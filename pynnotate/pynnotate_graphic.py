# -*- coding: utf-8 -*-
# pynnotate_graphic.py (revisado)

import sys, os, traceback, pathlib, logging, queue, threading, webbrowser, json
import tkinter as tk
from tkinter import ttk, filedialog, messagebox
from PIL import Image, ImageTk

if not __package__:
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

# --- Patch SSL para certificados (tolerante) ---
import ssl
try:
    import certifi
    ssl._create_default_https_context = lambda: ssl.create_default_context(cafile=certifi.where())
except Exception:
    # Se certifi não estiver disponível, segue com o contexto padrão
    pass

# ===== Helpers para rodar empacotado e logar erros =====
def _app_base():
    # Quando empacotado, PyInstaller expõe _MEIPASS com os arquivos do bundle
    return getattr(sys, "_MEIPASS", os.path.dirname(os.path.abspath(__file__)))

BASE = _app_base()

def resource_path(*parts):
    """Resolve caminho tanto em dev quanto no bundle do PyInstaller."""
    return os.path.join(BASE, *parts)

# (Opcional, mas ajuda com código que ainda usa caminhos relativos)
if getattr(sys, "_MEIPASS", None):
    os.chdir(BASE)

# Diretório de logs do app
LOG_DIR = pathlib.Path.home() / ".pynnotate" / "logs"
LOG_DIR.mkdir(parents=True, exist_ok=True)
LOG_FILE = LOG_DIR / "app_startup.log"
logging.basicConfig(
    filename=str(LOG_FILE),
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s"
)

# ===== Imports do projeto =====
from pynnotate import __version__
from pynnotate.graphic.utils import (
    configure_app_theme, show_gene_selector, show_field_selector, show_help, open_genome_guide
)
from pynnotate.main.services.search_workflow_service import begin_search
from pynnotate.main.services.common_service import combine_synonym_inputs
from pynnotate.main.synonym_updates import (
    check_for_synonym_updates,
    get_synonym_database_info,
    install_synonym_update,
    restore_bundled_synonym_database,
)


def open_custom_synonym_editor(parent, initial_synonyms, on_save):
    dialog = tk.Toplevel(parent)
    dialog.title("Add gene synonyms")
    dialog.transient(parent)
    dialog.grab_set()
    dialog.configure(background=parent.cget("background"))
    dialog_width = max(320, min(600, int(parent.winfo_screenwidth() * 0.9)))
    dialog_height = max(320, min(650, int(parent.winfo_screenheight() * 0.85)))
    dialog.geometry(f"{dialog_width}x{dialog_height}")
    dialog.minsize(min(480, dialog_width), min(420, dialog_height))

    synonyms = {gene: list(aliases) for gene, aliases in initial_synonyms.items()}
    editing_gene = {"value": None}

    ttk.Label(
        dialog,
        text=(
            "Add one gene name (key), then enter each synonym (value) on its own line. "
            "Select an existing row to edit it."
        ),
        wraplength=max(240, dialog_width - 36),
        justify="left",
    ).pack(fill="x", padx=18, pady=(14, 8))

    fields = ttk.Frame(dialog)
    fields.pack(fill="x", padx=18)

    ttk.Label(fields, text="Gene name (key):").grid(row=0, column=0, sticky="w", pady=4)
    gene_var = tk.StringVar()
    gene_entry = ttk.Entry(fields, textvariable=gene_var)
    gene_entry.grid(row=0, column=1, sticky="ew", padx=(8, 0), pady=(2, 6))

    ttk.Label(
        fields,
        text="Synonyms (one per line):",
    ).grid(row=1, column=0, sticky="nw", pady=4)
    aliases_entry = tk.Text(
        fields,
        height=4,
        wrap="word",
        font=("TkTextFont", 12),
        background="#FFFFFF",
        foreground="#263449",
        insertbackground="#263449",
        relief="solid",
        borderwidth=1,
        highlightthickness=0,
        padx=8,
        pady=6,
    )
    aliases_entry.grid(row=1, column=1, sticky="ew", padx=(8, 0), pady=4)
    fields.columnconfigure(1, weight=1)

    table_frame = ttk.Frame(dialog)
    table_frame.pack(fill="both", expand=True, padx=18, pady=(8, 4))

    table = ttk.Treeview(
        table_frame,
        columns=("gene", "synonyms"),
        show="headings",
        height=6,
        selectmode="extended",
    )
    table.heading("gene", text="Gene name")
    table.heading("synonyms", text="Synonyms")
    gene_column_width = min(120, max(90, dialog_width // 4))
    table.column("gene", width=gene_column_width, stretch=False)
    table.column(
        "synonyms",
        width=max(100, dialog_width - gene_column_width - 100),
    )
    table.pack(side="left", fill="both", expand=True)
    table_scrollbar = ttk.Scrollbar(table_frame, orient="vertical", command=table.yview)
    table_scrollbar.pack(side="right", fill="y")
    table.configure(yscrollcommand=table_scrollbar.set)

    preview_label = ttk.Label(
        dialog,
        text="JSON preview (this is the structure that will be used):",
    )
    preview_label.pack(anchor="w", padx=18, pady=(8, 3))

    preview_frame = ttk.Frame(dialog)
    preview_frame.pack(fill="both", expand=True, padx=18, pady=(0, 8))
    preview = tk.Text(
        preview_frame,
        height=7,
        wrap="none",
        font=("TkFixedFont", 12),
        background="#FFFFFF",
        foreground="#263449",
        insertbackground="#263449",
        relief="solid",
        borderwidth=1,
        highlightthickness=0,
        padx=8,
        pady=6,
        state="disabled",
    )
    preview.pack(side="left", fill="both", expand=True)
    preview_y_scrollbar = ttk.Scrollbar(
        preview_frame,
        orient="vertical",
        command=preview.yview,
    )
    preview_y_scrollbar.pack(side="right", fill="y")
    preview_x_scrollbar = ttk.Scrollbar(
        dialog,
        orient="horizontal",
        command=preview.xview,
    )
    preview_x_scrollbar.pack(fill="x", padx=18, pady=(0, 5))
    preview.configure(
        yscrollcommand=preview_y_scrollbar.set,
        xscrollcommand=preview_x_scrollbar.set,
    )

    def refresh_table():
        table.delete(*table.get_children())
        selected_item = None
        for gene, aliases in synonyms.items():
            item = table.insert("", "end", values=(gene, ", ".join(aliases)))
            if gene == editing_gene["value"]:
                selected_item = item
        if selected_item:
            table.selection_set(selected_item)
            table.focus(selected_item)

        preview.configure(state="normal")
        preview.delete("1.0", tk.END)
        preview.insert("1.0", json.dumps(synonyms, ensure_ascii=False, indent=2))
        preview.configure(state="disabled")

    def clear_form():
        editing_gene["value"] = None
        gene_var.set("")
        aliases_entry.delete("1.0", tk.END)
        update_button.configure(state="disabled")
        refresh_table()
        gene_entry.focus_set()

    def get_form_values():
        gene = gene_var.get().strip()
        aliases = [
            line.strip()
            for line in aliases_entry.get("1.0", tk.END).splitlines()
            if line.strip()
        ]
        if not gene:
            messagebox.showerror("Gene synonyms", "Enter a gene name.", parent=dialog)
            gene_entry.focus_set()
            return None
        if not aliases:
            messagebox.showerror(
                "Gene synonyms",
                "Enter at least one synonym, with each synonym on its own line.",
                parent=dialog,
            )
            aliases_entry.focus_set()
            return None
        return gene, list(dict.fromkeys(aliases))

    def add_gene():
        values = get_form_values()
        if values is None:
            return False
        gene, aliases = values
        if gene in synonyms:
            messagebox.showerror(
                "Gene synonyms",
                "That gene already exists. Select it in the list and use Update selected.",
                parent=dialog,
            )
            return False
        synonyms[gene] = aliases
        clear_form()
        return True

    def update_gene():
        old_gene = editing_gene["value"]
        if old_gene is None:
            messagebox.showinfo("Gene synonyms", "Select an entry to update.", parent=dialog)
            return False
        values = get_form_values()
        if values is None:
            return False
        gene, aliases = values
        if gene != old_gene and gene in synonyms:
            messagebox.showerror(
                "Gene synonyms",
                "Another entry already uses that gene name.",
                parent=dialog,
            )
            return False
        del synonyms[old_gene]
        synonyms[gene] = aliases
        editing_gene["value"] = gene
        refresh_table()
        return True

    def remove_selected():
        selected = table.selection()
        if not selected:
            messagebox.showinfo("Gene synonyms", "Select an entry to remove.", parent=dialog)
            return
        for item in selected:
            gene = table.item(item, "values")[0]
            synonyms.pop(gene, None)
        clear_form()

    def load_selected(_event=None):
        selected = table.selection()
        if len(selected) != 1:
            editing_gene["value"] = None
            update_button.configure(state="disabled")
            return
        gene = table.item(selected[0], "values")[0]
        editing_gene["value"] = gene
        gene_var.set(gene)
        aliases_entry.delete("1.0", tk.END)
        aliases_entry.insert("1.0", "\n".join(synonyms[gene]))
        update_button.configure(state="normal")

    refresh_table()
    gene_entry.focus_set()
    table.bind("<<TreeviewSelect>>", load_selected)

    actions = ttk.Frame(dialog)
    actions.pack(fill="x", padx=18, pady=(2, 10))

    management_actions = ttk.Frame(actions)
    management_actions.pack(fill="x")
    for column in range(2):
        management_actions.columnconfigure(column, weight=1)
    ttk.Button(
        management_actions,
        text="Add new gene",
        command=add_gene,
    ).grid(row=0, column=0, sticky="ew", padx=(0, 4), pady=2)
    ttk.Button(
        management_actions,
        text="New entry / clear",
        command=clear_form,
    ).grid(row=0, column=1, sticky="ew", padx=(4, 0), pady=2)
    update_button = ttk.Button(
        management_actions,
        text="Update selected",
        command=update_gene,
        state="disabled",
    )
    update_button.grid(row=1, column=0, sticky="ew", padx=(0, 4), pady=2)
    ttk.Button(
        management_actions,
        text="Remove selected",
        command=remove_selected,
    ).grid(row=1, column=1, sticky="ew", padx=(4, 0), pady=2)

    def save_and_close():
        has_pending_values = bool(
            gene_var.get().strip() or aliases_entry.get("1.0", tk.END).strip()
        )
        if has_pending_values:
            save_pending = update_gene if editing_gene["value"] is not None else add_gene
            if not save_pending():
                return
        on_save(synonyms)
        dialog.destroy()

    dialog.protocol("WM_DELETE_WINDOW", save_and_close)
    close_actions = ttk.Frame(actions)
    close_actions.pack(fill="x", pady=(6, 0))
    ttk.Button(close_actions, text="Discard", command=dialog.destroy).pack(side="right")
    ttk.Button(close_actions, text="Save and close", command=save_and_close).pack(
        side="right", padx=(0, 8)
    )


# ========= Lógica do botão principal (começar busca) =========
def start_download():
    """Coleta configurações da GUI e chama begin_search()."""
    try:
        custom_synonyms = combine_synonym_inputs(
            entry_syn.get("1.0", tk.END).strip(),
            interactive_synonyms,
        )
    except ValueError as exc:
        messagebox.showerror("Invalid gene synonyms", str(exc), parent=root)
        return

    selected_mode = filter_mode_var.get()

    if selected_mode == "strict":
        prioritize_more_genes = True
        unique_species = False
    elif selected_mode == "flexible":
        prioritize_more_genes = False
        unique_species = True
    else:
        prioritize_more_genes = False
        unique_species = False

    config = {
        "email": entry_email.get().strip(),
        "title": entry_title.get().strip(),
        "organisms": entry_org.get().strip(),
        "genes": entry_genes.get().strip(),
        "fields": entry_fields.get().strip(),
        "output_name": entry_path.get().strip(),
        "folder_name": folder_name_var.get().strip(),
        "include_id": var_id.get(),
        "mito": var_mito.get(),
        "mitogenome": var_mitogenome.get(),
        "ids_text": entry_ids.get("1.0", tk.END).strip(),
        "chloroplast": var_chloroplast.get(),
        "min_len": entry_min_len.get(),
        "max_len": entry_max_len.get(),
        "delete_unverified": var_delete_unverified.get(),
        "extraction": var_extract_all_genes.get(),
        "overlap": var_delete_overlap.get(),
        "unique": unique_species,
        "prioritize_more_genes": prioritize_more_genes,
        "logmissing": var_log_missing.get(),
        "org_type": var_org_type.get(),
        "api_key": entry_api_key.get().strip(),
        "add_synonyms": custom_synonyms,
        "additional": entry_add.get().strip(),
    }
    begin_search(config, root=root)


# ========= Construção da GUI =========
def create_viewport():
    frame = ttk.Frame(root)
    frame.grid(row=0, column=0, sticky="nsew")

    root.grid_rowconfigure(0, weight=1)
    root.grid_columnconfigure(0, weight=1)

    frame.grid_rowconfigure(0, weight=1)
    frame.grid_columnconfigure(0, weight=1)
    canvas = tk.Canvas(
        frame,
        borderwidth=0,
        highlightthickness=0,
        background="#F3F6FA",
    )
    canvas.grid(row=0, column=0, sticky="nsew")

    vertical_scrollbar = ttk.Scrollbar(frame, orient="vertical", command=canvas.yview)
    vertical_scrollbar.grid(row=0, column=1, sticky="ns")
    horizontal_scrollbar = ttk.Scrollbar(frame, orient="horizontal", command=canvas.xview)
    horizontal_scrollbar.grid(row=1, column=0, sticky="ew")
    horizontal_scrollbar.grid_remove()
    canvas.configure(
        yscrollcommand=vertical_scrollbar.set,
        xscrollcommand=horizontal_scrollbar.set,
    )

    content_window = canvas.create_window((0, 0), anchor="nw")
    # Geometry requests settle asynchronously. Never re-enter Tk from Configure.
    pending = None
    last_geometry = None

    def update_scroll_region():
        nonlocal pending, last_geometry
        pending = None
        if not frames or not canvas.winfo_ismapped():
            return
        width, height = canvas.winfo_width(), canvas.winfo_height()
        content = frames[current_index][1]
        cw, ch = content.winfo_reqwidth(), content.winfo_reqheight()
        geometry = (width, height, cw, ch)
        if geometry == last_geometry:
            return
        last_geometry = geometry
        if ch > height:
            vertical_scrollbar.grid()
        else:
            vertical_scrollbar.grid_remove()
        if cw > width:
            horizontal_scrollbar.grid()
        else:
            horizontal_scrollbar.grid_remove()
        canvas.coords(content_window, max(0, (width-cw)//2), max(0, (height-ch)//2))
        canvas.configure(scrollregion=(0, 0, max(width, cw), max(height, ch)))

    def schedule_scroll_region_update(_event=None):
        nonlocal pending
        if pending is None:
            pending = canvas.after_idle(update_scroll_region)

    canvas.bind("<Configure>", schedule_scroll_region_update)
    canvas.bind("<Map>", schedule_scroll_region_update)
    canvas.bind(
        "<MouseWheel>",
        lambda event: canvas.yview_scroll(-1 if event.delta > 0 else 1, "units"),
    )
    canvas.bind("<Button-4>", lambda _event: canvas.yview_scroll(-1, "units"))
    canvas.bind("<Button-5>", lambda _event: canvas.yview_scroll(1, "units"))
    frame.page_canvas = canvas
    frame.refresh_layout = schedule_scroll_region_update
    frame.page_slot = content_window
    return frame


def create_centered_frame():
    # A single mapped canvas avoids unmapping the whole viewport on Tk/Aqua.
    frame = viewport
    content = ttk.Frame(frame.page_canvas)
    content.bind("<Configure>", frame.refresh_layout)
    frames.append((frame, content))
    return frame, content


def set_synonyms_from_editor(root, entry_widget):
    current_value = entry_widget.get("1.0", tk.END).strip()

    def apply_result(result):
        entry_widget.delete("1.0", tk.END)
        if result:
            entry_widget.insert("1.0", result)

    open_synonyms_editor(
        root,
        on_save=apply_result,
        initial_value=current_value,
    )


def _synonym_status_text():
    info = get_synonym_database_info()
    source = "downloaded update" if info["source"] == "downloaded" else "included with app"
    return (
        f"Current base: {info['dictionary_version']} "
        f"(revision {info['database_revision']}, {source})"
    )


def refresh_synonym_status():
    try:
        synonym_status_var.set(_synonym_status_text())
    except Exception as exc:
        synonym_status_var.set(f"Synonym database unavailable: {exc}")


def check_synonym_updates_from_gui():
    """Check manually without blocking Tk's main thread."""
    btn_check_synonyms.config(state="disabled")
    btn_restore_synonyms.config(state="disabled")
    synonym_status_var.set("Checking the official synonym database...")
    result_queue = queue.Queue()

    def worker():
        try:
            result_queue.put(("ok", check_for_synonym_updates()))
        except Exception as exc:
            result_queue.put(("error", exc))

    def poll_result():
        try:
            status, payload = result_queue.get_nowait()
        except queue.Empty:
            root.after(100, poll_result)
            return

        btn_check_synonyms.config(state="normal")
        btn_restore_synonyms.config(state="normal")
        if status == "error":
            refresh_synonym_status()
            messagebox.showerror(
                "Synonym update",
                "The update could not be checked. The current local database was kept.\n\n"
                f"Details: {payload}",
            )
            return

        if not payload["update_available"]:
            refresh_synonym_status()
            messagebox.showinfo(
                "Synonym update",
                "The synonym database is already up to date!\n\n"
                f"Local: {payload['current_version']} (revision {payload['current_revision']})\n"
                f"Official: {payload['remote_version']} (revision {payload['remote_revision']})",
            )
            return

        changes = payload["changes"]
        install = messagebox.askyesno(
            "Synonym update available",
            f"A new complete database is available.\n\n"
            f"Current: {payload['current_version']} (revision {payload['current_revision']})\n"
            f"New: {payload['remote_version']} (revision {payload['remote_revision']})\n\n"
            f"Genes added/removed: {changes['genes_added']}/{changes['genes_removed']}\n"
            f"Aliases added/removed: {changes['aliases_added']}/{changes['aliases_removed']}\n\n"
            "Install it now?",
        )
        if not install:
            refresh_synonym_status()
            return
        try:
            info = install_synonym_update(payload)
            refresh_synonym_status()
            messagebox.showinfo(
                "Synonym update",
                f"Database {info['dictionary_version']} installed successfully.\n"
                "All four official genome dictionaries were updated.",
            )
        except Exception as exc:
            refresh_synonym_status()
            messagebox.showerror(
                "Synonym update",
                "The update was not installed; the previous database was preserved.\n\n"
                f"Details: {exc}",
            )

    threading.Thread(target=worker, name="synonym-update-check", daemon=True).start()
    root.after(100, poll_result)


def restore_bundled_synonyms_from_gui():
    try:
        info = get_synonym_database_info()
    except Exception as exc:
        messagebox.showerror("Synonym database", f"The database could not be read.\n\nDetails: {exc}")
        return
    if info["source"] == "bundled":
        messagebox.showinfo("Synonym database", "The app is already using its included database.")
        return
    if not messagebox.askyesno(
        "Restore included database",
        "Remove the downloaded update and return to the database included with this app?",
    ):
        return
    try:
        restore_bundled_synonym_database()
        refresh_synonym_status()
        messagebox.showinfo("Synonym database", "The included database was restored.")
    except Exception as exc:
        refresh_synonym_status()
        messagebox.showerror(
            "Synonym database",
            f"The downloaded database could not be removed.\n\nDetails: {exc}",
        )


def suggest_synonym_on_github():
    url = (
        "https://github.com/fernandacaron/pynnotate/issues/new"
        "?title=Synonym%20database%20suggestion"
        "&body=Genome%20type%3A%0ACanonical%20gene%3A%0ANew%20alias%3A%0AReference%20or%20example%20accession%3A"
    )
    webbrowser.open(url)


def update_checkbox_overlay_state(*args):
    org_type = var_org_type.get()
    if org_type != "animal_mito" or not var_extract_all_genes.get():
        chk_delete_overlap.config(state="disabled")
        var_delete_overlap.set(False)
    else:
        chk_delete_overlap.config(state="normal")


def update_extraction_warning(*args):
    if var_extract_all_genes.get():
        warning_extract_all_genes.pack(anchor="center", padx=5, pady=(10, 5))
    else:
        warning_extract_all_genes.pack_forget()


def update_extraction_options(*args):
    if filter_mode_var.get() == "flexible" and not var_extract_all_genes.get():
        var_extract_all_genes.set(True)
        return
    if var_extract_all_genes.get():
        chk_delete_overlap.pack(anchor="center", padx=5, pady=(0, 8))
        chk_delete_overlap.config(state="normal")
        chk_log_missing.pack(anchor="center", padx=5, pady=(0, 8))
        chk_log_missing.config(state="normal")
        update_checkbox_overlay_state()
    else:
        chk_delete_overlap.config(state="disabled")
        var_delete_overlap.set(False)
        chk_log_missing.config(state="disabled")
        var_log_missing.set(False)


def update_filtering_warning(*args):
    flexible = filter_mode_var.get() == "flexible"
    chk_extract_all_genes.configure(
        state="disabled" if flexible else "normal",
        text="Separate gene extraction [required in Flexible]" if flexible else "Separate gene extraction [optional]")
    if flexible:
        var_extract_all_genes.set(True)
    update_extraction_options()
    if filter_mode_var.get() == "strict":
        warning_label_strict.pack(anchor="center", padx=5, pady=(10, 5))
        warning_label_unconstrained.pack_forget()
        warning_label_flexible.pack_forget()
    elif filter_mode_var.get() == "unconstrained":
        warning_label_strict.pack_forget()
        warning_label_unconstrained.pack(anchor="center", padx=5, pady=(10, 5))
        warning_label_flexible.pack_forget()
    else:
        var_extract_all_genes.set(True)
        warning_label_strict.pack_forget()
        warning_label_unconstrained.pack_forget()
        warning_label_flexible.pack(anchor="center", padx=5, pady=(10, 5))


def audit_log():
    from pynnotate.main.audit import main as audit, parse_log
    from pynnotate.main.synonym_updates import _bundled_database_path
    filename = filedialog.askopenfilename(parent=root, title="Select Pynnotate log.txt")
    if not filename:
        return
    path = pathlib.Path(filename)
    try:
        if not parse_log(path)[1]:
            messagebox.showinfo("Synonym audit", "No unknown aliases in this log.", parent=root)
            return
        destination = path.parent / "synonym_audit"
        if destination.exists() and not messagebox.askyesno("Synonym audit", "Replace existing audit reports?", parent=root):
            return
        audit([str(path), "--database", str(_bundled_database_path()), "--output-dir", str(destination)])
        ready = destination / "synonyms_ready_to_paste.txt"
        suggestions = json.loads(ready.read_text(encoding="utf-8"))
        count = sum(len(values) for values in suggestions.values())
        message = (f"{count} suggested aliases. Review synonyms_ready_to_paste.txt, then copy its entire contents into Step 1."
                   if count else "No aliases proposed. Check audit_report.md for details.")
        messagebox.showinfo("Synonym audit complete", f"{message}\n\nOutput folder\n{destination}", parent=root)
    except (Exception, SystemExit) as error:
        messagebox.showerror("Synonym audit", str(error), parent=root)


def form_field(parent, label, *, variable=None, multiline=False, action=None):
    # Center labels over the full row. Only rows with a button split the input area.
    block = ttk.Frame(parent)
    block.pack(pady=(5, 8))
    block.columnconfigure(0, weight=1, minsize=field_width)
    block.columnconfigure(1, minsize=action_width)
    ttk.Label(block, text=label, wraplength=520, justify="center").grid(
        row=0, column=0, columnspan=2, pady=(0, 6))
    if action:
        caption, callback = action
        ttk.Button(block, text=caption, width=13, command=callback).grid(
            row=1, column=1, sticky="nsew", padx=(8, 0))
    if multiline:
        widget = tk.Text(block, height=3, width=1, font="TkTextFont",
                         borderwidth=0, highlightthickness=1, highlightbackground="#466A98",
                         highlightcolor="#28588E", padx=7, pady=5)
    else:
        widget = ttk.Entry(block, width=55, textvariable=variable)
    widget.grid(row=1, column=0, columnspan=1 if action else 2, sticky="ew")
    return widget


def choose_folder():
    folder = filedialog.askdirectory(title="Choose a folder to save the results")
    if folder:
        path_var.set(folder)


def show_frame(index):
    global current_index
    if not 0 <= index < len(frames):
        return
    page, content = frames[index]
    canvas = page.page_canvas
    current_index = index
    canvas.focus_set()
    canvas.itemconfigure(page.page_slot, window=content)
    canvas.xview_moveto(0)
    canvas.yview_moveto(0)
    page.refresh_layout()

    # Let the button release finish before requesting the Aqua repaint.
    if sys.platform == "darwin":
        def repaint():
            if current_index == index and canvas.winfo_ismapped():
                canvas.event_generate("<Expose>", width=canvas.winfo_width(),
                                      height=canvas.winfo_height(), when="tail")
                content.event_generate("<Expose>", width=content.winfo_width(),
                                       height=content.winfo_height(), when="tail")
        canvas.after(20, repaint)


def next_frame():
    if current_index + 1 < len(frames):
        show_frame(current_index + 1)


def previous_frame():
    if current_index - 1 >= 0:
        show_frame(current_index - 1)

def show_about():
    from tkinter import messagebox
    messagebox.showinfo(
        "About Pynnotate",
        f"Pynnotate v{__version__}\n"
        "© 2025–2026 Fernanda Caron, Felipe Magalhães, Matheus Salles, "
        "Bernardo Nunes & Fabricius Domingos\n\n"
        "If you use Pynnotate, please cite:\n"
        "Caron, F. S., Magalhães, F. M., Salles, M. M. A., Nunes, B., & "
        "Domingos, F. M. C. B. (2027). pynnotate: a flexible tool for retrieving "
        "and processing GenBank data in molecular evolution research and "
        "education. Manuscript in review.\n\n"
        "Documentation, updates and support: https://github.com/fernandacaron/pynnotate\n"
    )


# ========= Inicialização segura (com logging) =========
try:
    # Janela principal
    root = tk.Tk()
    root.title(f"Pynnotate v{__version__}")

    # Ícone / logo — busca logo_transparente.png em locais prováveis e mantém referência viva
    try:
        # Preferimos PNG via iconphoto (macOS/Linux). Windows também aceita.
        icon_candidates = [
            resource_path("data", "pynnotate.png"),
            resource_path("logo_transparente.png"),
        ]
        icon_path = next((p for p in icon_candidates if os.path.exists(p)), None)
        if icon_path:
            _logo_img_small = Image.open(icon_path).resize((64, 64))
            _logo_photo_small = ImageTk.PhotoImage(_logo_img_small)
            root.iconphoto(True, _logo_photo_small)
            root._icon_ref = _logo_photo_small  # evita GC

    except Exception as e:
        logging.warning("Falha ao definir ícone/logo da janela: %s", e)

    # Size the initial window to the current display and keep it resizable.
    try:
        from screeninfo import get_monitors
        monitors = get_monitors()
        monitor = next(
            (item for item in monitors if getattr(item, "is_primary", False)),
            monitors[0] if monitors else None,
        )
        if monitor:
            origin_x, origin_y = monitor.x, monitor.y
            screen_width, screen_height = monitor.width, monitor.height
        else:
            origin_x = origin_y = 0
            screen_width = root.winfo_screenwidth()
            screen_height = root.winfo_screenheight()
    except Exception as e:
        logging.warning("screeninfo indisponível (%s). Usando dimensões do Tk.", e)
        origin_x = origin_y = 0
        screen_width = root.winfo_screenwidth()
        screen_height = root.winfo_screenheight()

    window_width = max(320, min(850, int(screen_width * 0.9)))
    window_height = max(320, min(800, int(screen_height * 0.86)))
    root.geometry(
        f"{window_width}x{window_height}+"
        f"{origin_x + (screen_width - window_width) // 2}+"
        f"{origin_y + (screen_height - window_height) // 2}"
    )
    root.minsize(min(560, window_width), min(420, window_height))

    if sys.platform == "darwin":
        _base_scaling = root.tk.call('tk', 'scaling')
        _last_monitor_geom = {"value": None}

        def _get_current_monitor_geom():
            try:
                from screeninfo import get_monitors
                wx = root.winfo_x()
                wy = root.winfo_y()
                for m in get_monitors():
                    if m.x <= wx < m.x + m.width and m.y <= wy < m.y + m.height:
                        return (m.x, m.y, m.width, m.height)
            except Exception as e:
                logging.warning("screeninfo indisponível no monitor de reajuste: %s", e)
            return None

        def _reapply_scaling_and_geometry(event=None):
            geom = _get_current_monitor_geom()
            if geom is None or geom == _last_monitor_geom["value"]:
                return
            _last_monitor_geom["value"] = geom
            try:
                root.tk.call('tk', 'scaling', _base_scaling)
                w = root.winfo_width()
                h = root.winfo_height()
                x = root.winfo_x()
                y = root.winfo_y()
                if w > 1 and h > 1:
                    root.geometry(f"{w}x{h}+{x}+{y}")
            except Exception as e:
                logging.warning("Falha ao reaplicar escala/geometria: %s", e)
        _configure_after_id = {"id": None}

        def _on_configure(event):
            if event.widget is not root:
                return
            if _configure_after_id["id"] is not None:
                root.after_cancel(_configure_after_id["id"])
            _configure_after_id["id"] = root.after(200, _reapply_scaling_and_geometry)

        root.bind("<Configure>", _on_configure)

    # Tema
    configure_app_theme(root)

    # Frames
    current_index = 0
    frames = []
    viewport = create_viewport()

    # ---- Frame 0 ----
    frame0, content0 = create_centered_frame()

    try:
        # tenta nas pastas mais prováveis: data/, pynnotate/, pynnotate/main/
        candidates = [
            resource_path("data", "pynnotate.png"),
            resource_path("logo_transparente.png"),
        ]
        logo_path = next((p for p in candidates if os.path.exists(p)), None)
        if not logo_path:
            raise FileNotFoundError("Pynnotate logo not found in the application resources")

        logo_big = Image.open(logo_path).resize((200, 200))
        logo_photo = ImageTk.PhotoImage(logo_big)
        logo_label = ttk.Label(content0, image=logo_photo)
        logo_label.image = logo_photo  # evita GC
        logo_label.pack(pady=(0, 10))

        # opcional: também define o ícone da janela com o mesmo PNG
        try:
            root.iconphoto(True, logo_photo)
            root._icon_ref = logo_photo  # evita GC
        except Exception:
            pass

    except Exception as e:
        logging.warning("Não foi possível carregar o logo grande: %s", e)

    msg_label = ttk.Label(content0, text="Welcome to Pynnotate!", style="Title.TLabel")
    msg_label.pack(pady=(0, 20))

    intro_text = (
        "Pynnotate is your go-to tool for efficient gene extraction and analysis.\n\n"
        "Explore tutorials and tips to get the most out of the app."
    )
    intro_label = ttk.Label(content0, text=intro_text, justify="center")
    intro_label.pack(pady=(0, 20))

    next_btn = ttk.Button(content0, text="Start!", command=next_frame)
    next_btn.pack(pady=10)

    btn_about0 = ttk.Button(content0, text="Help / About", command=show_about)
    btn_about0.pack(pady=(0, 10))


    # ---- Frame 1 ----
    frame1, content1 = create_centered_frame()

    label_title = ttk.Label(content1, text="Step 1: Choose genome type", style="Title.TLabel")
    label_title.pack(pady=(0, 4))

    info_box = ttk.Frame(content1, padding=2)
    info_box.pack(fill="x", padx=10, pady=(4, 4))

    btn_guide_popup = ttk.Button(
        info_box,
        text="Read this before continuing",
        style="Primary.TButton",
        command=lambda: open_genome_guide(root),
    )
    btn_guide_popup.pack(anchor="center")

    var_org_type = tk.StringVar(value="animal_mito")
    var_org_type.trace_add("write", update_checkbox_overlay_state)

    interactive_synonyms = {}

    options_frame = ttk.Frame(content1)
    options_frame.pack(pady=4)

    r1 = ttk.Radiobutton(options_frame, text="Animal mitochondria", variable=var_org_type, value="animal_mito", style="type.TRadiobutton")
    r1.pack(anchor="w", pady=2)
    r_nuc = ttk.Radiobutton(options_frame, text="Animal nuclear", variable=var_org_type, value="animal_nuclear", style="type.TRadiobutton")
    r_nuc.pack(anchor="w", pady=2)
    r2 = ttk.Radiobutton(options_frame, text="Plant mitochondria", variable=var_org_type, value="plant_mito", style="type.TRadiobutton")
    r2.pack(anchor="w", pady=2)
    r3 = ttk.Radiobutton(options_frame, text="Chloroplast", variable=var_org_type, value="plant_chloro", style="type.TRadiobutton")
    r3.pack(anchor="w", pady=2)
    r4 = ttk.Radiobutton(options_frame, text="Other", variable=var_org_type, value="other", style="type.TRadiobutton")
    r4.pack(anchor="w", pady=2)

    frame_syn_header = ttk.Frame(content1)
    frame_syn_header.pack(fill="x", pady=(3, 0))

    inner_header_frame = ttk.Frame(frame_syn_header)
    inner_header_frame.pack(anchor="center")

    info_button = ttk.Button(
        inner_header_frame,
        text="Help",
        command=lambda: show_help(root),
    )
    info_button.pack(side="left", padx=(0, 5))

    label_syn = ttk.Label(
        inner_header_frame,
        text="Add gene synonyms [optional]:",
        style="Subtitle.TLabel",
    )
    label_syn.pack(side="left")

    interactive_synonym_frame = ttk.Frame(content1)
    interactive_synonym_frame.pack(fill="x", padx=25, pady=(4, 2))

    synonym_editor_status_var = tk.StringVar(value="No interactive synonyms added.")
    def update_interactive_synonym_status(synonyms):
        interactive_synonyms.clear()
        interactive_synonyms.update(synonyms)
        gene_count = len(interactive_synonyms)
        synonym_count = sum(len(aliases) for aliases in interactive_synonyms.values())
        if gene_count:
            gene_label = "gene" if gene_count == 1 else "genes"
            synonym_label = "synonym" if synonym_count == 1 else "synonyms"
            synonym_editor_status_var.set(
                f"{gene_count} {gene_label}, {synonym_count} {synonym_label} saved for this search."
            )
        else:
            synonym_editor_status_var.set("No interactive synonyms added.")

    ttk.Button(
        interactive_synonym_frame,
        text="Add or edit synonyms",
        command=lambda: open_custom_synonym_editor(
            root,
            interactive_synonyms,
            update_interactive_synonym_status,
        ),
    ).pack(side="left")

    ttk.Label(
        interactive_synonym_frame,
        textvariable=synonym_editor_status_var,
        wraplength=300,
        justify="left",
    ).pack(side="left", padx=(10, 0))

    ttk.Label(
        content1,
        text='Or paste a dictionary here, e.g. {"CYTB": ["CYTOCHROME B", "CYT B"]}',
        wraplength=550,
        justify="left",
    ).pack(anchor="w", padx=25, pady=(4, 0))

    entry_syn = tk.Text(
        content1, width=55,
        height=2,
        wrap="word",
        font=("TkTextFont", 12),
        background="#FFFFFF",
        foreground="#263449",
        insertbackground="#263449",
        relief="solid",
        borderwidth=1,
        highlightthickness=0,
        padx=8,
        pady=6,
    )
    entry_syn.pack(fill="x", padx=25, pady=(3, 8))

    synonym_update_frame = ttk.LabelFrame(
        content1,
        text="Official synonym database",
        padding=6,
    )
    synonym_update_frame.pack(fill="x", padx=25, pady=(4, 2))

    synonym_status_var = tk.StringVar()
    synonym_status_label = ttk.Label(
        synonym_update_frame,
        textvariable=synonym_status_var,
        style="Muted.TLabel",
    )
    synonym_status_label.pack(anchor="center", pady=(0, 7))

    synonym_update_buttons = ttk.Frame(synonym_update_frame)
    synonym_update_buttons.pack(anchor="center")
    ttk.Button(synonym_update_frame, text="Audit unknown aliases from log", command=audit_log).pack(pady=3)
    btn_check_synonyms = ttk.Button(
        synonym_update_buttons,
        text="Check for updates",
        command=check_synonym_updates_from_gui,
    )
    btn_check_synonyms.pack(side="left", padx=4)
    btn_restore_synonyms = ttk.Button(
        synonym_update_buttons,
        text="Restore included",
        command=restore_bundled_synonyms_from_gui,
    )
    btn_restore_synonyms.pack(side="left", padx=4)
    btn_suggest_synonym = ttk.Button(
        synonym_update_buttons,
        text="Suggest a synonym",
        command=suggest_synonym_on_github,
    )
    btn_suggest_synonym.pack(side="left", padx=4)
    ttk.Label(
        synonym_update_frame,
        text="Update all four animal and plant dictionaries together.",
        style="Muted.TLabel",
        wraplength=540,
        justify="center",
    ).pack(anchor="center", pady=(7, 0))
    refresh_synonym_status()

    button_frame = ttk.Frame(content1)
    btn_previous = ttk.Button(button_frame, text="Previous", width=12, command=previous_frame)
    btn_previous.pack(side="left", padx=10)
    btn_next = ttk.Button(button_frame, text="Next", width=12, command=next_frame)
    btn_next.pack(side="left", padx=10)
    button_frame.pack(pady=8)

    # ---- Frame 2 ----
    frame2, content2 = create_centered_frame()

    label_title = ttk.Label(content2, text="Step 2: Build custom search query", style="Title.TLabel")
    label_title.pack(pady=(0, 5))

    field_ruler = ttk.Entry(content2, width=55)
    field_width = field_ruler.winfo_reqwidth()
    field_ruler.destroy()
    action_ruler = ttk.Button(content2, width=13)
    action_width = action_ruler.winfo_reqwidth() + 8
    action_ruler.destroy()
    entry_ids = form_field(content2, "GenBank IDs (one per line or comma separated) [optional]", multiline=True)
    entry_genes = form_field(content2, "Gene(s) [e.g. 16S, COI] [optional]",
                             action=("Select genes", lambda: show_gene_selector(entry_genes, var_org_type.get(), root)))
    entry_org = form_field(content2, "Organism(s) [optional]")
    entry_title = form_field(content2, "Publication term (title, authors, year) [optional]")
    entry_add = form_field(content2, "Additional query [e.g. NOT sp.] [optional]")

    ttk.Label(content2, text="Refine GenBank search [optional]:").pack(anchor="center", pady=(10, 5))

    frame_checkboxes = ttk.Frame(content2)
    var_mito = tk.BooleanVar(value=False)
    chk_mito = ttk.Checkbutton(frame_checkboxes, text="Mitochondrial gene", variable=var_mito)
    chk_mito.grid(row=0, column=0, sticky="w", padx=5, pady=2)
    var_mitogenome = tk.BooleanVar(value=False)
    chk_mitogenome = ttk.Checkbutton(frame_checkboxes, text="Mitogenome", variable=var_mitogenome)
    chk_mitogenome.grid(row=0, column=1, sticky="w", padx=5, pady=2)
    var_chloroplast = tk.BooleanVar(value=False)
    chk_chloroplast = ttk.Checkbutton(frame_checkboxes, text="Chloroplast", variable=var_chloroplast)
    chk_chloroplast.grid(row=0, column=2, sticky="w", padx=5, pady=2)
    var_delete_unverified = tk.BooleanVar(value=False)
    chk_delete_unverified = ttk.Checkbutton(frame_checkboxes, text="Exclude UNVERIFIED", variable=var_delete_unverified)
    chk_delete_unverified.grid(row=0, column=3, sticky="w", padx=5, pady=2)
    frame_checkboxes.pack(pady=(0, 10), anchor="center")

    button_frame2 = ttk.Frame(content2)
    btn_previous = ttk.Button(button_frame2, text="Previous", width=12, command=previous_frame)
    btn_previous.pack(side="left", padx=10)
    btn_next_2 = ttk.Button(button_frame2, text="Next", width=12, command=next_frame)
    btn_next_2.pack(side="left", padx=10)
    button_frame2.pack(pady=20)

    # ---- Frame 3 ----
    frame3, content3 = create_centered_frame()

    label_title = ttk.Label(content3, text="Step 3: Formatting and filtering options for download", style="Title.TLabel")
    label_title.pack(pady=(0, 20))

    label_flexible = ttk.Label(content3, text="Choose the filtering mode:", style="Subtitle.TLabel")
    label_flexible.pack(pady=(25, 5))
    
    filter_mode_var = tk.StringVar(value="unconstrained")

    mode_group = ttk.Frame(content3)
    mode_group.pack(anchor="center")
    rbtn_unconstrained = ttk.Radiobutton(mode_group, text="Unconstrained: Retain all retrieved records", variable=filter_mode_var, value="unconstrained")
    rbtn_unconstrained.pack(anchor="w", pady=(5, 2))

    rbtn_strict = ttk.Radiobutton(
        mode_group,
        text="Strict: Select one representative individual per species",
        variable=filter_mode_var, value="strict"
    )
    rbtn_strict.pack(anchor="w", pady=2)

    rbtn_flexible = ttk.Radiobutton(
        mode_group,
        text="Flexible: Combine complementary genes at the species level",
        variable=filter_mode_var, value="flexible"
    )
    rbtn_flexible.pack(anchor="w", pady=(2, 10))

    warning_label_strict = ttk.Label(
        content3,
        text=("Strict mode: This mode filters and selects only one representative individual per species, "
              "keeping complementary accessions from that individual. Ranking by target count and length is based "
              "on the gene set defined in your selected genome type and/or custom user-provided synonym dictionary."),
        wraplength=550, justify="center", style="Muted.TLabel"
    )
    warning_label_unconstrained = ttk.Label(
        content3,
        text=("Unconstrained mode: Retains all retrieved records without filtering out duplicates or multiple sequences per species. "
              "If separate gene extraction is enabled in Step 4, only genes recognised by the selected and/or "
              "user-provided synonym dictionary will be extracted. "),
        wraplength=550, justify="center", style="Muted.TLabel"
    )
    warning_label_flexible = ttk.Label(
        content3,
        text=("Flexible mode requires separate gene extraction in Step 4. Automatically builds species supermatrices by combining complementary genes from different "
              "identified individuals. Gene FASTA headers contain only the species name; selected header fields and the "
              "GenBank-ID option apply exclusively to sequences.fasta, while full accession, isolate, and voucher "
              "provenance details are securely retained in genes_matrix.xlsx."),
        wraplength=550, justify="center", style="Muted.TLabel"
    )

    filter_mode_var.trace_add("write", update_filtering_warning)

    ttk.Label(content3, text="Complete sequences.fasta header fields (select):").pack(anchor="center", pady=(30, 5))
    fields_frame = ttk.Frame(content3)
    fields_frame.pack(fill="x", pady=(0, 10), padx=0)
    entry_fields = ttk.Entry(fields_frame, width=50)
    entry_fields.grid(row=0, column=0, sticky="ew", padx=(0, 5))
    entry_fields.insert(0, "organism")
    btn_fields = ttk.Button(fields_frame, text="Select", command=lambda: show_field_selector(entry_fields, root))
    btn_fields.grid(row=0, column=1)
    fields_frame.columnconfigure(0, weight=1)

    center_frame = ttk.Frame(content3)
    center_frame.pack(pady=2)

    var_id = tk.BooleanVar(value=True)
    chk_id = ttk.Checkbutton(center_frame, text="Include GenBank ID in fasta header [optional]", variable=var_id)
    chk_id.pack(anchor="center", pady=10)

    frame_min_len = ttk.Frame(content3)
    frame_min_len.pack(anchor="w", pady=(10, 10), fill="x")
    ttk.Label(frame_min_len, text="Minimum sequence size (bp) [optional]:").grid(row=0, column=0, sticky="w", padx=(0, 10))
    entry_min_len = ttk.Entry(frame_min_len, width=20)
    entry_min_len.grid(row=0, column=1, sticky="ew")
    frame_min_len.columnconfigure(1, weight=1)

    frame_max_len = ttk.Frame(content3)
    frame_max_len.pack(anchor="w", pady=(0, 10), fill="x")
    ttk.Label(frame_max_len, text="Maximum sequence size (bp) [optional]:").grid(row=0, column=0, sticky="w", padx=(0, 10))
    entry_max_len = ttk.Entry(frame_max_len, width=20)
    entry_max_len.grid(row=0, column=1, sticky="ew")
    frame_max_len.columnconfigure(1, weight=1)

    button_frame3 = ttk.Frame(content3)
    button_frame3.pack(pady=20)
    btn_previous3 = ttk.Button(button_frame3, text="Previous", width=12, command=previous_frame)
    btn_previous3.pack(side="left", padx=10)
    btn_next3 = ttk.Button(button_frame3, text="Next", width=12, command=next_frame)
    btn_next3.pack(side="left", padx=10)

    warning_label_unconstrained.pack(anchor="center", padx=5, pady=(10, 5))

    # ---- Frame 4 ----
    frame4, content4 = create_centered_frame()

    label_title = ttk.Label(content4, text="Step 4: Additional options", style="Title.TLabel")
    label_title.pack(pady=(0, 20))

    var_extract_all_genes = tk.BooleanVar(value=True)
    var_delete_overlap = tk.BooleanVar(value=False)
    var_log_missing = tk.BooleanVar(value=False)

    chk_extract_all_genes = ttk.Checkbutton(
        content4,
        text="Extract all annotated genes separately [optional]",
        variable=var_extract_all_genes,
        command=lambda: update_extraction_options(),
        style="Bold.TCheckbutton"
    )
    chk_extract_all_genes.pack(anchor="center", padx=5, pady=(0, 8))

    warning_extract_all_genes = ttk.Label(
        content4,
        text=("Gene extraction will be limited to the selected synonym dictionary. "
              "For example, when selecting 'plant_chloro', only chloroplast genes will be extracted. "
              "This is automatically required in 'Flexible' Mode, but optional in 'Strict' and 'Unconstrained' modes."),
        wraplength=550, justify="center", style="Muted.TLabel"
    )
    var_extract_all_genes.trace_add("write", update_extraction_warning)

    chk_delete_overlap = ttk.Checkbutton(
        content4,
        text="Fix overlap between extracted genes (only for animal mitochondria) [optional]",
        variable=var_delete_overlap
    )
    chk_delete_overlap.pack(anchor="center", padx=5, pady=(0, 8))

    chk_log_missing = ttk.Checkbutton(
        content4,
        text="Log missing genes per record, individual and taxon [optional]",
        variable=var_log_missing
    )
    chk_log_missing.pack(anchor="center", padx=5, pady=(0, 8))

    ttk.Label(
        content4,
        text="NCBI API key [optional]:",
        style="Subtitle.TLabel",
    ).pack(anchor="center", pady=(12, 5))
    entry_api_key = ttk.Entry(content4, width=52, show="*")
    entry_api_key.pack(anchor="center", padx=5, pady=(0, 8))
    ttk.Label(
        content4,
        text="Recommended for larger searches. The key is not written to the output log.",
        wraplength=520,
        justify="center",
        style="Muted.TLabel",
    ).pack(anchor="center", padx=5, pady=(0, 8))

    var_org_type.trace_add("write", update_checkbox_overlay_state)
    update_filtering_warning()

    button_frame4 = ttk.Frame(content4)
    button_frame4.pack(pady=20)
    btn_previous4 = ttk.Button(button_frame4, text="Previous", width=12, command=previous_frame)
    btn_previous4.pack(side="left", padx=10)
    btn_next4 = ttk.Button(button_frame4, text="Next", width=12, command=next_frame)
    btn_next4.pack(side="left", padx=10)

    warning_extract_all_genes.pack(anchor="center", padx=5, pady=(10, 5))

    # ---- Frame 5 ----
    frame5, content5 = create_centered_frame()

    label_title = ttk.Label(content5, text="Step 5: Final options", style="Title.TLabel")
    label_title.pack(pady=(0, 20))

    path_var = tk.StringVar()
    folder_name_var = tk.StringVar()
    entry_email = form_field(content5, "User e-mail to access NCBI database")
    entry_path = form_field(content5, "Output folder", variable=path_var,
                            action=("Select folder", choose_folder))
    entry_folder_name = form_field(content5, "Subfolder name [optional]", variable=folder_name_var)

    btn_previous5 = ttk.Button(content5, text="Previous", width=12, command=previous_frame)
    btn_previous5.pack(pady=25)

    btn = ttk.Button(
        content5,
        text="Search and download sequences",
        command=start_download,
        style="Primary.TButton",
    )
    btn.pack(pady=(10, 0))

    # Inicia com o primeiro frame
    show_frame(0)

    # Mainloop
    root.mainloop()

except Exception:
    # Crash amigável ao abrir pelo Finder: mostra diálogo e grava log
    try:
        with open(LOG_FILE, "w", encoding="utf-8") as f:
            f.write("=== Pynnotate crash ===\n")
            traceback.print_exc(file=f)
    except Exception:
        pass
    try:
        _r = tk.Tk(); _r.withdraw()
        messagebox.showerror("Erro ao iniciar", f"Ocorreu um erro.\nVeja o log em:\n{LOG_FILE}")
    except Exception:
        pass
    raise
