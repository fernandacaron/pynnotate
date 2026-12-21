"""Validate search settings and coordinate interactive search flows."""

from pynnotate.main.services.common_service import (
    load_synonyms_from_str,
    report_message,
    sanitize_filename,
)
from pynnotate.main.services.query_service import make_query
from pynnotate.main.services.download_workflow_service import download_sequences


def begin_search(config, root=None):

	from datetime import datetime
	import threading
	import logging
	import os
	import re

	logging.basicConfig(level=logging.INFO, format='%(levelname)s:%(message)s')

	from pynnotate.main.synonym_updates import export_effective_synonyms

	report_message("WELCOME TO PYNNOTATE!\n", "info", "Info")

	email = config.get("email", "")
	title = config.get("title", "")
	additional = config.get("additional", "")
	organisms = config.get("organisms", "")
	genes = config.get("genes", "")
	fields = config.get("fields", "")
	output_name = config.get("output_name", "")
	folder_name = config.get("folder_name", "")
	if folder_name:
		folder_name = sanitize_filename(folder_name)
	include_id = config.get("include_id", True)
	mito = config.get("mito", False)
	mitogenome = config.get("mitogenome", False)
	ids_text = config.get("ids_text", "")
	chloroplast = config.get("chloroplast", False)
	min_len = config.get("min_len", "")
	max_len = config.get("max_len", "")
	delete_unverified = config.get("delete_unverified", False)
	extraction = config.get("extraction", False)
	overlap = config.get("overlap", False)
	unique = config.get("unique", False)
	prioritize = config.get("prioritize_more_genes", False)
	logmissing = config.get("logmissing", False)
	org_type = config.get("org_type", "animal_mito")
	api_key = config.get("api_key", "")
	add_synonyms = config.get("add_synonyms", "")

	if unique and not extraction:
		report_message(
			"Flexible mode requires 'Separate gene extraction' to identify and compare genes.",
			"warning", "Required option", root
		)
		return

	if not extraction:
		if overlap:
			report_message("⚠️  '--overlap' ignored because '--extraction' was not enabled.", "warning", "Warning")
		if logmissing:
			report_message("⚠️  '--logmissing' ignored because '--extraction' was not enabled.", "warning", "Warning")
		overlap = False
		logmissing = False
	elif org_type != "animal_mito":
		if overlap:
			report_message("⚠️  '--overlap' is only applicable to 'animal_mito'. Ignoring.", "warning", "Warning")
		overlap = False

	if add_synonyms:
		try:
			if isinstance(add_synonyms, dict):
				user_synonyms = add_synonyms
			elif isinstance(add_synonyms, str):
				user_synonyms = load_synonyms_from_str(add_synonyms, root)
			else:
				raise ValueError("add_synonyms must be a string or a dictionary.")
		except ValueError as e:
			report_message(f"Failed to parse synonyms: {e}", "error", "Error", root)
			return
	else:
		user_synonyms = {}

	try:
		synonym_snapshot = export_effective_synonyms(org_type, user_synonyms)
	except Exception as e:
		report_message(f"Failed to load the synonym database: {e}", "error", "Error", root)
		return
	alias_map = synonym_snapshot["synonyms"]

	valid_fields = ["organism", "isolate", "specimen_voucher", "geo_loc_name",
		"country", "collection_date", "host", "strain", "isolation_source",
		"lat_lon"]

	add_unverified_deletion = delete_unverified

	if not fields or not output_name or not email:
		report_message("Fill in the required fields: email, output, and header", "warning", "Required fields", root)
		return

	if isinstance(fields, list):
		header_fields = [i.strip() for i in fields if i.strip()]
	elif isinstance(fields, str):
		header_fields = [i.strip() for i in re.split(r"[\s,]+", fields) if i.strip()]
	else:
		header_fields = []

	invalid_fields = [f for f in header_fields if f not in valid_fields]
	
	if invalid_fields:
		report_message(f"Invalid fields: {', '.join(invalid_fields)}", "error", "Error", root)
		return

	if min_len or max_len:
		try:
			min_val = int(min_len) if min_len else ""
			max_val = int(max_len) if max_len else ""
		except ValueError:
			report_message("Min/max size values must be integers.", "error", "Error", root)
			return

	date_string = datetime.now().strftime("%d%b%y").lower()
	time_string = datetime.now().strftime("%Hh%Mm%Ss").lower()
	folder = output_name if isinstance(output_name, str) else output_name[0]

	if folder_name:
		output_dir = os.path.join(folder, folder_name)
	else:
		output_dir = os.path.join(folder, f"pynnotate_{date_string}_{time_string}")

	def launch_download(download_config, download_genes, download_query):
		ui_state = None
		if root is not None:
			from pynnotate.graphic.utils import create_loading_window_with_progress
			ui_state = create_loading_window_with_progress(root)

		worker = threading.Thread(
			target=download_sequences,
			args=(
				email, ids, output_dir, header_fields, alias_map,
				download_config, download_genes, download_query, root, ui_state,
			),
			name="pynnotate-download",
		)
		worker.start()

	if ids_text:
		if isinstance(ids_text, str):
			ids = [i.strip() for i in re.split(r"[\s,]+", ids_text) if i.strip()]
		else:
			ids = [str(i).strip() for i in ids_text if str(i).strip()]

		if root is not None:
			from tkinter import messagebox
			proceed_man = messagebox.askyesno("Confirmation", f"🔢 {len(ids)} IDs provided manually.\n\nDo you want to start the download?")
		else:
			response_man = input(f"🔢 {len(ids)} IDs provided manually.\n\nDo you want to start the download? (y/n): ")
			proceed_man = response_man.lower() in ["y", "yes"]

		if proceed_man:
			config = {
				"include_id": include_id,
				"extract_all_genes": extraction,
				"delete_overlap": overlap,
				"unique_species": unique,
				"prioritize_more_genes": prioritize,
				"min_len": int(min_len or 0),
				"max_len": int(max_len or 999999),
				"log_missing": logmissing,
				"org_type": org_type,
				"api_key": api_key,
				"add_synonyms": add_synonyms,
				"mitogenome": mitogenome,
				"chloroplast": chloroplast,
				"synonym_database": synonym_snapshot,
			}
			launch_download(config, genes, None)
		return

	if not any([genes, organisms, title, additional, mito, mitogenome, chloroplast]):
		report_message("Invalid search: Please enter genes, organism, title or select at least one mitochondria/mitogenome option to perform the search.", "warning", "Warning", root)
		return

	def run_query():
		return make_query(
			email, alias_map, genes, organisms, mito, mitogenome, chloroplast,
			title, additional, min_len, max_len, add_unverified_deletion, api_key,
			history=True, folder=output_dir)

	try:
		if root is not None and hasattr(root, "wait_variable"):
			from concurrent.futures import ThreadPoolExecutor
			import tkinter as tk
			done = tk.BooleanVar(master=root)
			with ThreadPoolExecutor(max_workers=1) as pool:
				future = pool.submit(run_query)
				def poll():
					if future.done():
						done.set(True)
					else:
						root.after(100, poll)
				root.after(10, poll)
				root.wait_variable(done)
				ids, query = future.result()
		else:
			ids, query = run_query()
	except Exception as error:
		report_message(f"Search failed: {error}", "error", "Error", root)
		return

	history = ids if isinstance(ids, tuple) else None
	if history:
		ids = range(history[0])
	if ids:
		if root is not None:
			from pynnotate.graphic.utils import confirm_query_download
			proceed_down = confirm_query_download(root, len(ids), query)
		else:
			response_down = input(f"🔢 {len(ids)} records found.\n\nDo you want to start downloading? (y/n): ")
			proceed_down = response_down.lower() in ["y", "yes"]
		if proceed_down:
			config = {
				"include_id": include_id,
				"extract_all_genes": extraction,
				"delete_overlap": overlap,
				"unique_species": unique,
				"prioritize_more_genes": prioritize,
				"min_len": int(min_len or 0),
				"max_len": int(max_len or 999999),
				"log_missing": logmissing,
				"org_type": org_type,
				"api_key": api_key,
				"add_synonyms": add_synonyms,
				"mitogenome": mitogenome,
				"chloroplast": chloroplast,
				"synonym_database": synonym_snapshot,
			}
			config["history"] = history
			launch_download(config, genes, query)
	else:
		report_message("No results: No ID found for search.", "info", "Info", root)
