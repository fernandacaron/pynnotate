<div align="center">

<img src="pynnotate/data/pynnotate.png" alt="Pynnotate logo" width="120">

# Pynnotate

**Search, download and annotate GenBank sequences — no programming required.**

[![Python](https://img.shields.io/badge/Python-3.8+-blue?logo=python&logoColor=white)](https://www.python.org/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![Tests](https://github.com/fernandacaron/pynnotate/actions/workflows/tests.yml/badge.svg)](https://github.com/fernandacaron/pynnotate/actions/workflows/tests.yml)
[![Release](https://img.shields.io/github/v/release/fernandacaron/pynnotate)](https://github.com/fernandacaron/pynnotate/releases/latest)
<!-- DOI badge: replace XXXXXXX after the Zenodo release
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.XXXXXXX.svg)](https://doi.org/10.5281/zenodo.XXXXXXX)
-->

**Version 1.1.0** · [What's new](CHANGELOG.md) · [Design decisions and limitations](RELEASE_NOTES_1.1.0.md) <sub>(in Portuguese)</sub>

[🇧🇷 Versão em Português](README.pt-BR.md)

</div>

---

Pynnotate is a desktop application that builds GenBank queries, downloads the matching records, and extracts each annotated gene into analysis-ready FASTA files and spreadsheets. It was designed for researchers assembling molecular datasets for phylogenetics and molecular evolution, and for teachers and students taking their first steps in bioinformatics. Everything runs through a guided graphical interface; a command-line version is available for pipelines.

<p align="center">
  <img src="docs/images/page1.png" alt="Pynnotate welcome screen" width="560">
</p>

## Authors and citation

**Fernanda S. Caron**¹\*, **Felipe de M. Magalhães**²\*, **Matheus M. A. Salles**³, **Bernardo Nunes**⁴ and **Fabricius M. C. B. Domingos**³

<sub>¹ Graduate Program in Ecology and Conservation, Federal University of Paraná (UFPR), Brazil · ² Federal University of Paraíba (UFPB), Brazil · ³ Graduate Program in Zoology, Federal University of Paraná (UFPR), Brazil · ⁴ Department of Zoology, Federal University of Paraná (UFPR), Brazil · \* These authors contributed equally.</sub>

If you use Pynnotate, please cite:

> Caron, F. S.\*, Magalhães, F. M.\*, Salles, M. M. A., Nunes, B., & Domingos, F. M. C. B. (2027). Pynnotate: a flexible tool for retrieving and processing GenBank data in molecular evolution research and education. *Manuscript in review.*

and the version of the software you used (see [`CITATION.cff`](CITATION.cff), or click **Cite this repository** on GitHub). Pynnotate is released under the [MIT License](LICENSE).

## Contents

1. [Features](#features)
2. [Installation](#installation)
3. [Using the graphical interface](#using-the-graphical-interface)
4. [Output files](#output-files)
5. [Gene synonyms](#gene-synonyms)
6. [Command-line use](#command-line-use)
7. [Reproducibility](#reproducibility)
8. [Frequently asked questions](#frequently-asked-questions)
9. [Contributing](#contributing)

---

## Features

- 🔍 **Flexible searches** by gene, organism, publication, free Entrez terms or a list of GenBank accessions, with a review window showing the exact query before anything is downloaded.
- 🧬 **Five genome types**: animal mitochondria, animal nuclear, plant mitochondria, chloroplast, and other (your own gene list).
- 🧠 **Automatic gene extraction** guided by curated synonym dictionaries, including split (joined) features, reverse strands, and positional groups for repeated tRNA-Leu and tRNA-Ser copies.
- 🌐🔒🌱 **Three filtering modes** to control redundancy: keep everything, keep one representative individual per species, or combine complementary genes into species-level supermatrices.
- 📂 **Analysis-ready outputs**: complete and per-gene FASTA files, GenBank metadata, a gene matrix with provenance, and a detailed log explaining every decision.
- 🔄 **Updatable synonym database**, with built-in tools to audit unrecognised gene names and suggest new synonyms.
- ⏯️ **Resumable downloads**: an interrupted search can continue where it stopped.
- 🧾 **Reproducible by design**: every run records the query, the settings, the synonym database version and the exact dictionary used.

---

## Installation

### Desktop application (recommended)

1. Open the [latest release](https://github.com/fernandacaron/pynnotate/releases/latest).
2. Under **Assets**, download the file for your operating system (Windows, macOS or Linux).
3. Unzip it and open **Pynnotate**.

> [!NOTE]
> The application is not signed by Apple or Microsoft, so your system may block it the first time.
> - **macOS**: right-click `Pynnotate.app` → **Open** → **Open**. If macOS still refuses, go to **System Settings → Privacy & Security** and click **Open Anyway**.
> - **Windows**: if SmartScreen appears, click **More info** → **Run anyway**.
> - **Linux**: keep the whole `Pynnotate` folder together and run `./Pynnotate` from inside it.

### Python package

Use this option to run the latest source code, or to use the command-line version. It requires Python 3.8 or newer with Tk (included in the installers from [python.org](https://www.python.org/downloads/); on Debian/Ubuntu, install `python3-tk`).

```bash
git clone https://github.com/fernandacaron/pynnotate.git
cd pynnotate
python -m pip install .
```

Then start the graphical interface with `pynnotate-gui`, or the command-line version with `pynnotate --help`.

To build the desktop application yourself, see the [build guide](BUILD.md).

---

## Using the graphical interface

Pynnotate guides you through five steps. Use **Next** and **Previous** to move between them; your choices are kept when you go back. Nothing is downloaded until you confirm at the end. Click **Help / About** on the welcome screen, or the **Help** and **Read this before continuing** buttons in Step 1, for short reminders inside the app.

### Step 1 · Choose the genome type

<img src="docs/images/page2.png" alt="Step 1: genome type and synonyms" width="560">

The genome type selects the synonym dictionary used to recognise gene names in GenBank annotations.

| Option | Use it for |
|---|---|
| Animal mitochondria | mtDNA markers and mitogenomes (COI, CYTB, 16S, ND genes, tRNAs…) |
| Animal nuclear | Nuclear markers commonly used in animal phylogenetics |
| Plant mitochondria | Plant mitochondrial genes |
| Chloroplast | Plastid genes and plastomes |
| Other | Any other group: only the synonyms you provide are used |

**Add gene synonyms [optional].** If GenBank uses a name Pynnotate does not recognise, add it here. Click **Add or edit synonyms** to use a form, or paste a dictionary directly into the box, for example `{"CYTB": ["CYTOCHROME B", "CYT B"]}`. Your synonyms are added to the selected dictionary; with **Other**, they replace it. → *Full details in [Adding your own synonyms](#adding-your-own-synonyms).*

**Official synonym database.** Shows the database version currently in use and lets you update it, audit unrecognised names and suggest new synonyms. → *Full details in [The official synonym database](#the-official-synonym-database) and [Finding and fixing unrecognised gene names](#finding-and-fixing-unrecognised-gene-names).*

> [!TIP]
> Gene names in GenBank are far from standardised. Read the **[Gene synonyms](#gene-synonyms)** section to understand how Pynnotate recognises genes and how to make sure none of yours is missed.


### Step 2 · Build the search query

<img src="docs/images/page3.png" alt="Step 2: search query" width="560">

There are two ways to tell Pynnotate what to download.

**A. A list of GenBank accessions.** Paste accession numbers in **GenBank IDs**, one per line or separated by commas or spaces (e.g. `MN123456, MN123457`). When this box is filled, Pynnotate downloads exactly these records and **ignores the other search fields** of this step. The **Gene(s)** field still applies: if filled, only those genes are extracted from the records.

**B. A search.** Leave **GenBank IDs** empty and fill one or more of the fields below. Pynnotate combines them into a single Entrez query:

| Field | What it does | Example |
|---|---|---|
| **Gene(s)** | Searches for each gene *and all its synonyms*. Separate several genes with commas: records with **any** of them are retrieved. Click **Select genes** to pick from the dictionary chosen in Step 1. | `COI, CYTB` |
| **Organism(s)** | Searches GenBank's taxonomy, so a higher taxon includes everything below it. Separate several taxa with commas: records from **any** of them are retrieved. | `Anura` or `Hylidae, Leptodactylidae` |
| **Publication term** | Free text matched against the record, typically words of the title, an author or a year. | `Caron 2024` |
| **Additional query** | Any Entrez syntax, added as written to the end of the query. Useful to exclude terms. | `NOT sp.` |

The different fields are combined with **AND**: `COI` + `Anura` retrieves COI records of frogs. Two kinds of records are always excluded because they are not suitable for gene extraction: whole-genome shotgun (`wgs`) and transcriptome shotgun assemblies (`tsa`).

**Refine GenBank search [optional]**

- **Mitochondrial gene**: adds the word *mitochondrial* to the query, favouring mitochondrial records.
- **Mitogenome**: restricts results to sequences from the mitochondrial genome (GenBank's `mitochondrion` filter). If you extract genes without listing any, nuclear markers are skipped.
- **Chloroplast**: restricts results to sequences from the chloroplast genome.
- **Exclude UNVERIFIED**: removes records flagged by GenBank as *UNVERIFIED*, whose sequence or annotation has not been confirmed. This does not check whether the record contains annotated genes.

> [!TIP]
> Not sure your query is right? Run it, then copy the query from the review window (Step 5) and paste it into the [GenBank website](https://www.ncbi.nlm.nih.gov/nuccore) to browse the results before downloading.

### Step 3 · Filtering and formatting

<img src="docs/images/page4.png" alt="Step 3: filtering modes" width="560">

**Choose the filtering mode.** GenBank often holds many records for the same species. The mode decides how Pynnotate handles them:

| Mode | What it keeps | Best for |
|---|---|---|
| 🌐 **Unconstrained** | Every retrieved record | Exploring or curating all available data yourself |
| 🔒 **Strict** | One individual per species | Datasets with exactly one terminal per species, all genes from the same specimen |
| 🌱 **Flexible** | For each species, the best individual plus others only when they add a missing gene | Species-level supermatrices with as few gaps as possible |

<details>
<summary><b>How Strict mode chooses the individual</b></summary>

1. Records are grouped into **individuals** by `specimen_voucher`; if absent, by `isolate`; if both are absent, each accession is its own individual. Several accessions of the same voucher (e.g. COI and CYTB deposited separately) therefore count as one individual and are kept together.
2. Within each species, individuals are ranked by:
   1. the number of target genes recognised;
   2. if tied, the summed length of their longest fragment per gene;
   3. if still tied, the accession numbers, so the choice is always the same.
3. The best individual is kept and the others are removed. Each removal is explained in `log.txt`.

Species are defined by the organism name in the GenBank record, so provisional names such as *Boana sp. 1* and *Boana sp. 2* stay separate.
</details>

<details>
<summary><b>How Flexible mode builds supermatrices</b></summary>

1. Individuals are identified as in Strict mode and ranked by the number of target genes they contain, then by fragment length.
2. For each species, genes are taken from the best individual first. Other individuals are used only to fill genes that are still missing.
3. Because one species may now combine several specimens, per-gene FASTA headers contain only the standardised species name (without voucher or accession), so the files can be concatenated directly. The selected header fields still apply to `sequences.fasta`.
4. `genes_matrix.xlsx` has one row per species, and its `gene_provenance` sheet records which accession, isolate and voucher supplied each gene.

Flexible mode requires **Separate gene extraction** (Step 4).
</details>

**Complete `sequences.fasta` header fields.** Click **Select** to choose which GenBank `/source` fields form the FASTA headers, in the order you choose: `organism`, `isolate`, `specimen_voucher`, `geo_loc_name`, `country`, `collection_date`, `host`, `strain`, `isolation_source`, `lat_lon`. Values are joined with underscores and spaces become underscores, e.g. `Boana_faber_MNRJ1234`. Empty fields are skipped; if all are empty, the organism name is used. Identical headers receive a numeric suffix (`_1`, `_2`) so every header stays unique.

**Include GenBank ID in fasta header.** Appends the accession, e.g. `Boana_faber_MNRJ1234_MN123456`. Recommended, as it makes every sequence traceable.

**Minimum / maximum sequence size (bp).** Filters by the length of the **whole GenBank record**, not of each extracted gene. Use it, for example, to keep only complete mitogenomes (`minimum = 14000`) or to avoid long genomic records when you want single-gene sequences (`maximum = 3000`). Leave empty for no limit.

### Step 4 · Additional options

<img src="docs/images/page5.png" alt="Step 4: additional options" width="560">

**Separate gene extraction.** Writes one FASTA file per gene in a `genes/` folder, using the synonym dictionary to identify each gene in every record (see [Gene synonyms](#gene-synonyms)).

- If you listed genes in Step 2, only those are extracted; otherwise all genes of the dictionary are.
- With extraction enabled, records in which none of the target genes is recognised are left out of all outputs, and the reason is listed in `log.txt`.
- Split features (e.g. `join(1..300,450..900)`) are assembled as annotated, and genes on the reverse strand are reverse-complemented, so every sequence is in the gene's own orientation.
- Required in Flexible mode; optional in the other modes. Without it, Pynnotate saves only `sequences.fasta` with the complete records.

**Fix overlap between extracted genes** *(animal mitochondria only)*. Adjacent mitochondrial genes often overlap by a few bases (for example ATP8/ATP6 or ND4L/ND4). When enabled, the overlapping bases are removed from the gene that comes first in the genome, so no base is present in two gene files; every trimmed overlap is reported in `log.txt`. Keep it disabled if you need complete gene sequences, for instance to preserve reading frames.

**Log missing genes per record, individual and taxon.** Adds to `log.txt` a list of the target genes absent from each record, each individual and each species. Useful to plan additional sequencing or to find poorly annotated mitogenomes. Remember that a gene missing from a GenBank record is not necessarily missing from the organism: it may be unannotated or annotated under an unrecognised name.

**NCBI API key.** Without a key, NCBI accepts up to 3 requests per second; with one, up to 10, which makes large downloads faster and less prone to interruptions. You can create a free key in your [NCBI account settings](https://www.ncbi.nlm.nih.gov/account/settings/). The key is used only for the requests and is never written to the output files.

### Step 5 · Run

<img src="docs/images/page6.png" alt="Step 5: final options" width="560">

1. **User e-mail.** NCBI requires an e-mail address from every user of its Entrez system, so it can get in touch in case of problems. It is sent only to NCBI and recorded in `log.txt`.
2. **Output folder.** Where results are saved. Click **Select folder** to choose it.
3. **Subfolder name [optional].** Pynnotate creates this folder inside the output folder. If you leave it empty, a new one is created with the date and time, such as `pynnotate_21dec26_14h05m12s`, so runs never overwrite each other.
4. Click **Search and download sequences**.
5. **Review the query.** For searches, a window shows the number of records found and the complete Entrez query, including all synonyms. Click to copy it if you want to check it on the [GenBank website](https://www.ncbi.nlm.nih.gov/nuccore), then confirm to start. For accession lists, Pynnotate asks you to confirm the number of IDs instead.
6. **Wait for the download.** A progress window shows a progress bar and the elapsed time. Large searches can take a while, as NCBI limits download speed.
7. When it finishes, a message shows the total time and your results are in the subfolder.

> [!TIP]
> **Interrupted downloads.** If the connection drops or the app is closed, repeat the same search **with the same output folder and subfolder name** within four hours: Pynnotate reuses the batches already downloaded (kept in a temporary hidden `.pynnotate-*.sqlite` file, deleted when the download completes). This only works if you gave the subfolder a name, because an empty name creates a new, time-stamped folder each time. To start over instead, use another folder. Do not run two searches in the same folder at the same time.

---

## Output files

| File | Contents |
|---|---|
| `sequences.fasta` | The complete sequence of every retained record, with the header fields you selected |
| `genes/` | One FASTA file per extracted gene, named after the gene's canonical name (e.g. `genes/COI.fasta`). Only with separate extraction |
| `metadata.xlsx` | One row per record with its accession and the GenBank source fields (organism, isolate, voucher, locality, country, collection date, host, strain, isolation source, coordinates). When several genes are extracted, there is also one sheet per gene listing the records that supplied it |
| `genes_matrix.xlsx` | A matrix with one row per individual (one per species in Flexible mode) and one column per gene. Each cell contains the accession that supplied that gene; empty cells mean the gene is absent. In Flexible mode, the `gene_provenance` sheet lists the accession, isolate and voucher behind every species/gene entry. Only with separate extraction |
| `log.txt` | The full record of the run: Pynnotate version, query, settings, number of records, why each record was removed, genes extracted, unrecognised and repeated gene names, trimmed overlaps, missing genes, synonym database version and elapsed time |
| `synonyms_used.json` | The exact synonym dictionary applied, including your custom synonyms, with the database version and checksums |
| `unrecognized_gene_synonyms.txt` | Gene names found in the records but not recognised, as a template ready to edit and paste into Step 1. Only created when such names exist |

<details>
<summary><b>How to read <code>log.txt</code></b></summary>

The log is organised in labelled sections. The ones you will use most:

- **`[🔎 SEQUENCES REMOVED BY APPLIED FILTERS]`**: every record that did not reach the final files, with the reason (outside the length limit, no target gene recognised, another individual preferred by Strict mode, gene already provided for the species in Flexible mode…).
- **`[UNKNOWN ALIASES]`**: gene names that were not recognised and therefore not extracted. See [Finding and fixing unrecognised gene names](#finding-and-fixing-unrecognised-gene-names).
- **`[REPEATED GENE ANNOTATIONS]`**: genes annotated more than once in the same record; only the first was kept.
- **`[MATRIX CONFLICTS]`**: cases where several accessions supplied the same gene for the same row of the matrix; all are listed in the cell, separated by `;`.
- **`[MISSING GENES]`**: when enabled in Step 4, the target genes absent per record, individual and taxon.
- **`[IGNORED RECORDS]`**: records downloaded without sequence content.
- **`[HEADER FALLBACKS]`**: in Flexible mode, records without an organism name, for which the accession was used as the species label.
</details>

---

## Gene synonyms

GenBank has no single naming standard: the same gene may be annotated as `COI`, `COX1`, `CO1`, `MT-CO1` or `cytochrome c oxidase subunit I`, depending on the authors. Pynnotate solves this with **synonym dictionaries**: each gene has one standard name (its **canonical name**) and a list of alternative names (its **synonyms**). Every name in the list is treated as the same gene.

This section explains exactly how synonyms are used, how to add your own, and what to do when a gene is not recognised.

### What synonyms affect

Synonyms are used in two places:

1. **The search.** When you type a gene in Step 2, Pynnotate searches GenBank for the gene *and all of its synonyms*. For example, `CYTB` becomes `(CYTB OR "CYTOCHROME B" OR COB OR MT-CYB …)`. You can see the complete expanded query in the review window before downloading. A gene that is not in the dictionary is searched exactly as you typed it.
2. **The extraction.** When reading each record, Pynnotate uses the dictionary to decide which annotated feature corresponds to which gene, and saves it under the canonical name: all sequences of `COX1`, `CO1` and `COI` end up together in `genes/COI.fasta` and in the `COI` column of `genes_matrix.xlsx`.

The **Strict** and **Flexible** modes also count genes through the dictionary, so an unrecognised gene does not count towards choosing the best individual.

### How a gene is recognised

For every record, Pynnotate reads the features of type `gene`, `CDS`, `rRNA` and `tRNA`, and checks their names in this order:

1. the `/gene` qualifier,
2. then `/product`,
3. then `/note`.

The first name found in the dictionary identifies the feature. The comparison:

- **ignores upper and lower case** (`cytb`, `CytB` and `CYTB` are the same) and spaces at the start or end;
- otherwise requires the **whole name to match exactly**: `cytochrome b` does not match `cytochrome b gene`, and `ND4-L` does not match `ND4L`. Hyphens, underscores and inner spaces count.

The canonical name itself always counts as a synonym, so you never need to list it twice.

Some situations worth knowing:

- **Unrecognised names.** A feature whose name is not in the dictionary is not extracted. Its name is listed in `log.txt` under `[UNKNOWN ALIASES]` and in `unrecognized_gene_synonyms.txt`, so you can add it (see below).
- **The same gene twice in one record.** Only the first occurrence is kept; the others are listed in `log.txt` under `[REPEATED GENE ANNOTATIONS]`. This can be an annotation duplicated as `gene` and `CDS`, or a true biological copy; Pynnotate does not decide which, so review these cases if they matter for your study.
- **tRNA-Leu and tRNA-Ser.** Animal mitogenomes have two copies of each. Pynnotate names them by their position relative to the next non-tRNA gene, for example `tRNA-Leu_before_start_ND1`, producing a separate file for each copy. These groups indicate relative position only; homology assessment remains with the researcher.

### Which dictionary is used

The genome type chosen in Step 1 decides the dictionary:

| Genome type | Dictionary |
|---|---|
| Animal mitochondria | Official animal mitochondrial dictionary + your synonyms |
| Animal nuclear | Official animal nuclear dictionary + your synonyms |
| Plant mitochondria | Official plant mitochondrial dictionary + your synonyms |
| Chloroplast | Official chloroplast dictionary + your synonyms |
| Other | **Only your synonyms.** Nothing is recognised unless you add it |

To see which genes a dictionary contains, click **Select genes** in Step 2. The names listed there are the canonical names.

### Adding your own synonyms

You can add synonyms in Step 1 in two ways, and use both at once:

- **Add or edit synonyms** opens a form: type the canonical name in *Gene name (key)*, put one synonym per line, and click **Add new gene**. Select a row to change or remove it, then click **Save and close**. A preview shows the resulting dictionary.
- **Paste a dictionary** into the box below the button. Both JSON and YAML are accepted:

```json
{
  "CYTB": ["cytochrome b gene", "cytochrome-b"],
  "ND4L": ["ND4-L", "NADH dehydrogenase 4L"]
}
```

```yaml
CYTB:
  - cytochrome b gene
  - cytochrome-b
ND4L:
  - ND4-L
```

Rules:

- **To add synonyms to a gene that already exists**, use its canonical name as the key, spelled as it appears in **Select genes**. Your synonyms are added to the official ones; nothing is removed.
- **To create a new gene**, use any new key. It becomes the name of its FASTA file and matrix column.
- **A synonym can belong to only one gene.** If you assign a name that the official dictionary already gives to another gene, Pynnotate stops with a *Conflicting custom synonym* message naming both genes. Remove or correct that synonym and run again.
- **Case variants are not needed**: `cytochrome-b` also covers `Cytochrome-B` and `CYTOCHROME-B`.
- **Custom synonyms last for the current session only.** Keep them in a text file to paste again next time. In the command-line version, put them under `add_synonyms` in your YAML file.
- Every run saves the exact dictionary it used, including your synonyms, in `synonyms_used.json`.

### Finding and fixing unrecognised gene names

We recommend a short test search before a large one:

1. **Run a test search** with a few of your target taxa or accessions.
2. **Open `unrecognized_gene_synonyms.txt`** in the output folder. It appears only when unrecognised names were found, and lists each one under a provisional key:

   ```json
   {
       "CYTOCHROME_B_GENE": ["CYTOCHROME B GENE"],
       "CYTOCHROME_B": ["CYTOCHROME-B"]
   }
   ```

3. **Group and rename.** Replace each provisional key with the canonical name of the gene it belongs to, and group names that refer to the same gene under one key. Delete entries you do not want (for example, non-gene features):

   ```json
   {
       "CYTB": ["CYTOCHROME B GENE", "CYTOCHROME-B"]
   }
   ```

4. **Paste** the edited dictionary into the synonym box in Step 1 and run the search again.

**Automatic suggestions.** Instead of steps 2–3, click **Audit unknown aliases from log** in Step 1 and select the `log.txt` of a run. Pynnotate compares the unknown names with all official dictionaries and creates a `synonym_audit/` folder next to the log with:

| File | Contents |
|---|---|
| `synonyms_ready_to_paste.txt` | Suggested synonyms, grouped by gene, ready to review and paste into Step 1 |
| `unknown_aliases_audit.csv` | Every unknown name with its status, suggested gene and example records |
| `audit_report.md` | A readable summary of the audit |
| `synonym_proposals.json` | The complete audit in machine-readable form |

Always review the suggestions before pasting them: they are proposals, not certainties.

### The official synonym database

The official dictionaries are maintained by the Pynnotate team and distributed with the application. Step 1 shows the version in use (for example, *Current base: 2026.12.17 (revision 2, included with app)*).

- **Check for updates** downloads the newest official database, covering all four dictionaries at once. Pynnotate only contacts the internet when you click this button, and checks the file's integrity before installing it. The update is stored in your user folder (`~/Library/Application Support/Pynnotate` on macOS, `%APPDATA%\Pynnotate` on Windows, `~/.local/share/Pynnotate` on Linux) and is used only if it is newer than the included one.
- **Restore included** discards the downloaded update and returns to the database shipped with the application.
- **Suggest a synonym** opens a pre-filled GitHub issue. Use it to propose a name so that it is recognised for every user in a future update.

Updating the database never changes results you have already produced, and the version used in each run is recorded in `log.txt` and `synonyms_used.json`.

### Troubleshooting

<details>
<summary><b>A gene I expected was not extracted</b></summary>

Check, in this order:
1. Was **Separate gene extraction** enabled in Step 4?
2. Is the **genome type** correct? A chloroplast gene is not recognised with *Animal mitochondria*.
3. Is the gene listed in **Select genes**? If not, add it as a new key.
4. Is its name in `[UNKNOWN ALIASES]` in `log.txt`? Add it as a synonym.
5. Is the record listed in the removal reasons of `log.txt`? It may have been filtered out by length or by the Strict/Flexible selection.
</details>

<details>
<summary><b>The same gene appears in two different FASTA files</b></summary>

The two names are probably registered as separate keys (for example, a custom key `COX1` alongside the official `COI`). Use the official canonical name as the key and list the other name as its synonym.
</details>

<details>
<summary><b>The search returns many unrelated records</b></summary>

Some short synonyms (such as `COB` or `RNS`) also occur in unrelated GenBank entries. Combine the gene with an organism, use the *Refine GenBank search* options, or add an extra term in *Additional query*. The extraction step only keeps features that match the dictionary, so unrelated records do not contaminate the gene files.
</details>

<details>
<summary><b>I selected "Other" and nothing was extracted</b></summary>

With *Other*, only your own synonyms are used. Add a dictionary in Step 1 containing every gene you want to extract.
</details>

Maintainer instructions for the official database are in [`SYNONYM_DATABASE.md`](SYNONYM_DATABASE.md).

---

## Command-line use

The command-line version reads its settings from a YAML file. Copy and edit the example [`pynnotate/examples/config.yaml`](pynnotate/examples/config.yaml), then run:

```bash
pynnotate --config config.yaml
```

Any option can also be given on the command line, where it overrides the YAML value. Run `pynnotate --help` for the full list.

| YAML key | Command-line flag | Description |
|---|---|---|
| `type` | `-t`, `--type` | Genome type: `animal_mito`, `animal_nuclear`, `plant_mito`, `plant_chloro` or `other` |
| `filter_mode` | `-f`, `--filter-mode` | `unconstrained`, `strict` or `flexible` |
| `email` | `-e`, `--email` | **Required.** E-mail used to identify you to NCBI |
| `api_key` | `--api-key` | NCBI API key (optional) |
| `output` | `-o`, `--output` | Output directory |
| `folder` | `--folder` | Subfolder created inside the output directory |
| `accession` | `--accession` | GenBank accessions (comma-separated on the command line) |
| `genes` | `--genes` | Genes to search and extract (e.g. `COI,CYTB`) |
| `organism` | `--organism` | Taxon to search |
| `publication` | `--publication` | Publication term (title, authors, year) |
| `additional` | `--additional` | Extra Entrez terms (e.g. `NOT sp.`) |
| `mitochondrialgene` | `--mitochondrialgene` | Restrict to mitochondrial genes |
| `mitogenome` | `--mitogenome` | Restrict to mitogenomes |
| `chloroplast` | `--chloroplast` | Restrict to chloroplast records |
| `annotated` | `--annotated` | Exclude UNVERIFIED records |
| `header` | `--header` | GenBank fields used in `sequences.fasta` headers |
| `genbankid` | `--genbankid` | Include the GenBank ID in headers |
| `add_synonyms` | `--add_synonyms` | Extra synonyms, as JSON |
| `minbp` / `maxbp` | `--minbp` / `--maxbp` | Minimum / maximum sequence length (bp) |
| `extraction` | `--extraction` | Extract each gene into its own FASTA file |
| `overlap` | `--overlap` | Fix overlap between extracted genes |
| `logmissing` | `--logmissing` | Log missing genes per record, individual and taxon |

All options behave exactly as described for the graphical interface. In particular:

- at least one search field (`accession`, `genes`, `organism`, `publication` or `additional`) must be provided, and when `accession` is given the other search fields are ignored;
- `minbp` and `maxbp` apply to the length of the whole GenBank record;
- before downloading, Pynnotate shows the number of records and asks for confirmation (`y/n`) in the terminal;
- `--prioritize` is kept only as a legacy alias for `--filter-mode strict`.

---

## Reproducibility

Each output folder documents how it was produced: `log.txt` records the full Entrez query, all settings, every filtering decision and the synonym database version and checksums, while `synonyms_used.json` stores the exact dictionary applied. Together with the Pynnotate version, these files allow any dataset to be regenerated or audited. Note that GenBank itself changes over time, so repeating a query later may return additional records.

---

## Frequently asked questions

<details>
<summary><b>Do I need to know how to program?</b></summary>

No. The desktop application does everything through the five steps described above. Programming is only needed if you want to use the command-line version in automated pipelines.
</details>

<details>
<summary><b>Does Pynnotate need an internet connection?</b></summary>

Yes, to search and download from GenBank. The synonym database is included in the application and works offline; Pynnotate only contacts GitHub when you click **Check for updates** or **Suggest a synonym**.
</details>

<details>
<summary><b>Why does Pynnotate ask for my e-mail?</b></summary>

NCBI requires every user of its Entrez system to provide an e-mail address, so it can contact them if their requests cause problems. Pynnotate sends it only to NCBI. It is also recorded in `log.txt`, as part of the run's settings; remove that line before sharing a log publicly if you prefer.
</details>

<details>
<summary><b>How many records can I download?</b></summary>

There is no fixed limit, but very large searches (tens of thousands of records) take time, because NCBI limits the download rate, and use more memory, because the final selection is made with all records loaded. Use an NCBI API key, narrow the search where possible (by taxon, genes or length), and prefer several medium-sized searches to a single huge one.
</details>

<details>
<summary><b>The search found no records, or far fewer than I expected</b></summary>

- Check the query in the review window: every field is combined with **AND**, so each additional field narrows the search.
- Check the spelling of the organism: it must match a name in the NCBI Taxonomy.
- *Mitogenome* and *Chloroplast* restrict the search to those genomes; *Exclude UNVERIFIED* removes unverified records.
- Length limits apply to the whole record and may exclude long genomic records or short gene fragments.
- Paste the query on the [GenBank website](https://www.ncbi.nlm.nih.gov/nuccore) to compare.
</details>

<details>
<summary><b>The search found many records, but few sequences were saved</b></summary>

Open `log.txt`: the section `[🔎 SEQUENCES REMOVED BY APPLIED FILTERS]` explains why each record was removed. The usual causes are the Strict or Flexible selection, the length limits, or genes annotated under names Pynnotate did not recognise (see [Gene synonyms](#gene-synonyms)).
</details>

<details>
<summary><b>Can I use my own sequences or local GenBank files?</b></summary>

Not at the moment. Pynnotate works with records downloaded from GenBank, which ensures that every sequence in the output can be traced to a public accession.
</details>

<details>
<summary><b>Are the sequences aligned?</b></summary>

No. Pynnotate retrieves and organises sequences; alignment, trimming and phylogenetic inference are done afterwards with dedicated software. The per-gene FASTA files are ready to be used as input for aligners.
</details>

<details>
<summary><b>Which filtering mode should I choose?</b></summary>

- To see everything available and curate it yourself: **Unconstrained**.
- For one terminal per species where all genes come from the same specimen: **Strict**.
- For a species-level supermatrix with as few missing genes as possible, accepting that genes may come from different specimens of the same species: **Flexible**.
</details>

<details>
<summary><b>Will I get the same results if I repeat a search later?</b></summary>

Not necessarily: GenBank grows every day, so a later search may return new records. Keep the output folder of each analysis. Its `log.txt` and `synonyms_used.json` record the query, the settings and the synonym dictionary used, and the accessions are listed in the FASTA headers (if enabled) and in `metadata.xlsx`. To reproduce a dataset exactly, download the same accessions with the **GenBank IDs** field.
</details>

<details>
<summary><b>macOS or Windows says the application cannot be opened</b></summary>

The application is not signed by Apple or Microsoft. See the note in [Installation](#installation) for how to open it the first time.
</details>

<details>
<summary><b>The application closed unexpectedly or showed an error</b></summary>

Please open an [issue](https://github.com/fernandacaron/pynnotate/issues) with your Pynnotate version, operating system, what you were doing and, if a run had started, its `log.txt`. If the app failed to start, it writes a startup log at `~/.pynnotate/logs/app_startup.log` (in your user folder) that is also helpful.
</details>

---

## Contributing

### Questions, ideas and bug reports

Pynnotate uses two GitHub spaces for community contact. Please choose the one that fits your message:

| | 💬 [Discussions](https://github.com/fernandacaron/pynnotate/discussions) | 🐞 [Issues](https://github.com/fernandacaron/pynnotate/issues) |
|---|---|---|
| **What it is** | An open forum for conversation with the developers and other users | A task list of concrete problems or changes to be made in the code |
| **Use it for** | Questions on how to use Pynnotate, help with a search or a dataset, ideas for new features, sharing how you use it in research or teaching | Something that does not work as documented (errors, crashes, wrong output), a well-defined feature request, or a new gene synonym |
| **Examples** | *"How do I build a supermatrix for a family?"* · *"Which filtering mode suits my study?"* | *"The app closes when I select Chloroplast"* · *"Gene name 'XYZ' should be recognised as ND4L"* |

If you are unsure, start a discussion: it can be turned into an issue later if it reveals a problem. When opening an issue about an error, please include your Pynnotate version, operating system and, if possible, the `log.txt` of the run.

### Code contributions

Pull requests are welcome.

The code separates the interfaces from the domain logic:

```text
pynnotate/
├── pynnotate_graphic.py    # Graphical interface
├── pynnotate.py            # Command-line interface
├── graphic/                # GUI helpers
├── main/
│   ├── services/           # Search, download, gene, metadata and checkpoint services
│   ├── audit.py            # Unknown-alias audit
│   └── synonym_updates.py  # Synonym database updates and validation
├── data/                   # Bundled synonym database and icons
└── examples/               # Example YAML configuration
tests/                      # Offline test suite
```

New features should live in the service that owns their responsibility, with interfaces only collecting input and presenting results. Please add tests under `tests/` for any change; the suite runs offline with `python -m pytest` and automatically on Windows, macOS and Linux for every pull request.
