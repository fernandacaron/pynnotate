"""Download GenBank records and coordinate sequence/output processing."""

from pynnotate.main.services.common_service import (
    create_directory_safely,
    normalize,
    report_message,
    sanitize_filename,
    standardize_organism,
)
from pynnotate.main.services.genbank_service import (
    fetch_with_retry,
    search_genbank,
)
from pynnotate.main.services.gene_service import (
    assign_flexible_taxon_labels,
    extract_genes,
    filter_ind_by_spp,
    filter_largest_fragment,
    get_gene_extraction_failure_reason,
    get_individual_identity,
    get_record_gene_profile,
    order_records_for_flexible,
    overlap_animals,
)
from pynnotate.main.services.metadata_service import (
    metadata_by_gene,
    metadata_gene_vs_sample,
)


def download_sequences(email, genbank_ids, output_dir, header_fields, alias_map, config, genes, query=None, root=None, ui_state=None):

	import os
	import json
	import time
	from tqdm import tqdm
	from Bio import Entrez, SeqIO
	from openpyxl import Workbook
	from collections import defaultdict
	import traceback

	Entrez.email = email
	Entrez.api_key = config.get("api_key") or None

	valid_fields = ["organism", "isolate", "specimen_voucher", "geo_loc_name",
		"country", "collection_date", "host", "strain", "isolation_source",
		"lat_lon"]

	genbank_ids = genbank_ids or []
	include_id = config["include_id"]
	extract_all_genes = config["extract_all_genes"]
	delete_overlap = config["delete_overlap"]
	unique_species = config.get("unique_species", False)
	prioritize_more_genes = config.get("prioritize_more_genes", False)
	log_missing = config.get("log_missing", False)
	org_type = config["org_type"]
	add_synonyms = config["add_synonyms"]
	mitogenome = config["mitogenome"]
	chloroplast = config["chloroplast"]

	if not genbank_ids and not query:
		report_message("No ID found.", "warning", "Warning", root)
		return
	
	if isinstance(genes, str):
		genes_list = [g.strip() for g in genes.split(",") if g.strip()]
	elif isinstance(genes, list):
		genes_list = [g.strip() for g in genes if isinstance(g, str) and g.strip()]
	else:
		genes_list = []

	genes_selected = set()
	gene_alias_lookup = {}
	for main_name, aliases in alias_map.items():
		for alias in [main_name, *aliases]:
			gene_alias_lookup[normalize(alias)] = main_name

	for g in genes_list:
		match = gene_alias_lookup.get(normalize(g))
		genes_selected.add(match if match else g)
	genes_selected_original = set(genes_selected)
		
	removal_reasons = defaultdict(list)

	if extract_all_genes and not genes_selected:
		if mitogenome:
			all_keys = set(alias_map.keys())
			keys_to_remove = {"18S", "28S", "ITS1", "ITS2", "RAG1", "RAG2", "BDNF", "CMOS", "POMC", "TYR", "RHO", "SIAH1", "CRYB", "TNS3", "S7", "TYRP1", "EIF3", "CXCR4", "NT3", "FIB7", "MYH6", "CMYC", "CMYC2", "H3A", "ZEB2", "MC1R", "SNCAIP", "PTPRC", "OPA1"}
			genes_selected = all_keys - keys_to_remove
			report_message("No genes specified, but mitogenome flag enabled — extracting all mitogenome genes", "info", "Info", root)
		else:
			genes_selected = set(alias_map.keys())
			report_message("No genes specified — extracting all genes", "info", "Info", root)
		genes_selected_original = set(genes_selected)

	unknown_aliases = defaultdict(set)
	duplicated_aliases = set()
	grouper_leu = defaultdict(list)
	grouper_ser = defaultdict(list)
	loading_win = progress_var = None
	timer_state = None
	download_started_at = time.monotonic()
	completion_message = None
	completion_level = "info"
	completion_title = "Success"
	pbar = None
	if ui_state is not None:
		loading_win, progress_var, _ = ui_state
		timer_state = getattr(loading_win, "_pynnotate_timer_state", None)
		if timer_state is not None:
			download_started_at = timer_state["started_at"]

	try:
		if not create_directory_safely(output_dir, root):
			return

		gene_folder = os.path.join(output_dir, "genes")
		fasta_file = os.path.join(output_dir, "sequences.fasta")
		excel_file = os.path.join(output_dir, "metadata.xlsx")
		log_file = os.path.join(output_dir, "log.txt")
		synonym_file = os.path.join(output_dir, "synonyms_used.json")
		synonym_snapshot = config.get("synonym_database")
		if not synonym_snapshot:
			from pynnotate.main.synonym_updates import build_synonym_snapshot
			synonym_snapshot = build_synonym_snapshot(org_type, alias_map, bool(add_synonyms))
		with open(synonym_file, "w", encoding="utf-8", newline="\n") as synonym_out:
			json.dump(synonym_snapshot, synonym_out, ensure_ascii=False, indent=2, sort_keys=True)
			synonym_out.write("\n")

		all_records = []
		batch_size = 500
		ignored_ids = []

		if query:

			count, webenv, query_key = search_genbank(
				email=email, query=query, retmax=0, usehistory="y",
				download=True, api_key=config.get("api_key"),
			)

			if root is None:
				pbar = tqdm(total=count, desc="Downloading data from GenBank... Please wait a few minutes", unit="seq")

			for start in range(0, count, batch_size):

				records = fetch_with_retry(
					retstart=start, retmax=batch_size,
					webenv=webenv, query_key=query_key
				)

				for rec in records:
					try:
						seq_string = str(rec.seq).upper()
						if not rec.seq or len(seq_string.strip("N")) == 0 or "SEQUENCE CONTENT IS UNDEFINED" in seq_string:
							ignored_ids.append(rec.id)
							continue
						all_records.append(rec)
					except Exception:
						ignored_ids.append(rec.id)
						continue
				if root is not None:
					progress = int(((start + batch_size) / count) * 100)
					if progress_var is not None:
						root.after(0, lambda value=min(progress, 100): progress_var.set(value))
				else:
					pbar.update(batch_size)

		else:

			if root is None:
				pbar = tqdm(total=len(genbank_ids), desc="Downloading data from GenBank... Please wait a few minutes", unit="seq")
			
			for i in range(0, len(genbank_ids), batch_size):
				chunk = genbank_ids[i:i + batch_size]
				records = fetch_with_retry(ids=chunk)
				for rec in records:
					try:
						seq_string = str(rec.seq).upper()
						if not rec.seq or len(seq_string.strip("N")) == 0 or "SEQUENCE CONTENT IS UNDEFINED" in seq_string:
							ignored_ids.append(rec.id)
							continue
						all_records.append(rec)
					except Exception:
						ignored_ids.append(rec.id)
						continue
				if root is not None:
					progress = int(((i + batch_size) / len(genbank_ids)) * 100)
					if progress_var is not None:
						root.after(0, lambda value=min(progress, 100): progress_var.set(value))
				else:
					pbar.update(batch_size)

		all_records_orig = all_records.copy()
		min_len = config.get("min_len", 0)
		max_len = config.get("max_len", 999999)

		all_records = [rec for rec in all_records if min_len <= len(rec.seq) <= max_len]

		if not all_records:
			report_message(f"No sequences kept after aplying length filter: {min_len}-{max_len}.", "error", "Error", root)
			return

		use_genes_priority = False

		if prioritize_more_genes:
			if not genes_list:
				use_genes_priority = True
			else:
				num_genes = len(genes_list)
				if num_genes > 1:
					use_genes_priority = True
	
		if use_genes_priority:
			all_records = filter_ind_by_spp(
				all_records, alias_map, genes_selected, removal_reasons, unique_species, prioritize_more_genes
			)

		if unique_species:
			all_records = order_records_for_flexible(
				all_records, alias_map, genes_selected
			)
			assign_flexible_taxon_labels(all_records)

		filtered_records = []
		species_seen = set()
		seen_headers = set()
		excel_data = []
		fields_excel = valid_fields
		gene_dict = {}
		original_id_to_species = {}
		ignored_aliases = set()
		all_log_overlap = []
		seen_genes = set()
		seen_headers = set()
		seen_leu_ser = set()
		taxon_label_fallbacks = []

		species_to_genes = defaultdict(set)

		for record in all_records:

			genbank_id = record.id.split(".")[0]
			record.annotations["original_id"] = genbank_id
			
			organism = record.annotations.get("organism", "")
			if not organism:
				for feature in record.features:
					if feature.type == "source" and "organism" in feature.qualifiers:
						organism = feature.qualifiers["organism"][0]
						break
			if not organism:
				organism = "Unknown"

			organism = standardize_organism(organism)
			_, identity_source, identity_value = get_individual_identity(record)
			record.annotations["pynnotate_individual_id"] = identity_value
			record.annotations["pynnotate_individual_id_source"] = identity_source

			current_record_genes, _ = get_record_gene_profile(
				record, alias_map, genes_selected
			)
			current_record_genes = {gene.upper() for gene in current_record_genes}

			if unique_species:
				new_genes = current_record_genes - species_to_genes[organism]
				if not new_genes:
					removal_reasons[genbank_id].append("All genes already saved for species (flexible mode⎯unique_species enabled)")
					continue

			if prioritize_more_genes:
				if organism in species_seen:
					removal_reasons[genbank_id].append("Another sequence for species already added (strict mode⎯prioritize enabled)")
					continue
			species_seen.add(organism)

			values = []
			feature_info = {f: "" for f in fields_excel}
			feature_info["_individual_id"] = identity_value
			feature_info["_individual_id_source"] = identity_source
			feature_info["_taxon_label"] = record.annotations.get(
				"pynnotate_taxon_label", ""
			)
			feature_info["_taxon_label_source"] = record.annotations.get(
				"pynnotate_taxon_label_source", ""
			)
			for field in header_fields:
				val = ""
				for feature in record.features:
					if feature.type == "source":
						val = feature.qualifiers.get(field, [""])[0].strip()
						break
				values.append(val.replace(" ", "_") if val else "")
		
			for feature in record.features:
				if feature.type == "source":
					for f in fields_excel:
						if f in feature.qualifiers:
							feature_info[f] = feature.qualifiers[f][0]
					break
		
			base_header = "_".join([v for v in values if v]).strip("_")
			if not base_header:
				base_header = organism.replace(" ", "_")
			header_id = f"{base_header}_{genbank_id}" if include_id else base_header
			original_header = header_id
				
			if not prioritize_more_genes:
				suffix = 1
				while header_id in seen_headers:
					header_id = f"{original_header}_{genbank_id if include_id else suffix}"
					suffix += 1
				seen_headers.add(header_id)
			else:
				seen_headers.add(header_id)
		
			if not include_id and genbank_id in header_id:
				header_id = header_id.replace(f"_{genbank_id}", "")
		
			record.id = header_id
			record.description = ""
			gene_header_id = (
				record.annotations.get("pynnotate_taxon_label", header_id)
				if unique_species else header_id
			)

			original_id_to_species[gene_header_id] = organism

			genes_found = set()

			overlap_header=None
			overlap_name=None
			overlap_records=[]

			if extract_all_genes:

				extract_genes(
					record,
					gene_header_id,
					alias_map,
					genes_selected,
					seen_genes,
					gene_dict,
					unknown_aliases,
					duplicated_aliases,
					grouper_leu,
					grouper_ser,
					seen_leu_ser,
					unique_species,
					prioritize_more_genes,
					species_to_genes,
					organism
				)
				
				if delete_overlap and org_type == "animal_mito":
					overlap_header, overlap_name, overlap_records = overlap_animals(record, gene_dict, alias_map)
					if overlap_records:
						all_log_overlap.append((overlap_header, overlap_name, overlap_records))

				for gene, seqs in gene_dict.items():
					for head, seq, seq_original_id in seqs:
						if seq_original_id == record.annotations["original_id"]:
							genes_found.add(gene.upper())
							break

			species_to_genes[organism].update(genes_found)

			if not extract_all_genes or genes_found:
				filtered_records.append(record)
				excel_data.append((record.annotations["original_id"], feature_info))
				if (
					unique_species
					and feature_info.get("_taxon_label_source") == "genbank_id"
				):
					taxon_label_fallbacks.append((genbank_id, header_fields))
			else:
				removal_reasons[genbank_id].append(
					get_gene_extraction_failure_reason(record, alias_map, genes_selected)
				)
				continue

		if prioritize_more_genes or unique_species:
			gene_dict = filter_largest_fragment(gene_dict)
		
		if unique_species:
			gene_dict = filter_largest_fragment(gene_dict, original_id_to_species)
		
		if extract_all_genes and not genes:
			genes_selected = set(gene_dict.keys())

		if filtered_records:
			with open(fasta_file, "w", encoding='utf-8', newline='\n') as f_out:
				SeqIO.write(filtered_records, f_out, "fasta")

		for tag, entries in grouper_leu.items():
			if not create_directory_safely(gene_folder, root):
				return
			path = os.path.join(gene_folder, f"{tag}.fasta")
			with open(path, "w", encoding='utf-8', newline='\n') as out:
				for header, seq, oid in entries:
					out.write(f">{header}\n{seq}\n")
		 
		for tag, entries in grouper_ser.items():
			if not create_directory_safely(gene_folder, root):
				return
			path = os.path.join(gene_folder, f"{tag}.fasta")
			with open(path, "w", encoding='utf-8', newline='\n') as out:
				for header, seq, oid in entries:
					out.write(f">{header}\n{seq}\n")

		with open(log_file, "w", encoding='utf-8', newline='\n') as lf:
			lf.write("PYNNOTATE\n")
			lf.write("\n")
			lf.write(f"User email: {email}\n")
			lf.write(f"Output folder: {output_dir}\n")
			lf.write("\n")
			lf.write(f"FASTA file generated: {fasta_file}\n")
			if extract_all_genes:
				lf.write(f"FASTA files separated by genes generated: {gene_folder}\n")
			lf.write(f"Generated Excel file: {excel_file}\n")
			lf.write("\n")
			if query:
				lf.write(f"Search query used: {query}\n")
			else:
				lf.write(f"GenBank IDS search: {genbank_ids}\n")
			lf.write(f"Genome type chosen: {org_type}\n")
			lf.write(f"Synonym database version: {synonym_snapshot.get('dictionary_version', 'unknown')}\n")
			lf.write(f"Synonym database revision: {synonym_snapshot.get('database_revision', 'unknown')}\n")
			lf.write(f"Synonym database source: {synonym_snapshot.get('database_source', 'unknown')}\n")
			lf.write(f"Synonym database SHA256: {synonym_snapshot.get('database_sha256', 'unknown')}\n")
			lf.write(f"Effective synonym SHA256: {synonym_snapshot.get('effective_sha256', 'unknown')}\n")
			lf.write(f"Synonym snapshot saved: {synonym_file}\n")
			if add_synonyms:
				lf.write("Custom synonyms supplied by the user: Yes\n")
			lf.write("\n")

			if not unique_species and not prioritize_more_genes:
				lf.write("[🌐 UNCONSTRAINED MODE: INCLUDING ALL SEQUENCES]\n")
			elif unique_species:
				lf.write("[🌱 FLEXIBLE MODE ENABLED: ALLOWING MULTIPLE SEQUENCES PER SPECIES IF THEY HAVE NEW GENES]\n")
				lf.write("Individual identity priority: specimen_voucher > isolate > GenBank ID (independent of FASTA header fields)\n")
			elif prioritize_more_genes:
				lf.write("[🔒 STRICT MODE: INCLUDING ONLY ONE SEQUENCE PER SPECIES, PRIORITIZING INDIVIDUALS WITH MORE GENES]\n")
			lf.write("\n")

			lf.write(f"Total sequences found (before filters): {len(all_records_orig)}\n")
			lf.write(f"Total sequences saved: {len(filtered_records)}\n")
			lf.write(f"Total species saved: {len(species_seen)}\n")
			individuals_saved = {
				(
					standardize_organism(meta.get("organism", "")),
					meta.get("_individual_id_source", "genbank_id"),
					meta.get("_individual_id", genbank_id),
				)
				for genbank_id, meta in excel_data
			}
			lf.write(f"Total individuals represented: {len(individuals_saved)}\n")
			lf.write(f"Fields used in the header: {', '.join(header_fields)}\n")
			lf.write(f"Include GenBank ID in header: {'Yes' if include_id else 'No'}\n")
			if unique_species:
				lf.write("Flexible gene FASTA headers use organism-only species labels; selected header fields and the GenBank-ID option apply only to sequences.fasta.\n")
				lf.write("genes_matrix.xlsx contains one row per organism plus a gene_provenance sheet with accession, isolate, and specimen voucher.\n")
			lf.write("\n")

			if taxon_label_fallbacks:
				lf.write("[HEADER FALLBACKS] Organism was unavailable; GenBank ID was used as the Flexible supermatrix label for these records:\n")
				for fallback_id, fallback_fields in taxon_label_fallbacks:
					lf.write(f"{fallback_id}\n")
				lf.write("\n")

			if extract_all_genes:
				lf.write(f"[🌟 SEPARATE GENE EXTRACTION ENABLED]: {len(gene_dict)} genes grouped by synonym\n")

			if extract_all_genes and gene_dict:
				lf.write("[EXTRACT GENES SUMMARY]:\n")
				for gene in sorted(gene_dict):
					entries = gene_dict[gene]
					if not create_directory_safely(gene_folder, root):
						return
					safe_gene_name = sanitize_filename(gene)
					path = os.path.join(gene_folder, f"{safe_gene_name}.fasta")
					with open(path, "w", encoding='utf-8', newline='\n') as out:
						for head, seq, *_ in entries:
							out.write(f">{head}\n{seq}\n")
					lf.write(f"{gene}: {len(entries)} extracted sequences\n")

				grouper_combined = list(grouper_leu.items()) + list(grouper_ser.items())
				lf.write("\n[TRNA-LEU/SER CLUSTERINGS BY POSITIONAL PATTERN]: When using flexible mode, it's expected that some species will have more than two copies of tRNA-Leu and tRNA-Ser. This happens because GenBank entries often lack a clear specification about which copy of Leu/Ser a sequence refers to. Due to this, pynnotate strategy is that genes are extracted based on their genomic position. Therefore, it's up to the researcher to manually inspect and process these cases afterwards.\n")
				
				tags_set = sorted({tag for tag, _ in grouper_combined})
				
				for tag in tags_set:
					count = 0
					for name in gene_dict:
						if name == tag:
							for header, seq, oid in gene_dict[name]:
								count += 1
					lf.write(f"{tag}: {count} grouped sequences\n")
				lf.write("\n")

			if delete_overlap and org_type == "animal_mito":
				if not all_log_overlap:
					lf.write("[FIXING OVERLAP BETWEEN EXTRACTED GENES ENABLED] No overlap found!\n")
				else:
					lf.write("[FIXING OVERLAP BETWEEN EXTRACTED GENES ENABLED] Here are the bp removed:\n")
					for overlap_header, overlap_name, overlap_records in all_log_overlap:
						key = f"{overlap_name} ({overlap_header})"
						lf.write(f"[{key}]\n")
						for g1, s1, e1, g2, s2, e2, o in overlap_records:
							lf.write(f"⚠️ {g1} ({s1}..{e1}) overlap {g2} ({s2}..{e2}): {o} bp removed from the end of {g1}\n")
				lf.write("\n")

			if unknown_aliases:
				lf.write("[UNKNOWN ALIASES] Some aliases were not detected in the synonyms dictionary and were not extracted:\n")
				for alias in sorted(unknown_aliases):
					origins = ", ".join(sorted(unknown_aliases[alias]))
					lf.write(f"{alias} (from records: {origins})\n")
				lf.write("\n")

			if duplicated_aliases:
				lf.write("[REPEATED GENE ANNOTATIONS] These canonical gene names appeared more than once in the same GenBank record. Later occurrences were ignored to keep one sequence per gene. This report does not distinguish overlapping feature annotations from distinct biological gene copies:\n")
				for alias in sorted(duplicated_aliases):
					lf.write(alias + "\n")
				lf.write("\n")

			if ignored_ids:
				lf.write("[IGNORED RECORDS] Records with missing or undefined sequence content:\n")
				for ignored_id in sorted(set(ignored_ids)):
					lf.write(f"{ignored_id}\n")
				lf.write("\n")

			if log_missing and genes_selected_original:
				lf.write("[MISSING GENES] Some records did not present the genes of interest:\n")
				for record in filtered_records:
					found_genes = set()
					record_id = record.annotations.get("original_id", record.id)
					for gene, seqs in gene_dict.items():
						for _, _, seq_original_id in seqs:
							if seq_original_id == record_id:
								found_genes.add(gene)
								break
					missing = genes_selected_original - found_genes
					if missing:
						name = record.annotations.get("organism", "Unknown")
						chave = f"{name} ({record_id})"
						lf.write(f"[{chave}]\n")
						for gene in sorted(missing):
							lf.write(f"⚠️ {gene} missing\n")
						lf.write("\n")

			if removal_reasons:
				lf.write(f"[🔎 SEQUENCES REMOVED BY APPLIED FILTERS]: {len(all_records_orig) - len(filtered_records)}\n")
				all_reasons = defaultdict(list)
				for rec_id, reasons in removal_reasons.items():
					for reason in reasons:
						all_reasons[reason].append(rec_id)
						
				for reason, ids in all_reasons.items():
					ids_ordered = sorted(set(ids))
					lf.write(f"{reason}: {', '.join(ids_ordered)}\n")

				if unknown_aliases:
					lf.write("\n")
					lf.write(f"[💡 CUSTOM SYNONYMS TEMPLATE GENERATED]: A custom synonyms template with {len(unknown_aliases)} unrecognized names was generated at 'unrecognized_gene_synonyms.txt'. You can copy, edit, and paste its content directly into 'Add gene synonyms' for your next search.\n\n")

			else:
				lf.write("✅ No sequences were removed by filters.\n")
			lf.write("\n")

		if unknown_aliases:
			template_file = os.path.join(output_dir, "unrecognized_gene_synonyms.txt")
			with open(template_file, "w", encoding="utf-8", newline="\n") as tf:
				tf.write("================================================================================\n")
				tf.write("            PYNNOTATE - UNRECOGNIZED GENE SYNONYMS TEMPLATE                     \n")
				tf.write("================================================================================\n\n")
				tf.write("HOW TO USE THIS TEMPLATE:\n")
				tf.write("1. Copy the formatted YAML/dictionary structure at the bottom of this file.\n")
				tf.write("2. Open Pynnotate GUI and click 'Edit gene synonyms' (or paste into 'Add gene synonyms').\n")
				tf.write("3. Map each unrecognized alias to its correct CANONICAL GENE NAME.\n\n")
				tf.write("CRITICAL INSTRUCTION FOR GROUPING MULTIPLE ALIASES:\n")
				tf.write("- By default, each unrecognized name below has been given its own placeholder key.\n")
				tf.write("- IF MULTIPLE UNRECOGNIZED NAMES REFER TO THE SAME GENE (for example, 'CYTB',\n")
				tf.write("  'Cytb', and 'cytochrome b' all mean CYTB), YOU MUST GROUP THEM UNDER A SINGLE\n\n")
				tf.write("  KEY!\n\n")
				tf.write("EXAMPLE OF GROUPING MULTIPLE SYNONYMS:\n")
				tf.write("  CYTB:\n")
				tf.write("    - CYTB\n")
				tf.write("    - Cytb\n")
				tf.write("    - cytochrome b\n")
				tf.write("  16S:\n")
				tf.write("    - large subunit ribosomal RNA\n")
				tf.write("    - 16S rRNA\n\n")
				tf.write("================================================================================\n")
				tf.write("READY-TO-USE TEMPLATE (EDIT CANONICAL NAMES BEFORE PASTE):\n")
				tf.write("================================================================================\n\n")
			
				template_dict = {}
				for raw_alias in sorted(unknown_aliases.keys()):
					clean_key = raw_alias.upper().replace(" ", "_").replace("-", "_")
					template_dict[clean_key] = [raw_alias]
				
				json.dump(template_dict, tf, indent=4, ensure_ascii=False)
				tf.write("\n")

		metadata_by_gene(gene_dict, excel_data, fields_excel, output_dir, all_records, extract_all_genes)

		if extract_all_genes and len(gene_dict) > 1 and len(all_records) > 1:
			matrix_conflicts = metadata_gene_vs_sample(
				gene_dict, excel_data, header_fields, output_dir, config
			)
			if matrix_conflicts:
				with open(log_file, "a", encoding="utf-8", newline="\n") as lf:
					lf.write("\n[MATRIX CONFLICTS] Multiple GenBank accessions were found for the same matrix taxon and gene:\n")
					for conflict in matrix_conflicts:
						label = conflict["individual"]
						if conflict["organism"]:
							label = f'{conflict["organism"]} | {label}'
						accessions = "; ".join(conflict["accessions"])
						lf.write(f'{label} | {conflict["gene"]}: {accessions}\n')

		from pynnotate.graphic.utils import format_elapsed_time
		elapsed_text = format_elapsed_time(time.monotonic() - download_started_at)
		with open(log_file, "a", encoding="utf-8", newline="\n") as lf:
			lf.write(f"\nElapsed time: {elapsed_text}\n")
		completion_message = f"Download complete!\nElapsed time: {elapsed_text}"

	except Exception as e:
		traceback.print_exc()
		from pynnotate.graphic.utils import format_elapsed_time
		elapsed_text = format_elapsed_time(time.monotonic() - download_started_at)
		completion_message = f"Error processing sequences: {e}\nElapsed time: {elapsed_text}"
		completion_level = "error"
		completion_title = "Error"
	finally:
		if timer_state is not None:
			timer_state["running"] = False
		if root is not None and loading_win is not None:
			try:
				root.after(0, loading_win.destroy)
			except Exception:
				pass
		elif pbar is not None:
			pbar.close()

	if completion_message is not None:
		report_message(
			completion_message, completion_level, completion_title, root
		)
