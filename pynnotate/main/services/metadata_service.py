"""Metadata workbook generation services."""

from pynnotate.main.services.common_service import standardize_organism

def metadata_by_gene(gene_dict, excel_data, fields_excel, output_dir, all_records, extract_all_genes):
	
	from openpyxl import Workbook
	import os
	
	wb = Workbook()

	ws = wb.active
	ws.title = "Metadata"

	header_map = dict(excel_data)

	ws.append(["GenBank_ID"] + fields_excel)
	excel_data.sort(key=lambda x: x[1].get("organism", "").lower())
	for rid, info in excel_data:
		ws.append([rid] + [info.get(f, "") for f in fields_excel])

	if extract_all_genes and len(gene_dict) > 1 and len(all_records) > 1:
		for gene, entries in sorted(gene_dict.items()):
			ws = wb.create_sheet(title=gene[:31])  # Excel limits tab name
			ws.append(["GenBank_ID"] + fields_excel)
				
			entries = sorted(entries, key=lambda x: header_map.get(x[2], {}).get("organism", "").lower())
				 
			for head, _, original_id in entries:
				meta = header_map.get(original_id, {}).copy()
				if "organism" in meta:
					meta["organism"] = standardize_organism(meta["organism"])
				ws.append([original_id] + [meta.get(f, "") for f in fields_excel])

	out_path = os.path.join(output_dir, "metadata.xlsx")
	wb.save(out_path)

def metadata_gene_vs_sample(gene_dict, excel_data, header_fields, output_dir, config):

	from openpyxl import Workbook
	from openpyxl.styles import Font, PatternFill
	from openpyxl.utils import get_column_letter
	import os
	import re

	header_map = dict(excel_data)
	genes = sorted(gene_dict.keys())
	flexible_mode = config.get("unique_species", False)
	show_internal_identity = not flexible_mode and not any(
		field in header_fields for field in ("specimen_voucher", "isolate")
	)
	matrix_fields = ["organism"] if flexible_mode else list(header_fields)
	output_metadata_fields = list(matrix_fields)
	if show_internal_identity:
		output_metadata_fields.extend(["individual_id", "individual_id_source"])
	samples = {}

	def normalize_identifier(value):
		return re.sub(r"\s+", " ", str(value or "").strip()).casefold()

	def add_unique(values, value):
		value = str(value or "").strip()
		if value and value not in values:
			values.append(value)

	for gene, entries in gene_dict.items():
		for _, _, genbank_id in entries:
			meta = header_map.get(genbank_id, {})
			organism = standardize_organism(meta.get("organism", ""))
			if flexible_mode:
				identifier_value = str(
					meta.get("_taxon_label", "") or genbank_id
				).strip()
				identifier_field = str(
					meta.get("_taxon_label_source", "") or "organism"
				).strip()
				key = ("species", normalize_identifier(identifier_value))
			else:
				identifier_field = str(
					meta.get("_individual_id_source", "") or ""
				).strip()
				identifier_value = str(
					meta.get("_individual_id", "") or ""
				).strip()

				if not identifier_value:
					voucher = str(meta.get("specimen_voucher", "") or "").strip()
					isolate = str(meta.get("isolate", "") or "").strip()
					if voucher:
						identifier_field, identifier_value = "specimen_voucher", voucher
					elif isolate:
						identifier_field, identifier_value = "isolate", isolate
					else:
						identifier_field, identifier_value = "genbank_id", genbank_id

				key = (
					"individual",
					normalize_identifier(organism),
					identifier_field,
					normalize_identifier(identifier_value),
				)

			if key not in samples:
				samples[key] = {
					"metadata": {field: [] for field in matrix_fields},
					"genes": {selected_gene: [] for selected_gene in genes},
					"organism": organism,
					"identifier": identifier_value or genbank_id,
					"identifier_source": identifier_field,
				}

			sample = samples[key]
			for field in matrix_fields:
				if flexible_mode and field == "organism":
					value = organism or identifier_value
				else:
					value = organism if field == "organism" else meta.get(field, "")
				add_unique(sample["metadata"][field], value)
			add_unique(sample["genes"][gene], genbank_id)

	wb = Workbook()
	ws = wb.active
	ws.title = "metadata_gene_vs_sample"
	ws.append(output_metadata_fields + genes)

	ordered = sorted(
		samples.values(),
		key=lambda sample: (
			normalize_identifier(sample["organism"]),
			normalize_identifier(sample["identifier"]),
		),
	)

	conflicts = []
	for sample in ordered:
		row = ["; ".join(sample["metadata"][field]) for field in matrix_fields]
		if show_internal_identity:
			row.extend([sample["identifier"], sample["identifier_source"]])
		for gene in genes:
			accessions = sample["genes"][gene]
			row.append("; ".join(accessions))
			if len(accessions) > 1:
				conflicts.append({
					"individual": sample["identifier"],
					"organism": sample["organism"],
					"gene": gene,
					"accessions": accessions.copy(),
				})
		ws.append(row)

	def format_data_sheet(sheet, widths):
		header_fill = PatternFill("solid", fgColor="D9EAD3")
		for cell in sheet[1]:
			cell.font = Font(bold=True)
			cell.fill = header_fill
		sheet.freeze_panes = "B2" if sheet.max_column > 1 else "A2"
		sheet.auto_filter.ref = sheet.dimensions
		for column, width in widths.items():
			sheet.column_dimensions[column].width = width

	main_widths = {"A": 34}
	for column_index in range(2, ws.max_column + 1):
		main_widths[get_column_letter(column_index)] = 16
	format_data_sheet(ws, main_widths)

	if flexible_mode:
		provenance_ws = wb.create_sheet(title="gene_provenance")
		provenance_ws.append([
			"organism", "gene", "GenBank_ID", "isolate", "specimen_voucher"
		])
		provenance_rows = []
		for gene in genes:
			for _, _, genbank_id in gene_dict.get(gene, []):
				meta = header_map.get(genbank_id, {})
				organism = standardize_organism(meta.get("organism", ""))
				if not organism:
					organism = str(meta.get("_taxon_label", "") or genbank_id)
				provenance_rows.append([
					organism,
					gene,
					genbank_id,
					meta.get("isolate", ""),
					meta.get("specimen_voucher", ""),
				])
		for provenance_row in sorted(
			provenance_rows,
			key=lambda row: (
				normalize_identifier(row[0]),
				normalize_identifier(row[1]),
				normalize_identifier(row[2]),
			),
		):
			provenance_ws.append(provenance_row)
		format_data_sheet(
			provenance_ws,
			{"A": 34, "B": 16, "C": 16, "D": 22, "E": 28},
		)

	out_path = os.path.join(output_dir, "genes_matrix.xlsx")
	wb.save(out_path)
	return conflicts
