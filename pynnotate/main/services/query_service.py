"""GenBank query construction."""

from pynnotate.main.services.common_service import (
    normalize,
    report_message,
)
from pynnotate.main.services.genbank_service import search_genbank


def make_query(email, alias_map, genes, organisms, mito, mitogenome, chloroplast, title, additional, min_len, max_len, add_unverified_exclusion, api_key=None, history=False, folder=None):

	import logging

	# Generates gene synonyms
	gene_query = ""

	if isinstance(genes, list):
		selected_genes = [g.strip() for g in genes if g.strip()]
	elif isinstance(genes, str):
		selected_genes = [g.strip() for g in genes.split(",") if g.strip()]
	else:
		selected_genes = []
	grouped_aliases = []
	for g in selected_genes:
		match_found = False
		for main_name, aliases in alias_map.items():
			all_names = [main_name, *aliases]
			if normalize(g) in {normalize(name) for name in all_names}:
				unique_names = list(dict.fromkeys(all_names))
				group = " OR ".join(f'"{a}"' if " " in a else a for a in unique_names)
				grouped_aliases.append(f"({group})")
				match_found = True
				break
		if not match_found:
			grouped_aliases.append(f'"{g}"' if " " in g else g)
			
		if grouped_aliases:
			gene_query = " OR ".join(grouped_aliases)
		
	query_parts = []
	if gene_query:
		query_parts.append(f"({gene_query})")

	if organisms:
		if isinstance(organisms, str):
			organism_terms = [o.strip() for o in organisms.split(",") if o.strip()]
		else:
			organism_terms = [str(o).strip() for o in organisms if str(o).strip()]
		org_query = " OR ".join([f'"{o}"[Organism]' for o in organism_terms])
		query_parts.append(f"({org_query})")

	if mito:
		query_parts.append("mitochondrial")

	if mitogenome:
		query_parts.append("mitochondrion[Filter]")

	if chloroplast:
		query_parts.append("chloroplast[Filter]")

	if title:
		query_parts.append(title)
	 
	if min_len or max_len:
		min_val = int(min_len) if min_len else ""
		max_val = int(max_len) if max_len else ""
			
		if min_val and max_val:
			query_parts.append(f"{min_val}:{max_val}[SLEN]")
		elif min_val:
			query_parts.append(f"{min_val}:99999999[SLEN]")
		elif max_val:
			query_parts.append(f"2:{max_val}[SLEN]")

	query = " AND ".join(query_parts)
	query += " NOT wgs[prop] NOT tsa[prop]"
	if additional:
		query += f" {additional}"
	
	if add_unverified_exclusion:
		query += " NOT UNVERIFIED"

	try:
		if history and folder:
			from .checkpoint import saved_history
			previous = saved_history(folder, query)
			if previous:
				return previous, query
		ids = search_genbank(email, query, retmax=0, usehistory="y", download=True, api_key=api_key) if history else search_genbank(email, query, retmax=999999, api_key=api_key)
	except Exception as e:
		if history:
			raise
		report_message(f"An error occurred: {e}", "error", "Error")
		ids = []

	return ids, query
