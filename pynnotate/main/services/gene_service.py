"""Gene extraction, record filtering, and taxon-label services."""

from pynnotate.main.services.common_service import normalize, standardize_organism

class IndexedAliases(dict):
	"""An immutable-by-convention dictionary snapshot for a single run."""
	def __init__(self, mapping):
		super().__init__(mapping)
		self.lookup = build_gene_alias_lookup(mapping)


def build_gene_alias_lookup(alias_map):
	"""Reserve canonical names before adding aliases."""
	if isinstance(alias_map, IndexedAliases):
		return alias_map.lookup
	lookup = {}
	for gene in alias_map:
		lookup.setdefault(normalize(gene), gene)
	for gene, aliases in alias_map.items():
		canonical_gene = lookup[normalize(gene)]
		for alias in aliases:
			lookup.setdefault(normalize(alias), canonical_gene)
	return lookup


def count_genes(rec):
	genes_found = set()
	for feature in rec.features:
		if feature.type in ["gene", "CDS", "rRNA", "tRNA"]:
			for key in ["gene", "product", "note"]:
				if key in feature.qualifiers:
					genes_found.add(feature.qualifiers[key][0].strip().upper())
					break
	return len(genes_found)

def filter_ind_by_spp(all_records, alias_map, genes_selected, removal_reasons, unique, prioritize):
	
	from collections import defaultdict

	filtered_records = []
	groups_by_spp = defaultdict(list)

	for record in all_records:
		organism, identity_source, ident = get_individual_identity(record)
		record.annotations["pynnotate_individual_id"] = ident
		record.annotations["pynnotate_individual_id_source"] = identity_source
		groups_by_spp[(organism, identity_source, ident)].append(record)

	candidates_by_spp = defaultdict(list)
	for (organism, identity_source, ident), records in groups_by_spp.items():
		candidates_by_spp[organism].append(((identity_source, ident), records))

	for spp, candidates in candidates_by_spp.items():
		ranked_candidates = []
		for ident, records in candidates:
			genes_temp = set()
			seen_temp = set()
			dummy_dict = {}
			dummy_seen_leu_ser = set()
			dummy_leu = defaultdict(list)
			dummy_ser = defaultdict(list)
			for r in records:
				r.annotations["original_id"] = r.id.split(".")[0]
				extract_genes(
					r, "dummy", alias_map, genes_selected, seen_temp,
					dummy_dict, defaultdict(set), set(), dummy_leu, dummy_ser, dummy_seen_leu_ser, unique, prioritize
				)
			genes_temp.update(dummy_dict.keys())
			total_bp = sum(
				max((len(sequence) for _, sequence, _ in entries), default=0)
				for entries in dummy_dict.values()
			)
			accession_key = tuple(sorted(r.id.split(".")[0] for r in records))
			ranked_candidates.append(
				(ident, records, len(genes_temp), total_bp, accession_key)
			)

		if not ranked_candidates:
			continue

		ranked_candidates.sort(
			key=lambda item: (
				-item[2],
				-item[3],
				item[4],
				str(item[0][0]).casefold(),
				str(item[0][1]).casefold(),
			)
		)
		best_id, best, best_gene_count, best_total_bp, _ = ranked_candidates[0]

		filtered_records.extend(best)

		for ident, records, gene_count, total_bp, _ in ranked_candidates[1:]:
			if gene_count < best_gene_count:
				reason = "Removed by strict prioritization: another individual contained more recognized target genes"
			elif total_bp < best_total_bp:
				reason = "Removed by strict prioritization: gene count tied, but another individual had a greater cumulative target-gene length"
			else:
				reason = "Removed by strict prioritization: gene count and cumulative length tied; stable GenBank-accession tie-breaker applied"
			if ident != best_id:
				for r in records:
					removal_reasons[r.id].append(reason)

	return filtered_records

def filter_largest_fragment(gene_dict, header_to_species=None):

	from collections import defaultdict

	new_dict = {}
	for gene, entries in gene_dict.items():
		by_key = defaultdict(list)
		for header, seq, original_id in entries:
			key = (
				header_to_species.get(header)
				if header_to_species
				else header
			)
			if key:
				by_key[key].append((header, seq, original_id))

		new_dict[gene] = []
		for group in by_key.values():
			largest = min(group, key=lambda x: (-len(x[1]), x[2]))
			new_dict[gene].append(largest)

	return new_dict

def get_standardized_organism(record):

	organism = record.annotations.get("organism", "")
	if not organism:
		for feature in record.features:
			if feature.type == "source" and "organism" in feature.qualifiers:
				organism = feature.qualifiers["organism"][0]
				break
	return standardize_organism(organism or record.annotations.get("original_id") or record.id.split(".")[0])

def classify_positional_tRNA(start, ref_pos_all, name_trna, tolerancia_bp=10):
	
	anchors = sorted(
		[(gene, pos) for gene, pos_list in ref_pos_all.items()
		 if not gene.upper().startswith("TRNA") for pos in pos_list],
		key=lambda x: x[1]
	)

	for gene, pos in anchors:
		if start < (pos + tolerancia_bp):
			return f"{name_trna}_before_start_{gene}"

	return f"{name_trna}_unclassified"

def feature_name(feature, lookup):
	for key in ("gene", "product", "note"):
		for value in feature.qualifiers.get(key, []):
			name = lookup.get(normalize(value))
			if name:
				return name
	return None


def extract_genes(record, header_id, alias_map, genes_selected, seen_genes, gene_dict, aliases_unknown, aliases_duplicated, grouper_leu, grouper_ser, seen_leu_ser, unique, prioritize, species_to_genes=None, organism=None):

	from collections import defaultdict

	original_id = record.annotations.get("original_id", record.id)

	alias_lookup = build_gene_alias_lookup(alias_map)

	genes_selected_set = {g.upper() for g in genes_selected} if genes_selected else None

	ref_pos = {}
	ref_pos_all = {}
	for feature in record.features:
		try:
			if feature.type not in ["gene", "CDS", "rRNA", "tRNA"]:
				continue

			raw_name = None
			for key in ["gene", "product", "note"]:
				if key in feature.qualifiers:
					raw_name = feature.qualifiers[key][0].strip()
					break
				if not raw_name:
					continue

			gene = feature_name(feature, alias_lookup)

			if not gene:
				continue

			pos = int(feature.location.start)
			if gene not in ref_pos_all:
				ref_pos_all[gene] = []
			ref_pos_all[gene].append(pos)

		except:
			pass

	for feature in record.features:
		try:
			if feature.type not in ["gene", "CDS", "rRNA", "tRNA"]:
				continue

			raw_name = None
			for key in ["gene", "product", "note"]:
				if key in feature.qualifiers:
					raw_name = feature.qualifiers[key][0]
					break
			if not raw_name:
				continue

			raw_name = normalize(raw_name)
			name = feature_name(feature, alias_lookup)
			if not name:
				aliases_unknown[raw_name].add(record.id)
				continue

			if genes_selected_set and name.upper() not in genes_selected_set:
				continue

			if unique:
				if species_to_genes is not None and organism:
					if name.upper() in species_to_genes.get(organism, set()):
						continue

			start = int(feature.location.start)
			end = int(feature.location.end)
			strand = feature.location.strand
			if hasattr(feature, "extract"):
				seq = feature.extract(record.seq)
			else:
				seq = record.seq[start:end]
				if strand == -1:
					seq = seq.reverse_complement()
			if not seq:
				continue
			if unique and species_to_genes is not None and len(seq) < getattr(record, "_pynn_best", {}).get(name, 0):
				continue

			if name in ["tRNA-Leu", "tRNA-Ser"]:
				tag = classify_positional_tRNA(start, ref_pos_all, name)

				if (original_id, tag) in seen_genes:
					aliases_duplicated.add(f"{original_id}: {tag} ({start + 1}..{end})")
					continue
				
				if unique:
					if species_to_genes is not None and organism:
						if tag.upper() in species_to_genes.get(organism, set()):
							continue

						gene_name = tag.split("_")[0]
						tags_for_same_gene = [t for t in gene_dict if t.startswith(gene_name)]

						tags_with_header = set()
						for t in tags_for_same_gene:
							for h, _, oid in gene_dict[t]:
								if h == header_id:
									tags_with_header.add(t)

						# Agora permite até 2 tags diferentes com esse header_id
						if len(tags_with_header) >= 2 and tag not in tags_with_header:
							# header_id já está em pelo menos 2 tags diferentes e não está na tag atual,
							# então ignora essa entrada
							continue

				if tag not in gene_dict:
					gene_dict[tag] = []
				gene_dict[tag].append((header_id, str(seq), original_id))
				seen_genes.add((original_id, tag))

				key = (header_id, name, tag)
				if key not in seen_leu_ser:
					if name.upper() == "TRNA-LEU":
						grouper_leu[tag].append((header_id, str(seq), original_id))
					else:
						grouper_ser[tag].append((header_id, str(seq), original_id))
					seen_leu_ser.add(key)
				continue

			if (original_id, name) in seen_genes:
				aliases_duplicated.add(f"{original_id}: {name} ({feature.type}, {start + 1}..{end})")
				continue

			if name not in gene_dict:
				gene_dict[name] = []
			gene_dict[name].append((header_id, str(seq), original_id))
			seen_genes.add((original_id, name))
		except (ValueError, TypeError, AttributeError, IndexError) as error:
			import logging
			logging.warning("Skipped feature in %s: %s", original_id, error)

def get_gene_extraction_failure_reason(record, alias_map, genes_selected):

	feature_types = {"gene", "CDS", "rRNA", "tRNA"}
	annotated_features = []
	annotated_names = []
	for feature in record.features:
		if feature.type not in feature_types:
			continue
		annotated_features.append(feature)
		for key in ["gene", "product", "note"]:
			values = feature.qualifiers.get(key, [])
			if values and str(values[0]).strip():
				annotated_names.append(str(values[0]).strip())
				break

	if not annotated_features or not annotated_names:
		return "Gene extraction failed: no annotated gene features were found in the GenBank record"

	alias_lookup = build_gene_alias_lookup(alias_map)

	recognized_genes = {
		alias_lookup[normalize(raw_name)]
		for raw_name in annotated_names
		if normalize(raw_name) in alias_lookup
	}
	
	if not recognized_genes:
		unrecognized_names = sorted(list(set(annotated_names)))
		unrecognized_str = ", ".join(f"'{name}'" for name in unrecognized_names)
		return f"Gene extraction failed: annotated gene names were not recognized by the selected synonym dictionary (found: {unrecognized_str})"

	selected_genes = {normalize(gene) for gene in genes_selected} if genes_selected else set()
	if selected_genes and not any(
		normalize(gene) in selected_genes for gene in recognized_genes
	):
		return "No requested genes extracted: annotated genes in this record do not match the selected target genes"

	return "Gene extraction failed: requested genes were recognized, but no sequence could be extracted"

def get_individual_identity(record):

	organism = get_standardized_organism(record)
	voucher = ""
	isolate = ""
	for feature in record.features:
		if feature.type == "source":
			voucher = str(feature.qualifiers.get("specimen_voucher", [""])[0]).strip()
			isolate = str(feature.qualifiers.get("isolate", [""])[0]).strip()
			break

	if voucher:
		return organism, "specimen_voucher", voucher
	if isolate:
		return organism, "isolate", isolate
	return organism, "genbank_id", record.id.split(".")[0]

def get_record_gene_profile(record, alias_map, genes_selected):

	from collections import defaultdict

	original_id = record.id.split(".")[0]
	record.annotations["original_id"] = original_id
	dummy_dict = {}
	extract_genes(
		record,
		f"profile_{original_id}",
		alias_map,
		genes_selected,
		set(),
		dummy_dict,
		defaultdict(set),
		set(),
		defaultdict(list),
		defaultdict(list),
		set(),
		False,
		False,
	)
	genes = set(dummy_dict.keys())
	total_bp = sum(
		max((len(sequence) for _, sequence, _ in entries), default=0)
		for entries in dummy_dict.values()
	)
	record._pynn_lengths = {g: max(len(entry[1]) for entry in entries) for g, entries in dummy_dict.items() if entries}
	return genes, total_bp

def order_records_for_flexible(records, alias_map, genes_selected):

	from collections import defaultdict
	import re

	def normalized(value):
		return re.sub(r"\s+", " ", str(value or "").strip()).casefold()

	profiles = {}
	groups_by_species = defaultdict(lambda: defaultdict(list))
	for record in records:
		organism, identity_source, identity_value = get_individual_identity(record)
		record.annotations["pynnotate_individual_id"] = identity_value
		record.annotations["pynnotate_individual_id_source"] = identity_source
		profiles[id(record)] = get_record_gene_profile(record, alias_map, genes_selected)
		individual_key = (identity_source, normalized(identity_value))
		groups_by_species[organism][individual_key].append(record)

	ordered_records = []
	for organism in sorted(groups_by_species, key=normalized):
		individuals = []
		for individual_key, individual_records in groups_by_species[organism].items():
			genes = set()
			best_lengths = {}
			for record in individual_records:
				record_genes, record_bp = profiles[id(record)]
				genes.update(record_genes)
				for gene, length in record._pynn_lengths.items():
					best_lengths[gene] = max(best_lengths.get(gene, 0), length)
			total_bp = sum(best_lengths.values())
			individual_records.sort(
				key=lambda record: (
					-len(profiles[id(record)][0]),
					-profiles[id(record)][1],
					record.id,
				)
			)
			for r in individual_records:
				r._pynn_best = best_lengths
			individuals.append((individual_key, genes, total_bp, individual_records))

		individuals.sort(
			key=lambda item: (-len(item[1]), -item[2], item[0][0], item[0][1])
		)
		for _, _, _, individual_records in individuals:
			ordered_records.extend(individual_records)

	return ordered_records

def assign_flexible_taxon_labels(records, header_fields=None):

	import re

	def component(value):
		return re.sub(r"\s+", "_", str(value or "").strip()).strip("_")

	for record in records:
		genbank_id = record.id.split(".")[0]
		organism = get_standardized_organism(record)
		if organism and organism != genbank_id and organism.casefold() != "unknown":
			label = component(organism)
			label_source = "organism"
		else:
			label = genbank_id
			label_source = "genbank_id"
		record.annotations["pynnotate_taxon_label"] = label
		record.annotations["pynnotate_taxon_label_source"] = label_source

def overlap_animals(record, gene_dict, alias_map):

	original_id = record.annotations.get("original_id", record.id)
	organism_name = record.annotations.get("organism", "Unknown")
	header_id = f"{original_id}"
	alias_lookup = {}
	for main_name, aliases in alias_map.items():
		alias_lookup[normalize(main_name)] = main_name
		for alias in aliases:
			alias_lookup[normalize(alias)] = main_name

	gene_coords = []
	for feature in record.features:
		if feature.type not in ["gene", "CDS", "rRNA"]:
			continue

		raw_name = None
		for key in ["gene", "product", "note"]:
			if key in feature.qualifiers:
				raw_name = feature.qualifiers[key][0]
				break

		if not raw_name:
			continue

		name = feature_name(feature, alias_lookup)
		if not name:
			continue

		start = int(feature.location.start)
		end = int(feature.location.end)
		strand = feature.location.strand
		gene_coords.append((name, start, end, strand, feature))

	gene_coords.sort(key=lambda x: x[1])
	log_records = []

	for i in range(len(gene_coords) - 1):
		name, start, end, strand, _ = gene_coords[i]
		next_name, next_start, next_end, _, _ = gene_coords[i + 1]

		if name != next_name and end > next_start:
			overlap = end - next_start
			log_records.append((name, start, end, next_name, next_start, next_end, overlap))

			new_entries = []
			for header, seq, orig_id in gene_dict.get(name, []):
				if orig_id != original_id:
					new_entries.append((header, seq, orig_id))
					continue

				if strand == 1:
					seq_corrected = seq[:next_start - start]
				else:
					cut = end - next_start
					seq_corrected = seq[cut:]

				new_entries.append((header, seq_corrected, orig_id))

			gene_dict[name] = new_entries

	return header_id, organism_name, log_records
