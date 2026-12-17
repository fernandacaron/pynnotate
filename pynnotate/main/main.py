"""Backward-compatible public facade for Pynnotate's application services.

New code should import service functions from ``pynnotate.main.services``.
"""

from pynnotate.main.services.common_service import (
    create_directory_safely,
    load_synonyms_from_str,
    merge_synonyms,
    normalize,
    standardize_organism,
    report_message,
    sanitize_filename,
)
from pynnotate.main.services.genbank_service import (
    search_genbank,
    fetch_with_retry,
)
from pynnotate.main.services.gene_service import (
    count_genes,
    filter_ind_by_spp,
    filter_largest_fragment,
    get_standardized_organism,
    classify_positional_tRNA,
    extract_genes,
    get_gene_extraction_failure_reason,
    get_individual_identity,
    get_record_gene_profile,
    order_records_for_flexible,
    assign_flexible_taxon_labels,
    overlap_animals,
)
from pynnotate.main.services.metadata_service import (
    metadata_by_gene,
    metadata_gene_vs_sample,
)
from pynnotate.main.services.query_service import (
    make_query,
)
from pynnotate.main.services.search_workflow_service import (
    begin_search,
)
from pynnotate.main.services.download_workflow_service import (
    download_sequences,
)
