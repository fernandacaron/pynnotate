"""GenBank API access and retry handling."""

from pynnotate.main.services.common_service import report_message

def search_genbank(email, query, retmax, usehistory=None, download=None, api_key=None):
	
	from Bio import Entrez

	Entrez.email = email
	Entrez.api_key = api_key or None
	with Entrez.esearch(db="nucleotide", term=query, retmax=retmax, usehistory=usehistory) as search_handle:

		search_results = Entrez.read(search_handle)

		if download:
			count = int(search_results["Count"])
			webenv = search_results["WebEnv"]
			query_key = search_results["QueryKey"]
			return count, webenv, query_key
		else: 
			return search_results["IdList"]

def fetch_with_retry(ids=None, rettype="gb", retmode="text", checkpoint=None, offset=0, expected=None, **kwargs):

	from http.client import IncompleteRead
	from Bio import Entrez, SeqIO
	import time

	from io import StringIO
	if checkpoint:
		cached = checkpoint.read(offset)
		if cached:
			return list(SeqIO.parse(StringIO(cached), "genbank"))
	last_error = None
	for try_n in range(3):
		try:
			if ids:
				kwargs["id"] = ids
			with Entrez.efetch(db="nucleotide", rettype=rettype, retmode=retmode, **kwargs) as handle:
				raw = handle.read()
			records = list(SeqIO.parse(StringIO(raw), "genbank"))
			if not records or not raw.rstrip().endswith("//") or (expected and len(records) != expected):
				raise ValueError("Incomplete GenBank batch")
			if checkpoint:
				checkpoint.write(offset, raw)
			return records
		except IncompleteRead as e:
			last_error = e
			report_message(f"Incomplete response from GenBank, try {try_n+1}/3...", "warning", "Warning")
		except Exception as e:
			last_error = e
			report_message(f"GenBank request failed, try {try_n+1}/3: {e}", "warning", "Warning")
		if try_n < 2:
			time.sleep(2 * (try_n + 1))
	raise RuntimeError(f"Unable to retrieve a GenBank batch after 3 attempts: {last_error}")
