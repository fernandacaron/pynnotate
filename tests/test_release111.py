"""Offline checks with real Biopython features and real workbook/FASTA exports."""
import hashlib
import json
from io import StringIO
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import SeqFeature, FeatureLocation
from Bio.SeqRecord import SeqRecord
from openpyxl import load_workbook

from pynnotate.main.services import download_workflow_service as workflow
from pynnotate.main.services.checkpoint import Checkpoint, saved_history
from pynnotate.main.services.genbank_service import fetch_with_retry
from pynnotate.main.services.search_workflow_service import begin_search
from pynnotate.main.services.query_service import make_query
from pynnotate.main.services.gene_service import get_record_gene_profile
from pynnotate.main.synonym_updates import get_bundled_database, export_effective_synonyms


def record(accession, voucher, gene="16S", size=200):
    r = SeqRecord(Seq("A" * size), id=accession + ".1", name=accession,
                  annotations={"organism": "Test taxon", "molecule_type": "DNA"})
    loc = FeatureLocation(0, size, strand=1)
    r.features = [
        SeqFeature(loc, type="source", qualifiers={"organism": ["Test taxon"], "specimen_voucher": [voucher]}),
        SeqFeature(loc, type="gene", qualifiers={"gene": [gene]})]
    return r


class ReleaseTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.out = Path(temp.name)

    def export(self, records, genes="16S", mode="strict", extraction=True):
        cfg = dict(include_id=True, extract_all_genes=extraction, delete_overlap=False,
                   prioritize_more_genes=mode == "strict", unique_species=mode == "flexible",
                   org_type="animal_mito", add_synonyms={}, mitogenome=False,
                   chloroplast=False, log_missing=extraction)
        with patch.object(workflow, "fetch_with_retry", return_value=records), patch("tqdm.tqdm") as bar:
            workflow.download_sequences("a@example.org", [r.id for r in records], str(self.out),
                                        ["organism"], {"16S": [], "CYTB": []}, cfg, genes)
            bar.return_value.update.assert_called_once_with(len(records))
        log = (self.out / "log.txt").read_text(encoding="utf8")
        self.assertIn("Elapsed time", log)
        return log

    def locus(self, name="16S"):
        return SeqIO.read(self.out / "genes" / (name + ".fasta"), "fasta")

    def test_strict_complementary(self):
        log = self.export([record("A", "v1"), record("B", "v1", "CYTB"),
                           record("C", "v2", size=700)], "16S,CYTB")
        self.assertTrue(self.locus().id.endswith("_A"))
        self.assertTrue(self.locus("CYTB").id.endswith("_B"))
        self.assertNotIn(" missing", log.split("per individual in exported loci")[1])
        book = load_workbook(self.out / "genes_matrix.xlsx")
        self.assertEqual(book.active.max_row, 2)
        book.close()

    def test_single_target(self):
        self.export([record("A", "v1"), record("B", "v2", size=300)])
        self.assertEqual(len(self.locus()), 300)

    def test_no_extraction(self):
        self.export([record("A", "v1"), record("B", "v2", size=300)], extraction=False)
        self.assertEqual(len(SeqIO.read(self.out / "sequences.fasta", "fasta")), 300)
        self.assertFalse((self.out / "genes").exists())

    def test_duplicate_lengths(self):
        self.export([record("A", "v1"), record("B", "v1"), record("C", "v2", size=310)], mode="flexible")
        self.assertEqual(len(self.locus()), 310)

    def test_gene_first_keeps_span(self):
        r = record("A", "v1", "CYTB", 9)
        r.seq = Seq("AAATTTCCC")
        r.features.append(SeqFeature(FeatureLocation(0, 3) + FeatureLocation(6, 9),
                                     type="CDS", qualifiers={"gene": ["CYTB"]}))
        self.export([r], "CYTB")
        self.assertEqual(str(self.locus("CYTB").seq), "AAATTTCCC")

    def test_join_first_keeps_segments(self):
        r = record("A", "v1", "CYTB", 9)
        r.seq = Seq("AAATTTCCC")
        r.features.insert(1, SeqFeature(FeatureLocation(0, 3) + FeatureLocation(6, 9),
                                      type="CDS", qualifiers={"gene": ["CYTB"]}))
        self.export([r], "CYTB")
        self.assertEqual(str(self.locus("CYTB").seq), "AAACCC")

    def test_reverse_join(self):
        r = record("A", "v1", "CYTB", 9)
        r.seq = Seq("AAATTTCCC")
        r.features[1].location = FeatureLocation(6, 9, -1) + FeatureLocation(0, 3, -1)
        self.export([r], "CYTB")
        self.assertEqual(str(self.locus("CYTB").seq), "GGGTTT")

    def test_positional_even_with_anticodon(self):
        for gene, code in [("tRNA-Leu","TAA"), ("tRNA-Ser","GCT")]:
            r = record("A", "v1", "ND1")
            r.features[1].location = FeatureLocation(80, 200)
            r.features.append(SeqFeature(FeatureLocation(0,60), type="tRNA",
                qualifiers={"gene":[gene], "anticodon":[code]}))
            genes, _ = get_record_gene_profile(r, {gene:[], "ND1":[]}, {gene})
            self.assertEqual(genes, {gene+"_before_start_ND1"})

    def test_h1_opt_in(self):
        self.assertNotIn("H1", get_bundled_database()["dictionaries"]["animal_mito"])
        aliases = export_effective_synonyms("animal_mito", {"H1":["custom H1"]})["synonyms"]
        r = record("A","v1","H1")
        r.features.append(SeqFeature(FeatureLocation(0,80), type="rRNA", qualifiers={"gene":["12S"]}))
        self.assertEqual(get_record_gene_profile(r, aliases, {"12S","H1"})[0], {"12S","H1"})

    def test_product_fallback(self):
        r = record("A","v1","unknown")
        r.features[1].qualifiers["product"] = ["16S"]
        self.export([r])
        self.assertEqual(len(self.locus()), 200)

    def test_manual_targets(self):
        with patch("builtins.input", return_value="y"), patch("threading.Thread") as worker:
            begin_search(dict(email="a@example.org", output_name=str(self.out), ids_text="ABC",
                              fields="organism", extraction=True, genes=["16S"]))
            self.assertEqual(worker.call_args.kwargs["args"][6], ["16S"])

    def test_resume(self):
        db = Checkpoint(self.out, ["query", 500])
        db.write(-1, json.dumps([1, "env", "key"]))
        raw = record("A", "v1").format("genbank")
        with patch("Bio.Entrez.efetch", return_value=StringIO(raw)) as fetch:
            fetch_with_retry(checkpoint=db, expected=1)
            db.close()
            self.assertEqual(saved_history(self.out, "query"), (1, "env", "key"))
            self.assertIsNone(saved_history(self.out, "other"))
            db = Checkpoint(self.out, ["query", 500])
            self.assertEqual(fetch_with_retry(checkpoint=db)[0].id, "A.1")
            fetch.assert_called_once()
            db.close(True)

    def test_history(self):
        with patch("pynnotate.main.services.query_service.search_genbank", return_value=(12, "env", "key")) as search:
            results, _ = make_query("a@example.org", {}, "", "Anura", False, False, False, "", "", "", "", False, history=True)
            self.assertEqual(results[0], 12)
            self.assertEqual(search.call_args.kwargs["retmax"], 0)

    def test_manifest(self):
        data = Path(__file__).resolve().parents[1] / "pynnotate/data"
        digest = hashlib.sha256((data / "synonyms_database.json").read_bytes()).hexdigest()
        self.assertEqual(digest, json.loads((data / "synonyms_manifest.json").read_text())["sha256"])
