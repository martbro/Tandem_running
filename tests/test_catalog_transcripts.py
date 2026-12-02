"""MANE lookup uses the transcript observed in the allele's annotation."""

import unittest

from acmg_snv.selection import catalog_transcripts, choose_annotation


class FixtureCatalogue:
    def lookup(self, symbol):
        if symbol != "GENE_DEMO":
            return ()
        return ({
            "mane_select_refseq": "NM_001.2",
            "mane_select_ensembl": "ENST001.4",
            "mane_plus_clinical": "NM_002.3 / ENST002.1 | NM_003.1 / ENST003.3",
            "mane_sequence_grch38": "NM_001.2 / NC_000001.11 | NM_002.3 / NC_000001.11 | NM_003.1 / NW_000001.2",
        },)


def apply(annotations, **context):
    rows = [{"gene": "GENE_DEMO", "consequence": "stop_gained"} | a for a in annotations]
    originals = [dict(row) for row in rows]
    enriched, audit = catalog_transcripts(rows, context, FixtureCatalogue())
    assert originals == rows
    return enriched, audit


class CatalogTranscriptTests(unittest.TestCase):
    def test_orders_observed_refseq_and_ensembl_with_respect_for_requested_isoform(self):
        rows, audit = apply([{"transcript": "NM_002.3"}, {"transcript": "ENST001.4"}])
        self.assertEqual([r["mane"] for r in rows], ["MANE Plus Clinical", "MANE Select"])
        self.assertEqual([entry["status"] for entry in audit], ["applied", "applied"])
        self.assertEqual(choose_annotation(rows, {})[0]["transcript"], "ENST001.4")
        self.assertEqual(choose_annotation(rows, {"transcript": "NM_002.3"})[0]["transcript"], "NM_002.3")
        rows, audit = apply([{"transcript": "ENST001.4"}, {"transcript": "ENST002.1"}],
                            transcript="ENST002.1")
        self.assertNotIn("mane", rows[0])
        self.assertEqual(rows[1]["mane"], "MANE Plus Clinical")

    def test_absence_or_uncertain_version_never_assigns_a_transcript_or_status(self):
        rows, audit = apply([{}, {"transcript": "NM_001", "hgvsc": "c.1A>T"},
                             {"transcript": "NM_001.5"}, {"transcript": "NM_044.1"},
                             {"transcript": "NM_001.2", "gene": "OTHER"}])
        self.assertNotIn("transcript", rows[0])
        self.assertEqual(rows[1]["transcript"], "NM_001")
        self.assertFalse(any("mane" in row for row in rows))
        self.assertEqual([item["status"] for item in audit], ["suggested", "conflict"])

    def test_exact_hgvs_provides_own_version(self):
        for row in [{"hgvsc": "NM_001.2:c.1A>T"},
                    {"transcript": "NM_001", "hgvsc": "NM_001.2:c.1A>T"}]:
            with self.subTest(row=row):
                rows, audit = apply([row])
                self.assertEqual(rows[0]["transcript"], "NM_001.2")
                self.assertEqual(audit[0]["applied"]["mane"], "MANE Select")

    def test_inconsistent_tag_hgvs_or_placement_stays_explicit(self):
        rows, audit = apply([{"transcript": "NM_001.2", "mane": "MANE Plus Clinical"},
                             {"transcript": "NM_001.2", "hgvsc": "NM_001.5:c.1A>T"},
                             {"transcript": "NM_001.2", "chrom": "2"},
                             {"transcript": "ENST003.3"}])
        self.assertEqual(rows[0]["mane"], "MANE Plus Clinical")
        self.assertFalse(any("mane" in row for row in rows[1:]))
        self.assertTrue(all(item["status"] == "conflict" for item in audit))
        self.assertEqual(len(audit), 4)


if __name__ == "__main__":
    unittest.main()
