import csv
import unittest
from pathlib import Path

from acmg_snv.vcep import Catalog, catalog_specification


class GeneCardVcepTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.catalog = Catalog()

    def test_exact_card_key_preserves_review_and_rule_guidance(self):
        resolution = self.catalog.resolve("DICER1", "MONDO:0100216", "AD")
        key = "GN024@1.5"
        self.assertEqual(catalog_specification(resolution, [key]), key)
        self.assertTrue(resolution["requires_review"])
        self.assertIn("PVS1", resolution["guidance"][0]["criteria"])
        self.assertIsNone(catalog_specification(resolution, ["GN024@1.4"]))
        self.assertIsNone(catalog_specification(resolution, [key, "GN024@1.4"]))
        duplicated = dict(resolution, matches=resolution["matches"] * 2)
        self.assertIsNone(catalog_specification(duplicated, [key]))

    def test_incomplete_or_compatible_only_scope_is_not_preselected(self):
        key = "GN071@2.0"
        for disease, mode in (("", "XL"), ("MONDO:0010602", ""),
                              ("MONDO:0010602", "XLR"), ("MONDO:0010602", "OTHER")):
            with self.subTest(disease=disease, mode=mode):
                resolution = self.catalog.resolve("F8", disease, mode)
                self.assertIsNone(catalog_specification(resolution, [key]))

    def test_active_runtime_versions_cover_the_gene_card_snapshot(self):
        folder = Path(__file__).resolve().parents[1] / "catalogue" / "genes-maladies"
        with (folder / "vcep_pvs1.tsv").open(encoding="utf-8", newline="") as stream:
            rows = csv.DictReader(stream, delimiter="\t")
            for record in rows:
                scope = self.catalog.for_gene(record["gene"])
                self.assertTrue(any(
                    entry["key"] == record["specification"]
                    and entry["rule_set"] == record["rule_set"]
                    and entry["disease"] == record["mondo_id"]
                    and entry["inheritance"] == record["inheritance"]
                    for entry in scope
                ), record)
