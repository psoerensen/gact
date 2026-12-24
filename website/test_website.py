import csv
from io import StringIO
import unittest

from catalog import catalogues, csv_outputs, render_catalogues


class InventoryTests(unittest.TestCase):
    def test_release_metadata_is_used_as_recorded(self):
        data = catalogues()
        studies = {row["study"]: row for row in data["studies"][1]}
        self.assertEqual(len(studies), 8)
        self.assertEqual(studies["GWAS2"]["ancestry"], "")
        self.assertEqual(studies["GWAS7"]["samples"], 283423)
        self.assertEqual(studies["GWAS7"]["ancestry"], "EAS")
        panels = [row for row in data["references"][1] if row["build"] == "GRCh38"]
        self.assertEqual(len(panels), 5)
        self.assertEqual(sum(row["samples"] for row in panels), 2504)
        self.assertEqual({row["markers"] for row in panels}, {11620156})
        counts = {row["resource"]: row["memberships"] for row in data["annotations"][1]}
        self.assertEqual(counts["reactome2ensg.rds"], 316486)
        self.assertIsNone(counts["regulatory_annotation.rds"])

    def test_exports_match_embedded_catalogues_and_protect_formula_cells(self):
        data = catalogues()
        for slug, text in csv_outputs(data).items():
            key = slug.removeprefix("guide/inventory-").removesuffix(".csv")
            self.assertEqual(len(list(csv.DictReader(StringIO(text)))), len(data[key][1]))
        value = "=1+2</script>"
        sample = {"example": ("Example", [{"value": value}])}
        self.assertNotIn(value, render_catalogues(sample))
        line = next(csv.DictReader(StringIO(csv_outputs(sample)["guide/inventory-example.csv"])))
        self.assertEqual(line["value"], "'" + value)
