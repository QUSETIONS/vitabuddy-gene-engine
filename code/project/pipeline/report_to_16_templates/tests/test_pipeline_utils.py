from __future__ import annotations

import sys
import unittest
from pathlib import Path


PIPELINE_DIR = Path(__file__).resolve().parents[1] / "wgs_phase1_pipeline"
sys.path.insert(0, str(PIPELINE_DIR))

from pipeline_utils import is_called_alt_variant, normalize_variant  # noqa: E402


class PipelineUtilsTests(unittest.TestCase):
    def test_normalizes_clinvar_disease_identifiers(self) -> None:
        variant = normalize_variant(
            {
                "CHROM": "7",
                "POS": 44146511,
                "REF": "A",
                "ALT": "G",
                "Genotype": "0/1",
                "CLNDISDB": "MONDO:0015967,OMIM:125851",
            },
            0,
        )
        self.assertEqual(variant["clinvar_disease_ids"], "MONDO:0015967,OMIM:125851")
        self.assertTrue(is_called_alt_variant(variant))

    def test_reference_and_missing_calls_are_not_reportable(self) -> None:
        for genotype in ("0/0", "./.", ".|.", ""):
            variant = normalize_variant({"CHROM": "1", "POS": 1, "REF": "A", "ALT": "G", "Genotype": genotype}, 0)
            self.assertFalse(is_called_alt_variant(variant), genotype)

    def test_multiallelic_alt_call_is_reportable(self) -> None:
        variant = normalize_variant({"CHROM": "1", "POS": 1, "REF": "A", "ALT": "C,G", "Genotype": "0/2"}, 0)
        self.assertTrue(is_called_alt_variant(variant))
        self.assertEqual(variant["alt_dosage"], 1)


if __name__ == "__main__":
    unittest.main()
