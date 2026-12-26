"""Regression checks for the standalone WGS pipeline's VCF FILTER handling."""

from __future__ import annotations

import ast
from pathlib import Path
import unittest


PIPELINE = Path(__file__).resolve().parents[2] / "fq_to_report" / "Gene2Report" / "wgs_pipeline.py"
tree = ast.parse(PIPELINE.read_text(encoding="utf-8"))
function = next(node for node in tree.body if isinstance(node, ast.FunctionDef) and node.name == "original_filter_label")
namespace: dict = {}
exec(compile(ast.Module(body=[function], type_ignores=[]), str(PIPELINE), "exec"), namespace)
original_filter_label = namespace["original_filter_label"]


class FakeVariant:
    def __init__(self, raw_filter: str, parsed_filter: str | None = None):
        self.FILTER = parsed_filter
        self.raw_filter = raw_filter

    def __str__(self) -> str:
        return f"chr1\t100\t.\tA\tG\t50\t{self.raw_filter}\tDP=12\tGT\t0/1\n"


class FilterSemanticsTests(unittest.TestCase):
    def test_unassessed_is_not_pass(self) -> None:
        self.assertEqual(original_filter_label(FakeVariant(".")), ".")

    def test_explicit_pass_is_preserved(self) -> None:
        self.assertEqual(original_filter_label(FakeVariant("PASS")), "PASS")

    def test_named_failure_is_preserved(self) -> None:
        self.assertEqual(original_filter_label(FakeVariant("LowQual", "LowQual")), "LowQual")


if __name__ == "__main__":
    unittest.main()
