"""Offline regression checks. No account, clinical records, or writes."""
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "pipelines/genomics/backend-ingest"))
import add_sparse_marker_summary as marker
import ingest_wgs_to_bio_report as ingest

class Links(unittest.TestCase):
    def setUp(self):
        self.row = {"染色体_GRCh38":"1", "位置_1起始":"101", "本次基因型":"A/G",
                    "计分等位基因":"G", "本次深度DP":"25", "本次基因型质量GQ":"40",
                    "本次指定等位基因份数":"1", "样本代号":"demo", "本次状态":"合格"}

    def test_qualified(self):
        self.assertEqual(marker.counts_at_qualified_sites([self.row], "demo"), (1,1))

    def test_ambiguous(self):
        self.assertIsNone(marker.counts_at_qualified_sites([self.row, self.row], "demo"))
        self.assertIsNone(marker.counts_at_qualified_sites([self.row], "other"))

    def test_display_source(self):
        scope, fill = ingest._frontend_tables()
        self.assertTrue(scope)
        self.assertTrue(fill)

if __name__ == "__main__":
    unittest.main()
