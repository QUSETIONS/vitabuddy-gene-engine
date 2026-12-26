import hashlib
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'wgs_phase1_pipeline'))
from finalize_gap_collection_v1 import verify,finalize


class GapCollectionFinalizationTests(unittest.TestCase):
    def test_changed_public_bytes_are_rejected_before_aggregation(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);(root/'source.txt').write_text('changed')
            (root/'source.txt.receipt.json').write_text(json.dumps({'bytes':3,'sha256':hashlib.sha256(b'old').hexdigest()}))
            with self.assertRaisesRegex(ValueError,'source_receipt_mismatch'):verify(root)

    def test_discovery_scope_cannot_be_partial(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);inventory=root/'inventory.json'
            inventory.write_text(json.dumps({'items':[{'item_id':'missing'}]}))
            for filename in ('健康病种批量候选.json','药物多来源批量检索.json','遗传病PanelApp批量检索.json','其他特征PGS批量检索.json'):
                (root/filename).write_text(json.dumps({'items':[]}))
            with patch('finalize_gap_collection_v1.verify',return_value={}):
                with self.assertRaisesRegex(ValueError,'complete_unique_1177'):finalize(root,inventory)

    def test_same_item_cannot_be_counted_in_two_source_domains(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);inventory=root/'inventory.json';inventory.write_text('{}')
            for filename in ('健康病种批量候选.json','药物多来源批量检索.json'):
                (root/filename).write_text(json.dumps({'items':[{'item_id':'duplicate'}]}))
            with patch('finalize_gap_collection_v1.verify',return_value={}):
                with self.assertRaisesRegex(ValueError,'duplicate_discovery_item_identity'):finalize(root,inventory)


if __name__=='__main__':unittest.main()
