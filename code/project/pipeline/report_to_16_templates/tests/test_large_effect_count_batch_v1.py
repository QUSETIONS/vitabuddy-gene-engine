import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'wgs_phase1_pipeline'))
from run_large_effect_count_batch_v1 import bulk_reference


class BulkReferenceTests(unittest.TestCase):
    def test_complete_unique_regions_and_softmask(self):
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/'regions.txt'
            with patch('run_large_effect_count_batch_v1.subprocess.check_output',return_value='>chr1:2-3\naC\n>chr2:1-1\nG\n') as call:
                result=bulk_reference(['chr2:1-1','chr1:2-3','chr1:2-3'],'ref',path)
            self.assertEqual(result,{'chr1:2-3':'AC','chr2:1-1':'G'})
            self.assertEqual(path.read_text(),'chr1:2-3\nchr2:1-1\n')
            self.assertEqual(call.call_args.args[0],['samtools','faidx','-r',str(path),'ref'])

    def test_missing_duplicate_or_short_reference_fails(self):
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/'regions.txt'
            for text in ('>chr1:2-3\nA\n','>chr1:2-3\nAC\n>chr1:2-3\nAC\n','>chr2:2-3\nAC\n'):
                with patch('run_large_effect_count_batch_v1.subprocess.check_output',return_value=text):
                    with self.assertRaises(ValueError):bulk_reference(['chr1:2-3'],'ref',path)
