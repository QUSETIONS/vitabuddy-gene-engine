import hashlib
import io
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch
import urllib.error
import zipfile

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"wgs_phase1_pipeline"))
from collect_gap_sources_batch_v1 import get_bytes, match_scores, normalize, snapshot
from collect_open_gap_repository_assets_v1 import zip_inventory


class PublicGapBatchTests(unittest.TestCase):
    def score(self,trait):
        return {"Polygenic Score (PGS) ID":"PGS999999","Reported Trait":trait,
            "Mapped Trait(s) (EFO label)":trait,"Number of Variants":"2","Type of Variant Weight":"beta",
            "Publication (doi)":"synthetic","Release Date":"2026-10-05","License/Terms of Use":"synthetic",
            "Ancestry Distribution (%) - PGS Evaluation":"Not Reported"}

    def response(self,content,declared=None):
        class Response(io.BytesIO):
            headers={"Content-Length":str(declared if declared is not None else len(content))}
            def geturl(self):return "https://example.org/public"
            def read(self,size=-1):return super().read(min(size,2))
        return Response(content)

    def test_exact_label_not_incidental_disease_word(self):
        self.assertEqual(match_scores(["gallbladder cancer"],[self.score("Cholesterolosis of gallbladder")]),[])
        self.assertEqual(match_scores(["restless legs syndrome"],[self.score("Body mass index")]),[])

    def test_discovery_is_not_model_or_license_admission(self):
        match=match_scores(["Parkinson's disease"],[self.score("Parkinson’s disease")])[0]
        for key in ("rule_registered","coordinate_verified","endpoint_reviewed","commercial_license_cleared"):
            self.assertFalse(match[key])

    def test_empty_template_identity_has_no_spurious_match(self):
        self.assertEqual(normalize(None),"")
        self.assertEqual(match_scores([None,""] ,[self.score("Height")]),[])

    def test_chunked_reads_are_complete_and_hash_pinned(self):
        with patch("urllib.request.urlopen",return_value=self.response(b"abcdef")):
            content,rec=get_bytes("https://example.org/public",10)
        self.assertEqual(content,b"abcdef")
        self.assertEqual(rec["sha256"],hashlib.sha256(content).hexdigest())

    def test_declared_size_and_actual_size_are_bounded(self):
        with patch("urllib.request.urlopen",return_value=self.response(b"abcdef",99)):
            with self.assertRaisesRegex(ValueError,"download_budget"):get_bytes("https://example.org/public",10)
        with patch("urllib.request.urlopen",return_value=self.response(b"abcd",6)):
            with self.assertRaisesRegex(ValueError,"incomplete_source"):get_bytes("https://example.org/public",10)

    def test_retry_after_respected_and_forbidden_not_retried(self):
        error=urllib.error.HTTPError("https://example.org/public",429,"rate limit",{"Retry-After":"2"},None)
        with patch("urllib.request.urlopen",side_effect=[error,self.response(b"OK")]),patch("time.sleep") as sleep:
            self.assertEqual(get_bytes("https://example.org/public")[0],b"OK")
            sleep.assert_called_once_with(2)
        error=urllib.error.HTTPError("https://example.org/public",403,"forbidden",{},None)
        with patch("urllib.request.urlopen",side_effect=error) as fetch:
            with self.assertRaises(urllib.error.HTTPError):get_bytes("https://example.org/public")
            self.assertEqual(fetch.call_count,1)

    def test_long_retry_after_is_not_overridden(self):
        error=urllib.error.HTTPError("https://example.org/public",429,"rate limit",{"Retry-After":"600"},None)
        with patch("urllib.request.urlopen",side_effect=error),patch("time.sleep") as sleep:
            with self.assertRaises(urllib.error.HTTPError):get_bytes("https://example.org/public")
            sleep.assert_not_called()

    def test_cached_changed_source_rejected(self):
        with tempfile.TemporaryDirectory() as temporary:
            root=Path(temporary)
            with patch("urllib.request.urlopen",return_value=self.response(b"OK")):
                path,_=snapshot(root,"public.txt","https://example.org/public")
            path.write_bytes(b"changed")
            with self.assertRaisesRegex(ValueError,"identity_changed"):
                snapshot(root,"public.txt","https://example.org/public")

    def test_author_archive_is_inspected_but_not_executed_or_extracted(self):
        with tempfile.TemporaryDirectory() as temporary:
            path=Path(temporary)/"public.zip"
            with zipfile.ZipFile(path,"w") as archive:archive.writestr("model.R","stop('never execute')")
            self.assertEqual(zip_inventory(path)[0]["name"],"model.R")
            self.assertFalse((path.parent/"model.R").exists())


if __name__=="__main__":unittest.main()
