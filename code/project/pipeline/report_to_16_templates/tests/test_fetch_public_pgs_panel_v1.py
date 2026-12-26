import sys
from pathlib import Path
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "wgs_phase1_pipeline"))
from fetch_public_pgs_panel_v1 import merged_target_windows, official_checksums, RELEASES, reusable_subsets, selected_loci
from public_igsr_range_relay_v1 import allowed_path


def test_nearby_windows_are_unioned_before_query():
    assert merged_target_windows([10000, 10139]) == [(9000, 11139)]


def test_sort_duplicates_and_non_overlaps():
    assert merged_target_windows([10000, 20000, 10000, 5]) == [(1, 1005), (9000, 11000), (19000, 21000)]


def test_adjacent_windows_and_zero_flank():
    assert merged_target_windows([100, 101], flank=0) == [(100, 101)]
    assert merged_target_windows([100, 102], flank=0) == [(100, 100), (102, 102)]


def test_invalid_windows_rejected():
    for positions, flank in (([], 1000), ([0], 1000), ([True], 1000), ([1.5], 1000), ([1], -1)):
        with pytest.raises(ValueError):
            merged_target_windows(positions, flank)


def test_official_manifest_formats():
    digest = "a"*32
    assert official_checksums(f"{digest} *a.tbi\n".encode()) == {"a.tbi": digest}
    assert official_checksums(f"a.tbi {digest}\n".encode()) == {"a.tbi": digest}
    assert official_checksums(f"./a.tbi 85199 {digest}\n".encode()) == {"a.tbi": digest}
    with pytest.raises(ValueError):
        official_checksums(f"a.tbi {digest}\n./a.tbi {digest}\n".encode())
    with pytest.raises(ValueError):
        official_checksums(b"not a checksum")


def test_relay_release_isolation():
    for release, config in RELEASES.items():
        filename = config["filename"].format(chrom=14)
        assert allowed_path("/"+filename, release) == filename
        assert allowed_path("/"+config["document"], release) == config["document"]
        other = "2019" if release == "2022" else "2022"
        with pytest.raises(ValueError):
            allowed_path("/"+filename, other)


def test_reuse_requires_same_model_release_region_and_intact_files(tmp_path):
    import copy
    import hashlib
    config = RELEASES["2019"]
    name = config["filename"].format(chrom="14")
    subset = tmp_path / "chr14.vcf.gz"
    subset.write_bytes(b"public fixture subset")
    Path(str(subset)+".tbi").write_bytes(b"fixture subset index")
    index = tmp_path / (name+".tbi")
    index.write_bytes(b"fixture source index")
    digest = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
    row = {"chromosome": "14", "regions": "14:10-20", "source_url": config["base"]+name,
        "subset_path": str(subset), "subset_sha256": digest(subset), "subset_index_sha256": digest(Path(str(subset)+".tbi")),
        "source_index_sha256": digest(index), "source_index_md5_verified": True}
    old = {"model_file_sha256": "a"*64, "reference_version": config["version"],
           "source_collection_url": config["base"], "subsets": [row]}
    checksums = {index.name: hashlib.md5(index.read_bytes()).hexdigest()}
    assert reusable_subsets(old, "a"*64, config, checksums, {"14": "14:10-20"}) == {"14": row}
    for field in ("model_file_sha256", "reference_version", "source_collection_url"):
        changed = copy.deepcopy(old)
        changed[field] = "wrong"
        with pytest.raises(ValueError):
            reusable_subsets(changed, "a"*64, config, checksums, {"14": "14:10-20"})
    with pytest.raises(ValueError):
        reusable_subsets(old, "a"*64, config, checksums, {"14": "14:11-20"})
    with pytest.raises(ValueError):
        reusable_subsets(old, "a"*64, config, {index.name: "0"*32}, {"14": "14:10-20"})
    subset.write_bytes(b"changed")
    with pytest.raises(ValueError):
        reusable_subsets(old, "a"*64, config, checksums, {"14": "14:10-20"})


def test_variant_probe_cannot_change_or_invent_model_loci():
    spec = {"loci": [{"variant_id": "1:10:A:G", "weight": 0.1}, {"variant_id": "2:20:C:T", "weight": -0.2}]}
    assert selected_loci(spec) == spec["loci"]
    assert selected_loci(spec, ["2:20:C:T"]) == [spec["loci"][1]]
    assert len(spec["loci"]) == 2 and spec["loci"][1]["weight"] == -0.2
    for values in ([], ["1:11:A:G"], ["1:10:A:G", "1:11:A:G"]):
        with pytest.raises(ValueError):
            selected_loci(spec, values)


def test_original_build_probe_is_not_a_scoring_release():
    from public_igsr_range_relay_v1 import RELAY_RELEASES
    name = "phase3_GRCh37_probe"
    assert name not in RELEASES
    assert allowed_path("/"+RELAY_RELEASES[name]["filename"].format(chrom=6), name)
    for chrom in (1, 14, 22):
        with pytest.raises(ValueError):
            allowed_path("/"+RELAY_RELEASES[name]["filename"].format(chrom=chrom), name)
    with pytest.raises(ValueError):
        allowed_path("/phase3.chr6.GRCh38.GT.crossmap.vcf.gz", name)


def test_additional_AD_probe_does_not_admit_new_reference_release():
    from public_igsr_range_relay_v1 import RELAY_RELEASES
    name = "highcoverage_2020_probe"
    assert name not in RELEASES
    assert allowed_path("/"+RELAY_RELEASES[name]["filename"].format(chrom=14)+".tbi", name)
    with pytest.raises(ValueError):
        allowed_path("/"+RELAY_RELEASES[name]["filename"].format(chrom=6), name)
