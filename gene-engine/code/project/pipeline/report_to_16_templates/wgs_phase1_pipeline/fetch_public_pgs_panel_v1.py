"""Fetch bounded public IGSR regions for one fixed model, not whole chromosomes."""
from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import subprocess
import shutil
import urllib.request

BASE = "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV/"
RELEASES = {
    "2022": {"base": BASE, "version": "20220422_3202_phased_SNV_INDEL_SV",
        "filename": "1kGP_high_coverage_Illumina.chr{chrom}.filtered.SNV_INDEL_SV_phased_panel.vcf.gz",
        "contig_prefix": "chr", "document": "README_1kGP_phased_panel_110722.pdf"},
    "2019": {"base": "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000_genomes_project/release/20190312_biallelic_SNV_and_INDEL/",
        "version": "20190312_biallelic_SNV_and_INDEL",
        "filename": "ALL.chr{chrom}.shapeit2_integrated_snvindels_v2a_27022019.GRCh38.phased.vcf.gz",
        "contig_prefix": "", "document": "20190312_biallelic_SNV_and_INDEL_README.txt"},
    "phase3_2021": {"base": "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/phase3_liftover_nygc_dir/",
        "version": "phase3_crossmap_GRCh38_07302021", "filename": "phase3.chr{chrom}.GRCh38.GT.crossmap.vcf.gz",
        "contig_prefix": "chr", "document": "phase3.crossmap.GRCh38.07302021.README.html"},
}


def official_checksums(manifest):
    """Accept the official two-column MD5 or filename/size/MD5 formats."""
    import re
    checksums = {}
    for line in manifest.decode().splitlines():
        fields = line.split()
        if len(fields) == 3 and fields[1].isdecimal() and re.fullmatch(r"[a-fA-F0-9]{32}", fields[2]):
            filename, _, checksum = fields
        elif len(fields) == 2 and re.fullmatch(r"[a-fA-F0-9]{32}", fields[0]):
            checksum, filename = fields
        elif len(fields) == 2 and re.fullmatch(r"[a-fA-F0-9]{32}", fields[1]):
            filename, checksum = fields
        else:
            continue
        basename = Path(filename.lstrip("*")).name
        if basename in checksums:
            raise ValueError("duplicate_manifest_filename")
        checksums[basename] = checksum.lower()
    if not checksums:
        raise ValueError("empty_official_checksums")
    return checksums


def merged_target_windows(positions, flank=1000):
    """Union windows before indexed reads so nearby targets do not repeat rows."""
    if type(flank) is not int or flank < 0 or not positions or any(type(p) is not int or p < 1 for p in positions):
        raise ValueError("invalid_target_windows")
    result = []
    for p in sorted(set(positions)):
        start, end = max(1, p-flank), p+flank
        if result and start <= result[-1][1]+1:
            result[-1] = (result[-1][0], max(end, result[-1][1]))
        else:
            result.append((start, end))
    return result


def reusable_subsets(previous, spec_digest, config, checksums, regions):
    """Reuse intact public windows only under the same model and release."""
    if (previous.get("model_file_sha256") != spec_digest or
        previous.get("reference_version") != config["version"] or
        previous.get("source_collection_url") != config["base"]):
        raise ValueError("reuse_model_or_release_mismatch")
    result = {}
    for row in previous["subsets"]:
        chrom = row["chromosome"]
        name = config["filename"].format(chrom=chrom)
        if chrom in result or row["regions"] != regions.get(chrom) or row["source_url"] != config["base"]+name:
            raise ValueError("reuse_region_or_source_mismatch")
        subset = Path(row["subset_path"])
        index = subset.parent / (name+".tbi")
        for path, expected in ((subset, row["subset_sha256"]),
                               (Path(str(subset)+".tbi"), row["subset_index_sha256"]),
                               (index, row["source_index_sha256"])):
            if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
                raise ValueError("reuse_file_hash_mismatch")
        if row["source_index_md5_verified"] is not True or hashlib.md5(index.read_bytes()).hexdigest() != checksums.get(index.name):
            raise ValueError("reuse_official_index_checksum_mismatch")
        result[chrom] = row
    return result


def selected_loci(spec, variant_ids=None):
    if variant_ids is None:
        return spec["loci"]
    selection = set(variant_ids)
    model_ids = {row["variant_id"] for row in spec["loci"]}
    if not selection or not selection <= model_ids:
        raise ValueError("probe_variants_not_in_fixed_model")
    return [row for row in spec["loci"] if row["variant_id"] in selection]


def fetch(model, output, transport_base=None, *, release="2022", chromosomes=None, reuse_manifest=None, variant_ids=None):
    if release not in RELEASES:
        raise ValueError("unreviewed_panel_release")
    config = RELEASES[release]
    base = config["base"]
    transport_base = transport_base or base
    spec = json.loads(model.read_text())
    if spec["genome_build"] != "GRCh38":
        raise ValueError("unsupported_model_build")
    output.mkdir(parents=True, exist_ok=False)
    if transport_base != base:
        import re
        if not re.fullmatch(r"http://127\.0\.0\.1:[0-9]+/", transport_base):
            raise ValueError("transport_must_be_public_loopback_relay")
    with urllib.request.urlopen(transport_base, timeout=30) as response:
        listing = response.read().decode()
    # Pin the official manifest, rather than accepting an unchecked index.
    import re
    names = re.findall(r'href="([^"/]+)"', listing)
    manifests = [name for name in names if "md5" in name.lower() or "manifest" in name.lower()]
    if len(manifests) != 1:
        raise ValueError("ambiguous_official_manifest")
    with urllib.request.urlopen(transport_base + manifests[0], timeout=30) as response:
        manifest = response.read()
    (output / "official.manifest.txt").write_bytes(manifest)
    quality_document = output / config["document"]
    with urllib.request.urlopen(transport_base + quality_document.name, timeout=30) as response:
        quality_document.write_bytes(response.read())
    checksums = official_checksums(manifest)
    grouped = {}
    selected = selected_loci(spec, variant_ids)
    for locus in selected:
        chrom, position, _, _ = locus["variant_id"].split(":")
        grouped.setdefault(chrom, []).append(int(position))
    all_chromosomes = {row["variant_id"].split(":")[0] for row in spec["loci"]}
    if chromosomes is not None:
        if not chromosomes or not set(chromosomes) <= set(grouped):
            raise ValueError("requested_chromosomes_not_in_model")
        grouped = {chrom: positions for chrom, positions in grouped.items() if chrom in chromosomes}
    regions_by_chromosome = {chrom: ",".join(f"{config['contig_prefix']}{chrom}:{start}-{end}"
        for start, end in merged_target_windows(positions)) for chrom, positions in grouped.items()}
    model_digest = hashlib.sha256(model.read_bytes()).hexdigest()
    reusable = reusable_subsets(json.loads(reuse_manifest.read_text()), model_digest, config, checksums,
                               regions_by_chromosome) if reuse_manifest else {}

    def chromosome(item):
        chrom, positions = item
        if chrom in reusable:
            print(json.dumps({"chromosome_reused_after_hash_checks": chrom}), flush=True)
            return reusable[chrom]
        name = config["filename"].format(chrom=chrom)
        index = output / (name + ".tbi")
        with urllib.request.urlopen(transport_base + index.name, timeout=45) as response:
            raw = response.read()
        if hashlib.md5(raw).hexdigest() != checksums.get(index.name):
            raise ValueError("official_index_checksum_mismatch")
        index.write_bytes(raw)
        panel_contig = config["contig_prefix"] + chrom
        regions = ",".join(f"{panel_contig}:{start}-{end}" for start, end in merged_target_windows(positions))
        subset = output / f"chr{chrom}.vcf.gz"
        with (output / f"chr{chrom}.fetch.stderr.log").open("w") as log:
            # A fresh bounded read per merged window avoids fragile long-distance
            # HTTP seeks. Source rows are not deduplicated or changed. Filtering
            # by start keeps huge overlapping SVs from repeating across windows.
            parts = []
            for number, (start, end) in enumerate(merged_target_windows(positions)):
                part = output / f"chr{chrom}.window{number}.vcf.gz"
                for attempt in range(3):
                    log.write(f"window={number} attempt={attempt+1}\n")
                    log.flush()
                    try:
                        subprocess.run(["bcftools", "view", "-r", f"{panel_contig}:{start}-{end}",
                            "-i", f"POS>={start} && POS<={end}", "-Oz", "-o", str(part),
                            transport_base + name + "##idx##" + str(index)], check=True, stderr=log, timeout=90)
                        subprocess.run(["bcftools", "index", "-t", "-f", str(part)], check=True, stderr=log, timeout=30)
                        break
                    except (subprocess.CalledProcessError, subprocess.TimeoutExpired):
                        if attempt == 2:
                            raise
                parts.append(part)
            if len(parts) == 1:
                # Copy a single intact generated region; old concat versions can
                # crash on empty/header-only input. No records are rewritten.
                shutil.copyfile(parts[0], subset)
            else:
                subprocess.run(["bcftools", "concat", "-a", "-Oz", "-o", str(subset), *map(str, parts)],
                               check=True, stderr=log, timeout=90)
            subprocess.run(["bcftools", "index", "-t", str(subset)], check=True, stderr=log, timeout=30)
        digest = lambda path: hashlib.sha256(path.read_bytes()).hexdigest()
        result = {"chromosome": chrom, "regions": regions, "source_url": base + name,
                  "source_index_md5_verified": True, "source_index_sha256": digest(index),
                  "subset_path": str(subset), "subset_sha256": digest(subset),
                  "subset_index_sha256": digest(Path(str(subset) + ".tbi")),
                  "subset_bytes": subset.stat().st_size, "whole_source_vcf_checksum_verified": False}
        print(json.dumps({"chromosome_fetched": chrom, "bytes": result["subset_bytes"]}), flush=True)
        return result

    with ThreadPoolExecutor(max_workers=3) as pool:
        subsets = list(pool.map(chromosome, sorted(grouped.items(), key=lambda item: int(item[0]))))
    result = {"schema_version": "bounded-public-panel-fetch-v1", "source_collection_url": base,
              "reference_version": config["version"],
              "official_manifest_sha256": hashlib.sha256(manifest).hexdigest(),
              "release_quality_document_path": str(quality_document),
              "release_quality_document_sha256": hashlib.sha256(quality_document.read_bytes()).hexdigest(),
              "model_file_sha256": model_digest,
              "subsets": subsets, "whole_chromosomes_downloaded": False}
    result["all_model_chromosomes_selected"] = set(grouped) == all_chromosomes
    result["all_model_targets_selected"] = (len(selected) == len(spec["loci"]) and set(grouped) == all_chromosomes)
    result["requested_model_variant_ids"] = sorted(row["variant_id"] for row in selected if row["variant_id"].split(":")[0] in grouped)
    result["window_read_method"] = "merged_disjoint_windows_start_bounded_no_row_deduplication"
    (output / "fetch.manifest.json").write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--model", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--transport-base-url")
    parser.add_argument("--release", choices=sorted(RELEASES), default="2022")
    parser.add_argument("--chromosome", action="append", help="Availability probe only; incomplete models cannot be scored.")
    parser.add_argument("--reuse-fetch-manifest", type=Path, help="Reuse hash-checked windows from this same release and model, without changing them.")
    parser.add_argument("--variant-id", action="append", help="Bounded availability probe of existing fixed model loci; does not change the model.")
    args = parser.parse_args()
    fetch(args.model, args.output_dir.resolve(), args.transport_base_url, release=args.release,
          chromosomes=args.chromosome, reuse_manifest=args.reuse_fetch_manifest, variant_ids=args.variant_id)
