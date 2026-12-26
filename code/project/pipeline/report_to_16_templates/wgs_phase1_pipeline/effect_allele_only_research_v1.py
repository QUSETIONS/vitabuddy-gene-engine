"""Full PGS effect-allele counting without inventing optional other_allele.

Restricted to explicit unchanged GRCh38 forward source coordinates and SNVs.
Native multi-allelic GT is counted literally, never coerced to biallelic GT.
Not clinical risk, not a current-disease diagnosis, not dosage imputation.
"""
import argparse
from bisect import bisect_right
from collections import Counter
import csv
from decimal import Decimal, localcontext
import gzip
import hashlib
import io
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
from types import SimpleNamespace

from experimental_weight_grade_v1 import band_exact_score
from score_band_policy_v2 import display_fields
from pgs_exact_arithmetic_v1 import decimal_text
from prepare_generic_research_bam_v2 import merged_calling_regions
from prepare_research_bam_input_v1 import file_sha256
from repair_pgs_alt_alignment_v1 import run as realign
from run_research_scores_v1 import _atomic_write
from run_full_disease_weight_batch_v1 import SOURCE_ALIGNMENT, REFERENCE, DBSNP, FREEBAYES
try:
    from run_full_disease_weight_batch_v1 import verify_reusable_alignment
except ImportError:
    from run_full_disease_weight_batch_v2 import verify_reusable_alignment


def fasta_sequence(text):
    return "".join(text.splitlines()[1:]).upper()


def all_snv_targets(loci):
    """Native genotype hypothesis space, not invented PGS other_alleles.

    The same four literal bases are tested at every SNV, including reference
    homozygotes. No sample calls, frequencies, or desired grades select alleles.
    """
    lines = []
    for locus in sorted(loci, key=lambda l: (int(l["chromosome"]), l["position"])):
        ref = locus["reference_allele"]
        if ref not in {"A", "C", "G", "T"}: raise ValueError("literal_SNV_reference_required")
        alleles = [ref] + [base for base in "ACGT" if base != ref]
        lines.append(f"chr{locus['chromosome']}\t{locus['position']}\t{','.join(alleles)}\n")
    return "".join(lines)


def bcftools_commands(reference, bed, bam, pileup, callset, allele_targets=None):
    commands = [["bcftools", "mpileup", "-f", str(reference), "-R", str(bed), "-q", "20", "-Q", "20", "-d", "1000",
                 "-a", "FORMAT/DP", "-Ob", "-o", str(pileup), str(bam)],
                ["bcftools", "call", "-m", "-A", "-a", "GQ", "--ploidy", "2", "-Ov", "-o", str(callset)]]
    if allele_targets:
        commands[1] += ["-C", "alleles", "-T", str(allele_targets)]
    # Do not insert missed sites or manufacture their quality/likelihood fields.
    commands[1].append(str(pileup))
    return commands


def parse_source(raw, review):
    if hashlib.sha256(raw).hexdigest() != review["source_sha256"]:
        raise ValueError("source_hash_mismatch")
    metadata, lines = {}, []
    for line in gzip.decompress(raw).decode().splitlines():
        if line.startswith("#") and "=" in line:
            key, value = line.lstrip("#").split("=", 1)
            if key in metadata: raise ValueError("duplicate_metadata")
            metadata[key] = value
        elif line and not line.startswith("#"): lines.append(line)
    for key in ("pgs_id", "trait_reported", "weight_type"):
        if metadata.get(key) != review.get(key): raise ValueError("reviewed_source_mismatch")
    if metadata.get("genome_build") != "GRCh38" or metadata.get("HmPOS_build") != "GRCh38" or metadata.get("format_version") != "2.0":
        raise ValueError("requires_original_and_harmonized_GRCh38")
    if metadata["weight_type"] not in {"beta", "log(OR)", "ln(OR)", "log(HR)"}:
        raise ValueError("unsupported_weight_semantics")
    rows = list(csv.DictReader(io.StringIO("\n".join(lines)), delimiter="\t"))
    if len(rows) != review["variants_number"] or len(rows) != int(metadata["variants_number"]):
        raise ValueError("all_source_rows_required")
    seen = set()
    for row in rows:
        if row.get("hm_source") != "Author-reported" or row.get("hm_chr") != row.get("chr_name") or row.get("hm_pos") != row.get("chr_position"):
            raise ValueError("requires_explicit_unchanged_author_coordinates")
        if row.get("hm_match_chr") != "True" or row.get("hm_match_pos") != "True":
            raise ValueError("source_coordinate_verification_missing")
        if row["hm_chr"] not in {str(i) for i in range(1, 23)} or not row["hm_pos"].isdecimal() or int(row["hm_pos"]) < 1:
            raise ValueError("unsupported_coordinate_or_ploidy")
        if not re.fullmatch("[ACGT]", row["effect_allele"]): raise ValueError("requires_literal_SNV_EA")
        if any(row.get(k, "").lower() not in {"", "0", "false"} for k in ("is_haplotype", "is_diplotype", "is_interaction", "is_dominant", "is_recessive")):
            raise ValueError("nonadditive_model_not_supported")
        if any(row.get(k) for k in ("inclusion_criteria", "dosage_0_weight", "dosage_1_weight", "dosage_2_weight")):
            raise ValueError("conditional_model_not_supported")
        weight = Decimal(row["effect_weight"])
        if not weight.is_finite() or abs(weight) > 100: raise ValueError("invalid_weight")
        key = (row["hm_chr"], int(row["hm_pos"]))
        if key in seen: raise ValueError("duplicate_source_locus")
        seen.add(key)
    return metadata, rows


def evaluate_native_record(fields, locus):
    if len(fields) != 10 or fields[0] != "chr" + locus["chromosome"] or int(fields[1]) != locus["position"]:
        return None, "missing_or_wrong_locus_record"
    ref, alts = fields[3].upper(), [] if fields[4] == "." else fields[4].upper().split(",")
    if ref != locus["reference_allele"] or not all(re.fullmatch("[ACGT]", a) for a in [ref] + alts) or len(set([ref] + alts)) != 1 + len(alts):
        return None, "non_SNV_or_ambiguous_native_alleles"
    if fields[6] not in {".", "PASS"}: return None, "native_filter_failed"
    formats, values = fields[8].split(":"), fields[9].split(":")
    if len(formats) != len(values) or len(set(formats)) != len(formats): return None, "invalid_native_format"
    cell = dict(zip(formats, values)); gt = re.split(r"[/|]", cell.get("GT", ""))
    if len(gt) != 2 or not all(g.isdecimal() and int(g) < 1 + len(alts) for g in gt): return None, "missing_or_non_diploid_GT"
    try: dp, gq = int(cell.get("DP", ".")), float(cell.get("GQ", "."))
    except ValueError: return None, "missing_DP_GQ"
    if not math.isfinite(gq) or not 0 <= gq <= 999 or dp < 0: return None, "invalid_DP_GQ"
    alleles = [ref] + alts
    qualified = dp >= 10 and gq >= 20
    return {"chromosome": locus["chromosome"], "position": locus["position"],
            "genotype_alleles": [alleles[int(g)] for g in gt], "depth": dp, "gq": gq,
            "qc_pass": qualified, "raw_filter": fields[6]}, None if qualified else "depth_or_gq_below_threshold"


def evaluate_native_substitution(fields, locus, reference_sequence):
    """Read a source SNV inside an ungapped, exact-reference substitution.

    Native diploid allele strings already specify each base of the haplotype.
    Reading a base is not indel normalization, dosage imputation, or a new call.
    Keep the original haplotype FORMAT/GQ and DP; never infer missing quality.
    """
    if len(fields) != 10 or fields[0] != "chr" + locus["chromosome"]:
        return None, "missing_or_wrong_locus_record"
    ref = fields[3].upper()
    alts = [] if fields[4] == "." else fields[4].upper().split(",")
    offset = locus["position"] - int(fields[1])
    if (reference_sequence != ref or not 0 <= offset < len(ref)
            or not all(re.fullmatch("[ACGT]+", a) and len(a) == len(ref) for a in [ref] + alts)
            or len(set([ref] + alts)) != len(alts) + 1 or ref[offset] != locus["reference_allele"]):
        return None, "non_substitution_or_unverified_reference_span"
    projected = fields.copy()
    projected[1], projected[3] = str(locus["position"]), ref[offset]
    # evaluate_native_record checks uniqueness of literal alleles. Distinct
    # native haplotypes may legitimately share the same base at this position,
    # so map their original GT indices to a unique per-base allele table.
    bases = [ref[offset]]
    for allele in alts:
        if allele[offset] not in bases: bases.append(allele[offset])
    formats, values = fields[8].split(":"), fields[9].split(":")
    if len(formats) != len(values) or len(set(formats)) != len(formats):
        return None, "invalid_native_format"
    cell = dict(zip(formats, values)); gt = re.split(r"[/|]", cell.get("GT", ""))
    if len(gt) != 2 or not all(g.isdecimal() and int(g) < len(alts) + 1 for g in gt):
        return None, "missing_or_non_diploid_GT"
    native_alleles = [ref] + alts
    projected[4] = ",".join(bases[1:]) or "."
    values[formats.index("GT")] = "/".join(str(bases.index(native_alleles[int(g)][offset])) for g in gt)
    projected[9] = ":".join(values)
    call, reason = evaluate_native_record(projected, locus)
    if call:
        call["quality_scope"] = "native_ungapped_haplotype_FORMAT_GQ"
        call["native_reference_span_length"] = len(ref)
    return call, reason


def covering_record_index(records):
    """Index intervals without selecting/deduplicating overlapping records."""
    groups = {}
    for f in records: groups.setdefault(f[0], []).append(f)
    index = {}
    for chrom, rows in groups.items():
        rows.sort(key=lambda f: int(f[1]))
        starts, maximum_ends, maximum = [], [], 0
        for f in rows:
            starts.append(int(f[1])); maximum = max(maximum, int(f[1]) + len(f[3]))
            maximum_ends.append(maximum)
        index[chrom] = rows, starts, maximum_ends
    return index


def covering_records(index, chrom, position):
    rows, starts, ends = index.get(chrom, ([], [], []))
    right = bisect_right(starts, position)
    left = bisect_right(ends, position, 0, right)
    return [f for f in rows[left:right] if position < int(f[1]) + len(f[3])]


def evaluate_callset(records, loci, reference, reference_fetch=None):
    """One covering record per locus, exact REF span, no genotype selection."""
    calls, failures = [], Counter()
    index = covering_record_index(records)
    for locus in loci:
        matches = covering_records(index, "chr" + locus["chromosome"], locus["position"])
        if len(matches) != 1:
            failures["missing_or_duplicate_native_record"] += 1
            continue
        f = matches[0]
        if int(f[1]) == locus["position"] and len(f[3]) == 1:
            call, reason = evaluate_native_record(f, locus)
        else:
            if reference_fetch:
                sequence = reference_fetch(f[0], int(f[1]), len(f[3]))
            else:
                sequence = fasta_sequence(subprocess.check_output(["samtools", "faidx", str(reference),
                              f"{f[0]}:{f[1]}-{int(f[1]) + len(f[3]) - 1}"], text=True))
            call, reason = evaluate_native_substitution(f, locus, sequence)
        if call: calls.append(call)
        if reason: failures[reason] += 1
    return calls, dict(failures)


def score_complete(loci, calls):
    by_key = {(c["chromosome"], c["position"]): c for c in calls}
    if len(by_key) != len(calls): raise ValueError("duplicate_derived_calls")
    expected = {(l["chromosome"], l["position"]) for l in loci}
    if len(expected) != len(loci): raise ValueError("duplicate_model_loci")
    if set(by_key) != expected or not all(c["qc_pass"] is True for c in calls): return None
    if any(len(c.get("genotype_alleles", [])) != 2 or not all(re.fullmatch("[ACGT]", a) for a in c["genotype_alleles"])
           or type(c.get("depth")) is not int or c["depth"] < 10
           or isinstance(c.get("gq"), bool) or not isinstance(c.get("gq"), (int, float))
           or not math.isfinite(c["gq"]) or not 20 <= c["gq"] <= 999 for c in calls):
        raise ValueError("qualified_native_call_contract_invalid")
    with localcontext() as ctx:
        ctx.prec = 400
        total = sum((Decimal(l["weight_text"]) * by_key[(l["chromosome"], l["position"])]["genotype_alleles"].count(l["effect_allele"]) for l in loci), Decimal(0))
        lower = sum((2 * min(Decimal(l["weight_text"]), Decimal(0)) for l in loci), Decimal(0))
        upper = sum((2 * max(Decimal(l["weight_text"]), Decimal(0)) for l in loci), Decimal(0))
        # Independent per-call traversal, not the model-order calculation above.
        weights = {(l["chromosome"], l["position"]): l for l in loci}
        independent = sum((Decimal(weights[(c["chromosome"], c["position"])]["weight_text"]) * sum(a == weights[(c["chromosome"], c["position"])]["effect_allele"] for a in c["genotype_alleles"]) for c in calls), Decimal(0))
        if total != independent: raise ValueError("independent_arithmetic_failed")
    if upper == lower: return None
    band, index = band_exact_score(decimal_text(total), lower, upper)
    return {**display_fields(band), "raw_score_exact_decimal": decimal_text(total), "experimental_weight_grade": band,
            "algebraic_interval_index": index, "independent_exact_sum_checked": True}


def prepare_assets(workspace, output):
    if output.exists(): raise ValueError("output_must_be_new")
    reviews, paths = [], []
    for condition in ("epilepsy", "liver_cancer"):
        item = json.loads((workspace / "deliverables/疾病全量材料核查_第五批_20261005/health_items" / (condition + ".json")).read_text())
        metadata = item["audit"]["metadata"]
        review = {"condition_id": condition, "pgs_id": item["score_id"], "source_sha256": item["sha256"],
                  "variants_number": int(metadata["variants_number"]), "trait_reported": metadata["trait_reported"],
                  "weight_type": metadata["weight_type"], "commercial_license_cleared": False,
                  "scope_note": item.get("scope_note", ""), "catalog_url": item["source_url"]}
        path = Path(item["source_path"]); parse_source(path.read_bytes(), review)
        reviews.append(review); paths.append(path)
    output.mkdir(mode=0o700, parents=True)
    for path, review in zip(paths, reviews): shutil.copyfile(path, output / (review["pgs_id"] + ".txt.gz"))
    _atomic_write(output / "reviews.json", {"models": reviews, "adapter_scope": "original_GRCh38_EA_only_no_other_allele_invention"})


def run(assets, output, threads, reuse_alignment=None, caller="freebayes"):
    os.umask(0o077); output.mkdir(mode=0o700, parents=True, exist_ok=False)
    def progress(stage, **values):
        data = {"stage": stage, **values}; _atomic_write(output / "progress.json", data); print(json.dumps(data), flush=True)
    reviews = json.loads((assets / "reviews.json").read_text())["models"]
    ref_hash = file_sha256(REFERENCE)
    contigs = {str(int(line.split("\t")[0].split(".")[0].split("_")[1])): line.split("\t")[0]
               for line in subprocess.check_output(["bcftools", "index", "-s", str(DBSNP)], text=True).splitlines() if line.startswith("NC_0000")}
    models = []
    for review in reviews:
        metadata, source_rows = parse_source((assets / (review["pgs_id"] + ".txt.gz")).read_bytes(), review)
        loci = []
        for row in source_rows:
            chrom, pos = row["hm_chr"], int(row["hm_pos"])
            ref = fasta_sequence(subprocess.check_output(["samtools", "faidx", str(REFERENCE), f"chr{chrom}:{pos}-{pos}"], text=True))
            records = subprocess.check_output(["bcftools", "view", "-H", "-r", f"{contigs[chrom]}:{pos}-{pos}", str(DBSNP)], text=True)
            alternatives = set()
            for line in records.splitlines():
                f = line.split("\t")
                if int(f[1]) == pos and f[3] == ref:
                    alternatives.update(a for a in f[4].split(",") if re.fullmatch("[ACGT]", a) and a != ref)
            if not re.fullmatch("[ACGT]", ref):
                raise ValueError("ambiguous_actual_reference_base")
            # A PGS may specify an author-reported coordinate without an rsID
            # or OA. dbSNP presence is not part of that score's identity. The
            # exact pinned GRCh38 source establishes EA; actual FASTA binds REF.
            # Add the specified EA as a calling candidate, never as a genotype.
            dbsnp_verified_EA = row["effect_allele"] in alternatives | {ref}
            if row["effect_allele"] != ref: alternatives.add(row["effect_allele"])
            loci.append({"chromosome": chrom, "position": pos, "reference_allele": ref,
                         "known_SNV_alternatives": sorted(alternatives), "effect_allele": row["effect_allele"],
                         "weight_text": row["effect_weight"], "dbsnp_EA_supported": dbsnp_verified_EA,
                         "EA_identity_source": "hash_pinned_explicit_author_GRCh38_coordinate_and_EA"})
        model = {"schema_version": "effect-allele-count-research-model-v1", "genome_build": "GRCh38",
                 "condition_id": review["condition_id"], "pgs_id": review["pgs_id"], "metadata": metadata,
                 "source_provenance": {"source_score_sha256": review["source_sha256"], "reference_sha256": ref_hash,
                                       "dbsnp_index_sha256": file_sha256(Path(str(DBSNP) + ".tbi")),
                                       "weights_changed": False, "other_alleles_invented": False}, "loci": loci}
        path = output / (review["pgs_id"] + ".model.public.json"); _atomic_write(path, model); models.append((path, model))
    source = json.loads((SOURCE_ALIGNMENT / "alignment.provenance.private.json").read_text()); original = Path(source["source_bam"])
    if original.stat().st_size != source["source_bam_size"] or original.stat().st_mtime_ns != source["source_bam_mtime_ns"]: raise ValueError("source_BAM_changed")
    progress("models_verified_preparing_original_BAM", models=len(models), loci=sum(len(m["loci"]) for _, m in models))
    if reuse_alignment:
        audit = verify_reusable_alignment(reuse_alignment, {m["pgs_id"]: p for p, m in models}, original, REFERENCE)
        (output / "alignment").symlink_to(reuse_alignment.resolve(), target_is_directory=True)
        _atomic_write(output / "alignment.reuse.audit.json", audit)
    else:
        realign(SimpleNamespace(bam=original, reference=REFERENCE, model=[p for p, _ in models], output_dir=output / "alignment", threads=threads))
    rows = []
    for path, model in models:
        pgs = model["pgs_id"]; root = output / "inputs" / pgs; root.mkdir(mode=0o700, parents=True)
        progress("native_calling", pgs_id=pgs)
        target_map = {(l["chromosome"], l["position"]): {"reference": l["reference_allele"]} for l in model["loci"]}
        bed = root / "targets.bed"; bed.write_text("".join(f"chr{c}\t{s}\t{e}\n" for c, s, e in merged_calling_regions(target_map)))
        vcf = root / "public.targets.vcf"
        headers = ["##fileformat=VCFv4.2"] + [f"##contig=<ID={l.split(chr(9))[0]},length={l.split(chr(9))[1]}>" for l in Path(str(REFERENCE)+".fai").read_text().splitlines()]
        vcf.write_text("\n".join(headers + ["#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"]) + "\n" + "".join(f"chr{l['chromosome']}\t{l['position']}\t.\t{l['reference_allele']}\t{','.join(l['known_SNV_alternatives'])}\t.\t.\t.\n" for l in sorted(model["loci"], key=lambda l: (int(l["chromosome"]), l["position"])) if l["known_SNV_alternatives"]))
        with Path(str(vcf)+".gz").open("wb") as out: subprocess.run(["bgzip", "-c", str(vcf)], stdout=out, check=True)
        subprocess.run(["tabix", "-p", "vcf", str(vcf)+".gz"], check=True)
        callset = root / "calls.private.vcf"
        command = [str(FREEBAYES), "-f", str(REFERENCE), "-t", str(bed), "-@", str(vcf)+".gz",
                   "--genotype-qualities", "--report-monomorphic", "--haplotype-length", "0",
                   "--min-mapping-quality", "20", "--min-base-quality", "20", "--ploidy", "2", str(output / "alignment/targeted.altaware.bam")]
        if caller == "freebayes-native":
            # Independent native calling, without supplied candidate variants.
            # Still require actual GT/DP/GQ and retain all source model loci.
            index = command.index("-@")
            del command[index:index + 2]
        if caller in {"bcftools", "bcftools-all-snv"}:
            pileup = root / "native.pileup.private.bcf"
            allele_targets = None
            if caller == "bcftools-all-snv":
                targets = root / "all_snv_hypotheses.public.tsv"
                targets.write_text(all_snv_targets(model["loci"]))
                allele_targets = Path(str(targets) + ".gz")
                with allele_targets.open("wb") as out:
                    subprocess.run(["bgzip", "-c", str(targets)], stdout=out, check=True)
                subprocess.run(["tabix", "-s", "1", "-b", "2", "-e", "2", str(allele_targets)], check=True)
            commands = bcftools_commands(REFERENCE, bed, output / "alignment/targeted.altaware.bam", pileup, callset, allele_targets)
            with (root / "stderr.private.log").open("wb") as log:
                for item in commands: subprocess.run(item, stdout=log, stderr=log, check=True)
            command = commands
        else:
            with callset.open("w") as out, (root / "stderr.private.log").open("wb") as log:
                subprocess.run(command, stdout=out, stderr=log, check=True)
        records = []
        for line in callset.read_text().splitlines():
            if line.startswith("#"): continue
            records.append(line.split("\t"))
        calls, failures = evaluate_callset(records, model["loci"], REFERENCE)
        result = score_complete(model["loci"], calls)
        _atomic_write(root / "calls.private.json", {"calls": calls, "raw_result": result})
        _atomic_write(root / "provenance.private.json", {"model_sha256": file_sha256(path), "callset_sha256": file_sha256(callset),
                      "calls_file_sha256": file_sha256(root / "calls.private.json"), "source_score_sha256": model["source_provenance"]["source_score_sha256"],
                      "reference_sha256": ref_hash, "caller": caller,
                      "caller_sha256": file_sha256(Path(shutil.which("bcftools"))) if caller.startswith("bcftools") else file_sha256(FREEBAYES), "command": command,
                      "target_BAM_sha256": json.loads((output / "alignment/alignment.provenance.private.json").read_text())["output_BAM_sha256"]})
        public = {"condition_id": model["condition_id"], "pgs_id": pgs, "published_endpoint": model["metadata"]["trait_reported"],
                  "model_locus_count": len(model["loci"]), "input_call_count": len(calls), "qc_pass_call_count": sum(c["qc_pass"] for c in calls),
                  "call_failure_reason_counts": failures, "model_file_sha256": file_sha256(path),
                  "adapter": "literal_native_effect_allele_count_no_OA_imputation", "caller": caller, "clinical_risk_fields_null": True,
                  "experimental_weight_grade": None, "status": "not_computed"}
        if result: public.update({k: v for k, v in result.items() if k != "raw_score_exact_decimal"}, status="experimental_weight_band_computed")
        rows.append(public); _atomic_write(output / "results.deidentified.json", {"results": rows, "genotypes_exported": False,
                  "raw_scores_exported": False, "user_delivery_enabled": False, "production_changed": False})
    progress("completed", computed=sum(r["experimental_weight_grade"] is not None for r in rows))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--assets", type=Path); p.add_argument("--output", type=Path, required=True)
    p.add_argument("--prepare-workspace", type=Path)
    p.add_argument("--reuse-verified-alignment", type=Path)
    p.add_argument("--caller", choices=("freebayes", "freebayes-native", "bcftools", "bcftools-all-snv"), default="freebayes")
    p.add_argument("--threads", type=int, default=32); a = p.parse_args()
    if not 1 <= a.threads <= 32: raise ValueError("bounded_threads_required")
    if a.prepare_workspace:
        if a.assets: raise ValueError("prepare_and_run_are_separate")
        prepare_assets(a.prepare_workspace, a.output)
    else:
        if not a.assets: raise ValueError("assets_required_for_run")
        run(a.assets, a.output, a.threads, a.reuse_verified_alignment, a.caller)
