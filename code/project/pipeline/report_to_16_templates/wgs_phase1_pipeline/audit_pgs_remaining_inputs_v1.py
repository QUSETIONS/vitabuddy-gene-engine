"""Audit fixed PGS reference context and independently call inputs without score changes.

ALT gap evidence describes reference alignments, not a sample deletion. Native
BCFtools calls are diagnostic: never choose the caller with the highest GQ,
fill absent genotypes, replace the accepted callset or recompute a score here.
"""
from __future__ import annotations

import argparse
import gzip
import json
import math
import os
import re
import subprocess
from collections import Counter
from pathlib import Path

from prepare_research_bam_input_v1 import file_sha256
from run_research_scores_v1 import _atomic_write


def cigar_ops(cigar):
    parts = re.findall(r"([0-9]+)([MIDNSHP=X])", cigar)
    if not parts or "".join(n+op for n, op in parts) != cigar or any(int(n)<1 for n,_ in parts):
        raise ValueError("invalid_ALT_alignment_CIGAR")
    return [(int(n),op) for n,op in parts]


def reference_to_ALT(fields, position, lengths):
    """Map a primary 1-based coordinate to full ALT sequence, or report a gap."""
    if len(fields)<11 or int(fields[1]) & 4:
        raise ValueError("unmapped_or_incomplete_ALT_alignment")
    ops = cigar_ops(fields[5])
    qlen = sum(n for n,op in ops if op in "MIS=XH")
    if lengths.get(fields[0]) != qlen or fields[2] not in lengths:
        raise ValueError("ALT_alignment_reference_name_or_length_mismatch")
    reference, query = int(fields[3]), 0
    end = reference + sum(n for n,op in ops if op in "MDN=X") - 1
    if reference<1 or end>lengths[fields[2]]:
        raise ValueError("ALT_alignment_outside_primary_reference")
    for number, op in ops:
        if op in "M=X":
            if reference <= position < reference+number:
                offset = query+position-reference
                return {"status":"mapped", "ALT_position":qlen-offset if int(fields[1])&16 else offset+1}
            reference += number
            query += number
        elif op in "DN":
            if reference <= position < reference+number:
                return {"status":"primary_position_in_ALT_alignment_gap", "reference_gap_length":number}
            reference += number
        elif op in "ISH":
            query += number
    return {"status":"outside_ALT_alignment"}


def decode_packed_window(handle, offset, size):
    handle.seek(offset//4)
    data = handle.read((offset%4+size+3)//4)
    if len(data)<(offset%4+size+3)//4:
        raise ValueError("BWA_packed_index_truncated")
    return "".join("ACGT"[(data[(offset%4+i)//4]>>((3-(offset%4+i)%4)*2))&3] for i in range(size))


def zero_run_summary(depths, anchor, window_start, window_end):
    if anchor not in depths:
        raise ValueError("depth_output_missing_anchor_do_not_assume_zero")
    left=right=anchor
    zero=depths[anchor]==0
    if zero:
        while left-1 in depths and depths[left-1]==0:left-=1
        while right+1 in depths and depths[right+1]==0:right+=1
    return {"anchor_zero_coverage":zero,"anchor_zero_run_bp":right-left+1 if zero else 0,
            "zero_run_reaches_window_edge":zero and (left==window_start or right==window_end),
            "regional_positions_with_coverage":sum(d>0 for d in depths.values()),
            "maximum_regional_depth":max(depths.values(),default=0)}


def native_record_metadata(fields, target):
    """Keep genotype only in owner-environment memory; never emit it in summary."""
    if len(fields)!=10:
        return None
    chrom, pos, ref, alt = target["variant_id"].split(":")
    if fields[0].removeprefix("chr")!=chrom or fields[1]!=pos or fields[3]!=ref:
        return None
    values = dict(zip(fields[8].split(":"),fields[9].split(":")))
    indices = re.split(r"[/|]",values.get("GT",""))
    alleles = [fields[3], *fields[4].split(",")]
    if len(indices)!=2 or any(not i.isdecimal() or int(i)>=len(alleles) for i in indices):
        return None
    genotype = [alleles[int(i)] for i in indices]
    if any(a in {".","*","<*>"} or not re.fullmatch("[ACGT]+",a) for a in genotype):
        return None
    try:
        depth = int(values.get("DP","."))
        gq = float(values.get("GQ","."))
        complete_quality = depth>=0 and math.isfinite(gq) and 0<=gq<=999
    except ValueError:
        depth,gq,complete_quality = None,None,False
    return {"genotype":genotype, "quality_complete":complete_quality,
            "qc_pass":complete_quality and depth>=10 and gq>=20 and fields[6] in {".","PASS"},
            "outside_model_alleles":any(a not in {ref,alt} for a in genotype)}


def compare_native_calls(previous, native):
    counts = Counter()
    for identifier, call in previous.items():
        row = native.get(identifier)
        counts["baseline_calls"] += 1
        counts["baseline_qualified_calls"] += bool(call["qc_pass"])
        if row is None:
            counts["native_genotype_unavailable"] += 1
            continue
        counts["native_genotype_available"] += 1
        counts["native_quality_complete"] += row["quality_complete"]
        counts["native_QC_pass"] += row["qc_pass"]
        agreement = sorted(call["genotype_alleles"]) == sorted(row["genotype"])
        counts["all_available_genotype_discordant"] += not agreement
        if row["qc_pass"] and call["qc_pass"]:
            counts["both_QC_pass"] += 1
            counts["both_QC_pass_genotype_discordant"] += not agreement
        counts["native_QC_pass_outside_model_alleles"] += row["qc_pass"] and row["outside_model_alleles"]
        counts["native_QC_pass_but_baseline_low_QC"] += row["qc_pass"] and not call["qc_pass"]
    return dict(counts)


def compare_primary_read_payloads(original_sam, repaired_sam):
    """Compare regional primary reads in memory; return no names or sequences.

    Restore original read orientation before comparison. A regional view is
    not an exhaustive FASTQ audit and cannot establish a biological deletion.
    """
    def payloads(sam):
        rows = {}
        for line in sam.splitlines():
            if not line or line.startswith("@"):
                continue
            fields = line.split("\t")
            if len(fields) < 11:
                raise ValueError("incomplete_SAM_record")
            flag = int(fields[1])
            if flag & 0x900:
                continue
            mate = flag & 0xC0
            if not flag & 1 or mate not in {0x40, 0x80}:
                raise ValueError("ambiguous_primary_read_mate")
            sequence, quality = fields[9], fields[10]
            if sequence == "*" or quality == "*" or len(sequence) != len(quality):
                raise ValueError("missing_or_inconsistent_read_payload")
            if not re.fullmatch("[ACGTRYSWKMBDHVNacgtryswkmbdhvn=]+", sequence):
                raise ValueError("invalid_SAM_read_sequence")
            if flag & 16:
                sequence = sequence.translate(str.maketrans(
                    "ACGTRYSWKMBDHVNacgtryswkmbdhvn", "TGCAYRSWMKVHDBNtgcayrswmkvhdbn"))[::-1]
                quality = quality[::-1]
            key = (fields[0], mate)
            if key in rows:
                raise ValueError("duplicate_primary_read_identity")
            rows[key] = (sequence, quality)
        return rows

    before, after = payloads(original_sam), payloads(repaired_sam)
    shared = before.keys() & after.keys()
    return {"original_primary_reads": len(before), "repaired_primary_reads": len(after),
            "shared_read_identities": len(shared),
            "reads_only_in_original": len(before.keys() - after.keys()),
            "reads_only_in_repaired": len(after.keys() - before.keys()),
            "shared_payload_mismatches": sum(before[k] != after[k] for k in shared),
            "scope": "regional_primary_reads_not_exhaustive_FASTQ_audit",
            "read_names_sequences_and_qualities_included": False}


def model_input_compatibility(spec, section, source_method=None):
    """Separate complete research hard calls from reproducing source methods.

    This diagnostic never authorizes scoring or changes the accepted callset.
    Missing source methods remain unknown even when every locus is callable.
    """
    expected = [row["variant_id"] for row in spec["loci"]]
    if not expected:
        raise ValueError("empty_fixed_model_cannot_be_complete")
    calls = section["calls"]
    observed = [row["variant_id"] for row in calls]
    if len(expected) != len(set(expected)) or len(observed) != len(set(observed)):
        raise ValueError("duplicate_model_or_input_locus")
    if not set(observed) <= set(expected):
        raise ValueError("input_contains_locus_outside_fixed_model")
    if (section["genome_build"] != spec["genome_build"] or
            section["reference_sha256"] != spec["source_provenance"]["reference_sha256"]):
        raise ValueError("method_audit_reference_binding_mismatch")
    if any(type(row["qc_pass"]) is not bool for row in calls):
        raise ValueError("method_audit_requires_explicit_boolean_QC")
    pgs = spec["source_provenance"]["source_pgs_id"]
    if source_method is not None and source_method["source_pgs_id"] != pgs:
        raise ValueError("source_method_PGS_binding_mismatch")
    passed = sum(row["qc_pass"] for row in calls)
    full = passed == len(expected)
    source_input = source_method["cohort_input"] if source_method else "not_audited"
    return {"source_pgs_id": pgs, "condition_id": spec["condition_id"],
            "model_loci": len(expected), "qualified_loci": passed,
            "missing_loci": len(expected) - len(calls),
            "called_but_low_QC_loci": len(calls) - passed,
            "current_input": "direct_sequencing_diploid_hard_calls",
            "complete_input_status": "complete_research_input" if full else "incomplete_do_not_score",
            "source_cohort_input": source_input,
            "source_method_status": "different_input_pipeline_requires_method_review"
                if source_input == "array_phased_imputed" else "source_method_not_established",
            "source_score_encoding": source_method.get("score_encoding", "not_audited")
                if source_method else "not_audited",
            "source_method_equivalence_established": False,
            "diagnostic_only_not_scoring_authorization": True,
            "missing_loci_filled": False, "clinical_risk_ready": False}


def run(args):
    os.umask(0o077)
    root = args.output_dir.resolve()
    root.mkdir(mode=0o700,parents=True,exist_ok=False)
    reference = args.reference.resolve()
    lengths = {f[0]:int(f[1]) for f in (l.split("\t") for l in Path(str(reference)+".fai").read_text().splitlines())}
    specs = [json.loads((d/"model.json").read_text()) for d in args.model_dir]
    digest = file_sha256(reference)
    if any(s["genome_build"]!="GRCh38" or s["source_provenance"]["reference_sha256"]!=digest for s in specs):
        raise ValueError("fixed_model_reference_binding_mismatch")
    fai_order = {name:i for i,name in enumerate(lengths)}
    offsets = {}
    annotation = Path(str(reference)+".ann").read_text().splitlines()
    for i in range(1,len(annotation),2):
        name = annotation[i].split()[1]
        offset, size, _ = map(int,annotation[i+1].split())
        if lengths.get(name)!=size:
            raise ValueError("BWA_annotation_FASTA_length_mismatch")
        offsets[name]=offset
    def fetch(chrom, start, end):
        data = subprocess.check_output(["samtools","faidx",str(reference),f"{chrom}:{start}-{end}"],text=True)
        return "".join(data.splitlines()[1:]).upper()
    windows = Counter()
    with Path(str(reference)+".pac").open("rb") as packed:
        for spec in specs:
            for locus in spec["loci"]:
                c,p,_,_ = locus["variant_id"].split(":");c="chr"+c;p=int(p)
                start,end = max(1,p-100),min(lengths[c],p+100)
                sequence = fetch(c,start,end)
                indexed = decode_packed_window(packed,offsets[c]+start-1,len(sequence))
                mismatch = sum(a!=b for a,b in zip(sequence,indexed) if a in "ACGT")
                windows["locus_windows_checked"]+=1
                windows["mismatched_windows"]+=bool(mismatch)
    if windows["mismatched_windows"]:
        raise ValueError("BWA_packed_sequence_FASTA_mismatch")
    raw = args.alt_alignments.read_bytes()
    lines = gzip.decompress(raw).decode().splitlines() if raw.startswith(b"\x1f\x8b") else raw.decode().splitlines()
    placements=[]
    for line in lines:
        if line.startswith("@"):continue
        fields=line.split("\t")
        reference_to_ALT(fields,int(fields[3]),lengths)  # validate even records not overlapping a model locus
        placements.append(fields)
    expected={n for n in lengths if n.endswith("_alt")}
    supplied={f[0] for f in placements}
    if supplied!=expected:
        raise ValueError("ALT_alignment_set_does_not_match_reference_ALT_contigs")
    public=[]
    for spec in specs:
        for locus in spec["loci"]:
            c,p,_,_ = locus["variant_id"].split(":");overlaps=[]
            for fields in placements:
                if fields[2]!="chr"+c:continue
                mapped=reference_to_ALT(fields,int(p),lengths)
                if mapped["status"]!="outside_ALT_alignment":overlaps.append({"ALT":fields[0],**mapped})
            if overlaps:public.append({"condition_id":spec["condition_id"],"variant_id":locus["variant_id"],"ALT_placements":overlaps})
    ref_summary={"schema_version":"PGS-reference-context-audit-v1","reference_sha256":digest,
                 "ALT_alignment_asset_sha256":file_sha256(args.alt_alignments),"ALT_alignment_records":len(placements),
                 "matched_unique_ALT_contigs":len(supplied),"index_FASTA_window_check":dict(windows),
                 "model_locus_ALT_context":public,"scope":"public_reference_context_not_sample_deletion_diagnosis"}
    _atomic_write(root/"reference.context.summary.json",ref_summary)
    if not args.independent_caller:
        print(json.dumps({"reference_audit_passed":True,"reference_windows":dict(windows)}));return
    targets={l["variant_id"]:l for s in specs for l in s["loci"]}
    bed=root/"public.targets.bed"
    ordered=sorted(targets,key=lambda k:(fai_order["chr"+k.split(":")[0]],int(k.split(":")[1])))
    bed.write_text("".join(f"chr{c}\t{int(p)-1}\t{int(p)+len(ref)-1}\n" for c,p,ref,_ in (key.split(":") for key in ordered)))
    summaries=[]
    coverage_rows=[]
    with (root/"commands.stderr.log").open("wb") as log:
        for binding in args.bam:
            alias,separator,path=binding.partition("=")
            if not separator or not re.fullmatch(r"RESEARCH_[A-Za-z0-9_-]+",alias):raise ValueError("invalid_research_binding")
            output=root/alias;output.mkdir(mode=0o700)
            vcf=output/"native.calls.private.vcf"
            mpileup=["bcftools","mpileup","-f",str(reference),"-R",str(bed),"-q","20","-Q","20",
                     "-d","1000000","-a","FORMAT/DP,FORMAT/AD","-Ou",path]
            call=["bcftools","call","-m","-A","-f","GQ,GP","-Ov"]
            with vcf.open("w") as out,subprocess.Popen(mpileup,stdout=subprocess.PIPE,stderr=log) as upstream:
                subprocess.run(call,stdin=upstream.stdout,stdout=out,stderr=log,check=True)
                upstream.stdout.close()
                if upstream.wait():raise ValueError("independent_mpileup_failed")
            native={};seen=Counter()
            for line in vcf.read_text().splitlines():
                if line.startswith("#"):continue
                fields=line.split("\t")
                for key,locus in targets.items():
                    c,p,ref,alt=key.split(":")
                    if fields[0].removeprefix("chr")==c and fields[1]==p:
                        seen[key]+=1
                        row=native_record_metadata(fields,locus)
                        if row is not None:native[key]=row
            for key,count in seen.items():
                if count!=1:native.pop(key,None)
            baseline=json.loads((args.baseline_batch/alias/"sample.calls.json").read_text())
            if baseline["sample_id"]!=alias:raise ValueError("baseline_alias_mismatch")
            for spec in specs:
                key=spec["source_provenance"]["source_pgs_id"].lower()
                previous={row["variant_id"]:row for row in baseline[key]["calls"]}
                summaries.append({"condition_id":spec["condition_id"],"full_model_loci":len(spec["loci"]),
                                  **compare_native_calls(previous,native)})
                for locus in spec["loci"]:
                    identifier=locus["variant_id"]
                    if identifier in previous and previous[identifier]["qc_pass"]:continue
                    chrom,pos,_,_=identifier.split(":");chrom="chr"+chrom;pos=int(pos)
                    start,end=max(1,pos-1000),min(lengths[chrom],pos+1000)
                    command=["samtools","depth","-a","-q","0","-Q","0","-r",f"{chrom}:{start}-{end}",path]
                    data=subprocess.check_output(command,text=True,stderr=log)
                    depths={int(f[1]):int(f[2]) for f in (l.split("\t") for l in data.splitlines())}
                    coverage_rows.append({"condition_id":spec["condition_id"],"variant_id":identifier,
                                          **zero_run_summary(depths,pos,start,end)})
            _atomic_write(output/"provenance.private.json",{"commands":[mpileup,call],"source_bam":path,
                          "native_vcf_sha256":file_sha256(vcf),"reference_sha256":digest,
                          "input_callset_modified":False,"score_recalculated":False})
    summary={"schema_version":"unconstrained-independent-PGS-caller-audit-v1","rows":summaries,
             "native_alleles_not_forced_to_model":True,"baseline_callset_modified":False,"scores_recalculated":False,
             "caller_selected_by_highest_quality":False,"genotypes_included":False,"sample_id_included":False,
             "clinical_validation":False}
    _atomic_write(root/"independent.caller.summary.json",summary)
    _atomic_write(root/"remaining.coverage.summary.json",{
        "schema_version":"remaining-PGS-coverage-geometry-v1","rows":coverage_rows,
        "quality_scope":"BQ0_MQ0_default_samtools_depth_flags_not_genotype_QC",
        "sample_id_included":False,"genotypes_included":False,
        "zero_run_is_not_sample_deletion_diagnosis":True})
    print(json.dumps(summary,sort_keys=True))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ("reference","alt-alignments","output-dir"):
        parser.add_argument("--"+name,type=Path,required=True)
    parser.add_argument("--model-dir",type=Path,action="append",required=True)
    parser.add_argument("--bam",action="append",default=[])
    parser.add_argument("--baseline-batch",type=Path)
    parser.add_argument("--independent-caller",action="store_true")
    args=parser.parse_args()
    if args.independent_caller and (not args.bam or args.baseline_batch is None):
        parser.error("independent caller requires BAMs and baseline batch")
    run(args)


if __name__=="__main__":main()
