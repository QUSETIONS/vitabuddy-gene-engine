"""Trace novel paired candidates to original BAM, then align diagnostically.

Requires a complete FASTQ search. Reject missing/altered source read payloads,
hard clips and excluded source flags. Never merge into an admitted callset.
"""
from __future__ import annotations
import argparse
import gzip
import json
import os
import re
import subprocess
from collections import Counter
from pathlib import Path
from audit_pgs_remaining_inputs_v1 import compare_primary_read_payloads
from diagnose_pgs_input_v1 import anchor_observation, summarize_observations
from run_research_scores_v1 import _atomic_write
from prepare_research_bam_input_v1 import file_sha256
from prepare_generic_research_bam_v2 import check_ALT_annotation
from repair_pgs_alt_alignment_v1 import read_fai


def fastq_as_sam(one, two):
    """Owner-memory synthetic unmapped SAM used only for payload comparison."""
    names, rows = set(), []
    with gzip.open(one,"rt") as a, gzip.open(two,"rt") as b:
        while True:
            left, right = [a.readline() for _ in range(4)], [b.readline() for _ in range(4)]
            if not left[0] and not right[0]:
                break
            pair = []
            for record in (left, right):
                if not all(record) or not record[0].startswith("@") or not record[2].startswith("+"):
                    raise ValueError("invalid_candidate_FASTQ_record")
                name=record[0][1:].split()[0]
                if name.endswith(("/1","/2")):name=name[:-2]
                seq,quality=record[1].rstrip("\r\n"),record[3].rstrip("\r\n")
                if not seq or len(seq)!=len(quality):raise ValueError("candidate_sequence_quality_mismatch")
                pair.append((name,seq,quality))
            if pair[0][0]!=pair[1][0] or pair[0][0] in names:
                raise ValueError("candidate_pair_name_mismatch_or_duplicate")
            names.add(pair[0][0])
            for index,(name,seq,quality) in enumerate(pair):
                rows.append("\t".join([name,str(77 if index==0 else 141),"*","0","0","*","*","0","0",seq,quality]))
    return "\n".join(rows),names


def run(args):
    os.umask(0o077)
    search=json.loads((args.search_root/"search.aggregate.summary.json").read_text())
    if search.get("all_sources_read_to_EOF") is not True:
        raise ValueError("candidate_search_not_complete")
    policy=json.loads((args.search_root/"search.policy.public.json").read_text())
    args.output_dir.mkdir(mode=0o700,parents=True,exist_ok=False)
    origins, retention, coverage = Counter(),Counter(),{}
    layouts=[]
    for sample in sorted(args.search_root.glob("RESEARCH_*")):
        if not sample.is_dir():continue
        summary=json.loads((sample/"search.summary.json").read_text())
        if summary.get("source_files_read_to_EOF") is not True:raise ValueError("candidate_sample_search_not_complete")
        raw_sam,names=fastq_as_sam(sample/"novel_1.private.fq.gz",sample/"novel_2.private.fq.gz")
        if len(names)!=summary["novel_candidate_pairs"] or len(names)>100000:
            raise ValueError("candidate_count_mismatch_or_diagnostic_size_limit")
        if not names:continue
        directory=args.output_dir/sample.name;directory.mkdir(mode=0o700)
        _atomic_write(args.output_dir/"progress.json",{"stage":"tracing_original_candidate_alignments",
                                                       "completed_inputs":len(layouts),"novel_pairs":len(names)})
        names_path=directory/"candidate.read_names.private.txt";names_path.write_text("\n".join(sorted(names))+"\n")
        provenance=json.loads((args.repair_root/sample.name/"alignment.provenance.private.json").read_text())
        original=Path(provenance["source_bam"])
        if (original.stat().st_size,original.stat().st_mtime_ns)!=(provenance["source_bam_size"],provenance["source_bam_mtime_ns"]):
            raise ValueError("candidate_original_BAM_stat_changed")
        with (directory/"commands.private.log").open("wb") as log:
            def run(command,**kwargs):return subprocess.run(command,check=True,stderr=log,**kwargs)
            source_sam=run(["samtools","view","-@","4","-N",str(names_path),"-F","0x900",str(original)],
                           stdout=subprocess.PIPE,text=True).stdout
            comparison=compare_primary_read_payloads(raw_sam,source_sam)
            if any(comparison[k] for k in ("reads_only_in_original","reads_only_in_repaired","shared_payload_mismatches")):
                raise ValueError("raw_candidate_original_BAM_payloads_not_exactly_bound")
            local=Counter()
            for line in source_sam.splitlines():
                f=line.split("\t");flag=int(f[1]);local["original_primary_candidate_records"]+=1
                if flag&0x600 or "H" in f[5]:raise ValueError("excluded_flags_or_hard_clips_require_separate_candidate_workflow")
                if flag&4:local["original_unmapped_candidate_records"]+=1
                elif f[2].endswith("_alt"):local["original_ALT_candidate_records"]+=1
                else:
                    end=int(f[3])+sum(int(n) for n,op in re.findall(r"(\d+)([MIDNSHP=X])",f[5]) if op in "MDN=X")-1
                    overlap=any(f[2]=="chr"+t["variant_id"].split(":")[0]
                                and int(f[3])<=int(t["variant_id"].split(":")[1])+2000
                                and end>=int(t["variant_id"].split(":")[1])-2000 for t in policy["targets"])
                    local["original_primary_candidate_records_in_search_flanks" if overlap
                          else "original_primary_candidate_records_elsewhere"]+=1
            origins.update(local)
            retention.update({"raw_candidate_records_bound_to_original_BAM":comparison["shared_read_identities"],
                              "payload_mismatches":comparison["shared_payload_mismatches"]})
            prefix=args.repair_root/sample.name/"reference/GRCh38.fa"
            if provenance["reference_sha256"]!=policy["reference_sha256"] or not Path(str(prefix)+".alt").is_file():
                raise ValueError("candidate_reference_or_ALT_labels_mismatch")
            if (file_sha256(prefix)!=policy["reference_sha256"] or
                file_sha256(Path(str(prefix)+".alt"))!=provenance["ALT_labels_sha256"]):
                raise ValueError("candidate_reference_or_ALT_content_changed")
            bam=directory/"novel.candidates.diagnostic.bam"
            _atomic_write(args.output_dir/"progress.json",{"stage":"full_reference_candidate_alignment",
                                                           "completed_inputs":len(layouts),"novel_pairs":len(names)})
            command=["bwa","mem","-t","8","-K","100000000",str(prefix),
                     str(sample/"novel_1.private.fq.gz"),str(sample/"novel_2.private.fq.gz")]
            with subprocess.Popen(command,stdout=subprocess.PIPE,stderr=log) as bwa:
                run(["samtools","sort","-@","2","-m","512M","-o",str(bam),"-"],stdin=bwa.stdout)
                bwa.stdout.close()
                if bwa.wait()!=0:raise ValueError("candidate_alignment_failed")
            run(["samtools","index",str(bam)]);run(["samtools","quickcheck",str(bam)])
            header=run(["samtools","view","-H",str(bam)],stdout=subprocess.PIPE,text=True).stdout
            check_ALT_annotation(header,read_fai(Path(str(prefix)+".fai")),require=True)
            for target in policy["targets"]:
                identifier=target["variant_id"];chrom,pos,ref,alt=identifier.split(":")
                sam=run(["samtools","view",str(bam),f"chr{chrom}:{pos}-{pos}"],stdout=subprocess.PIPE,text=True).stdout
                observations=summarize_observations(anchor_observation(line.split("\t"),int(pos)) for line in sam.splitlines())
                coverage.setdefault(identifier,Counter()).update(observations)
            _atomic_write(directory/"candidate.provenance.private.json",{"original_BAM_path":str(original),
                "candidate_source_dir":str(sample),"original_read_categories":dict(local),
                "payload_comparison":comparison,"reference_sha256":policy["reference_sha256"],"alignment_command":command})
            layouts.append({"novel_pairs":len(names)})
    if sum(r["novel_pairs"] for r in layouts)!=search["novel_candidate_pairs"]:
        raise ValueError("aggregate_novel_candidate_count_mismatch")
    summary={"schema_version":"FASTQ-novel-candidate-origin-and-alignment-audit-v1",
             "searched_input_count":search["input_count"],"inputs_with_novel_candidates":len(layouts),
             "novel_candidate_pairs":search["novel_candidate_pairs"],"original_candidate_read_categories":dict(origins),
             "raw_to_BAM_payload_binding_counts":dict(retention),
             "new_candidate_anchor_observations":{k:dict(v) for k,v in coverage.items()},
             "full_fixed_reference_and_ALT_aware_stage1_used":bool(layouts),"candidate_calls_or_scores_generated":False,
             "existing_BAMs_and_callsets_modified":False,"case_level_data_included":False,"sample_id_included":False,
             "genotypes_included":False,"raw_scores_included":False,"source_paths_included":False}
    _atomic_write(args.output_dir/"candidate.audit.summary.json",summary)
    _atomic_write(args.output_dir/"progress.json",{"stage":"completed"})
    print(json.dumps(summary,sort_keys=True))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for n in ("search-root","repair-root","output-dir"):p.add_argument("--"+n,type=Path,required=True)
    run(p.parse_args())


if __name__=="__main__":main()
