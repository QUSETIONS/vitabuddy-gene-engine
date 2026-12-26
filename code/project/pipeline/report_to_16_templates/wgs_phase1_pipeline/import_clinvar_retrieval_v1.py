"""Recover public ClinVar candidates, not disease results, from a retrieval ZIP.

All source records are retained. Only a unique forward primary-GRCh38 literal
SNV, consistent with the recorded location, gets a candidate VCF identity.
SPDI is zero-based; VCF is one-based. Indels require separate normalization.
Neither keyword selection nor a VCV aggregate classification admits a clinical
panel. No patient input is read and no risk or default negative is generated.
"""
from __future__ import annotations
import argparse
from collections import Counter
import csv
import hashlib
import io
import json
from pathlib import Path
import re
import zipfile

ACCESSIONS_38 = dict(zip(
    [f"NC_{i:06d}.{v}" for i,v in enumerate(
        [11,12,12,12,10,12,14,11,12,11,10,12,11,9,10,10,11,10,10,11,9,11,11,10],1)],
    [str(i) for i in range(1,23)]+["X","Y"]))
P_LP = {"Pathogenic", "Likely pathogenic", "Pathogenic/Likely pathogenic"}
LEGACY_FIELDS = ["vcv","title","gene","clinsig","review_status","last_evaluated",
    "assembly","chr","pos_start","pos_stop","ref","alt","mol_conseq","phenotypes","歧义标记"]
EXTRA_FIELDS = ["canonical_spdi","coordinate_status","identity_status",
    "classification_bucket","condition_review_status","reference_verified"]


def decode_name(info):
    if info.flag_bits & 0x800: return info.filename
    try: return info.filename.encode("cp437").decode("utf8")
    except UnicodeError: return info.filename


def classification_bucket(description):
    if description in P_LP: return "P_LP_aggregate_candidate"
    if "conflict" in description.lower(): return "conflicting_not_admitted"
    if "uncertain" in description.lower(): return "uncertain_not_admitted"
    return "other_not_admitted"


def recover(record, ambiguity=""):
    classification=record.get("germline_classification") or {}
    variations=record.get("variation_set") or []
    traits=classification.get("trait_set") or []
    out={"vcv":record.get("accession",""),"title":record.get("title",""),
        "gene":";".join(g.get("symbol","") for g in record.get("genes",[])),
        "clinsig":classification.get("description",""),
        "review_status":classification.get("review_status",""),
        "last_evaluated":classification.get("last_evaluated",""),
        "mol_conseq":";".join(record.get("molecular_consequence_list",[])),
        "phenotypes":";".join(t.get("trait_name","") for t in traits),"歧义标记":ambiguity,
        "classification_bucket":classification_bucket(classification.get("description","")),
        "condition_review_status":"requires_exact_condition_and_inheritance_review",
        "reference_verified":False,"coordinate_status":"no_unique_current_GRCh38_location",
        "identity_status":"not_resolved","canonical_spdi":";".join(v.get("canonical_spdi","") for v in variations)}
    out.update({k:"" for k in ("assembly","chr","pos_start","pos_stop","ref","alt")})
    locations=[]
    for var in variations:
        for loc in var.get("variation_loc") or []:
            if loc.get("assembly_name")=="GRCh38" and loc.get("status")=="current":
                locations.append((var,loc))
    # Haplotype/set records are not collapsed to one constituent allele.
    if len(variations)!=1 or len(locations)!=1:
        if len(variations)>1:out["identity_status"]="multiple_variations_not_collapsed"
        return out
    var,loc=locations[0]
    start,stop=str(loc.get("start","")),str(loc.get("stop",""))
    chrom=str(loc.get("chr",""))
    if not start.isdecimal() or not stop.isdecimal() or int(start)<1 or int(stop)<int(start) or not chrom:
        out["coordinate_status"]="invalid_location";return out
    out.update(assembly="GRCh38",chr=chrom,pos_start=start,pos_stop=stop,
               coordinate_status="current_GRCh38_location_recovered")
    parts=var.get("canonical_spdi","").split(":")
    if len(parts)!=4 or not parts[1].isdecimal():
        out["identity_status"]="missing_or_invalid_SPDI";return out
    accession,pos0,deleted,inserted=parts
    if accession not in ACCESSIONS_38:
        out["identity_status"]="SPDI_not_primary_GRCh38_accession";return out
    if ACCESSIONS_38[accession]!=chrom:
        out["identity_status"]="SPDI_location_chromosome_mismatch";return out
    if not re.fullmatch("[ACGT]",deleted) or not re.fullmatch("[ACGT]",inserted) or deleted==inserted:
        out["identity_status"]="complex_or_nonliteral_SPDI_requires_reference_normalization";return out
    if int(pos0)+1!=int(start) or start!=stop:
        out["identity_status"]="SPDI_location_position_mismatch";return out
    # A raw ref/alt field, when provided, must agree with forward SPDI.
    if (loc.get("ref") and loc["ref"]!=deleted) or (loc.get("alt") and loc["alt"]!=inserted):
        out["identity_status"]="SPDI_location_allele_mismatch";return out
    out.update(ref=deleted,alt=inserted,identity_status="literal_SNV_candidate_requires_FASTA_check")
    return out


def repaired_tsv(records, previous=None):
    previous=previous or {}
    stream=io.StringIO(newline="")
    writer=csv.DictWriter(stream,fieldnames=LEGACY_FIELDS+EXTRA_FIELDS,delimiter="\t",lineterminator="\n")
    writer.writeheader()
    rows=[]
    for record in records:
        row=recover(record,previous.get(record.get("accession"),{}).get("歧义标记",""))
        rows.append(row);writer.writerow(row)
    return stream.getvalue(),rows


def run(archive, inventory, output):
    output.mkdir(parents=True,exist_ok=False)
    tables=output/"repaired_tables";tables.mkdir()
    evidence=output/"candidate_evidence";evidence.mkdir()
    known={r["file"]:r for r in json.loads(inventory.read_text())}
    diseases=[];candidate_sites={};baseline_rows=baseline_coordinates=0
    with zipfile.ZipFile(archive) as z:
        files={decode_name(i):i for i in z.infolist() if not i.is_dir()}
        chosen=sorted(n for n in files if n.endswith(".json") and
            (re.search(r"/clinvar_24病/M\d+_",n) or re.search(r"/clinvar_7项已有材料/Y\d+_",n)))
        if len(chosen)!=31:raise ValueError("expected_24_new_and_7_existing_disease_subsets")
        def read_checked(name):
            raw=z.read(files[name])
            if hashlib.sha256(raw).hexdigest()!=known[name]["sha256"]:
                raise ValueError("source_member_changed:"+name)
            return raw
        for name in chosen:
            raw=read_checked(name);source_digest=hashlib.sha256(raw).hexdigest()
            payload=json.loads(raw);records=payload["variants"]
            tsv=name[:-5]+".tsv";old={};old_count=old_coords=0
            if tsv in files:
                parsed=list(csv.DictReader(io.StringIO(read_checked(tsv).decode("utf-8-sig")),delimiter="\t"))
                old_count=len(parsed);old_coords=sum(bool(r["pos_start"]) for r in parsed)
                old={r["vcv"]:r for r in parsed}
                if len(old)!=len(parsed) or [r["vcv"] for r in parsed]!=[r.get("accession") for r in records]:
                    raise ValueError("source_JSON_TSV_identity_or_order_mismatch:"+name)
            text,rows=repaired_tsv(records,old);stem=Path(name).stem
            (tables/(stem+".tsv")).write_text(text)
            counts=Counter(r["identity_status"] for r in rows)
            recovered=sum(bool(r["pos_start"]) for r in rows)
            candidates=[r for r in rows if r["classification_bucket"]=="P_LP_aggregate_candidate" and r["ref"]]
            with (evidence/(stem+".jsonl")).open("w") as f:
                for record,row in zip(records,rows):
                    f.write(json.dumps({"subset_id":stem,"source_member":name,
                        "source_member_sha256":source_digest,"recovered":row,
                        "source_variation_set":record.get("variation_set",[]),
                        "source_condition_assertions":record.get("germline_classification",{}),
                        "panel_admitted":False,"disease_result":None},ensure_ascii=False)+"\n")
            for row in candidates:
                key=(row["chr"],int(row["pos_start"]),row["ref"],row["alt"])
                candidate_sites.setdefault(key,set()).add(row["vcv"])
            diseases.append({"subset_id":stem,"source_member":name,"source_count_declared":payload.get("count"),
                "record_count":len(rows),"previous_tsv_rows":old_count,"previous_rows_with_coordinates":old_coords,
                "rows_with_recovered_coordinates":recovered,"identity_status_counts":dict(counts),
                "classification_counts":dict(Counter(r["classification_bucket"] for r in rows)),
                "P_LP_literal_SNV_candidates":len(candidates),"repaired_table":str(tables/(stem+".tsv")),
                "condition_panel_admitted":False,"patient_computation_performed":False})
            baseline_rows+=old_count;baseline_coordinates+=old_coords
            print("SUBSET_REPAIRED",stem,len(rows),recovered,len(candidates),flush=True)
    with (output/"public_candidate_sites.vcf").open("w") as f:
        f.write("##fileformat=VCFv4.2\n##reference=GRCh38\n")
        f.write('##INFO=<ID=STAGE,Number=1,Type=String,Description="Unadmitted public candidate requiring FASTA and condition review">\n')
        f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        order={v:i for i,v in enumerate(ACCESSIONS_38.values())}
        for (chrom,pos,ref,alt),vcvs in sorted(candidate_sites.items(),key=lambda x:(order[x[0][0]],x[0][1:])):
            f.write(f"{chrom}\t{pos}\t{';'.join(sorted(vcvs))}\t{ref}\t{alt}\t.\t.\tSTAGE=unadmitted_candidate\n")
    summary={"schema_version":"clinvar-retrieval-repair-v1","archive":str(archive),
        "inventory_sha256":hashlib.sha256(inventory.read_bytes()).hexdigest(),"disease_subsets":len(diseases),
        "source_record_count":sum(d["record_count"] for d in diseases),
        "baseline_24_TSV_rows":baseline_rows,"baseline_24_TSV_coordinate_rows":baseline_coordinates,
        "recovered_coordinate_rows":sum(d["rows_with_recovered_coordinates"] for d in diseases),
        "literal_SNV_rows":sum(d["identity_status_counts"].get("literal_SNV_candidate_requires_FASTA_check",0) for d in diseases),
        "P_LP_literal_SNV_candidate_rows":sum(d["P_LP_literal_SNV_candidates"] for d in diseases),
        "unique_candidate_sites":len(candidate_sites),"rows_deleted":0,"patient_input_accessed":False,
        "new_diseases_scored":0,"diseases":diseases}
    (output/"summary.json").write_text(json.dumps(summary,ensure_ascii=False,indent=2)+"\n")
    print("CLINVAR_REPAIR_COMPLETE",json.dumps({k:v for k,v in summary.items() if k!="diseases"},ensure_ascii=False))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive",required=True,type=Path);p.add_argument("--inventory",required=True,type=Path)
    p.add_argument("--output",required=True,type=Path);a=p.parse_args();run(a.archive,a.inventory,a.output)
