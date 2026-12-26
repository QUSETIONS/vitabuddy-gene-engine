"""Match discovery terms to public ClinGen rows, never approve a variant panel."""
from __future__ import annotations
import argparse
import csv
import hashlib
import json
from pathlib import Path
from run_research_scores_v1 import _atomic_write

SEARCH_TERMS={
    "dmd":["dystrophinopathy","duchenne"],"sma":["spinal muscular atrophy"],
    "autosomal_dominant_spastic_ataxia":["spastic ataxia"],
    "emery_dreifuss_muscular_dystrophy":["emery-dreifuss"],"huntingtons_disease":["huntington"],
    "mcc2d":["3-methylcrotonyl"],"cpt_deficiency":["carnitine palmitoyltransferase"],
    "pku":["phenylketonuria","phenylalanine hydroxylase"],"maple_syrup_urine_disease":["maple syrup"],
    "glycogen_storage_disease":["glycogen storage"],"thalassemia":["thalassemia"],
    "hemophilia":["hemophilia","haemophilia"],"sickle_cell_anemia":["sickle cell"],
    "scid":["severe combined immunodeficiency"],"albinism":["albinism"],
    "epidermolysis_bullosa":["epidermolysis bullosa"],"ectodermal_dysplasia":["ectodermal dysplasia"],
    "marfan_syndrome":["marfan syndrome"],"osteogenesis_imperfecta":["osteogenesis imperfecta"],
    "congenital_deafness":["deafness","hearing loss"],"retinitis_pigmentosa":["retinitis pigmentosa"],
    "usher_syndrome":["usher syndrome"],"leber_congenital_amaurosis":["leber congenital amaurosis"],
    "21_hydroxylase_deficiency":["21-hydroxylase"],"17_alpha_hydroxylase_deficiency":["17-alpha-hydroxylase","17 alpha hydroxylase"],
    "congenital_hypothyroidism":["congenital hypothyroidism"],"pkd":["polycystic kidney"],
    "congenital_diarrhea":["congenital diarrhea","congenital diarrhoea"],"cystic_fibrosis":["cystic fibrosis"],
    "tufting_enteropathy":["tufting enteropathy"],"wilson_disease":["wilson disease","wilson's disease"]}


def build(args):
    inventory=json.loads(args.item_inventory.read_text())
    rows=list(csv.DictReader(args.clingen_csv.open(encoding="utf-8-sig",newline="")))
    targets=[i for i in inventory["items"] if i["template_name"]=="遗传性疾病"]
    if {i["trait_id"] for i in targets}!=set(SEARCH_TERMS):raise ValueError("monogenic_template_changed_review_search_terms")
    entries=[]
    for item in targets:
        terms=SEARCH_TERMS[item["trait_id"]]
        matches=[r for r in rows if any(term in r["DISEASE LABEL"].lower() for term in terms)]
        entries.append({"item_id":item["item_id"],"name_cn":item["name_cn"],"trait_id":item["trait_id"],
            "discovery_terms":terms,"candidate_gene_disease_rows":matches,
            "gene_count":len({r["GENE SYMBOL"] for r in matches}),
            "status":"candidate_gene_disease_source_found" if matches else "no_match_in_fixed_ClinGen_snapshot",
            "panel_approved":False,"variant_panel_complete":False,"personal_result_computed":False,
            "next_step":"review_exact_condition_and_inheritance_then_bind_germline_variant_assertions_and_SNV_indel_CNV_repeat_coverage",
            "note":"Term hits can include disease subtypes and must not be renamed or promoted to an approved complete gene panel."})
    output={"source":"ClinGen Gene-Disease Validity","source_csv_sha256":hashlib.sha256(args.clingen_csv.read_bytes()).hexdigest(),
        "source_snapshot":"2026-09-27","item_count":len(entries),
        "items_with_candidate_source":sum(bool(e["candidate_gene_disease_rows"]) for e in entries),
        "fully_approved_variant_panels":0,"patient_data_read":False,"items":entries}
    _atomic_write(args.output,output)
    print(json.dumps({k:v for k,v in output.items() if k!="items"},ensure_ascii=False))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("item-inventory","clingen-csv","output"):p.add_argument("--"+name,type=Path,required=True)
    build(p.parse_args())


if __name__=="__main__":main()
