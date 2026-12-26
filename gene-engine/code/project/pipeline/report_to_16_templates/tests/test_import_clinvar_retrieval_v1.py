import copy
import csv
import io
import pytest
from import_clinvar_retrieval_v1 import recover, repaired_tsv, classification_bucket


def fixture():
    return {"accession":"VCV004813311","title":"negative_strand_transcript",
        "genes":[{"symbol":"F8","strand":"-"}],
        "germline_classification":{"description":"Likely pathogenic","trait_set":[{"trait_name":"Severe hemophilia A"}]},
        "variation_set":[{"canonical_spdi":"NC_000023.11:154837636:C:A","variation_loc":[
            {"assembly_name":"GRCh38","status":"current","chr":"X","start":"154837637","stop":"154837637","ref":"","alt":""}]}]}


def test_real_example_and_positive_strand():
    row=recover(fixture())
    assert (row["chr"],row["pos_start"],row["ref"],row["alt"])==("X","154837637","C","A")
    assert row["reference_verified"] is False
    assert row["condition_review_status"]!="admitted"


@pytest.mark.parametrize("spdi,status",[
    ("NC_000023.11:154837636::AA","complex_or_nonliteral_SPDI_requires_reference_normalization"),
    ("NC_000023.11:154837636:2:A","complex_or_nonliteral_SPDI_requires_reference_normalization"),
    ("NC_000023.10:154837636:C:A","SPDI_not_primary_GRCh38_accession"),
    ("NC_000001.11:154837636:C:A","SPDI_location_chromosome_mismatch"),
    ("NC_000023.11:154837637:C:A","SPDI_location_position_mismatch"),
    ("garbage","missing_or_invalid_SPDI"),
    ("NC_000023.11:-1:C:A","missing_or_invalid_SPDI"),
    ("NC_000023.11:154837636:C:C","complex_or_nonliteral_SPDI_requires_reference_normalization"),
    ("NC_000023.11:154837636:N:A","complex_or_nonliteral_SPDI_requires_reference_normalization"),
])
def test_problem_identity_retains_location_no_fake_alleles(spdi,status):
    r=fixture();r["variation_set"][0]["canonical_spdi"]=spdi;row=recover(r)
    assert row["pos_start"]=="154837637"
    assert row["identity_status"]==status
    assert row["ref"]==row["alt"]==""


def test_raw_allele_conflict():
    r=fixture();r["variation_set"][0]["variation_loc"][0]["ref"]="G"
    assert recover(r)["identity_status"]=="SPDI_location_allele_mismatch"


def test_multivariation_not_collapsed():
    r=fixture();r["variation_set"].append(copy.deepcopy(r["variation_set"][0]))
    assert recover(r)["identity_status"]=="multiple_variations_not_collapsed"
    assert recover(r)["pos_start"]==""


def test_no_current_coordinates_not_guessed_from_title():
    r=fixture();r["variation_set"][0]["variation_loc"][0]["status"]="previous"
    assert recover(r)["pos_start"]==""


def test_tsv_retains_ambiguity_and_all_rows():
    r=fixture();before=copy.deepcopy(r)
    text,rows=repaired_tsv([r,r],{r["accession"]:{"歧义标记":"病名歧义待核"}})
    assert r==before
    decoded=list(csv.DictReader(io.StringIO(text),delimiter="\t"))
    assert len(decoded)==2 and decoded[0]["歧义标记"]=="病名歧义待核"
    assert all(d["condition_review_status"]=="requires_exact_condition_and_inheritance_review" for d in decoded)


@pytest.mark.parametrize("c,b",[("Pathogenic","P_LP_aggregate_candidate"),("Likely pathogenic","P_LP_aggregate_candidate"),
    ("Pathogenic/Likely pathogenic","P_LP_aggregate_candidate"),("Uncertain significance","uncertain_not_admitted"),
    ("Conflicting classifications of pathogenicity","conflicting_not_admitted"),("Benign","other_not_admitted"),
    ("Pathogenic, low penetrance","other_not_admitted")])
def test_classification_separated(c,b):
    assert classification_bucket(c)==b
