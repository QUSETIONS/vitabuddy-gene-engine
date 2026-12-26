import pytest
from build_pgs_gap_evidence_v1 import join_performance


def test_many_scores_one_sample_set_joined_once():
    metrics=[{'Evaluated Score':'PGS000001','PGS Sample Set (PSS)':'PSS1'},
        {'Evaluated Score':'PGS000002','PGS Sample Set (PSS)':'PSS1'}]
    samples=[{'PGS Sample Set (PSS)':'PSS1','Polygenic Score (PGS) ID':'PGS000001, PGS000002'}]
    r=join_performance(metrics,samples,{'PGS000001','PGS000002'})
    assert r['performance_count']==2 and r['sample_set_row_count']==1


def test_inconsistent_sample_score_rejected():
    with pytest.raises(ValueError):
        join_performance([{'Evaluated Score':'PGS000001','PGS Sample Set (PSS)':'PSS1'}],
            [{'PGS Sample Set (PSS)':'PSS1','Polygenic Score (PGS) ID':'PGS000002'}],{'PGS000001'})


def test_missing_set_rejected():
    with pytest.raises(ValueError):join_performance([{'Evaluated Score':'PGS000001','PGS Sample Set (PSS)':'PSS1'}],[],{'PGS000001'})
