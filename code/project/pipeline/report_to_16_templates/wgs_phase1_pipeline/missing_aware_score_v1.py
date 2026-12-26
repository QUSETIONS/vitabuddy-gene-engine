"""Explicit estimated genetic scores; never fabricate missing genotypes.

Qualified observed dosages remain unchanged. A genotype likelihood posterior
may contribute its expected dosage, never a invented hard call. Otherwise use
an exact-identity external effect-allele frequency, or an explicitly labelled
minimax estimate of dosage 1. The latter is the midpoint of possible dosage
0..2 and is a robust point estimate, not a person's genotype or disease risk.
"""
from collections import Counter
from decimal import Decimal,localcontext
import math

from bounded_full_model_band_v1 import full_model_envelope
from experimental_weight_grade_v1 import band_exact_score
from pgs_exact_arithmetic_v1 import decimal_text
from score_band_policy_v2 import DEFAULT_POLICY, display_fields


def estimate_score(loci,inputs):
    if not loci:raise ValueError('nonempty_complete_model_required')
    keys=[l['key'] for l in loci]
    if len(set(keys))!=len(keys) or set(inputs)-set(keys):raise ValueError('duplicate_or_unbound_locus')
    modes=Counter();terms=[];known=[];total_weight=measured_weight=Decimal(0)
    for l in loci:
        w=Decimal(l['weight_text'])
        if not w.is_finite() or abs(w)>100:raise ValueError('invalid_weight')
        row=inputs.get(l['key'],{});kind=row.get('kind')
        if kind=='qualified_observed_dosage':
            dose=row['dosage']
            if type(dose) is not int or dose not in (0,1,2):raise ValueError('literal_diploid_dosage_required')
            if row.get('qc_pass') is not True or row.get('depth',0)<10 or row.get('gq',0)<20:raise ValueError('observed_dosage_QC_required')
            mode='observed';dose=Decimal(dose)
            known.append({'key':l['key'],'genotype_alleles':[l['effect_allele']]*int(dose)+['NOT_EFFECT']*(2-int(dose)),
                'qc_pass':True,'depth':row['depth'],'gq':row['gq']})
        elif kind=='genotype_posterior':
            probs=[Decimal(str(v)) for v in row['dosage_probabilities']]
            if len(probs)!=3 or any(not p.is_finite() or p<0 or p>1 for p in probs) or abs(sum(probs)-1)>Decimal('1e-10'):
                raise ValueError('normalized_dosage_probabilities_required')
            if row.get('depth',0)<1 or not row.get('source'):raise ValueError('real_likelihood_source_required')
            # Float likelihood vectors may sum to 1 +/- a few ulps. Normalize
            # within the already checked tolerance, without inventing a call.
            with localcontext() as ctx:
                ctx.prec=80
                normalizer=sum(probs)
                probs=[p/normalizer for p in probs]
                dose=min(Decimal(2),max(Decimal(0),probs[1]+2*probs[2]))
            mode='likelihood_expected_dosage'
        elif kind=='external_EAF':
            p=Decimal(str(row['frequency']))
            if not p.is_finite() or not 0<=p<=1 or row.get('exact_identity_verified') is not True or not row.get('source'):
                raise ValueError('exact_identity_frequency_provenance_required')
            dose=2*p;mode='external_frequency_expected_dosage'
        elif kind in (None,'unavailable'):
            dose=Decimal(1);mode='minimax_unknown_dosage_NOT_a_genotype'
        else:raise ValueError('unsupported_input_kind')
        terms.append((w,dose));modes[mode]+=1;total_weight+=abs(w)
        if mode in ('observed','likelihood_expected_dosage'):measured_weight+=abs(w)
    with localcontext() as ctx:
        ctx.prec=400
        score=sum((w*d for w,d in terms),Decimal(0))
        lower=sum((2*min(w,Decimal(0)) for w,d in terms),Decimal(0))
        upper=sum((2*max(w,Decimal(0)) for w,d in terms),Decimal(0))
    envelope_loci=[{**l,'allowed_alleles':[l['effect_allele'],'NOT_EFFECT']} for l in loci]
    envelope=full_model_envelope(envelope_loci,known)
    band,index=(None,None) if upper==lower else band_exact_score(decimal_text(score),lower,upper)
    if not Decimal(envelope['weighted_score_interval_lower_exact'])<=score<=Decimal(envelope['weighted_score_interval_upper_exact']):
        raise ValueError('estimate_outside_full_model_bounds')
    personalized=bool(modes.get('observed',0) or modes.get('likelihood_expected_dosage',0))
    return {**(display_fields(band) if band and personalized else {'band_policy':DEFAULT_POLICY}),
        'estimated_weighted_score_exact_decimal':decimal_text(score),'estimated_engineering_index':index,
        'estimated_engineering_band':band,'complete_source_loci':len(loci),'input_mode_counts':dict(modes),
        'measured_absolute_weight_fraction':float(measured_weight/total_weight) if total_weight else 0,
        'point_estimate_is_not_complete_observed_PGS':modes.get('observed',0)!=len(loci),
        'reference_only_not_personalized':not modes.get('observed',0) and not modes.get('likelihood_expected_dosage',0),
        'all_source_weights_retained':True,'hard_genotypes_imputed':False,'full_model_envelope':envelope,
        'clinical_risk':None,'absolute_risk':None,'clinical_high_medium_low_validated':False,'production_changed':False}


def posterior_dosage(alleles,pls,effect_allele):
    """VCF diploid Number=G order, flat prior; PL is likelihood, not posterior."""
    if not alleles or len(set(alleles))!=len(alleles):raise ValueError('unique_native_alleles_required')
    if len(pls)!=len(alleles)*(len(alleles)+1)//2:raise ValueError('diploid_NumberG_likelihood_count_mismatch')
    if any(not math.isfinite(p) or p<0 for p in pls):raise ValueError('finite_nonnegative_PL_required')
    offset=min(pls);values=[10**(-(p-offset)/10) for p in pls];normalizer=sum(values)
    totals=[0.,0.,0.];i=0
    for b in range(len(alleles)):
        for a in range(b+1):
            dose=(alleles[a]==effect_allele)+(alleles[b]==effect_allele)
            totals[dose]+=values[i]/normalizer;i+=1
    return totals
