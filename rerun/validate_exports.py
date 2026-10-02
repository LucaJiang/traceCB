"""Independently check all replication details, counts and denominators."""
from __future__ import annotations
import argparse
import json
import time
import numpy as np
import pandas as pd
import polars as pl
from config import ROOT
from manuscript import COHORTS, atomic


def validate(cohort):
    folder=ROOT/'results/figures'/cohort/'esnp_replication'
    summary=pd.read_csv(folder/'esnp_replication_summary.csv')
    keys=['QTDid','replicate','method']
    assert len(summary)==90 and not summary.duplicated(keys).any()
    assert set(summary['method'])=={'Original','traceC','traceCB'}
    assert set(summary['replicate'])=={'hum0197','hum0343','CIMA'}
    assert (summary.pvalue_threshold==1e-5).all()
    native=[]
    for path in (ROOT/'results/real_data'/cohort).glob('QTD*/GMM/chr*/summary.csv'):
        frame=pd.read_csv(path)
        frame['TAR_CeSNP']=frame.TAR_CeSNP.fillna(frame.TAR_SeSNP)
        frame['TAR_TeSNP']=frame.TAR_TeSNP.fillna(frame.TAR_CeSNP)
        native.append(dict(QTDid=path.parts[-4],**frame[['TAR_SeSNP','TAR_CeSNP','TAR_TeSNP']].sum().to_dict()))
    assert len(native)==220
    totals=pd.DataFrame(native).groupby('QTDid').sum().rename(columns={
        'TAR_SeSNP':'Original','TAR_CeSNP':'traceC','TAR_TeSNP':'traceCB'})
    detail=pl.scan_parquet(folder/'esnp_replication_intersections.parquet')
    evaluable=(pl.col('my_beta').is_finite() & pl.col('replicate_beta').is_finite()
               & (pl.col('my_beta')!=0) & (pl.col('replicate_beta')!=0))
    signed=pl.when(pl.col('allele_alignment').is_in(['swapped','strand_swapped'])).then(
        -pl.col('replicate_beta')).otherwise(pl.col('replicate_beta'))
    complement={'A':'T','T':'A','C':'G','G':'C'}
    a1,a2=pl.col('my_A1'),pl.col('my_A2')
    b1,b2=pl.col('replicate_A1'),pl.col('replicate_A2')
    c1=b1.replace_strict(complement,default=None)
    c2=b2.replace_strict(complement,default=None)
    from_alleles=(pl.when((a1==b1)&(a2==b2)).then(pl.lit('same'))
                  .when((a1==b2)&(a2==b1)).then(pl.lit('swapped'))
                  .when((a1==c1)&(a2==c2)).then(pl.lit('strand_same'))
                  .when((a1==c2)&(a2==c1)).then(pl.lit('strand_swapped'))
                  .otherwise(pl.lit('mismatch')))
    checks=detail.select(
        pl.len().alias('rows'),
        (pl.col('my_pval').is_finite() & (pl.col('my_pval')>=0) & (pl.col('my_pval')<1e-5)).all().alias('discovery_threshold'),
        (pl.col('replicate_pval').is_finite() & (pl.col('replicate_pval')>=0) & (pl.col('replicate_pval')<1e-5)).all().alias('replication_threshold'),
        pl.col('allele_alignment').is_in(['same','swapped','strand_same','strand_swapped']).all().alias('alignment_classes'),
        pl.col('allele_alignment').eq_missing(from_alleles).all().alias('alignment_matches_raw_alleles'),
        pl.col('aligned_replicate_beta').eq_missing(signed).all().alias('aligned_beta'),
        pl.col('same_sign').eq_missing(pl.col('my_beta')*pl.col('aligned_replicate_beta')>0).all().alias('signs'),
        pl.col('CHR').is_between(1,22).all().alias('chromosomes'),
    ).collect(engine='streaming').row(0,named=True)
    assert all(v for k,v in checks.items()),checks
    groups=detail.group_by(keys).agg(
        pl.len().alias('detail_intersections'),
        evaluable.sum().alias('detail_evaluable'),
        (evaluable & pl.col('same_sign')).sum().alias('detail_same_sign'),
    ).collect(engine='streaming').to_pandas()
    merged=summary.merge(groups,on=keys,how='left',validate='1:1').fillna({
        'detail_intersections':0,'detail_evaluable':0,'detail_same_sign':0})
    assert merged.detail_intersections.sum()==checks['rows'],'Unexpected detail groups outside the summary'
    for left,right in [('esnp_intersection_count','detail_intersections'),
                       ('sign_evaluable_intersection_count','detail_evaluable'),('same_sign_count','detail_same_sign')]:
        assert (merged[left]==merged[right]).all(),(cohort,left)
    assert (merged.candidate_key_overlap_count==merged.esnp_intersection_count+merged.allele_mismatch_count).all()
    for row in merged.itertuples():
        assert row.my_esnp_count==totals.loc[row.QTDid,row.method],(cohort,row.QTDid,row.method)
    for ratio,num,den,scale in [
        ('same_sign_proportion','same_sign_count','sign_evaluable_intersection_count',1),
        ('same_sign_percentage','same_sign_count','sign_evaluable_intersection_count',100),
        ('esnp_overlap_proportion_of_my_data','esnp_intersection_count','my_esnp_count',1),
        ('esnp_overlap_proportion_of_replicate','esnp_intersection_count','replicate_esnp_count',1),
        ('esnp_overlap_proportion_of_rsid_mapped_replicate','esnp_intersection_count','replicate_rsid_mapped_esnp_count',1)]:
        wanted=merged[num].div(merged[den].replace(0,np.nan))*scale
        assert np.allclose(merged[ratio],wanted,atol=1e-12,rtol=1e-12,equal_nan=True),(cohort,ratio)
    unique=detail.select(pl.struct(keys+['GENE','RSID','replicate_variant_id']).n_unique()).collect(engine='streaming').item()
    assert unique==checks['rows'],(cohort,'duplicate detail keys')
    out=ROOT/'results/comparisons'/f'{cohort}_esnp_replication_validation.csv'
    merged.to_csv(out,index=False)
    return dict(cohort=cohort,status='passed',summary_rows=len(summary),native_chromosome_summaries=220,
                **checks,unique_detail_keys=unique,comparison=str(out.relative_to(ROOT)))


def main(wait=False):
    dest=ROOT/'provenance/esnp_full_validation.json'
    results={}
    while len(results)<len(COHORTS):
        for cohort in COHORTS:
            if cohort in results:continue
            state=ROOT/'control/figures'/f'{cohort}_esnp_replication.json'
            if not state.exists() or json.loads(state.read_text())['status']!='success':continue
            results[cohort]=validate(cohort)
            atomic(dest,dict(status='complete' if len(results)==len(COHORTS) else 'in_progress',
                   cohorts=list(results.values()),scope='Full details and denominators, matched to corrected native summaries'))
            print(cohort,results[cohort]['rows'],'passed',flush=True)
        if len(results)==len(COHORTS):return
        if not wait:raise RuntimeError('Some cohort exports are not yet successful')
        time.sleep(30)


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--wait',action='store_true')
    main(parser.parse_args().wait)
