"""Full independent numeric and completeness checks of corrected enrichment."""
import argparse
import hashlib
import json
import time
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import hypergeom, false_discovery_control
from config import ROOT
from manuscript import atomic

COHORTS=['EAS_eQTLGen']


def ora(cohort):
    path=ROOT/'results/enrichment'/cohort/'ora/significant_pathways/pathway_enrichment_results.tsv'
    frame=pd.read_csv(path,sep='\t')
    assert frame.QTDid.nunique()==10 and frame.library.nunique()==7 and frame.query_group.nunique()==4
    columns=['QTDid','query_group','library']
    assert frame.groupby(columns).ngroups==280
    assert not frame.duplicated(columns+['term']).any()
    for column in ['p_value','adjusted_p_value']:
        assert np.isfinite(frame[column]).all() and frame[column].between(0,1).all()
    overlap=frame.overlap.str.split('/',expand=True).astype(int)
    assert (overlap[0]==frame.overlap_size).all()
    assert (frame.query_group_size<=frame.background_size).all()
    expected=hypergeom.sf(frame.overlap_size.to_numpy()-1,frame.background_size.to_numpy(),
                         overlap[1].to_numpy(),frame.query_group_size.to_numpy())
    assert np.allclose(expected,frame.p_value,rtol=1e-10,atol=1e-14)
    fdr_error=0.
    for _,group in frame.groupby(columns):
        adjusted=false_discovery_control(group.p_value.to_numpy(),method='bh')
        error=np.max(np.abs(adjusted-group.adjusted_p_value))
        fdr_error=max(fdr_error,float(error))
        assert np.allclose(adjusted,group.adjusted_p_value,rtol=1e-10,atol=1e-12)
    return dict(status='passed',rows=len(frame),query_comparisons=280,libraries=7,
                max_p_absolute_error=float(np.max(np.abs(expected-frame.p_value))),
                max_fdr_absolute_error=fdr_error,significant_fdr_005=int((frame.adjusted_p_value<.05).sum()))


def sldsc(cohort):
    base=ROOT/'results/enrichment'/cohort/'sldsc_gsea_eur_fixed_se'
    annotations=pd.read_csv(base/'metadata/annotation_manifest.tsv',sep='\t').AnnotID.unique()
    traits=pd.read_csv(base/'metadata/trait_manifest.tsv',sep='\t').Trait.unique()
    assert len(annotations)==33 and len(traits)==6
    expected=[f'sldsc_l2_{a}_chr{c}' for a in annotations for c in range(1,23)]
    expected += [f'sldsc_h2_{a}_{t}' for a in annotations for t in traits]
    states=[json.loads((ROOT/'control/external'/f'{task}.json').read_text()) for task in expected]
    assert len(states)==924 and all(s['status']=='success' and s['exit_code']==0 for s in states)
    assert sum('--l2' in s['command'] for s in states)==726
    assert sum('--h2' in s['command'] for s in states)==198
    frame=pd.read_csv(base/'results/summary/master_sldsc_gsea_results.csv')
    assert len(frame)==198 and frame.AnnotID.nunique()==33 and frame.Trait.nunique()==6
    assert not frame.duplicated(['Trait','AnnotID']).any()
    mapping={k:k for k in ['Prop._SNPs','Prop._h2','Prop._h2_std_error','Enrichment','Enrichment_std_error','Enrichment_p']}
    mapping.update(Tau_Coefficient='Coefficient',Tau_Coefficient_SE='Coefficient_std_error',**{'Tau_Z_score':'Coefficient_z-score'})
    structural_nan=0
    for row in frame.to_dict('records'):
        path=base/'results/raw'/f'{row["Trait"]}__{row["AnnotID"]}.results'
        assert Path(row['source_file']).resolve()==path.resolve()
        raw=pd.read_csv(path,sep='\t')
        assert len(raw)==98
        for left,right in mapping.items():
            missing=~np.isfinite(raw[right])
            if right=='Enrichment_p' and missing.any():
                # The all-SNP baseline category has no complement against
                # which enrichment can be tested. Native LDSC returns NA.
                structural=raw.loc[missing]
                assert structural.Category.eq('baseL2_0').all()
                assert np.allclose(structural['Prop._SNPs'],1.,rtol=0,atol=1e-12)
                assert np.allclose(structural.Enrichment,1.,rtol=0,atol=1e-12)
                structural_nan+=int(missing.sum())
            else:
                assert not missing.any(),(cohort,path.name,right)
            assert np.isclose(row[left],raw.iloc[-1][right],rtol=1e-12,atol=1e-14)
        assert (raw.Coefficient_std_error>=0).all()
        assert np.allclose(raw.Coefficient/raw.Coefficient_std_error,raw['Coefficient_z-score'],rtol=1e-10,atol=1e-12)
    assert frame.Enrichment_p.between(0,1).all() and frame.Enrichment_FDR.between(0,1).all()
    assert np.allclose(false_discovery_control(frame.Enrichment_p.to_numpy(),method='bh'),
                       frame.Enrichment_FDR,rtol=1e-10,atol=1e-12)
    summary=frame.groupby('Model').agg(models=('Trait','size'),mean_enrichment=('Enrichment','mean'),
        min_enrichment=('Enrichment','min'),max_enrichment=('Enrichment','max'),
        significant_fdr_005=('Enrichment_FDR',lambda x:int((x<.05).sum())))
    summary.to_csv(ROOT/'results/comparisons'/f'{cohort}_sldsc_summary.csv')
    return dict(status='passed',ldscore_jobs=726,h2_models=198,raw_annotation_rows=198*98,
                all_custom_numeric_finite=True,baseline_all_snp_enrichment_p_structural_nan=structural_nan,
                aggregate_matches_raw=True,global_bh_fdr_passed=True,
                cpu_seconds=sum(x['cpu_seconds'] for x in states),
                worker_elapsed_seconds=sum(x['elapsed_seconds'] for x in states),
                max_rss_kib=max(x['max_rss_kib'] for x in states),
                summary=summary.reset_index().to_dict('records'))


def main(wait=False):
    dest=ROOT/'provenance/enrichment_full_validation.json';results={c:{} for c in COHORTS}
    while True:
        for cohort in COHORTS:
            if 'ora' not in results[cohort]:
                state=ROOT/'control/enrichment'/f'ora_{cohort}.json'
                if state.exists() and json.loads(state.read_text())['status']=='success':
                    results[cohort]['ora']=ora(cohort);print(cohort,'ORA passed',flush=True)
            if 'sldsc' not in results[cohort]:
                blocker=ROOT/'control/enrichment'/f'{cohort}_coordinate_blocker.json'
                if blocker.exists():
                    results[cohort]['sldsc']=json.loads(blocker.read_text())
                    continue
                stem=('EAS_GTEx_' if cohort=='EAS_GTEx' else '')+'sldsc_09_figures'
                state=ROOT/'control/enrichment'/f'{stem}.json'
                if state.exists() and json.loads(state.read_text())['status']=='success':
                    results[cohort]['sldsc']=sldsc(cohort);print(cohort,'S-LDSC passed',flush=True)
        complete=all(len(x)==2 for x in results.values())
        blocked=any(v.get('sldsc',{}).get('status')=='blocked' for v in results.values())
        atomic(dest,dict(status=('blocked' if blocked else 'complete') if complete else 'in_progress',
               all_runnable_work_validated=complete,cohorts=results))
        if complete:return
        if not wait:raise RuntimeError('Some enrichment outputs are not yet successful')
        time.sleep(30)


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--wait',action='store_true')
    main(parser.parse_args().wait)
