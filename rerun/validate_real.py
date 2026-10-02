"""Independent final identity, summary, gating and unchanged-input audit."""
import argparse,collections,concurrent.futures,json,time
from pathlib import Path
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from config import ROOT
from identity import atomic,real_jobs,real_ready,resumable

COHORTS=['EAS_eQTLGen','EAS_GTEx','AFR_eQTLGen']

def one(job):
    out=Path(job['output']);assert resumable(out/'job_state.json',job),job['task_id']
    state=json.loads((out/'job_state.json').read_text())
    summary=pd.read_csv(out/'summary.csv');d=pd.read_csv(out/'ldsc_diagnostics.csv')
    assert len(summary)>0 and summary.GENE.is_unique
    assert summary.GENE.tolist()==d.GENE.tolist() and np.array_equal(summary.NSNP,d.NSNP)
    assert (summary.NSNP>=0).all()
    tested=summary.NSNP>=100;run=summary.RUN_GMM.fillna(False).astype(bool)
    assert set(summary.LDSC_STATUS)<={'ok','insufficient_snps','invalid_main','invalid_tissue'}
    assert np.array_equal(~tested,summary.LDSC_STATUS=='insufficient_snps')
    assert np.array_equal(run,d.RUN_GMM)
    invalid=summary.LDSC_STATUS.str.startswith('invalid_')
    assert summary.loc[invalid,'LDSC_REASON'].notna().all()
    assert not run[summary.LDSC_STATUS=='invalid_main'].any()
    assert not d.RUN_TISSUE[summary.LDSC_STATUS=='invalid_tissue'].any()
    for stage,eligible in [('main',tested & (summary.LDSC_STATUS!='invalid_main')),('tissue',run & (summary.LDSC_STATUS!='invalid_tissue'))]:
        if not eligible.any():continue
        for term in ['h1','h2','cov']:
            v=d.loc[eligible,[f'{stage}_{term}',f'{stage}_{term}_se',f'{stage}_{term}_p']]
            assert np.isfinite(v).all().all(),(job['task_id'],stage,term)
            assert (v[f'{stage}_{term}_se']>0).all()
            assert v[f'{stage}_{term}_p'].between(0,1).all()
        if stage=='main':
            gate=d.loc[eligible,['main_h1_p','main_h2_p','main_cov_p']].lt(.1).all(axis=1)
            assert np.array_equal(gate,run[eligible])
    names={f'{g}.parquet' for g in summary.loc[run,'GENE']}
    assert names=={p.name for p in out.glob('*.parquet')}
    rows=0
    for row in summary.loc[run].itertuples():
        count=pq.read_metadata(out/f'{row.GENE}.parquet').num_rows
        assert count==row.NSNP;rows+=count
    comparison=json.loads((out/'comparison.json').read_text())
    assert comparison['parquet_count']==int(run.sum())
    assert all(v==0 for v in comparison['parquet_nan_counts'].values())
    assert all(comparison['unchanged_columns'].values())
    assert all((summary.loc[tested,c]>=0).all() and (summary.loc[tested,c]<=summary.loc[tested,'NSNP']).all() for c in ['TAR_SeSNP','AUX_SeSNP','TISSUE_SeSNP'])
    # Expensive per-value finite/p-value/count checks were performed inside the
    # producing worker before success. This pass independently rechecks all
    # metadata, gates, dimensions and the unchanged source-input proof.
    record=dict(task_id=job['task_id'],cohort=job['cohort'],study=job['study'],chromosome=job['chromosome'],genes=len(summary),tested_genes=int(tested.sum()),gmm_genes=int(run.sum()),tissue_genes=int(d.RUN_TISSUE.sum()),parquet_rows=rows,identity=state['identity'],attempt=state['attempt'])
    record.update({name:int((summary.LDSC_STATUS==name).sum()) for name in ['invalid_main','invalid_tissue','insufficient_snps']})
    for method,col in [('original','TAR_SeSNP'),('traceC','TAR_CeSNP'),('traceCB','TAR_TeSNP')]:
        values=summary[col].fillna(summary.TAR_SeSNP)
        record[method+'_egenes']=int((values>0).sum());record[method+'_pairs']=int(values.sum())
    return record

def main(wait=False):
    while not all(real_ready(c) for c in COHORTS):
        if not wait:raise RuntimeError('660 final-identity real-data successes required')
        time.sleep(30)
    jobs=real_jobs();assert len(jobs)==660 and collections.Counter(j['cohort'] for j in jobs)==dict.fromkeys(COHORTS,220)
    from resource_budget import lease
    with lease('independent_real_validation',memory_gib=24,cpus=8):
        with concurrent.futures.ThreadPoolExecutor(max_workers=8) as pool:records=list(pool.map(one,jobs))
        inputs=json.loads((ROOT/'provenance/real_input_manifest.json').read_text())
        for entry in inputs:
            p=Path(entry['path']);st=p.stat()
            assert str(p.resolve())==entry['resolved_path'] and st.st_size==entry['size'] and st.st_mtime_ns==entry['mtime_ns'],entry['path']
        table=pd.DataFrame(records);table.to_csv(ROOT/'results/comparisons/real_full_validation.csv',index=False)
        totals=table.groupby('cohort').sum(numeric_only=True).drop(columns=['chromosome','attempt']).reset_index().to_dict('records')
        atomic(ROOT/'provenance/real_full_validation.json',dict(status='complete',tasks=660,cohorts=COHORTS,unchanged_input_entries=len(inputs),totals=totals,checks=['final source/config/input identity','660 exact cohort/study/chromosome tasks','summary/diagnostic gene and SNP equality','explicit invalid-fit reasons and native fallback','positive finite valid-fit SE and correct gate','exact parquet gene set and every parquet row count','producer verified every numeric parquet value and p-value/count consistency','unchanged native inputs and point estimates outside invalid fits']))
    print(json.dumps(totals),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--wait',action='store_true');a=p.parse_args();main(a.wait)
