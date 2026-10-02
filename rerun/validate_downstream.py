"""Independently check complete coloc tables against their native R logs."""
import argparse
import datetime
import json
from pathlib import Path
import re
import time
import pandas as pd
from downstream import ROOT, atomic, definitions, state_path, validate


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--wait',action='store_true')
    args=parser.parse_args()
    jobs=definitions()
    def ready():
        return all(state_path(j).exists() and json.loads(state_path(j).read_text()).get('status')=='success' for j in jobs)
    while not ready():
        if not args.wait:
            raise RuntimeError(f'All {len(jobs)} coloc computations must be successful before final validation')
        time.sleep(30)
    rows=[]
    for job in jobs:
        count=validate(job)
        frame=pd.read_csv(job['output'])
        log=(ROOT/'logs/downstream'/f'{job["task_id"]}.log').read_text()
        record=dict(task_id=job['task_id'],cohort=job['cohort'],study=job['study'],trait=job['trait'],
                    loci=count,empty=(count==0),artifact=job['output'])
        if job['cohort']!='shared':
            candidates=pd.read_csv(job['inputs'][0])
            matches=re.findall(r'candidate genes: (\d+), available genes: (\d+), cross-significant genes: (\d+)',log)
            assert matches,job['task_id']
            candidate,available,cross=map(int,matches[-1])
            assert candidate==len(candidates)
            assert available==count, f'Output rows differ from computed loci: {job["task_id"]}'
            assert cross==int((frame.p_original!=frame.p_traceC).sum())
            assert (frame.n_snp_coloc>10).all()
            assert (frame.nsnp_eqtl>=frame.n_snp_coloc).all()
            assert (frame.nsnp_gwas>=frame.n_snp_coloc).all()
            record.update(candidate_loci=candidate,unavailable_or_low_overlap_loci=candidate-available)
            for method in ['original','traceC','traceCB']:
                significant=int((frame[f'p_{method}']>.7).sum())
                reported=re.findall(rf'"{method}: (\d+)"',log)
                assert reported and int(reported[-1])==significant
                record[f'{method}_PP4_gt_0_7']=significant
        rows.append(record)
    out=ROOT/'results/comparisons';out.mkdir(exist_ok=True,parents=True)
    table=pd.DataFrame(rows)
    table.to_csv(out/'coloc_validation_by_task.csv',index=False)
    scientific=table[table.cohort!='shared']
    columns=['loci','empty','candidate_loci','unavailable_or_low_overlap_loci']+[f'{m}_PP4_gt_0_7' for m in ['original','traceC','traceCB']]
    scientific.groupby('cohort')[columns].sum().reset_index().to_csv(out/'coloc_counts_by_cohort.csv',index=False)
    assert len(rows)==511
    atomic(ROOT/'provenance/coloc_full_validation.json',dict(status='complete',expected_jobs=len(jobs),validated_jobs=len(rows),
           checked_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),empty_tables=int(scientific['empty'].sum()),
           posterior_checks='All posterior columns finite in [0,1]; H0..H4 sum to 1 for every method and row.',
           completeness_checks='Output row count equals native R computed loci; candidate count equals input loci; reported PP4 counts exactly reproduced; retained SNP overlaps >10.',
           selection_note='Coloc eligibility uses existing GMM parquet presence and >10 shared SNPs. Candidate loci lacking corrected GMM are retained as absent/low-overlap counts, not imputed.',
           report=str(out/'coloc_validation_by_task.csv')))
    print(table.groupby('cohort')['loci'].sum().to_string(),flush=True)


if __name__=='__main__':
    main()
