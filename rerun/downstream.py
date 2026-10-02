"""Resumable coloc tasks using corrected GMM parquet and immutable GWAS inputs."""
from __future__ import annotations
import csv
import datetime
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time
import traceback
from config import ROOT,REPO,DATA,R_BIN,environment

TRAITS=['bcx_'+x for x in ['mon','lym','neu','wbc','mchc','rbc','mcv','mpv','plt','hct','hgb','mch','eos','bas']]+['bbj_'+x for x in ['ra','asthma','atopy']]
COHORTS=['EAS_eQTLGen','EAS_GTEx','AFR_eQTLGen']
METADATA=json.loads((REPO/'src/figures/metadata.json').read_text())


def atomic(path,data):
    path.parent.mkdir(parents=True,exist_ok=True)
    temp=path.with_suffix('.json.tmp');temp.write_text(json.dumps(data,indent=2)+'\n');temp.replace(path)


def definitions():
    jobs=[]
    source=DATA/'traceCB/coloc'
    for c in COHORTS:
        tissue=c.split('_')[1]
        for study in METADATA['QTDids']:
            for trait in TRAITS:
                inputs=[source/trait.split('_')[0]/f'{trait}_loci.csv',source/trait.split('_')[0]/f'{trait}_GWAS.csv']
                output=ROOT/'results/real_data'/c/'coloc'/f'{trait}_{tissue}_{study}_{METADATA["id2celltype"][study]}_coloc.csv'
                cmd=[R_BIN,str(REPO/'src/coloc/run_colocalization.R'),*map(str,inputs),str(ROOT/'results/real_data'/c/study/'GMM'),str(output)]
                jobs.append(dict(task_id=f'coloc_{c}_{study}_{trait}',category='coloc',cohort=c,study=study,
                                 trait=trait,command=cmd,output=str(output),inputs=list(map(str,inputs)),status='pending'))
    inputs=[source/'bcx/bcx_mon_loci.csv',source/'bcx/bcx_mon_GWAS.csv',DATA/'hum0343/hum0343_eSNP.csv']
    output=ROOT/'results/downstream/replication.csv'
    jobs.insert(0,dict(task_id='coloc_external_replication',category='coloc_reference',cohort='shared',study='',trait='bcx_mon',
                      command=[R_BIN,str(REPO/'src/coloc/run_replication_colocalization.R'),*map(str,inputs),str(output)],
                      output=str(output),inputs=list(map(str,inputs)),status='pending'))
    return jobs


def state_path(j):return ROOT/'control/downstream'/f'{j["task_id"]}.json'


def refresh(jobs):
    rows=[]
    for j in jobs:
        row=j.copy();p=state_path(j)
        if p.exists():row.update(json.loads(p.read_text()))
        row['command']=json.dumps(j['command']);row['inputs']=';'.join(j['inputs'])
        row['artifacts']=j['output'];row['log']=str(ROOT/'logs/downstream'/f'{j["task_id"]}.log')
        rows.append(row)
    fields=['task_id','category','cohort','study','trait','status','pid','command','inputs','log','artifacts','elapsed_seconds','exit_code','blocker']
    p=ROOT/'downstream_job_manifest.csv'
    with p.with_suffix('.csv.tmp').open('w') as f:
        w=csv.DictWriter(f,fieldnames=fields,extrasaction='ignore');w.writeheader();w.writerows(rows)
    p.with_suffix('.csv.tmp').replace(p)


def ready(j):
    if j['cohort']=='shared':return True
    files=list((ROOT/'results/real_data'/j['cohort']/j['study']/'GMM').glob('chr*/job_state.json'))
    return len(files)==22 and all(json.loads(p.read_text())['status']=='success' for p in files)


def validate(j):
    import numpy as np
    import pandas as pd
    frame=pd.read_csv(j['output'])
    assert frame.shape[1]>5
    columns=[k for k in frame.columns if k.startswith('p_') or k.startswith('pp_')]
    assert columns
    # A valid zero-candidate result has a header and no rows. Pandas infers
    # object dtype for these empty columns; explicit float conversion preserves
    # that result while still rejecting nonnumeric/NaN posteriors in real rows.
    frame=frame.astype({column:float for column in columns})
    a=frame[columns].to_numpy()
    assert np.isfinite(a).all() and (a>=0).all() and (a<=1).all()
    if j['cohort']=='shared':
        np.testing.assert_allclose(frame[['p_h0','p_h1','p_h2','p_h3','p_h4']].sum(axis=1),1,atol=1e-12)
    else:
        for m in ['original','traceC','traceCB']:
            np.testing.assert_allclose(frame[[f'pp_h{i}_{m}' for i in range(4)]+[f'p_{m}']].sum(axis=1),1,atol=1e-12)
    return len(frame)


def run():
    import fcntl
    lock=(ROOT/'control/downstream_scheduler.lock').open('a');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    jobs=definitions();atomic(ROOT/'provenance/downstream_jobs.json',jobs)
    remaining=[]
    for j in jobs:
        p=state_path(j)
        if p.exists() and json.loads(p.read_text())['status']=='success':continue
        missing=[p for p in j['inputs'] if not Path(p).is_file()]
        if missing:
            atomic(p,dict(status='blocked',blocker='Missing inputs: '+';'.join(missing)));continue
        remaining.append(j)
    active={}
    while remaining or active:
        workers_file=ROOT/'control/coloc_workers.txt'
        workers=int(workers_file.read_text()) if workers_file.exists() else 16
        candidates=[j for j in remaining if ready(j)]
        for j in candidates[:max(workers-len(active),0)]:
            assert shutil.disk_usage(ROOT).free>200*1024**3
            out=Path(j['output']);out.parent.mkdir(parents=True,exist_ok=True)
            assert out.resolve().is_relative_to(ROOT)
            log=ROOT/'logs/downstream'/f'{j["task_id"]}.log';log.parent.mkdir(parents=True,exist_ok=True)
            env=environment('EAS_eQTLGen' if j['cohort']=='shared' else j['cohort'])
            cmd=[sys.executable,str(REPO/'rerun/run_external.py'),'--task',j['task_id'],'--memory-gib','12','--',*j['command']]
            with log.open('a') as f:p=subprocess.Popen(cmd,env=env,cwd=REPO,stdout=f,stderr=subprocess.STDOUT)
            started=time.time()
            atomic(state_path(j),dict(status='running',pid=p.pid,started_utc=datetime.datetime.now(datetime.timezone.utc).isoformat()))
            active[p.pid]=(p,j,started);remaining.remove(j)
        for pid,(p,j,start) in list(active.items()):
            code=p.poll()
            if code is None:continue
            state=dict(status='failed',pid=pid,elapsed_seconds=time.time()-start,exit_code=code)
            try:
                assert code==0,f'Exit code {code}'
                state.update(status='success',rows=validate(j))
            except Exception:
                state['blocker']=traceback.format_exc()
            external=ROOT/'control/external'/f'{j["task_id"]}.json'
            if external.exists():
                measured=json.loads(external.read_text())
                state.update({k:measured[k] for k in ['cpu_seconds','max_rss_kib','identity','attempt'] if k in measured})
            atomic(state_path(j),state);del active[pid]
            print(j['task_id'],state['status'],flush=True)
        refresh(jobs)
        atomic(ROOT/'control/downstream_scheduler.json',dict(pid=os.getpid(),pending=len(remaining),running=len(active),workers=workers))
        time.sleep(10 if active else 30 if remaining else 0)


if __name__=='__main__':run()
