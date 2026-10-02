"""400 independent fits from the unchanged canonical-PCA R implementation."""
import concurrent.futures,json,os,subprocess,sys,time
from pathlib import Path
from config import ROOT,REPO,environment,R_BIN
from identity import atomic

def run_one(job):
    env=environment();env['R_LIBS_USER']=str(ROOT/'envs/Rlib');env['R_LIBS']=str(ROOT/'envs/Rlib')+':/opt/anaconda3/envs/r4/lib/R/library';env['R_PROFILE_USER']='/dev/null';env['R_ENVIRON_USER']='/dev/null'
    log=ROOT/'logs/simulation'/f'{job["id"]}.log'
    with log.open('a') as h:code=subprocess.call([sys.executable,str(REPO/'rerun/run_external.py'),'--task',job['id'],'--memory-gib','3','--',*job['command']],env=env,stdout=h,stderr=subprocess.STDOUT,cwd=REPO)
    if code:raise RuntimeError(f'{job["id"]}: {code}')
    import pandas as pd,numpy as np
    d=pd.read_csv(job['output']);assert len(d)==2000
    assert not (d.mash_fit_status=='failed').any();assert np.isfinite(d[['z1_mashr_pm','mash_lfsr_pop1sc']]).all().all()
    return {'id':job['id'],'status':'success','rows':len(d),'fit_statuses':d.mash_fit_status.value_counts().to_dict()}

def main():
    import fcntl
    lock=(ROOT/'control/mashr_scheduler.lock').open('a');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    plan=json.loads((ROOT/'provenance/simulation/plan.json').read_text())['jobs'];inputs=[j for j in plan if j['suite']=='mashr']
    while not all((ROOT/'provenance/simulation/jobs'/f'{j["id"]}.json').exists() and json.loads((ROOT/'provenance/simulation/jobs'/f'{j["id"]}.json').read_text())['status']=='success' for j in inputs):time.sleep(20)
    base=ROOT/'results/simulation/mashr';files=sorted(base.glob('nt_n2_propt_mashr/*/simulation_*.csv'));assert len(files)==200
    jobs=[]
    for i,f in enumerate(files):
        for conditions in ['sc','sc_bulk']:
            prefix='mashr_'+conditions;output=f.with_name(prefix+'_'+f.stem.split('_')[-1]+'.csv');task=f'mashr_{i:03d}_{conditions}'
            cmd=[R_BIN,'--vanilla',str(REPO/'rerun/mashr_one.R'),str(REPO/'src/simulation/experiments/benchmark_mashr.R'),str(f),'--base_path',str(base),'--runname','nt_n2_propt_mashr','--cov_method','canonical_pca','--condition_set',conditions,'--output_prefix',prefix,'--lfsr_threshold','0.05','--pvalue_threshold','0.05','--force']
            jobs.append(dict(id=task,input=str(f),output=str(output),command=cmd,seed='R original driver has no explicit seed; simulation seeds unchanged'))
    atomic(ROOT/'provenance/simulation/mashr_jobs.json',jobs)
    states=[]
    with concurrent.futures.ThreadPoolExecutor(max_workers=32) as pool:
        for state in pool.map(run_one,jobs):states.append(state);print(state,flush=True)
    atomic(ROOT/'provenance/simulation/mashr_validation.json',{'status':'complete','fits':len(states),'rows':sum(s['rows'] for s in states),'states':states})
if __name__=='__main__':main()
