"""Compare sharded fits with the unchanged sequential driver on both settings."""
import argparse,hashlib,json,subprocess,sys,time
from pathlib import Path
import pandas as pd
import numpy as np
from config import ROOT,REPO,R_BIN,environment
from identity import atomic

def main(wait=False):
    while not (ROOT/'provenance/simulation/mashr_validation.json').exists():
        if not wait:raise RuntimeError('Final production mashr fits are not complete')
        time.sleep(30)
    assert json.loads((ROOT/'provenance/simulation/mashr_validation.json').read_text())['status']=='complete'
    base=ROOT/'results/simulation/mashr/nt_n2_propt_mashr'
    settings=sorted(p for p in base.iterdir() if p.is_dir());assert len(settings)==2
    check=ROOT/'cache/validation/mashr_sequential'
    for setting in settings:
        target=check/'nt_n2_propt_mashr'/setting.name;target.mkdir(parents=True,exist_ok=True)
        link=target/'simulation_0.csv'
        if not link.exists():link.symlink_to(setting/'simulation_0.csv')
        assert link.resolve()==(setting/'simulation_0.csv').resolve()
    env=environment();env['R_LIBS_USER']=str(ROOT/'envs/Rlib');env['R_LIBS']=str(ROOT/'envs/Rlib')+':/opt/anaconda3/envs/r4/lib/R/library'
    records=[]
    for condition in ['sc','sc_bulk']:
        prefix='mashr_'+condition
        cache_identity={'input_sha256':{s.name:hashlib.sha256((s/'simulation_0.csv').read_bytes()).hexdigest() for s in settings},'driver_sha256':hashlib.sha256((REPO/'src/simulation/experiments/benchmark_mashr.R').read_bytes()).hexdigest(),'condition':condition}
        identity_path=check/f'{condition}_identity.json'
        cmd=[R_BIN,'--vanilla',str(REPO/'src/simulation/experiments/benchmark_mashr.R'),'--base_path',str(check),'--runname','nt_n2_propt_mashr','--cov_method','canonical_pca','--condition_set',condition,'--output_prefix',prefix,'--lfsr_threshold','0.05','--pvalue_threshold','0.05','--force']
        if not identity_path.exists() or json.loads(identity_path.read_text())!=cache_identity or not all((check/'nt_n2_propt_mashr'/s.name/f'{prefix}_0.csv').exists() for s in settings):
            subprocess.run([sys.executable,str(REPO/'rerun/run_external.py'),'--task','mashr_sequential_check_'+condition,'--memory-gib','4','--',*cmd],env=env,check=True,cwd=REPO)
            atomic(identity_path,cache_identity)
        for setting in settings:
            expected=setting/f'{prefix}_0.csv';actual=check/'nt_n2_propt_mashr'/setting.name/expected.name
            a,b=pd.read_csv(expected),pd.read_csv(actual)
            pd.testing.assert_frame_equal(a,b,check_exact=False,rtol=1e-9,atol=1e-10)
            errors={c:float((a[c]-b[c]).abs().max()) for c in a.select_dtypes('number') if a[c].notna().any()}
            for c in ['sig1_mashr_lfsr','sig1_mashr_pm','mash_fit_status','mash_strong_n']:
                pd.testing.assert_series_equal(a[c],b[c],check_exact=True)
            records.append(dict(condition=condition,setting=setting.name,rows=len(a),numeric_rtol=1e-9,numeric_atol=1e-10,max_absolute_errors=errors,identical_selection_and_fit_status=True,production_sha256=hashlib.sha256(expected.read_bytes()).hexdigest(),sequential_sha256=hashlib.sha256(actual.read_bytes()).hexdigest()))
    atomic(ROOT/'provenance/simulation/mashr_shard_validation.json',dict(status='passed',checks=records,explanation='Unmodified sequential canonical-PCA driver agrees with sharded fits to numerical tolerance, with identical selection/fit statuses. Tiny floating-point differences are recorded, not claimed bitwise equal. No new random seed or model option introduced.'))
    print('All four sequential/sharded comparisons passed numerical and selection checks',flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--wait',action='store_true');a=p.parse_args();main(a.wait)
