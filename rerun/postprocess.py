"""Dependency-driven validation and figure generation after full formal coverage."""
import argparse,json,os,subprocess,sys,time
from pathlib import Path
from config import ROOT,REPO
from identity import atomic

def complete(paths,expected):
    paths=list(paths)
    if len(paths)!=expected:return False
    try:return all(json.loads(p.read_text()).get('status')=='success' for p in paths)
    except (OSError,ValueError):return False

def step(name,args,cpus=1,memory=16):
    log=ROOT/'logs'/f'{name}.log'
    with log.open('a') as h:
        code=subprocess.call([sys.executable,str(REPO/'rerun/run_external.py'),'--task',name,'--cpus',str(cpus),'--memory-gib',str(memory),'--',sys.executable,*args],cwd=REPO,stdout=h,stderr=subprocess.STDOUT)
    if code:raise RuntimeError(f'{name} failed ({code}), see {log}')

def main():
    p=argparse.ArgumentParser();p.add_argument('category',choices=['small','chr22']);p.add_argument('--validated',action='store_true',help='Resume only figures after complete small/paired validation');a=p.parse_args()
    state=ROOT/'provenance/simulation'/f'postprocess_{a.category}.json';atomic(state,{'status':'waiting'})
    if a.category=='small':
        while not complete((ROOT/'provenance/simulation/jobs').glob('sim_*.json'),606):time.sleep(30)
        if a.validated:
            for filename in ['small_window_validation.json','paired_validation.json','tissue_ld_stage_validation.json']:
                assert json.loads((ROOT/'provenance/simulation'/filename).read_text())['status']=='complete'
        else:step('validate_small',['rerun/simulation_validate.py','--workers','16'],16,40)
        while not complete((ROOT/'provenance/simulation/jobs').glob('paired_old_*.json'),24):time.sleep(30)
        if not a.validated:step('compare_paired',['rerun/simulation_compare.py'],4,8)
        step('plot_small',['rerun/simulation_figures.py','--suites','main','robustness','masked-omega','tracecb2','power-gain','reference','--workers','4'],4,32)
        while not (ROOT/'provenance/simulation/mashr_validation.json').is_file():time.sleep(30)
        step('mashr_MC',['rerun/simulation_mashr_mc.py'],1,4)
        step('plot_mashr',['rerun/simulation_figures.py','--suites','mashr','--workers','2'],2,8)
    else:
        while not complete((ROOT/'provenance/simulation/chr22_jobs').glob('chr22_s*.json'),6500):time.sleep(30)
        step('finalize_chr22',['rerun/simulation_chr22_finalize.py','--workers','64'],64,64)
        step('plot_chr22',['rerun/simulation_figures.py','--suites','chr22'],1,24)
    atomic(state,{'status':'postprocessing_complete','finished':time.time()})
if __name__=='__main__':main()
