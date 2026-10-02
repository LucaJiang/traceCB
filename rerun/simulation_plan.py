"""Capture the unmodified curated shell grids and expand independent settings."""
import itertools,json,os,pathlib,subprocess,sys
REPO=pathlib.Path(__file__).resolve().parents[1]
ROOT=pathlib.Path(os.environ.get('TRACECB_RUN_ROOT','/home/wjiang49/traceCB_core_rerun_20261002'))
P=ROOT/'provenance/simulation'
P.mkdir(exist_ok=True,parents=True)
capture=P/'commands.jsonl'
capture.write_text('')
suites={'main':'run_main.sh','robustness':'experiments/run_robustness.sh','masked-omega':'experiments/run_masked_omega.sh','tracecb2':'experiments/run_tracecb2.sh','mashr':'experiments/run_mashr.sh','power-gain':'experiments/run_power_gain.sh','chr22':'chr22/run.sh'}
for suite,runner in suites.items():
    env=os.environ.copy()
    for k in ['NREP','NSNP','OMEGA_MODE','OUT_DIR','BASE_PATH','RUNNAME','SIM_DATA_DIR','POP1_GENO','POP2_GENO','IMG_DIR']:
        env.pop(k,None)
    env.update(SKIP_CONDA='1',PYTHON=str(REPO/'rerun/simulation_capture.py'),SIM_CAPTURE_PATH=str(capture),SIM_SUITE=suite,SIM_DATA_DIR='/home/wjiang49/traceCB/data/simulation',OUT_DIR=str(ROOT/'results/simulation'/suite),IMG_DIR=str(ROOT/'results/figures/simulation'/suite),PATH=str(ROOT/'cache/simulation/capture_bin')+':'+env['PATH'])
    with (ROOT/'logs/simulation'/f'capture_{suite}.log').open('w') as f:
        subprocess.run(['bash',str(REPO/'src/simulation'/runner)],env=env,cwd=REPO,stdout=f,stderr=subprocess.STDOUT,check=True)
commands=[json.loads(s) for s in capture.read_text().splitlines()]
multis={'--h1sq','--h2sq','--gc','--n1','--n2','--nt','--nt1','--nt2','--propt','--pcausal','--gmm_propt_mode','--gmm_propt_mode_scale','--gmm_propt_normal_var','--causal_overlap','--null_region_prop'}
jobs=[]; figs=[]; downstream=[]
for cmd in commands:
    argv=cmd['argv']; script=argv[0]
    if pathlib.Path(script).name.startswith('plot_'):
        figs.append(cmd);continue
    if script.endswith('.R') or cmd['suite']=='chr22':
        downstream.append(cmd);continue
    parts=[];i=1
    while i<len(argv):
        key=argv[i];j=i+1
        while j<len(argv) and not argv[j].startswith('--'):j+=1
        vals=argv[i+1:j]
        parts.append([[key,v] for v in vals] if key in multis else [[key]+vals]);i=j
    for combination in itertools.product(*parts):
        new=[script]+sum(combination,[])
        idx=len(jobs)
        job=dict(cmd,id=f'sim_{idx:04d}',argv=new,status='pending')
        if cmd['suite']=='masked-omega':
            pos=new.index('--out_dir')+1
            new[pos]=str(ROOT/'results/simulation/masked-omega/parts'/job['id'])
        jobs.append(job)
(P/'plan.json').write_text(json.dumps({'jobs':jobs,'figures':figs,'downstream':downstream},indent=2))
from collections import Counter
print(Counter(j['suite'] for j in jobs));print('Figures',len(figs),'downstream',len(downstream))
