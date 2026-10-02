"""Run curated setting commands with immutable cached genotype/LD inputs."""
import contextlib,importlib.util,json,os,pathlib,resource,sys,time,traceback
REPO=pathlib.Path(__file__).resolve().parents[1];ROOT=pathlib.Path(os.environ.get('TRACECB_RUN_ROOT','/home/wjiang49/traceCB_core_rerun_20261002'))
FREEZE=ROOT/'provenance/small_core_freeze.json'
SOURCE=pathlib.Path(json.loads(FREEZE.read_text())['source_root']) if FREEZE.exists() else ROOT/'cache/source_stages/production_core_68c1b35/src'
os.environ['TRACECB_SCIENCE_SOURCE_ROOT']=str(SOURCE)
for k in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS','NUMBA_NUM_THREADS']:os.environ[k]='1'
os.environ.update(NUMBA_CACHE_DIR=str(ROOT/'cache/simulation/numba_v2'),MPLCONFIGDIR=str(ROOT/'cache/simulation/matplotlib'),TMPDIR=str(ROOT/'tmp'),PYTHONPYCACHEPREFIX=str(ROOT/'cache/simulation/pycache'))
sys.path[:0]=[str(SOURCE),str(SOURCE/'simulation'),str(SOURCE/'simulation/experiments')]
import numpy as np
import simulation
import traceCB
import traceCB.ldsc
assert pathlib.Path(traceCB.__file__).resolve()==SOURCE/'traceCB/__init__.py'
assert pathlib.Path(traceCB.ldsc.__file__).resolve()==SOURCE/'traceCB/ldsc.py'
GENOTYPES={};MODULES={};LDS=None
ORIGINAL_GET_GENOTYPE=simulation.get_genotype

def genotype(path,n):
    key=(path,n)
    if key not in GENOTYPES:GENOTYPES[key]=ORIGINAL_GET_GENOTYPE(path,n)
    return GENOTYPES[key]

def cached_ld(*args):
    global LDS
    if LDS is None:
        data=np.load(ROOT/'cache/simulation/ld2000.npz')
        LDS=tuple(data[k] for k in ['ld1','ld2','ldx'])
    return LDS

def module_for(script):
    if script not in MODULES:
        import importlib
        mod=importlib.import_module(pathlib.Path(script).stem)
        mod.get_genotype=genotype
        if hasattr(mod,'cal_ld'):mod.cal_ld=cached_ld
        MODULES[script]=mod
    return MODULES[script]

def run_job(job):
    from resource_budget import lease
    with lease(job['id'], memory_gib=2):
        return _run_job(job)

def _run_job(job):
    t=time.time();cpu=time.process_time();log=ROOT/'logs/simulation'/f'{job["id"]}.log'
    state=dict(job,pid=os.getpid(),start=t,log=str(log.relative_to(ROOT)),module_file=traceCB.ldsc.__file__)
    path=ROOT/'provenance/simulation/jobs'/f'{job["id"]}.json';path.parent.mkdir(exist_ok=True)
    from identity import atomic,job_identity
    state.update(status='running',identity=job_identity(job),attempt=1+(json.loads(path.read_text()).get('attempt',0) if path.exists() else 0));atomic(path,state)
    try:
        with log.open('a') as handle,contextlib.redirect_stdout(handle),contextlib.redirect_stderr(handle):
            print('COMMAND',json.dumps(job['argv']),flush=True)
            sys.argv=job['argv']
            module_for(job['argv'][0]).main()
        state['status']='success';state['exit_code']=0
    except BaseException:
        with log.open('a') as handle:traceback.print_exc(file=handle)
        state['status']='failed';state['exit_code']=1
    state.update(end=time.time(),elapsed_seconds=time.time()-t,cpu_seconds=time.process_time()-cpu,max_rss_kb=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    atomic(path,state);return state

if __name__=='__main__':
    if sys.argv[1]=='prepare':
        t=time.time();g1=genotype('/home/wjiang49/traceCB/data/simulation/EAS_n5000_chr22_loci29.npy',2000);g2=genotype('/home/wjiang49/traceCB/data/simulation/EUR_n20000_chr22_loci29.npy',2000)
        from simulation_utils import sanitize_ld_scores
        ld=sanitize_ld_scores(*simulation.cal_ld(g1,g2));np.savez(ROOT/'cache/simulation/ld2000.npz',ld1=ld[0],ld2=ld[1],ldx=ld[2]);print('prepared',g1.shape,g2.shape,time.time()-t)
    elif sys.argv[1]=='benchmark':
        plan=json.loads((ROOT/'provenance/simulation/plan.json').read_text())
        for suite in ['main','robustness','masked-omega','tracecb2','mashr','power-gain']:
            j=next(x.copy() for x in plan['jobs'] if x['suite']==suite);j['argv']=j['argv'].copy();j['id']='benchmark_'+suite
            j['argv'][j['argv'].index('--nrep')+1]='3';j['argv'][j['argv'].index('--out_dir')+1]=str(ROOT/'results/simulation/_benchmark'/suite)
            print(json.dumps(run_job(j)),flush=True)
