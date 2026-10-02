"""Start a durable queue once; each scheduler also takes its own flock."""
from pathlib import Path
import json,os,subprocess,sys,time
from config import ROOT,REPO
name=sys.argv[1];cmd=sys.argv[2:]
state=ROOT/'control'/f'launch_{name}.json'
if state.exists():
    old=json.loads(state.read_text())
    p=Path('/proc')/str(old['pid'])/'cmdline'
    if p.exists() and p.read_bytes().replace(b'\0',b' ').decode().strip()==old['proc_cmdline']:
        raise SystemExit(f'{name} already running with pid {old["pid"]}')
env=os.environ.copy()
env.update(PYTHONPATH=str(REPO/'src'),OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',NUMBA_NUM_THREADS='1',NUMEXPR_NUM_THREADS='1',POLARS_MAX_THREADS='1',ARROW_NUM_THREADS='1',NUMBA_CACHE_DIR=str(ROOT/'cache/numba'),TMPDIR=str(ROOT/'tmp'),PYTHONDONTWRITEBYTECODE='1',PYTHONUNBUFFERED='1',MPLBACKEND='Agg',MPLCONFIGDIR=str(ROOT/'cache/matplotlib'))
log=ROOT/'logs'/f'{name}_scheduler.log'
with log.open('a') as handle:
    process=subprocess.Popen(cmd,cwd=REPO,env=env,stdout=handle,stderr=subprocess.STDOUT,start_new_session=True)
time.sleep(.2)
proc=Path('/proc')/str(process.pid)/'cmdline'
record=dict(name=name,pid=process.pid,command=cmd,proc_cmdline=proc.read_bytes().replace(b'\0',b' ').decode().strip() if proc.exists() else '',log=str(log),started=time.time())
state.write_text(json.dumps(record,indent=2));print(json.dumps(record))
