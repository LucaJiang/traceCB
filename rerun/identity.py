"""Identity-aware resume and atomic task records for this production run."""
from pathlib import Path
import hashlib,json,os,functools
ROOT=Path(os.environ.get('TRACECB_RUN_ROOT','/home/wjiang49/traceCB_core_rerun_20261002'))
REPO=Path(__file__).resolve().parents[1]

def digest(value):return hashlib.sha256(json.dumps(value,sort_keys=True,default=str).encode()).hexdigest()
@functools.lru_cache(None)
def source_identity():
    freeze=ROOT/'provenance/real_core_freeze.json'
    default=json.loads(freeze.read_text()).get('source_root',str(REPO/'src')) if freeze.exists() else str(REPO/'src')
    source=Path(os.environ.get('TRACECB_SCIENCE_SOURCE_ROOT',default))
    files=sorted((source/'traceCB').rglob('*.py'))+sorted((source/'simulation').rglob('*.py'))+sorted((source/'simulation').rglob('*.sh'))
    return digest([('src/'+str(p.relative_to(source)),hashlib.sha256(p.read_bytes()).hexdigest()) for p in files])

def file_identity(paths):
    result=[]
    for value in paths:
        p=Path(value);s=p.stat()
        result.append(dict(path=str(p),resolved=str(p.resolve()),size=s.st_size,mtime_ns=s.st_mtime_ns))
    return result

def job_identity(job):
    return digest({'source':source_identity(),'job':{k:v for k,v in job.items() if k not in ('status','missing')},'input_manifest':input_identity()})
@functools.lru_cache(None)
def input_identity():
    return digest([(str(p),hashlib.sha256(p.read_bytes()).hexdigest()) for p in sorted((ROOT/'provenance').glob('*input_manifest.json'))])

def resumable(path,job):
    if not path.exists():return False
    state=json.loads(path.read_text())
    if state.get('status')!='success':return False
    accepted={job_identity(job)}
    if job.get('suite')=='chr22' and 'artifact_path' in job:
        # Early scheduler versions attached this derived manifest field at
        # different times. It changes neither argv, seeds, inputs nor formulas.
        # Accept only the precisely recomputed alternate hash, never a generic
        # status-only resume. Keep the original producer identity in its record.
        accepted.add(job_identity({k:v for k,v in job.items() if k!='artifact_path'}))
    return state.get('identity') in accepted

def atomic(path,state):
    path.parent.mkdir(parents=True,exist_ok=True)
    temp=path.with_suffix(path.suffix+'.tmp');temp.write_text(json.dumps(state,indent=2,default=str)+'\n');temp.replace(path)

@functools.lru_cache(None)
def real_jobs():
    return json.loads((ROOT/'provenance/real_jobs.json').read_text())

@functools.lru_cache(maxsize=256)
def _real_ready(cohort, study, epoch):
    jobs=[j for j in real_jobs() if j['cohort']==cohort and (study is None or j['study']==study)]
    return len(jobs)==(220 if study is None else 22) and all(resumable(Path(j['output'])/'job_state.json',j) for j in jobs)

def real_ready(cohort, study=None):
    # Coloc's 17 traits share each study dependency. Read it once per poll epoch.
    import time
    return _real_ready(cohort,study,int(time.time()//30))
