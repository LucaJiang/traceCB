"""Identity-aware resume and atomic task records for this production run."""
from pathlib import Path
import hashlib,json,os,functools
ROOT=Path(os.environ.get('TRACECB_RUN_ROOT','/home/wjiang49/traceCB_core_rerun_20261002'))
REPO=Path(__file__).resolve().parents[1]

def digest(value):return hashlib.sha256(json.dumps(value,sort_keys=True,default=str).encode()).hexdigest()
@functools.lru_cache(None)
def source_identity():
    source=Path(os.environ.get('TRACECB_SCIENCE_SOURCE_ROOT',str(REPO/'src')))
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
    return state.get('status')=='success' and state.get('identity')==job_identity(job)

def atomic(path,state):
    path.parent.mkdir(parents=True,exist_ok=True)
    temp=path.with_suffix(path.suffix+'.tmp');temp.write_text(json.dumps(state,indent=2,default=str)+'\n');temp.replace(path)
