"""Measure and budget a subprocess, preserving its exact argument vector."""
import argparse,hashlib,json,os,resource,subprocess,time
from pathlib import Path
from resource_budget import ROOT,lease,atomic
from identity import digest

def main():
    p=argparse.ArgumentParser();p.add_argument('--task',required=True);p.add_argument('--memory-gib',type=float,default=8);p.add_argument('--cpus',type=int,default=1);p.add_argument('command',nargs=argparse.REMAINDER);a=p.parse_args()
    cmd=a.command[1:] if a.command and a.command[0]=='--' else a.command
    path=ROOT/'control/external'/f'{a.task}.json';path.parent.mkdir(parents=True,exist_ok=True)
    sources=[(x,hashlib.sha256(Path(x).read_bytes()).hexdigest()) for x in cmd if Path(x).is_file() and Path(x).suffix in ['.py','.R','.sh']]
    identity=digest({'command':cmd,'sources':sources})
    if path.exists():
        previous=json.loads(path.read_text())
        archive=ROOT/'provenance/job_attempts'/a.task/f'external_attempt_{previous.get("attempt",0)}.json'
        archive.parent.mkdir(parents=True,exist_ok=True);atomic(archive,previous)
    state=dict(task_id=a.task,command=cmd,identity=identity,attempt=1+(json.loads(path.read_text()).get('attempt',0) if path.exists() else 0),status='waiting',pid=os.getpid())
    atomic(path,state)
    with lease(a.task,a.memory_gib,a.cpus):
        start=time.monotonic();state.update(status='running',start=time.time());atomic(path,state)
        # R can open an implicit Rplots.pdf even when all intended figures use
        # explicit destinations. Confine such incidental output to this run.
        working=None
        if Path(cmd[0]).name=='Rscript':
            working=ROOT/'tmp'/a.task;working.mkdir(parents=True,exist_ok=True)
            state['working_directory']=str(working);atomic(path,state)
        child=subprocess.Popen(cmd,cwd=working)
        _,status,usage=os.wait4(child.pid,0);code=os.waitstatus_to_exitcode(status);child.returncode=code
        state.update(status='success' if code==0 else 'failed',exit_code=code,elapsed_seconds=time.monotonic()-start,cpu_seconds=usage.ru_utime+usage.ru_stime,max_rss_kib=usage.ru_maxrss,finished=time.time())
        atomic(path,state)
    raise SystemExit(code)
if __name__=='__main__':main()
