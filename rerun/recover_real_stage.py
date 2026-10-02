"""Recompute only terminal obsolete EAS tasks, disjoint from the initial queue."""
import concurrent.futures,fcntl,json,subprocess,sys,time
from pathlib import Path
import psutil
from config import ROOT,REPO
from identity import resumable,atomic

def one(entry):
    j=entry['job'];path=Path(j['output'])/'job_state.json'
    if resumable(path,j):return dict(task_id=j['task_id'],status='already_current')
    state=json.loads(path.read_text())
    assert state['status'] in ['success','failed'] and state['identity']==entry['state']['identity'],j['task_id']
    cmd=[sys.executable,str(REPO/'rerun/real_data.py'),'job',j['cohort'],j['study'],str(j['chromosome'])]
    with (ROOT/'logs/real_data'/f'{j["task_id"]}.log').open('a') as h:code=subprocess.call(cmd,stdout=h,stderr=subprocess.STDOUT,cwd=REPO)
    return dict(task_id=j['task_id'],status='success' if code==0 and resumable(path,j) else 'failed',exit_code=code)

def main():
    lock=(ROOT/'control/targeted_real_recovery.lock').open('a');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    initial=json.loads((ROOT/'control/launch_real.json').read_text());old_pid=initial['pid']
    entries=json.loads((ROOT/'provenance/targeted_real_recovery_plan.json').read_text());states=[]
    with concurrent.futures.ThreadPoolExecutor(max_workers=64) as pool:
        for state in pool.map(one,entries):
            states.append(state);print(state,flush=True)
            atomic(ROOT/'provenance/targeted_real_recovery.json',dict(status='running',states=states,expected=len(entries)))
    atomic(ROOT/'provenance/targeted_real_recovery.json',dict(status='complete' if all(s['status'] in ['success','already_current'] for s in states) else 'failed',states=states,expected=len(entries)))
    while psutil.pid_exists(old_pid):
        try:
            if psutil.Process(old_pid).status()==psutil.STATUS_ZOMBIE:break
        except psutil.Error:break
        time.sleep(15)
    subprocess.run([sys.executable,str(REPO/'rerun/launch.py'),'real',sys.executable,'-u','rerun/real_data.py','schedule','--workers','120'],cwd=REPO,check=True)

if __name__=='__main__':main()
