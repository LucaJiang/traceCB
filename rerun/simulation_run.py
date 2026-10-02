"""Durable bounded/resumable setting pool; seeds stay within original main loops."""
import argparse,collections,concurrent.futures,csv,json,multiprocessing,os,pathlib,sys,time
from simulation_worker import ROOT,run_job

def main():
    import fcntl
    from identity import resumable
    lock=(ROOT/'control/simulation_scheduler.lock').open('a');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    p=argparse.ArgumentParser();p.add_argument('--workers',type=int,default=32);p.add_argument('--suites',nargs='+');a=p.parse_args()
    plan=json.loads((ROOT/'provenance/simulation/plan.json').read_text());jobs=plan['jobs']
    if a.suites:jobs=[j for j in jobs if j['suite'] in a.suites]
    started=time.time()
    def update():
        states=[]
        for j in plan['jobs']:
            f=ROOT/'provenance/simulation/jobs'/f'{j["id"]}.json'
            try:s=json.loads(f.read_text()) if f.exists() else j
            except json.JSONDecodeError:s=j
            states.append(s)
        cols=['id','suite','status','pid','exit_code','elapsed_seconds','cpu_seconds','max_rss_kb','log','command']
        path=ROOT/'simulation_job_manifest.csv';tmp=path.with_suffix('.tmp')
        with tmp.open('w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=cols);w.writeheader()
            for s in states:
                row={k:s.get(k,'') for k in cols};row['command']=json.dumps(s['argv']);w.writerow(row)
        tmp.replace(path)
        counts=dict(collections.Counter(s['status'] for s in states))
        status={'phase':'small_window_running','updated':time.time(),'pid':os.getpid(),'workers':a.workers,'start':started,'counts':counts}
        (ROOT/'simulation_status.json').write_text(json.dumps(status,indent=2));return counts
    pending=[]
    for j in jobs:
        f=ROOT/'provenance/simulation/jobs'/f'{j["id"]}.json'
        if resumable(f,j):continue
        pending.append(j)
    # Interleave suites to obtain early progress across every independent experiment.
    groups={s:[j for j in pending if j['suite']==s] for s in sorted(set(j['suite'] for j in pending))}
    ordered=[]
    while any(groups.values()):
        for group in groups.values():
            if group:ordered.append(group.pop(0))
    print('START',os.getpid(),len(ordered),update(),flush=True)
    with concurrent.futures.ProcessPoolExecutor(max_workers=a.workers,mp_context=multiprocessing.get_context('spawn')) as pool:
        futures={pool.submit(run_job,j):j for j in ordered}
        while futures:
            done,_=concurrent.futures.wait(futures,timeout=30,return_when=concurrent.futures.FIRST_COMPLETED)
            for f in done:
                j=futures.pop(f)
                try:s=f.result();print(s['id'],s['status'],s['elapsed_seconds'],flush=True)
                except BaseException as e:print('POOL_ERROR',j['id'],repr(e),flush=True);raise
            print('STATUS',update(),flush=True)
    counts=update();print('DONE',counts,flush=True)
    if counts.get('failed'):sys.exit(1)
if __name__=='__main__':main()
