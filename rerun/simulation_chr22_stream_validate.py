"""Validate immutable completed shards while the remaining simulations run."""
import argparse,concurrent.futures,csv,json,pathlib,time,traceback
from simulation_chr22_finalize import ROOT,validate
P=ROOT/'provenance/simulation';jobs=json.loads((P/'chr22_plan.json').read_text());by_id={j['id']:j for j in jobs}
p=argparse.ArgumentParser();p.add_argument('--newest',action='store_true');p.add_argument('--workers',type=int,default=4);p.add_argument('--status-file',default='chr22_stream_validation_status.json');args=p.parse_args()
assert pathlib.Path(args.status_file).name==args.status_file
cache=P/'chr22_validation';cache.mkdir(exist_ok=True)
validated={f.stem for f in cache.glob('chr22_s*.json') if json.loads(f.read_text())['status']=='success'}
active={};queue=[];queued=set();last_scan=0;last_status=0;start=time.time()
def status(phase,**more):
 state={'status':phase,'validated_shards':len(validated),'expected_shards':6500,'workers':args.workers,'newest_first':args.newest,'started':start,'updated':time.time(),**more}
 target=P/args.status_file;temp=target.with_suffix('.tmp');temp.write_text(json.dumps(state,indent=2));temp.replace(target)
with concurrent.futures.ProcessPoolExecutor(max_workers=args.workers) as pool:
 while len(validated)<6500:
  if time.time()-last_scan>30:
   with (ROOT/'simulation_chr22_job_manifest.csv').open() as h:states=list(csv.DictReader(h))
   inflight=set(active.values())
   known=validated|inflight|queued
   for s in states:
    id=s['id']
    if s['status']=='success' and id not in known:queue.append(id);queued.add(id);known.add(id)
   last_scan=time.time()
  while queue and len(active)<args.workers*2:
   id=queue.pop(-1 if args.newest else 0);queued.remove(id);active[pool.submit(validate,by_id[id])]=id
  if active:
   done,_=concurrent.futures.wait(active,timeout=5,return_when=concurrent.futures.FIRST_COMPLETED)
   for future in done:
    id=active.pop(future)
    try:result=future.result();assert result['status']=='success';validated.add(id)
    except BaseException:
     status('failed',job=id,error=traceback.format_exc());raise
  else:time.sleep(10)
  if time.time()-last_status>30:status('running',queued=len(queue),inflight=len(active));print('VALIDATED',len(validated),flush=True);last_status=time.time()
status('complete');print('All6500shards validated',flush=True)
