import argparse,csv,fcntl,json,pathlib,subprocess,sys,time
REPO=pathlib.Path(__file__).resolve().parents[1];ROOT=pathlib.Path('/home/wjiang49/traceCB_core_rerun_20261002')
lock=(ROOT/'provenance/simulation/figure_runner.lock').open('a')
fcntl.flock(lock,fcntl.LOCK_EX)
plan=json.loads((ROOT/'provenance/simulation/plan.json').read_text())
figs=[dict(f,id=f'simfig_{i:02d}',status='pending') for i,f in enumerate(plan['figures'])]
extra_mashr=next(f for f in figs if f['suite']=='mashr').copy()
extra_mashr.update(id='simfig_mashr_p08',argv=extra_mashr['argv']+['--propt','0.8'],reason='Additional original-script panel covering the second configured mashr setting.')
figs.append(extra_mashr)
figs.append({'id':'simfig_ld','suite':'reference','status':'pending','argv':['src/simulation/plot_ld_window.py','--pop1-geno','/home/wjiang49/traceCB/data/simulation/EAS_n5000_chr22_loci29.npy','--pop2-geno','/home/wjiang49/traceCB/data/simulation/EUR_n20000_chr22_loci29.npy','--snp-txt','/home/wjiang49/group/wjiang49/data/traceCB_simulation/EAS_n5000_chr22_loci29.txt','--out-dir',str(ROOT/'results/figures/simulation/ld_window')]})
figs.append({'id':'simfig_archived','suite':'archived','status':'not_applicable','argv':['src/simulation/chr22/plot_paper_grid.py'],'reason':'Archived 16-setting reconstruction requires archived source statistics and exact equality; current curated corrected suite is 5 scenarios. No legacy derived statistics substituted.'})
statefile=ROOT/'provenance/simulation/figure_state.json'
if statefile.exists():
 old={f['id']:f for f in json.loads(statefile.read_text())}
 figs=[old.get(f['id'],f) for f in figs]
for f in figs:
 if f['suite']=='chr22' and '--egene_max_z_cache' not in f['argv']:f['argv'].append('--egene_max_z_cache')
 if f['id']=='simfig_ld' and '--index-only' not in f['argv']:
  i=f['argv'].index('--snp-txt');del f['argv'][i:i+2]
  f['argv'].append('--index-only')
 argv=f['argv']
 if '--omega' in argv:
  f['mode']='true_omega' if argv[argv.index('--omega')+1]=='true' else 'estimated_omega'
 else:
  f['mode']={'chr22':'estimated_omega','masked-omega':'estimated_omega','mashr':'mashr_simulated_true_effects','reference':'unchanged_genotype_LD_reference','archived':'archived_only_not_rerun'}[f['suite']]
def write():
 temporary=statefile.with_suffix('.json.tmp');temporary.write_text(json.dumps(figs,indent=2));temporary.replace(statefile)
 with (ROOT/'simulation_figure_manifest.csv').open('w',newline='') as h:
  w=csv.DictWriter(h,fieldnames=['id','suite','mode','script','status','artifacts','command','reason']);w.writeheader()
  for f in figs:w.writerow({'id':f['id'],'suite':f['suite'],'mode':f['mode'],'script':f['argv'][0],'status':f['status'],'artifacts':json.dumps(f.get('artifacts',[])),'command':json.dumps(f['argv']),'reason':f.get('reason','')})
write()
p=argparse.ArgumentParser();p.add_argument('--suites',nargs='+');p.add_argument('--workers',type=int,default=1);a=p.parse_args()
if a.suites:
 if 'masked-omega' in a.suites:
  import pandas as pd
  from simulation_validate import match_dir
  jobs=[j for j in plan['jobs'] if j['suite']=='masked-omega']
  frames=[pd.read_csv(match_dir(j)/'replicate_metrics.csv') for j in jobs]
  combined=pd.concat(frames,ignore_index=True)
  assert len(jobs)==30 and len(combined)==18000
  assert not combined.duplicated(['h1sq','h2sq','gc','n1','n2','nt','nsnp','propt','pcausal','rep','method']).any()
  target=ROOT/'results/simulation/masked-omega/alpha_masked_omega_estomega_gc0_h2sq_pcausal_propt'
  target.mkdir(exist_ok=True)
  temporary=target/'replicate_metrics.csv.tmp';combined.to_csv(temporary,index=False);temporary.replace(target/'replicate_metrics.csv')
 queue=[f for f in figs if f['suite'] in a.suites and f['status'] not in ['success','not_applicable']]
 active=[]
 while queue or active:
  while queue and len(active)<a.workers:
   ready=[f for f in queue if f['id']!='simfig_22' or all(next(x for x in figs if x['id']==dep)['status']=='success' for dep in ['simfig_20','simfig_21'])]
   if not ready:
    if not active:raise RuntimeError('Figure prerequisites failed: '+str([f['id'] for f in queue]))
    break
   f=ready[0];queue.remove(f)
   command=ROOT/'provenance/simulation'/f"plot_command_{f['id']}.json";command.write_text(json.dumps(f))
   log_path=ROOT/'logs/simulation'/f"figure_{f['id']}.log"
   if log_path.exists():
    archive=ROOT/'provenance/job_attempts'/f['id'];archive.mkdir(parents=True,exist_ok=True)
    (archive/f'plot_{time.time_ns()}.log').write_bytes(log_path.read_bytes())
   log=log_path.open('w')
   proc=subprocess.Popen([sys.executable,str(REPO/'rerun/simulation_plot_worker.py'),str(command)],cwd=REPO,stdout=log,stderr=subprocess.STDOUT)
   f.update(status='running',pid=proc.pid);active.append((f,proc,log,time.time()));write()
  completed=[job for job in active if job[1].poll() is not None]
  for f,proc,log,start in completed:
   log.close();f['status']='success' if proc.returncode==0 else 'failed';f['elapsed_seconds']=time.time()-start
   record=ROOT/'provenance/simulation'/f"figure_{f['id']}.json"
   if record.exists():f['artifacts']=[x['file'] for x in json.loads(record.read_text())]
   write();print(f['id'],f['status'],flush=True)
  # Remove only the exact jobs whose exit status was processed above. A second
  # poll could lose a child that finishes between the two list comprehensions.
  completed_ids={job[0]['id'] for job in completed}
  active=[job for job in active if job[0]['id'] not in completed_ids]
  if active:time.sleep(2)
 if any(f['status']=='failed' for f in figs if f['suite'] in a.suites):raise SystemExit(1)
