"""Seed-preserving chr22 shards using the supplied simulation driver."""
import argparse,collections,concurrent.futures,contextlib,csv,functools,json,multiprocessing,os,pathlib,pickle,resource,sys,time,traceback
REPO=pathlib.Path(__file__).resolve().parents[1];ROOT=pathlib.Path(os.environ.get('TRACECB_RUN_ROOT','/home/wjiang49/traceCB_core_rerun_20261002'));INPUT=ROOT/'results/simulation/chr22/inputs/chr22_eqtl'
SOURCE=ROOT/'cache/source_stages/production_core_68c1b35/src'
os.environ['TRACECB_SCIENCE_SOURCE_ROOT']=str(SOURCE)
for k in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS','NUMBA_NUM_THREADS']:os.environ[k]='1'
os.environ['NUMBA_CACHE_DIR']=str(ROOT/'cache/simulation/chr22_numba')
sys.path[:0]=[str(SOURCE/'simulation/chr22'),str(SOURCE)]
import traceCB, traceCB.ldsc
assert pathlib.Path(traceCB.__file__).resolve()==SOURCE/'traceCB/__init__.py'
assert pathlib.Path(traceCB.ldsc.__file__).resolve()==SOURCE/'traceCB/ldsc.py'
import simulate as sim
import numpy as np
ROWS=None;GROUPS=None;LD=None
ORIGINAL_LOAD=sim.load_snp_gene;ORIGINAL_GROUP=sim.group_snp_gene_rows;ORIGINAL_LD=sim.SldxrGeneLD

def inputargs():
 return ['--pop1_plink_prefix','/home/wjiang49/group/wjiang49/data/wg_ukb/height_merge_qc2_chr22','--pop2_plink_prefix','/home/wjiang49/OTC/data/raw/ukbb/height_ukb_50k_chr22','--snp_gene',str(INPUT/'chr22.snp_gene_500kb.tsv'),'--pop2_flip_snps',str(INPUT/'chr22.pop2_flip_to_pop1.txt'),'--ld_pop1',str(INPUT/'ld_harmonized/TAR_AUX_std_chr22_pop1.gz'),'--ld_pop2',str(INPUT/'ld_harmonized/TAR_AUX_std_chr22_pop2.gz'),'--ld_cross',str(INPUT/'ld_harmonized/TAR_AUX_std_chr22_te.gz')]

def cached_load(*args):
 global ROWS
 if ROWS is None:ROWS=ORIGINAL_LOAD(*args)
 return ROWS

def cached_group(rows):
 global GROUPS
 if GROUPS is None:GROUPS=ORIGINAL_GROUP(rows)
 return GROUPS

class CompactLD:
 def __init__(self,*args):
  global LD
  if LD is None:
   with (ROOT/'cache/simulation/chr22_ld_compact.pkl').open('rb') as f:LD=pickle.load(f)
 def get(self,gene,snps):
  stored,vals=LD[gene]
  assert snps==stored,'SNP ordering differs from original SldxrGeneLD.get'
  return vals

def run(job):
    from resource_budget import lease
    with lease(job['id'], memory_gib=4):
        return _run(job)

def _run(job):
 t=time.time();cpu=time.process_time();state=dict(job,pid=os.getpid(),start=t,status='running')
 from identity import atomic,job_identity
 d=ROOT/'provenance/simulation/chr22_jobs';d.mkdir(exist_ok=True);statepath=d/f'{job["id"]}.json'
 state.update(identity=job_identity(job),attempt=1+(json.loads(statepath.read_text()).get('attempt',0) if statepath.exists() else 0));atomic(statepath,state)
 log=ROOT/'logs/simulation'/f'{job["id"]}.log'
 try:
  with log.open('a') as h,contextlib.redirect_stdout(h),contextlib.redirect_stderr(h):
   print('COMMAND',json.dumps(job['argv']),flush=True)
   sim.load_snp_gene=cached_load;sim.group_snp_gene_rows=cached_group;sim.SldxrGeneLD=CompactLD
   args=sim.parse_args(job['argv'][1:])
   for setting in sim.iter_setting_args(args):sim.run_single_simulation(setting)
  state['status']='success';state['exit_code']=0
 except BaseException:
  with log.open('a') as h:traceback.print_exc(file=h)
  state['status']='failed';state['exit_code']=1
 state.update(elapsed_seconds=time.time()-t,cpu_seconds=time.process_time()-cpu,max_rss_kb=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,log=str(log.relative_to(ROOT)))
 atomic(statepath,state);return state

def prepare():
 rows=cached_load(INPUT/'chr22.snp_gene_500kb.tsv',False);groups=cached_group(rows)
 ld=ORIGINAL_LD(*[INPUT/f'ld_harmonized/TAR_AUX_std_chr22_{s}.gz' for s in ['pop1','pop2','te']])
 compact={}
 for gene,rs in groups:
  snps=[r['snp'] for r in rs];vals=ld.get(gene,snps)
  # Verify the memory-saving column-first lookup against the original indexing.
  row_idx=[ld.snp_to_row[s] for s in snps]
  if len(compact)<5:
   for frame,val in zip([ld.pop1,ld.pop2,ld.cross],vals):np.testing.assert_array_equal(frame.iloc[row_idx][gene].to_numpy(dtype=np.float64),val)
  compact[gene]=(snps,vals)
 with (ROOT/'cache/simulation/chr22_ld_compact.pkl').open('wb') as f:pickle.dump(compact,f,protocol=5)
 eligible=[(g,len(rs)) for g,rs in groups if len(rs)>=100]
 (ROOT/'provenance/simulation/chr22_genes.json').write_text(json.dumps(eligible))
 print('Prepared',len(eligible),'genes',sum(n for _,n in eligible),'SNP-gene rows',flush=True)

def plan():
 source=json.loads((ROOT/'provenance/simulation/plan.json').read_text())['downstream'];cmds=[x for x in source if x['suite']=='chr22']
 n=len(json.loads((ROOT/'provenance/simulation/chr22_genes.json').read_text()));jobs=[]
 # One replicate x 100 genes per shard. Architecture assignment uses all genes.
 for setting,cmd in enumerate(cmds):
  for rep in range(100):
   for start in range(0,n,100):
    argv=cmd['argv'].copy()+inputargs()+['--rep_start',str(rep),'--gene_start',str(start),'--gene_stop',str(min(start+100,n))]
    jobid=f'chr22_s{setting}_r{rep:03d}_g{start:04d}'
    argv[argv.index('--out_dir')+1]=str(ROOT/'results/simulation/chr22/parts'/jobid)
    argv[argv.index('--nrep')+1]='1'
    jobs.append({'id':jobid,'suite':'chr22','setting':setting,'rep':rep,'gene_start':start,'gene_stop':min(start+100,n),'argv':argv,'status':'pending'})
 (ROOT/'provenance/simulation/chr22_plan.json').write_text(json.dumps(jobs,indent=2));print(len(jobs),'shards',n,'genes')

def benchmark():
 source=json.loads((ROOT/'provenance/simulation/plan.json').read_text())['downstream'];cmd=next(x for x in source if x['suite']=='chr22')['argv']
 args=cmd.copy()+inputargs()+['--max_genes','4']
 args[args.index('--nrep')+1]='2';args[args.index('--out_dir')+1]=str(ROOT/'results/simulation/_benchmark/chr22_unsharded')
 base=run({'id':'chr22_benchmark_unsharded','argv':args});print(json.dumps(base),flush=True)
 for rep in range(2):
  for start in [0,2]:
   argv=args.copy()+['--rep_start',str(rep),'--gene_start',str(start),'--gene_stop',str(start+2)]
   argv[argv.index('--nrep')+1]='1';argv[argv.index('--out_dir')+1]=str(ROOT/f'results/simulation/_benchmark/chr22_shard_{rep}_{start}')
   print(json.dumps(run({'id':f'chr22_benchmark_{rep}_{start}','argv':argv})),flush=True)
 import pandas as pd
 basepath=next((ROOT/'results/simulation/_benchmark/chr22_unsharded').glob('*/snp_results.csv.gz'))
 expected=pd.read_csv(basepath);parts=[];summaries=[]
 for path in sorted((ROOT/'results/simulation/_benchmark').glob('chr22_shard_*/*/snp_results.csv.gz')):
  parts.append(pd.read_csv(path));summaries.append(pd.read_csv(path.parent/'gene_summary.csv'))
 actual=pd.concat(parts,ignore_index=True)
 keys=['rep','gene_id','snp'];pd.testing.assert_frame_equal(expected.sort_values(keys).reset_index(drop=True),actual.sort_values(keys).reset_index(drop=True),check_exact=True)
 exp_summary=pd.read_csv(basepath.parent/'gene_summary.csv');act_summary=pd.concat(summaries,ignore_index=True)
 keys=['rep','gene_id','method'];pd.testing.assert_frame_equal(exp_summary.sort_values(keys).reset_index(drop=True),act_summary.sort_values(keys).reset_index(drop=True),check_exact=True)
 out={'status':'passed','snp_rows':len(expected),'gene_method_rows':len(exp_summary),'exact_dataframe_equality':True,'replicates':[0,1],'gene_shards':[[0,2],[2,4]]}
 (ROOT/'provenance/simulation/chr22_shard_validation.json').write_text(json.dumps(out,indent=2));print(out)

def pool(workers):
 import fcntl
 lock=(ROOT/'control/chr22_scheduler.lock').open('a');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
 jobs=json.loads((ROOT/'provenance/simulation/chr22_plan.json').read_text());pending=[]
 for j in jobs:j['artifact_path']=str(ROOT/'results/simulation/chr22/parts'/j['id'])
 def update():
  states=[]
  for j in jobs:
   f=ROOT/'provenance/simulation/chr22_jobs'/f'{j["id"]}.json'
   try:s=json.loads(f.read_text()) if f.exists() else j
   except json.JSONDecodeError:s=j
   s['artifact_path']=str(ROOT/'results/simulation/chr22/parts'/j['id']);states.append(s)
  cols=['id','suite','status','setting','rep','gene_start','gene_stop','pid','exit_code','elapsed_seconds','cpu_seconds','max_rss_kb','log','artifact_path']
  manifest=ROOT/'simulation_chr22_job_manifest.csv';tmp=manifest.with_suffix('.tmp')
  with tmp.open('w',newline='') as f:
   w=csv.DictWriter(f,fieldnames=cols,extrasaction='ignore');w.writeheader();w.writerows(states)
  tmp.replace(manifest)
  counts=dict(collections.Counter(x['status'] for x in states));(ROOT/'provenance/simulation/chr22_status.json').write_text(json.dumps({'pid':os.getpid(),'workers':workers,'updated':time.time(),'counts':counts},indent=2));return counts
 for j in jobs:
  f=ROOT/'provenance/simulation/chr22_jobs'/f'{j["id"]}.json'
  from identity import resumable
  if not resumable(f,j):pending.append(j)
 print('START',os.getpid(),len(pending),update(),flush=True)
 with concurrent.futures.ProcessPoolExecutor(max_workers=workers,mp_context=multiprocessing.get_context('spawn')) as p:
  queue=iter(pending);futures={}
  def fill():
   while len(futures)<workers*2:
    try:j=next(queue)
    except StopIteration:break
    futures[p.submit(run,j)]=j
  fill()
  last=0
  while futures:
   done,_=concurrent.futures.wait(futures,timeout=30,return_when=concurrent.futures.FIRST_COMPLETED)
   for f in done:
    j=futures.pop(f);s=f.result();print(j['id'],s['status'],round(s['elapsed_seconds'],2),flush=True)
   fill()
   if time.time()-last>30:print('STATUS',update(),flush=True);last=time.time()
 counts=update();print('DONE',counts,flush=True)
 if counts.get('failed'):raise SystemExit(1)

if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('command',choices=['prepare','plan','benchmark','run']);p.add_argument('--workers',type=int,default=32);a=p.parse_args()
 if a.command=='prepare':prepare()
 elif a.command=='plan':plan()
 elif a.command=='benchmark':benchmark()
 else:pool(a.workers)
