"""Validate completed chr22 shards and rebuild the original five run directories."""
import argparse,concurrent.futures,csv,fcntl,gzip,json,os,pathlib,shutil,subprocess,sys,time,zlib
ROOT=pathlib.Path('/home/wjiang49/traceCB_core_rerun_20261002')
os.environ['TRACECB_SCIENCE_SOURCE_ROOT']=str(ROOT/'cache/source_stages/production_core_68c1b35/src')
for k in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS']:os.environ[k]='1'
import numpy as np,pandas as pd

def validate(job):
 cache_dir=ROOT/'provenance/simulation/chr22_validation';cache_dir.mkdir(exist_ok=True)
 with (cache_dir/f'{job["id"]}.lock').open('a') as lock:
  fcntl.flock(lock,fcntl.LOCK_EX)
  return validate_locked(job)

def validate_locked(job):
 from identity import resumable
 job=dict(job,artifact_path=str(ROOT/'results/simulation/chr22/parts'/job['id']))
 assert resumable(ROOT/'provenance/simulation/chr22_jobs'/f'{job["id"]}.json',job),job['id']
 cache=ROOT/'provenance/simulation/chr22_validation'/f'{job["id"]}.json';cache.parent.mkdir(exist_ok=True)
 if cache.exists():return json.loads(cache.read_text())
 state=json.loads((ROOT/'provenance/simulation/chr22_jobs'/f'{job["id"]}.json').read_text());assert state['status']=='success'
 dirs=list((ROOT/'results/simulation/chr22/parts'/job['id']).iterdir());assert len(dirs)==1;p=dirs[0]
 summary=pd.read_csv(p/'gene_summary.csv',keep_default_na=False,na_values=['','nan','NaN']);n=job['gene_stop']-job['gene_start'];assert len(summary)==n*5
 assert set(summary.rep)=={job['rep']};assert not summary.duplicated(['rep','gene_id','method']).any();assert set(summary.method)=={'pop1_sumstat','traceC','traceCB','meta','meta_tissue'}
 expected_rows=int(summary[summary.method=='pop1_sumstat'].nsnp_gene.sum())
 zcols=['z1_sumstat','z1_cross','z1_tissue','z2_sumstat','z2_cross','z2_tissue','zt_sumstat','z_meta','z_metatissue']
 d=pd.read_csv(p/'snp_results.csv.gz',usecols=['rep','gene_id','architecture','causal_pop1','causal_pop2']+zcols,keep_default_na=False)
 assert len(d)==expected_rows;assert set(d.rep)=={job['rep']};assert d.gene_id.nunique()==n
 assert np.isfinite(d[zcols]).all().all();assert set(d.causal_pop1.unique())<={0,1};assert set(d.causal_pop2.unique())<={0,1}
 for key in ['power_shared','power_pop1_specific','alpha_null','alpha_pop2_specific','fpr_noncausal']:
  vals=summary[key].dropna();assert ((vals>=0)&(vals<=1)).all()
 # Independent eGene sufficient statistic retained as a check on the raw SNP file.
 d[zcols]=d[zcols].abs();maxz=d.groupby(['rep','gene_id','architecture'],sort=False)[zcols].max();maxz.to_csv(p/'gene_max_abs_z.csv')
 out={'id':job['id'],'status':'success','runname':p.name,'path':str(p),'rep':job['rep'],'genes':n,'snp_rows':len(d),'summary_rows':len(summary),'snp_bytes':(p/'snp_results.csv.gz').stat().st_size,'nonfinite_z':0}
 cache.write_text(json.dumps(out,indent=2));return out

def append_gzip_without_header(src,dest,header):
 # Original append_rows emits one gzip member per gene. Recompress only the
 # first member, removing its CSV header; copy all other members unchanged.
 with src.open('rb') as f:
  decompressor=zlib.decompressobj(31);data=bytearray()
  while not decompressor.eof:
   block=f.read(65536)
   if not block:raise ValueError(f'Truncated gzip member {src}')
   data.extend(decompressor.decompress(block))
  first,sep,rest=bytes(data).partition(b'\n');assert first==header,(src,first[:50],header[:50])
  dest.write(gzip.compress(rest,compresslevel=6,mtime=0))
  dest.write(decompressor.unused_data)
  shutil.copyfileobj(f,dest,1024*1024)

def main():
 parser=argparse.ArgumentParser();parser.add_argument('--workers',type=int,default=64);args=parser.parse_args()
 assert args.workers>0
 jobs=json.loads((ROOT/'provenance/simulation/chr22_plan.json').read_text())
 assert all(json.loads((ROOT/'provenance/simulation/chr22_jobs'/f'{j["id"]}.json').read_text())['status']=='success' for j in jobs),'Unfinished shards'
 validated=[]
 with concurrent.futures.ProcessPoolExecutor(max_workers=args.workers) as p:
  for i,s in enumerate(p.map(validate,jobs),1):
   validated.append(s)
   if i%50==0:print('VALIDATED',i,'/',len(jobs),flush=True)
 outroot=ROOT/'results/simulation/chr22';summary=[];mc_records=[]
 for runname in dict.fromkeys(x['runname'] for x in validated):
  group=[s for s in validated if s['runname']==runname];out=outroot/runname;out.mkdir(exist_ok=True)
  assert len(group)==1300;assert sum(s['genes'] for s in group)==122800;assert {s['rep'] for s in group}==set(range(100))
  for filename in ['gene_summary.csv','gene_max_abs_z.csv']:
   tmp=out/(filename+'.tmp')
   with tmp.open('wb') as dest:
    for i,s in enumerate(group):
     with (pathlib.Path(s['path'])/filename).open('rb') as f:
      first=f.readline()
      if i==0:dest.write(first)
      shutil.copyfileobj(f,dest,1024*1024)
   tmp.replace(out/filename)
  for filename in ['gene_snp_counts.csv','gene_architecture.tsv']:
   frames=[pd.read_csv(pathlib.Path(s['path'])/filename,sep='\t' if filename.endswith('.tsv') else ',',keep_default_na=False) for s in group if s['rep']==0]
   pd.concat(frames,ignore_index=True).to_csv(out/filename,index=False,sep='\t' if filename.endswith('.tsv') else ',')
  from scipy.stats import t
  metrics=['power_shared','power_pop1_specific','alpha_null','alpha_pop2_specific','fpr_noncausal']
  gene_summary=pd.read_csv(out/'gene_summary.csv',keep_default_na=False,na_values=['','nan','NaN'])
  expected_genes={gene for gene,_ in json.loads((ROOT/'provenance/simulation/chr22_genes.json').read_text())}
  target=gene_summary.loc[gene_summary.method=='pop1_sumstat',['rep','gene_id']]
  assert not target.duplicated(['rep','gene_id']).any()
  assert set(target.gene_id)==expected_genes
  assert target.groupby('rep').size().eq(len(expected_genes)).all()
  max_table=pd.read_csv(out/'gene_max_abs_z.csv',usecols=['rep','gene_id'],keep_default_na=False)
  pd.testing.assert_frame_equal(target.sort_values(['rep','gene_id']).reset_index(drop=True),max_table.sort_values(['rep','gene_id']).reset_index(drop=True),check_exact=True)
  rep_rates=gene_summary.groupby(['rep','architecture','method'],observed=True)[metrics].mean().reset_index()
  for (architecture,method), block in rep_rates.groupby(['architecture','method'],observed=True):
   for metric in metrics:
    values=block[metric].dropna().to_numpy()
    if not len(values):continue
    assert len(values)==100
    mean=float(values.mean());se=float(values.std(ddof=1)/10);half=float(t.ppf(.975,99))*se
    mc_records.append({'runname':runname,'architecture':architecture,'method':method,'metric':metric,'nrep':100,'mean':mean,'mc_se':se,'ci_low':max(0,mean-half),'ci_high':min(1,mean+half),'weighting':'gene_mean within each replicate'})
  totalbytes=sum(s['snp_bytes'] for s in group)
  assert shutil.disk_usage(ROOT).free>200*2**30+totalbytes,'Disk reserve would be violated'
  tmp=out/'snp_results.csv.gz.tmp'
  with tmp.open('wb') as dest:
   first=pathlib.Path(group[0]['path'])/'snp_results.csv.gz'
   with gzip.open(first,'rb') as f:header=f.readline().rstrip(b'\n')
   with first.open('rb') as f:shutil.copyfileobj(f,dest,1024*1024)
   for s in group[1:]:append_gzip_without_header(pathlib.Path(s['path'])/'snp_results.csv.gz',dest,header)
  tmp.replace(out/'snp_results.csv.gz')
  subprocess.run(['gzip','-t',str(out/'snp_results.csv.gz')],check=True)
  pd.DataFrame(group).to_csv(out/'shard_manifest.csv',index=False)
  summary.append({'runname':runname,'shards':len(group),'replicates':100,'genes_per_replicate':1228,'snp_rows':sum(s['snp_rows'] for s in group),'summary_rows':sum(s['summary_rows'] for s in group),'gzip_integrity':'passed','status':'success'})
  print('MERGED',summary[-1],flush=True)
 pd.DataFrame(mc_records).to_csv(outroot/'monte_carlo_summary.csv',index=False)
 result={'status':'complete','shards':len(validated),'gene_simulations':sum(s['genes'] for s in validated),'snp_rows':sum(s['snp_rows'] for s in validated),'nonfinite_z':0,'gene_coverage':'Every configured gene occurs exactly once per replicate and method; raw-SNP-derived gene keys exactly match summary keys.','settings':summary,'structural_nan':'Power fields are undefined outside matching causal architectures; alpha fields outside null architectures. These expected NaNs were retained.'}
 (ROOT/'provenance/simulation/chr22_validation.json').write_text(json.dumps(result,indent=2));print(result)
if __name__=='__main__':main()
