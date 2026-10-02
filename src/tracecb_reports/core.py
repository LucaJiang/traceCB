"""Core analytic checks, staged pilot results, resources and task coverage."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from .common import setup,finish,require

def main(result_root, **options):
    root=Path(result_root);setup()
    inputs=[require(root/'provenance/core_freeze.json'),require(root/'provenance/se_only_pilot.json'),require(root/'provenance/gmm_benchmark.json')]
    pilot=json.loads(inputs[1].read_text());bench=json.loads(inputs[2].read_text())
    inputs.extend([require(root/'provenance/small_core_freeze.json'),require(root/'provenance/real_core_freeze.json')])
    ld=np.linspace(1,5,20);n=100.;w=np.linspace(.5,1.5,20);y=1+.02*n*ld+.2*np.sin(np.arange(20))
    x=np.column_stack([np.ones(20),ld])*np.sqrt(w)[:,None];yw=((y-1)*np.sqrt(w))[:,None]
    b=np.sum(w*ld*(y-1))/np.sum(w*ld**2)
    bugres=yw-x@np.array([[1.],[b]])
    oldse=np.sqrt(float((bugres.T@bugres).item())/19*np.linalg.inv(x.T@x)[1,1])/n
    newse=np.sqrt(np.sum(w*(y-1-b*ld)**2)/19/np.sum(w*ld**2))/n
    scalar=pd.DataFrame({'stage':['Original','Fixed intercept'],'slope':[b/n,b/n],'SE':[oldse,newse]})
    fig,ax=plt.subplots(1,2,figsize=(10,3.5))
    ax[0].errorbar(scalar.stage,scalar.slope,yerr=1.96*scalar.SE,fmt='o',capsize=6,color='#2878b5');ax[0].axhline(.02,ls=':',color='gray');ax[0].set(title='Same WLS estimate; corrected uncertainty',ylabel='Slope with 1.96 × SE')
    ax[1].bar(['Inverse','Solve'],[bench['inverse']['median'],bench['solve']['median']],color=['#6c757d','#2878b5']);ax[1].set(title='30,000 tissue GMM evaluations',ylabel='Wall time (s), warmed median')
    tables={'scalar_wls_check':scalar,'se_only_pilot':pd.DataFrame([pilot['counts']])};figures={'core_validation':fig}
    lookup_path=require(root/'provenance/chr22_ld_lookup_benchmark.json');inputs.append(lookup_path)
    lookup=json.loads(lookup_path.read_text());assert lookup['status']=='passed'
    tables['chr22_LD_lookup_benchmark']=pd.DataFrame([
        dict(operation=name,seconds_for_32_genes=value['median_seconds'],
             exact_agreement=lookup['exact_array_equality'],scope=lookup['scope'])
        for name,value in lookup['measurements'].items()])
    records=[]
    for name,pattern,expected in [('real_data','results/real_data/*/QTD*/GMM/chr*/job_state.json',660),('small_window','provenance/simulation/jobs/sim_*.json',606),('chr22_shards','provenance/simulation/chr22_jobs/chr22_s*.json',6500)]:
        paths=list(root.glob(pattern));states=[json.loads(p.read_text()) for p in paths];inputs.extend(paths)
        records.append({'category':name,'expected':expected,'success':sum(s['status']=='success' for s in states),'failed':sum(s['status']=='failed' for s in states),'running':sum(s['status']=='running' for s in states)})
    tables['coverage']=pd.DataFrame(records)
    raw_samples=require(root/'control/resources/samples.jsonl')
    sample=root/'results/notebook_tables/core/resource_samples.jsonl';sample.parent.mkdir(parents=True,exist_ok=True)
    sample.write_bytes(raw_samples.read_bytes());inputs.append(sample)
    resource=pd.read_json(sample,lines=True);minutes=(resource.time-resource.time.min()).dt.total_seconds()/60 if pd.api.types.is_datetime64_any_dtype(resource.time) else (resource.time-resource.time.min())/60
    fig,axes=plt.subplots(1,2,figsize=(10,3.2))
    axes[0].plot(minutes,resource.reserved_cpus);axes[0].axhline(460,color='red',ls='--',label='CPU ceiling');axes[0].set(xlabel='Minutes from first resource sample',ylabel='Reserved logical CPUs');axes[0].legend()
    axes[1].plot(minutes,100*resource.host_memory_used/resource.effective_memory_limit);axes[1].axhline(90,color='red',ls='--');axes[1].set(xlabel='Minutes from first sample',ylabel='Effective memory used (%)',ylim=(0,100))
    figures['resource_budget']=fig
    tables['resource_peaks']=pd.DataFrame([{'peak_reserved_cpus':resource.reserved_cpus.max(),'peak_host_memory_percent':(100*resource.host_memory_used/resource.effective_memory_limit).max(),'minimum_disk_free_GiB':resource.disk_free.min()/2**30}])
    return finish(root,'core',figures,tables,inputs)
