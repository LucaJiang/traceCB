"""Validate completed shards while production continues; finalizer reuses locks/cache."""
import concurrent.futures,csv,json,time
from simulation_chr22_finalize import ROOT,validate
from resource_budget import lease
from identity import atomic

def main():
    jobs=json.loads((ROOT/'provenance/simulation/chr22_plan.json').read_text());byid={j['id']:j for j in jobs};done=set()
    cache=ROOT/'provenance/simulation/chr22_validation'
    done.update(p.stem for p in cache.glob('*.json'))
    with concurrent.futures.ProcessPoolExecutor(max_workers=8) as pool:
        while len(done)<6500:
            with (ROOT/'simulation_chr22_job_manifest.csv').open() as h:
                ready=[byid[s['id']] for s in csv.DictReader(h) if s['status']=='success' and s['id'] not in done]
            if not ready:time.sleep(30);continue
            with lease('chr22_incremental_validation',memory_gib=32,cpus=8):
                for result in pool.map(validate,ready[:128]):done.add(result['id'])
            atomic(ROOT/'provenance/simulation/chr22_prevalidation.json',dict(status='complete' if len(done)==6500 else 'in_progress',validated_shards=len(done),updated=time.time()))
            print('Validated',len(done),'of 6500 shards',flush=True)

if __name__=='__main__':main()
