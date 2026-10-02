"""Final audit of immutable scientific sources, full grids and input identities."""
import argparse,collections,hashlib,json,time
from pathlib import Path
from config import ROOT
from identity import atomic,digest,input_identity

def source_hash(folder):
    files=sorted((folder/'traceCB').rglob('*.py'))+sorted((folder/'simulation').rglob('*.py'))+sorted((folder/'simulation').rglob('*.sh'))
    return digest([('src/'+str(p.relative_to(folder)),hashlib.sha256(p.read_bytes()).hexdigest()) for p in files])

def main(wait=False):
    required=['real_full_validation.json','simulation/small_window_validation.json','simulation/chr22_validation.json']
    def ready():return all((ROOT/'provenance'/p).exists() and json.loads((ROOT/'provenance'/p).read_text())['status']=='complete' for p in required)
    while not ready():
        if not wait:raise RuntimeError('Formal completeness validations are not ready')
        time.sleep(30)
    from resource_budget import lease
    with lease('identity_full_validation',memory_gib=2,cpus=1):
        core=json.loads((ROOT/'provenance/core_freeze.json').read_text());real=json.loads((ROOT/'provenance/real_core_freeze.json').read_text())
        small=json.loads((ROOT/'provenance/small_core_freeze.json').read_text())
        assert source_hash(ROOT/'cache/source_stages/production_core_68c1b35/src')==core['source_hash']
        assert source_hash(Path(real['source_root']))==real['source_hash']
        assert source_hash(Path(small['source_root']))==small['source_hash']
        ih=input_identity();assert ih==core['input_manifest_hash']==real['input_manifest_hash']==small['input_manifest_hash']
        settings=json.loads((ROOT/'provenance/simulation/plan.json').read_text())['jobs']
        assert collections.Counter(j['suite'] for j in settings)=={'main':240,'robustness':66,'masked-omega':30,'tracecb2':240,'mashr':2,'power-gain':28}
        real_jobs=json.loads((ROOT/'provenance/real_jobs.json').read_text())
        assert len(real_jobs)==660 and len({(j['cohort'],j['study'],j['chromosome']) for j in real_jobs})==660
        assert collections.Counter(j['cohort'] for j in real_jobs)=={'EAS_eQTLGen':220,'EAS_GTEx':220,'AFR_eQTLGen':220}
        shards=json.loads((ROOT/'provenance/simulation/chr22_plan.json').read_text());assert len(shards)==6500
        assert collections.Counter(j['setting'] for j in shards)==dict.fromkeys(range(5),1300)
        records=[]
        def check(j,path,source,alternatives=()):
            state=json.loads(path.read_text());assert state['status']=='success'
            configs=[j,*alternatives]
            accepted={digest({'source':source,'job':{k:v for k,v in c.items() if k not in ('status','missing')},'input_manifest':ih}) for c in configs}
            assert state['identity'] in accepted,(str(path),state['identity'],accepted)
            records.append(dict(task_id=j.get('id',j.get('task_id')),identity=state['identity']))
        for j in settings:
            a=j['argv'];assert a[a.index('--nrep')+1]=='100' and a[a.index('--nsnp')+1]=='2000' and '--seed' in a
            check(j,ROOT/'provenance/simulation/jobs'/f'{j["id"]}.json',small['source_hash'])
        for j in shards:
            alternate=dict(j,artifact_path=str(ROOT/'results/simulation/chr22/parts'/j['id']))
            check(j,ROOT/'provenance/simulation/chr22_jobs'/f'{j["id"]}.json',core['source_hash'],[alternate])
        for j in real_jobs:check(j,Path(j['output'])/'job_state.json',real['source_hash'])
        checked_inputs=0;checked_hashes=0
        for manifest in ['real_input_manifest.json','simulation_input_manifest.json']:
            for e in json.loads((ROOT/'provenance'/manifest).read_text()):
                p=Path(e['path']);st=p.stat()
                assert str(p.resolve())==e['resolved_path'] and st.st_size==e['size'] and st.st_mtime_ns==e['mtime_ns'],str(p)
                if 'sha256' in e:
                    with p.open('rb') as h:assert hashlib.file_digest(h,'sha256').hexdigest()==e['sha256']
                    checked_hashes+=1
                checked_inputs+=1
        atomic(ROOT/'provenance/identity_full_validation.json',dict(status='complete',primary_tasks=len(records),scientific_source_hashes={'small_simulation':small['source_hash'],'chr22':core['source_hash'],'real_data':real['source_hash']},input_manifest_identity=ih,unchanged_input_entries=checked_inputs,content_hashes_checked=checked_hashes,producer_identity_records=records,chr22_metadata_alias='Only the derived artifact_path manifest field may be absent; both precise hashes recomputed.'))
    print('Verified 7766 primary task identities and unchanged frozen inputs',flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--wait',action='store_true');a=p.parse_args();main(a.wait)
