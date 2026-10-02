"""Execute deliverable notebooks in fresh kernels and verify rendered outputs."""
import argparse,fcntl,hashlib,json,os,time
from pathlib import Path
import nbformat
from nbclient import NotebookClient
from config import ROOT,REPO
from identity import atomic,digest

def execute(entry):
    source=Path(entry['source_path']);target=Path(entry['path'])
    target.parent.mkdir(parents=True,exist_ok=True)
    nb=nbformat.read(source,as_version=4)
    for cell in nb.cells:
        if cell.cell_type=='code':cell.outputs=[];cell.execution_count=None
    started=time.time()
    client=NotebookClient(nb,timeout=3600,kernel_name='tracecb-py312',allow_errors=False,resources={'metadata':{'path':str(REPO)}})
    try:
        client.execute()
    except BaseException:
        nbformat.write(nb,target.with_suffix('.failed.ipynb'))
        raise
    code=[c for c in nb.cells if c.cell_type=='code'];assert code and all(c.execution_count is not None for c in code)
    outputs=[o for c in code for o in c.outputs]
    assert not any(o.output_type=='error' for o in outputs)
    rendered=[o for o in outputs if o.output_type in ['display_data','execute_result']]
    assert any('image/png' in o.get('data',{}) for o in rendered),entry['category']
    assert any('text/html' in o.get('data',{}) for o in rendered),entry['category']
    category='replication_coloc' if entry['category']=='replication' else entry['category']
    manifest=ROOT/'results/figures/notebooks'/category/'manifest.json'
    artifacts=json.loads(manifest.read_text());assert artifacts['status']=='success'
    modules=[Path(entry['underlying_python']),REPO/'src/tracecb_reports/common.py']
    identity=digest({'module_hashes':[(str(p),hashlib.sha256(p.read_bytes()).hexdigest()) for p in modules],'input_identity':artifacts['input_identity'],'figures':artifacts['figures']})
    nb.metadata['tracecb']={'artifact_input_identity':identity,'category':entry['category'],'executed_utc':time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime())}
    nbformat.write(nb,target)
    # Keep the Git source notebooks lean; the manifest points to the exact
    # executed, rendered copies in the run-root deliverable directory.
    entry.update(status='success',elapsed_seconds=time.time()-started,artifact_input_identity=identity,figure_manifest=str(manifest),executed_code_cells=len(code),rendered_outputs=len(rendered),sha256=hashlib.sha256(target.read_bytes()).hexdigest())
    return entry

def main(categories):
    os.environ['JUPYTER_PATH']=str(ROOT/'envs/jupyter')
    data=json.loads((ROOT/'notebook_manifest.json').read_text())
    for entry in data['notebooks']:
        if categories and entry['category'] not in categories:continue
        from resource_budget import lease
        with lease('notebook_'+entry['category'],memory_gib=20,cpus=1):execute(entry)
        atomic(ROOT/'notebook_manifest.json',data)
        print(entry['category'],entry['status'],flush=True)
    index=['# 已执行 notebook 索引','', '每本 notebook 的图形与数据处理均由 Python main() 生成。']
    for entry in data['notebooks']:
        index.append(f"- [{Path(entry['path']).name}]({entry['path']}) — {entry['status']}；`{entry['python_module']}.main()`")
    (ROOT/'results/notebooks/INDEX.md').write_text('\n'.join(index)+'\n')
    atomic(ROOT/'provenance/notebook_execution.json',dict(status='complete' if all(e['status']=='success' for e in data['notebooks']) else 'in_progress',notebooks=data['notebooks']))

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--categories',nargs='*');a=p.parse_args()
    with (ROOT/'control/notebook_execution.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        main(a.categories)
