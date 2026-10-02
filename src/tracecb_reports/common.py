from pathlib import Path
import hashlib,json
import matplotlib.pyplot as plt
import pandas as pd

COHORTS=['EAS_eQTLGen','EAS_GTEx','AFR_eQTLGen']
COLORS={'Original':'#6c757d','traceC':'#2878b5','traceCB':'#d95319','traceCB²':'#7651a8'}
METHODS={'z1_sumstat':'Original','z1_cross':'traceC','z1_tissue':'traceCB','z1_tracecb2':'traceCB²','pop1_sumstat':'Original','original_pop1':'Original','traceC_original':'traceC','traceCB_original':'traceCB'}

def setup():
    plt.rcParams.update({'figure.dpi':110,'savefig.dpi':180,'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.titlesize':11})

def finish(root,category,figures,tables,inputs):
    root=Path(root).resolve();out=root/'results/figures/notebooks'/category;out.mkdir(parents=True,exist_ok=True)
    data=root/'results/notebook_tables'/category;data.mkdir(parents=True,exist_ok=True)
    artifacts=[]
    for name,fig in figures.items():
        fig.tight_layout()
        for extension in ['png','pdf']:
            path=out/f'{name}.{extension}';fig.savefig(path,bbox_inches='tight')
            artifacts.append({'path':str(path),'category':category,'figure':name,'sha256':hashlib.sha256(path.read_bytes()).hexdigest()})
    for name,table in tables.items():table.to_csv(data/f'{name}.csv',index=False)
    manifest=[]
    for value in inputs:
        p=Path(value)
        if p.is_file():
            st=p.stat();manifest.append({'path':str(p.resolve()),'size':st.st_size,'mtime_ns':st.st_mtime_ns})
    identity=hashlib.sha256(json.dumps(manifest,sort_keys=True).encode()).hexdigest()
    record={'category':category,'status':'success','input_identity':identity,'inputs':manifest,'figures':artifacts,'tables':[str(data/f'{k}.csv') for k in tables]}
    (out/'manifest.json').write_text(json.dumps(record,indent=2))
    # Notebooks receive explicit displays, plus a small reusable return value.
    from IPython.display import display
    for name,table in tables.items():
        print(name);display(table.head(40))
    for fig in figures.values():display(fig);plt.close(fig)
    return record

def require(path):
    path=Path(path)
    if not path.is_file():raise FileNotFoundError(f'Required completed result: {path}')
    return path
