"""Run supplied plotting entry points and expand axes only upon observed clipping."""
import ast,fcntl,functools,hashlib,json,os,pathlib,pickle,runpy,sys
REPO=pathlib.Path(__file__).resolve().parents[1];ROOT=pathlib.Path('/home/wjiang49/traceCB_core_rerun_20261002')
for k in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS']:os.environ[k]='1'
os.environ['MPLCONFIGDIR']=str(ROOT/'cache/simulation/matplotlib')
import matplotlib
matplotlib.use('Agg')
import numpy as np
from matplotlib.figure import Figure
from matplotlib.container import BarContainer
original_save=Figure.savefig
records=[]
def save(self,fname,*a,**kw):
    destination=pathlib.Path(fname).resolve()
    assert destination.is_relative_to(ROOT/'results'),f'Unsafe figure destination: {destination}'
    changed=[];data_axes=[]
    for i,ax in enumerate(self.axes):
        lo,hi=ax.get_ylim();dlo,dhi=ax.dataLim.intervaly
        bars=[container for container in ax.containers if isinstance(container,BarContainer)]
        if bars:
            # The original manuscript intentionally truncates some bar axes.
            # Include the estimates and error bars, not each rectangle's zero
            # baseline, when deciding whether corrected results are clipped.
            ys=[patch.get_y()+patch.get_height() for container in bars for patch in container.patches]
            for line in ax.lines:ys.extend(np.asarray(line.get_ydata(),dtype=float).ravel())
            for collection in ax.collections:
                if hasattr(collection,'get_segments'):
                    for segment in collection.get_segments():
                        if len(segment):ys.extend(np.asarray(segment)[:,1])
            finite=np.asarray(ys,dtype=float);finite=finite[np.isfinite(finite)]
            if len(finite):dlo,dhi=float(finite.min()),float(finite.max())
        if np.isfinite([dlo,dhi]).all() and lo<hi and (dlo<lo-1e-8 or dhi>hi+1e-8):
            pad=max((dhi-dlo)*.03,.005)
            newlo=min(lo,dlo-pad);newhi=max(hi,dhi+pad)
            if 0<=dlo<=dhi<=1:newlo=max(0,newlo);newhi=min(1,newhi)
            ax.set_ylim(newlo,newhi);changed.append({'axis':i,'old':[lo,hi],'new':[newlo,newhi],'data':[dlo,dhi]})
        if np.isfinite([dlo,dhi]).all():data_axes.append({'axis':i,'observed_y':[dlo,dhi],'display_y':list(ax.get_ylim())})
    assert data_axes,f'No finite plotted data axes in {fname}'
    records.append({'file':str(destination),'expanded_limits':changed,'data_axes':data_axes})
    result=original_save(self,fname,*a,**kw)
    return result
Figure.savefig=save
cmd=json.loads(pathlib.Path(sys.argv[1]).read_text())
sys.argv=cmd['argv'];sys.path.insert(0,str((REPO/sys.argv[0]).parent));sys.path.insert(0,str(REPO/'src'))
script=REPO/sys.argv[0]
if script.name in {'plot_results.py','plot_tracecb2.py'} and 'chr22' not in script.parts:
    source=script.read_text()
    cache_dir=ROOT/'cache/simulation/figure_tables';cache_dir.mkdir(exist_ok=True)
    def cached_table(fn):
        @functools.wraps(fn)
        def wrapped(*args,**kwargs):
            assert pathlib.Path(args[0]).resolve().is_relative_to(ROOT/'results/simulation')
            from identity import input_identity
            freeze=ROOT/'provenance/small_core_freeze.json'
            if not freeze.exists():freeze=ROOT/'provenance/core_freeze.json'
            fingerprint=source+freeze.read_text()+input_identity()+json.dumps([args,kwargs],sort_keys=True,default=str)
            key=hashlib.sha256(fingerprint.encode()).hexdigest();cache=cache_dir/(key+'.pkl')
            with (cache_dir/(key+'.lock')).open('a') as lock:
                fcntl.flock(lock,fcntl.LOCK_EX)
                if cache.exists():
                    print('Using exact aggregation cache',cache,flush=True)
                    with cache.open('rb') as f:return pickle.load(f)
                result=fn(*args,**kwargs)
                with cache.open('wb') as f:pickle.dump(result,f,protocol=5)
                print('Saved exact aggregation cache',cache,flush=True)
                return result
        return wrapped
    tree=ast.parse(source,filename=str(script))
    for node in tree.body:
        if isinstance(node,ast.FunctionDef) and node.name=='get_result_table':
            node.decorator_list.append(ast.Name(id='_cached_table',ctx=ast.Load()))
    ast.fix_missing_locations(tree)
    exec(compile(tree,str(script),'exec'),{'__name__':'__main__','__file__':str(script),'_cached_table':cached_table})
else:
    runpy.run_path(str(script),run_name='__main__')
(ROOT/'provenance/simulation'/f"figure_{cmd['id']}.json").write_text(json.dumps(records,indent=2))
