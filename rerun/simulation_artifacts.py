"""Validate simulation figure files and build a linked script/input/mode index."""
import collections,csv,json,os,pathlib,sys
REPO=pathlib.Path(__file__).resolve().parents[1];ROOT=pathlib.Path('/home/wjiang49/traceCB_core_rerun_20261002')
import fitz
from PIL import Image
figs=json.loads((ROOT/'provenance/simulation/figure_state.json').read_text())
small_validation=ROOT/'provenance/simulation/small_window_validation.json'
if small_validation.exists() and json.loads(small_validation.read_text())['status']=='complete':
 with (ROOT/'provenance/simulation/validation_settings.csv').open() as h:validated={s['id']:s for s in csv.DictReader(h)}
 manifest=ROOT/'simulation_job_manifest.csv'
 with manifest.open() as h:jobs=list(csv.DictReader(h))
 for job in jobs:
  s=validated[job['id']];job.update(artifact_path=s.get('output',''),validation_status=s['status'],replicates=s.get('nrep',''),nsnp=s.get('nsnp',''),validated_rows=s.get('rows',''))
 tmp=manifest.with_suffix('.tmp')
 with tmp.open('w',newline='') as h:
  w=csv.DictWriter(h,fieldnames=jobs[0]);w.writeheader();w.writerows(jobs)
 tmp.replace(manifest)
index=ROOT/'results/figures/simulation/INDEX.md';index.parent.mkdir(parents=True,exist_ok=True)
rows=[];checks=[];limits=[]
def link(path,label=None):
 p=pathlib.Path(path);return f'[{label or p.name}]({os.path.relpath(p,index.parent)})'
def option(argv,name):
 if name not in argv:return None
 i=argv.index(name)+1;vals=[]
 while i<len(argv) and not argv[i].startswith('--'):vals.append(argv[i]);i+=1
 return ' '.join(vals)
for f in figs:
 argv=f['argv'];mode=option(argv,'--omega')
 if mode=='false':mode='estimated omega'
 elif mode=='true':mode='true omega'
 elif f['suite']=='chr22':mode='estimated omega'
 elif f['suite']=='masked-omega':mode='estimated omega'
 elif f['suite']=='mashr':mode='mashr, simulated true effects'
 else:mode=mode or 'see command'
 mode=f.get('mode',mode)
 inputs=option(argv,'--base_path') or option(argv,'--pop1-geno') or 'archived-only'
 artifacts=[]
 for path in f.get('artifacts',[]):
  p=pathlib.Path(path);assert p.resolve().is_relative_to(ROOT)
  check={'id':f['id'],'path':str(p.relative_to(ROOT)),'bytes':p.stat().st_size,'status':'success'}
  assert p.stat().st_size>0
  if p.suffix=='.pdf':
   with fitz.open(p) as doc:
    assert doc.page_count>0;check['pages']=doc.page_count
    for page in doc:
     assert page.rect.width>0 and page.rect.height>0
     assert page.get_text().strip() or page.get_images() or page.get_drawings()
  elif p.suffix.lower() in {'.png','.jpg','.jpeg'}:
   with Image.open(p) as img:check['pixels']=list(img.size);img.verify()
  else:raise ValueError(f'Unrecognized image format: {p}')
  checks.append(check);artifacts.append(link(p))
 record=ROOT/'provenance/simulation'/f"figure_{f['id']}.json"
 if record.exists():
  for x in json.loads(record.read_text()):
   if x.get('expanded_limits'):limits.append(dict(id=f['id'],**x))
 rows.append({'id':f['id'],'suite':f['suite'],'mode':mode,'status':f['status'],'script':f['argv'][0],'inputs':inputs,'artifacts':f.get('artifacts',[])})
md=['# 模拟图索引','', '所有论文网格图使用本次修正输出；estimated / true omega 分开汇总。烟雾测试图在 `_smoke/`，不计入完整重跑。','', '| ID | 网格 / 模式 | 状态 | 脚本 | 输入 | 图片 |','|---|---|---|---|---|---|']
for row in rows:
 inp=link(row['inputs']) if pathlib.Path(row['inputs']).is_absolute() else row['inputs']
 md.append('| '+ ' | '.join([row['id'],row['suite']+' / '+row['mode'],row['status'],link(REPO/row['script']),inp,', '.join(link(x) for x in row['artifacts'])])+' |')
md+=['','逐参数命令和来源见 '+link(ROOT/'simulation_figure_manifest.csv')+'；输入来源见 '+link(ROOT/'provenance/simulation/input_manifest.json')+'。', '', '归档16设置的 `plot_paper_grid.py` 依赖旧统计逐值相等，不适用于当前5场景；没有把归档结果作为新结果。']
index.write_text('\n'.join(md)+'\n')
by_directory=collections.defaultdict(list)
for f in figs:
 for file in f.get('artifacts',[]):by_directory[pathlib.Path(file).parent].append(f)
for directory,entries in by_directory.items():
 unique={f['id']:f for f in entries}
 readme=['# 本次模拟图件','', '图件来自本次完整配置重跑；具体含义、模式与输入见总索引 [INDEX.md]('+os.path.relpath(index,directory)+')。estimated / true omega 按原脚本分别汇总；保留原图标题、面板与标签。只有实际数据或误差条越过原范围时才扩大纵轴，调整记录在 provenance/simulation/figure_validation.json。', '', '以下原脚本命令由独立 rerun/simulation_plot_worker.py 执行，该包装器仅提供隔离缓存和上述坐标范围检查。']
 for f in unique.values():
  readme+=['', '## '+f['id']+' / '+f.get('mode',f['suite']), '', '```json',json.dumps(f['argv'],ensure_ascii=False,indent=2),'```']
 (directory/'README.md').write_text('\n'.join(readme)+'\n')
figscripts={f['argv'][0] for f in figs};inventory=[]
for p in sorted((REPO/'src/simulation').rglob('*')):
 if p.suffix not in {'.py','.R','.sh'}:continue
 rel=str(p.relative_to(REPO))
 kind='figure_entrypoint' if rel in figscripts else ('utility' if p.name in {'simulation_utils.py','common.sh'} else ('grid_runner' if p.suffix=='.sh' else ('reference_preparation' if p.name=='prepare_inputs.py' else 'simulation_or_downstream_computation')))
 inventory.append({'script':rel,'kind':kind,'figure_ids':','.join(f['id'] for f in figs if f['argv'][0]==rel)})
with (ROOT/'provenance/simulation/entrypoint_inventory.csv').open('w',newline='') as h:
 w=csv.DictWriter(h,fieldnames=inventory[0]);w.writeheader();w.writerows(inventory)
counts=dict(collections.Counter(f['status'] for f in figs))
result={'status':'complete' if all(f['status'] in {'success','not_applicable'} for f in figs) else 'in_progress','entrypoint_counts':counts,'artifact_count':len(checks),'artifacts':checks,'axis_expansions':limits,'index':str(index.relative_to(ROOT))}
(ROOT/'provenance/simulation/figure_validation.json').write_text(json.dumps(result,indent=2));print(json.dumps({k:v for k,v in result.items() if k not in {'artifacts','axis_expansions'}},indent=2))
