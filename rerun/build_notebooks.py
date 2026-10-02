"""Create small category notebooks; all processing and plotting stays in .py modules."""
from pathlib import Path
import json
import nbformat as nbf
REPO=Path(__file__).resolve().parents[1]
ROOT=Path('/home/wjiang49/traceCB_core_rerun_20261002')
CATEGORIES=[
('00_core_validation','core','核心算法、完整性与资源',
 '固定截距 WLS 的残差不再重复减截距，自由斜率使用独立 Gram 矩阵估计 SE。默认仍为传统 WLS SE。chr22、真实数据退化拟合回退与小窗口同祖源组织 LD 修订分别冻结；完整回归测试为 111 项。辅助 jackknife 不参与生产结果。资源曲线记录整个任务运行过程，CPU 亲和性上限 460。'),
('01_simulations','simulations','七类模拟：校准与功效',
 '小窗口正式网格共 606 设置，每设置 100 重复、2,000 SNP；chr22 为 5 场景 × 100 重复 × 1,228 基因，保留原架构与全局种子。estimated/true omega 分开展示。同祖源组织 LDSC 使用辅助祖源 LD；保留修正前完整结果作配对阶段比较，最终小窗口全部使用 fce3454 冻结版本。MC 区间以独立模拟重复为单位，不能把同一区域 SNP 当作独立样本；chr22 先在每个重复内取基因均值。功效变化须与 I 类错误共同解释。mashr 的 FSR 分母为选中的真实非零效应，保留原定义。'),
('02_real_data','real_data','三队列真实数据与阶段比较',
 'EAS_eQTLGen、EAS_GTEx、AFR_eQTLGen，各 10 study × chr1–22；AFR_GTEx 不在本次范围。eGene 数是 study–gene 调用之和，eSNP 数是 SNP–gene 对之和。GMM 未启用时按原统计回退；退化 LDSC 拟合单独记录原因。原始结果及 9 月历史 SE-only 结果仅作有标签的比较，不声称是本次重算。有效样本量图仅展示正且有限估计，属于模型推导量。'),
('03_replication_colocalization','replication','复制与共定位',
 '复制按原 p < 10⁻⁵ 阈值、等位基因匹配与方向检查；CIMA 为 lead-cis 参考，应与全 nominal 参考分开解释。各 study 可共享生物样本，因此跨 study 汇总不提供虚假的独立二项区间。共定位保持既定 17 性状及 PP4 > 0.70；BCX 定量性状按原研究逆正态标准化采用 quant、sdY=1，BBJ 疾病采用 cc。相同 GWAS 面板跨祖源应用的 LD/祖源差异保留为限制。'),
('04_eas_eqtlgen_enrichment','enrichment','EAS_eQTLGen 富集分析',
 '本页仅含 EAS_eQTLGen。S-LDSC 采用既定 EUR 参考、baseline-LD v2.2、精确 HM3 非 MHC 交集及既有性状面板；新队列注释由本次统计重新构建。ORA 使用 7 个本地 GMT 库；沿用 gseapy 的既有定义，在每个 query/library 的非零重叠词条中进行 BH 校正，不包含零重叠词条。S-LDSC 与 ORA 的多重校正范围不同；更多显著条目并不等同于独立确认的新生物学发现。GTEx/AFR 的 S-LDSC、ORA、GSEA 及通路复制全部排除。')]
manifest=[]
for stem,module,title,description in CATEGORIES:
    nb=nbf.v4.new_notebook()
    nb.metadata.kernelspec={'name':'tracecb-py312','display_name':'traceCB isolated py312','language':'python'}
    nb.cells=[nbf.v4.new_markdown_cell('# '+title+'\n\n'+description+'\n\n所有统计汇总与绘图实现位于 `src/tracecb_reports/'+module+'.py`；本 notebook 仅调用 `main()`，不会重新运行昂贵实验。'),nbf.v4.new_code_cell("from pathlib import Path\nimport os, sys\nREPO = Path(os.environ.get('TRACECB_REPO_ROOT', '/home/wjiang49/traceCB'))\nRESULT_ROOT = Path(os.environ.get('TRACECB_RUN_ROOT', '/home/wjiang49/traceCB_core_rerun_20261002'))\nsys.path.insert(0, str(REPO / 'src'))\nfrom tracecb_reports."+module+" import main"),nbf.v4.new_code_cell('artifacts = main(result_root=RESULT_ROOT)'),nbf.v4.new_markdown_cell('独立 PNG/PDF 与表格保存在结果根目录的 `results/figures/notebooks/` 和 `results/notebook_tables/`。本页只汇总已完成的正式输出；完整参数、种子、输入与版本见运行根目录 `REPORT.md`、`validation.json` 和各任务清单。')]
    path=REPO/'notebooks'/f'{stem}.ipynb';nbf.write(nb,path)
    manifest.append(dict(path=str(ROOT/'results/notebooks'/path.name),source_path=str(path),status='pending',category=module,python_module=f'tracecb_reports.{module}',underlying_python=str(REPO/'src/tracecb_reports'/f'{module}.py')))
(ROOT/'notebook_manifest.json').write_text(json.dumps({'notebooks':manifest},indent=2))
(REPO/'notebooks/README.md').write_text('# Executed analysis notebooks\n\n'+''.join(f'- [{x[2]}]({x[0]}.ipynb) — `tracecb_reports.{x[1]}.main()`\n' for x in CATEGORIES)+'\nSet `TRACECB_REPO_ROOT` and `TRACECB_RUN_ROOT` to use different paths. The notebooks summarize completed results and do not rerun experiments. Exact executed copies and identities are indexed in the run-root `notebook_manifest.json`.\n')
k=ROOT/'envs/jupyter/kernels/tracecb-py312';k.mkdir(parents=True,exist_ok=True)
(k/'kernel.json').write_text(json.dumps({'argv':['/opt/anaconda3/envs/py312/bin/python','-m','ipykernel_launcher','-f','{connection_file}'],'display_name':'traceCB isolated py312','language':'python','env':{'OPENBLAS_NUM_THREADS':'1','OMP_NUM_THREADS':'1','NUMBA_NUM_THREADS':'1','MPLBACKEND':'module://matplotlib_inline.backend_inline','MPLCONFIGDIR':str(ROOT/'cache/matplotlib')}},indent=2))
print('Created',len(manifest),'category notebooks')
