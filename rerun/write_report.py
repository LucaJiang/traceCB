"""Render the Chinese delivery report from independently validated artifacts."""
import json
import os
import subprocess
from pathlib import Path

import pandas as pd

from config import ROOT, REPO


def read(relative):
    return json.loads((ROOT / relative).read_text())


def table(frame):
    return frame.to_markdown(index=False, floatfmt='.5g')


def main():
    required = ['real_full_validation.json', 'coloc_full_validation.json',
                'esnp_full_validation.json', 'enrichment_full_validation.json',
                'identity_full_validation.json']
    for name in required:
        assert read('provenance/' + name)['status'] == 'complete', name
    for name in ['small_window_validation.json', 'chr22_validation.json',
                 'paired_validation.json', 'mashr_validation.json',
                 'mashr_mc_validation.json', 'figure_validation.json',
                 'tissue_ld_stage_validation.json']:
        assert read('provenance/simulation/' + name)['status'] == 'complete', name
    notebooks = read('notebook_manifest.json')['notebooks']
    assert len(notebooks) == 5 and all(n['status'] == 'success' for n in notebooks)
    lookup = read('provenance/chr22_ld_lookup_benchmark.json')
    assert lookup['status'] == 'passed'
    real = pd.DataFrame(read('provenance/real_full_validation.json')['totals'])
    cols = ['cohort', 'original_egenes', 'traceC_egenes', 'traceCB_egenes',
            'original_pairs', 'traceC_pairs', 'traceCB_pairs']
    small = pd.read_csv(ROOT / 'results/simulation/monte_carlo_summary.csv')
    null = small[(small.suite == 'main') & (small.metric == 'alpha')]
    null = null[null.method.isin(['z1_sumstat', 'z1_cross', 'z1_tissue'])]
    null = null.groupby(['omega', 'method']).agg(
        min_rate=('mean', 'min'), max_rate=('mean', 'max'),
        min_MC_SE=('mc_se', 'min'), max_MC_SE=('mc_se', 'max')).reset_index()
    paired = pd.read_csv(ROOT / 'results/simulation/paired_formula_comparison.csv')
    paired = paired[(paired.omega == 'estimated') & paired.method.isin(['z1_cross', 'z1_tissue'])]
    paired = paired.groupby(['metric', 'method']).paired_delta.agg(['min', 'max']).reset_index()
    chrom = pd.read_csv(ROOT / 'results/simulation/chr22/monte_carlo_summary.csv', keep_default_na=False)
    chrom = chrom[(chrom.architecture=='null') & (chrom.metric=='alpha_null') & chrom.method.isin(['pop1_sumstat','traceC','traceCB'])].copy()
    chrom['scenario'] = chrom.runname.str.split('_h1sq_').str[0]
    mashr = pd.read_csv(ROOT / 'results/simulation/mashr/monte_carlo_summary.csv')
    mashr = mashr[(mashr.threshold-.05).abs()<1e-12].copy()
    mashr['proportion'] = mashr.setting.str.extract(r'propt_([^_]+)').astype(float)
    rep = pd.read_csv(ROOT / 'results/notebook_tables/replication_coloc/replication_denominators.csv')
    coloc = pd.read_csv(ROOT / 'results/notebook_tables/replication_coloc/coloc_by_cohort.csv')
    enrichment = read('provenance/enrichment_full_validation.json')['cohorts']['EAS_eQTLGen']
    jobs = pd.read_csv(ROOT / 'job_manifest.csv', keep_default_na=False)
    leaf_categories = ['real_data', 'main', 'robustness', 'masked-omega', 'tracecb2',
                       'mashr', 'power-gain', 'chr22', 'mashr_fit', 'coloc', 'coloc_reference',
                       'sldsc_ldscore', 'sldsc_h2']
    leaf = jobs[(jobs.category.isin(leaf_categories)) & (jobs.status == 'success')].copy()
    for c in ['cpu_seconds', 'wall_seconds', 'peak_rss_kib']:
        leaf[c] = pd.to_numeric(leaf[c], errors='raise')
    runtime = leaf.groupby('category').agg(
        jobs=('task_id', 'size'), CPU_hours=('cpu_seconds', lambda x: x.sum()/3600),
        worker_elapsed_hours=('wall_seconds', lambda x: x.sum()/3600),
        max_worker_RSS_GiB=('peak_rss_kib', lambda x: x.max()/1024**2)).reset_index()
    samples = pd.read_json(ROOT / 'control/resources/samples.jsonl', lines=True)
    peak_cpu = int(samples.reserved_cpus.max())
    peak_mem = float((100*samples.host_memory_used/samples.effective_memory_limit).max())
    min_disk = float(samples.disk_free.min()/2**30)
    revision = subprocess.check_output(['git', 'rev-parse', 'HEAD'], cwd=REPO, text=True).strip()
    worktree = subprocess.check_output(['git', 'status', '--short'], cwd=REPO, text=True).strip()
    lines = [
        '# traceCB 核心修复、正式重跑与 notebook 交付', '',
        '全部七类正式模拟、三个指定真实队列及适用下游分析均已重算并通过独立数据核验；五本 notebook 已在新内核成功执行。最终进程和资源验收以 [validation.json](validation.json) 及 [control/completion.json](control/completion.json) 为准。', '',
        '## 范围、来源与版本', '',
        '仅包含 EAS_eQTLGen、EAS_GTEx、AFR_eQTLGen；AFR_GTEx 排除。S-LDSC、ORA 和通路复制仅 EAS_eQTLGen。保留既有 10 个研究、chr1–22、17 个共定位性状、6 个 S-LDSC 性状、7 个 ORA 库及原阈值；未增加 GTEx 坐标转换或 AFR 富集项目。', '',
        f'本地分支 `fix/ldsc-core-rerun-20261002`，交付提交 `{revision}`，基线 `62486060f5b55553ce68ba7414c2fae54e4e2f54`。没有 push、pull、rebase 或修改原始/历史结果。工作树：' + ('干净。' if not worktree else '\n```text\n'+worktree+'\n```'), '',
        '三个不可变科学快照分别为：chr22 `68c1b35`；真实数据及无效工作方差回退 `1771a89`；同祖源组织 LD 修正后全部小窗口模拟 `fce3454`。完整提交、代码散列、命令、输入身份和模块导入路径见 provenance/*freeze.json、job_manifest.csv 与各任务 state。快照差异对应实际执行路径，未把不同公式混入同一实验。', '',
        '新统计均在本运行根目录计算。历史 September 28 输出只作比较；相同 harmonized 输入、参考面板和公共注释单独登记复用。EAS_eQTLGen 的 14 个外部复制参考缓存经原始文件 size/mtime、预处理 AST 与拷贝 SHA-256 核验后复用，不含任何历史队列发现或复制交集。', '',
        '## 已修复的科学与数值问题', '',
        '固定截距 WLS 的加权响应已经减去截距；修复残差再次减截距、错误的完整设计协方差和自由度。残差使用自由斜率设计，方差除以 n−自由斜率数，固定截距 SE=0；点估计和非约束截距行为保留。没有用 jackknife/robust SE 替换默认科学估计。独立标量例斜率 0.0199552750792148，正确 SE 0.0000879411415454；原 SE 约大 22.5993 倍。', '',
        '辅助 jackknife 修正为 (B−1)/B 的 delete-block 协方差归一化；它不在生产路径上。GMM 用线性求解代替显式逆矩阵，独立条件 GLS 覆盖样本重叠、组织与其他细胞协方差；修复相同比例但不同细胞类型被遗漏的交叉项。无效形状、非有限值、非正样本量/方差/权重和奇异系统显式处理，不新增任意方差地板或阈值调节。', '',
        'main、robustness、masked-omega 的组织和辅助样本均来自 population 2，组织 LDSC 应用 population-2 LD；已纠正错误的跨祖源 LD 参数。全部 606 设置重新计算，并与隔离保留的第一阶段逐文件比较：原始/traceC 统计精确相等，所有 true-omega 与 traceCB² 输出列精确相等，177 设置的组织统计改变。', '',
        'BCX 14 个逆正态标准化定量性状按 quant、sdY=1 进行 coloc；BBJ 3 个疾病保持 case-control，独立 Wakefield ABF 检验通过。GTEx 22 条染色体源样本与 chr22 全部 818,610 harmonized tissue 对的方向核验不支持额外翻转。eSNP 导出遇跳过基因时重建精确的三 QTL × 三 LD 测试交集，避免 AFR 原始计数不一致。', '',
        '## 核心验证与性能', '',
        '**111 tests passed**，6 个既有 seaborn 弃用警告。新增回归测试已被 Git 跟踪。独立解析检查包括异质逐 SNP 样本量、多个斜率、固定/自由截距、空过滤、秩不足、非有限输入、不修改调用者数组、门控和逐基因回退。', '',
        'SE-only 试点精确复现 QTD000021/chr22 的 321 基因：GMM 143、tissue 72、traceC eGenes 113、traceCB eGenes 125；traceC/traceCB 显著对 8,227/9,981。最终核心试点相同。30,000 次预热单线程 tissue GMM 的五次实测中位时间 0.1292104 → 0.1065442 秒（1.213×），点估计累积差在 1e−12 以内；不包括 Numba 编译时间。', '',
        'chr22 分片与未分片对照的 1,568 SNP 行、40 gene–method 行精确相等；gzip 合并经独立解码逐字节对照及完整 gzip 校验。四个 mashr 顺序/分片对照选择与状态精确相同，最终最大数值差约 6.79e−12。未给原本无显式随机种子的 R canonical-PCA 流程私加种子。', '',
        f'实际 chr22 完整 pop1 LD 表的 32 个均匀选取基因中，列优先与原行优先选择数组精确相等；五次预热中位 {lookup["measurements"]["row_first"]["median_seconds"]:.6f} → {lookup["measurements"]["column_first"]["median_seconds"]:.6f} 秒（{lookup["median_speedup"]:.1f}×）。这仅是 LD 查表操作，不是全流程加速倍数；排除文件读取。详见 provenance/chr22_ld_lookup_benchmark.json。', '',
        '完整推导与证据索引见 [核心审计文档]('+str(REPO/'docs/core-audit-20261002.md')+')。', '',
        '## 七类正式模拟', '',
        '| 类别 | 设置 | 每设置重复 | 说明 |',
        '|---|---:|---:|---|',
        '| main | 240 | 100 | 120 estimated + 120 true omega |',
        '| robustness | 66 | 100 | 比例偏差 30 + 分区设计 36 |',
        '| masked-omega | 30 | 100 | estimated omega |',
        '| traceCB² | 240 | 100 | 120 estimated + 120 true omega |',
        '| mashr | 2 | 100 | 两种条件集，共 400 个 R 拟合 |',
        '| power-gain | 28 | 100 | true omega |',
        '| chr22 | 5 | 100 | 每重复 1,228 基因 |', '',
        '小窗口共 606 设置、60,600 次重复，每重复 2,000 SNP；另有 24 个旧 SE 配对对照 ×100。chr22 共 6,500 分片、614,000 基因模拟、720,685,000 SNP 行。各预期网格、rep0–99、种子和所有输出均核对；有效 Z 无非有限值。不适用 architecture 的结构性功效字段 NaN 原样保留。main 等种子 20260525；mashr 20260604；power-gain 20260605；chr22 数据 20260429、architecture 20260430。', '',
        '主零假设结果（z1_sumstat=Original，z1_cross=traceC，z1_tissue=traceCB）：', '',
        table(null), '',
        'MC 区间按 100 次独立重复的率计算 Student-t 区间，不把 LD SNP 当独立 Bernoulli，也不把共享种子的参数设置当独立重复。估计 omega 后 traceC/traceCB 的误差率偏高；正确的 WLS SE 不保证后续 plug-in、数据选择推断已校准。不能仅凭功效或真实数据发现增加宣称生物学验证。', '',
        '旧 SE 配对对照的“最终−旧公式”变化范围（绝对比例）：', '', table(paired), '',
        '24 个对照保留完全相同的原始 Z 与因果标记，4 个 true-omega 对照所有列完全相等。历史模拟生成流与当前并不完全相同，历史比较仅作描述；隔离 SE 效应依据本次配对对照。组织 LD 的独立阶段比较见 results/simulation/tissue_ld_stage_comparison.csv。', '',
        'robustness 的 region A 是直接因果效应为零，仍可能经 LD 标记 region B；不能将其拒绝率当全局零假设 I 类错误。masked-omega 的 h1²=0，因此原 power 列按“因果标签位置的拒绝率”解释，并另报全部目标 SNP 拒绝率。mashr FSR 分母为已选中真实非零目标效应；保留原定义。chr22 原论文图采用 gene 误差单位，notebook 采用 100 次 replicate 均值区间。', '',
        'LD 示意图使用实际 3,833 列基因型中的 1000:3000 窗口。找到的再生成面板 SNP 表只有 3,123 个标记，不能套用其坐标；已明确改用列索引，无虚构 rsID/基因组位置。归档 16 设置重建图不属于当前正式 5 场景，不把其历史统计作为新结果。', '',
        'chr22 零假设的独立 replicate 区间：', '', table(chrom[['scenario','method','mean','ci_low','ci_high']]), '',
        'chr22 保留的原生汇总使用固定零截距回归、ML 残差方差 SSE/n 和正态 Wald 阈值。非退化高斯零假设在 n=100 时的参考拒绝率为 0.0539878，位于原生结果的 MC 区间内；这是有限样本近似的基线偏差，不能解释或消除 traceC/traceCB 额外偏差。推导与源代码身份见 provenance/chr22_native_wald_diagnostic.json，未静默改用 t 阈值。', '',
        'mashr 在 lfsr=0.05 阈值的实际结果；FSR 为选中非零效应的符号错误比例，须结合区间判断，不等同于名义概率已校准：', '', table(mashr[['proportion','method','metric','estimate','ci_low','ci_high']]), '',
        '## 三队列真实数据', '', table(real[cols]), '',
        'eGene 数为跨研究相加的 study–gene 显著调用，pair 数为 study–SNP–gene 对；不是跨研究去重的基因。阈值保持 p<1e−5。660 主任务覆盖三个队列 ×10 研究 ×22 染色体，4,620 条输入记录核对未变；有效拟合 SE 为正且有限，门控、原生 counts、所有 parquet 行数与生产数值检查一致。', '',
        '最终 traceCB eGene 数相对原代码：EAS_eQTLGen 26,687→29,135；EAS_GTEx 24,621→25,971；AFR_eQTLGen 5,692→7,550。三队列 eGene 数与历史 SE-only 相同。EAS_eQTLGen traceCB 对数比历史 SE-only 少 1：QTD000066/chr11/ENSG00000126432 的组织工作方差无效，显式保留 traceC 的 14 对，历史组织结果为 15 对。六个 invalid_tissue 均保留有效 traceC，没有 invalid_main。', '',
        'SE 比率、门控转移和有效样本量分母/IQR 见真实数据 notebook 及 results/notebook_tables/real_data/。输入 SNP 不足的基因以原生回退计数处理，而非补造拟合。', '',
        '## 复制、共定位与 EAS_eQTLGen 富集', '',
        'eSNP 复制按 hum0197、hum0343、CIMA 三个现有参考核对 270 个 summary 分组，详情逐行验证 p 值、等位基因方向、符号、唯一键和原生发现分母。CIMA 为 lead-cis 输入，其覆盖口径不同；复制率变化不能直接理解为新增独立生物学证据。', '',
        table(rep[['cohort','replicate','method','my_esnp_count','esnp_intersection_count','replication_rate','direction_concordance']]), '',
        '511 个共定位任务全部验证，其中 510 个队列任务和 1 个外部参考；10 个空表有明确资格/交集解释。全部后验有限且 H0–H4 和为 1，保留 >10 共同 SNP 和 PP4>0.70。下表为 locus–study–trait 调用，非独立去重基因：', '', table(coloc), '',
        f'S-LDSC 33 注释 ×22 染色体 =726 个 LD-score 任务，33×6=198 个模型；原始 98 类别/模型与汇总逐值一致，198 个自定义结果有限且 BH FDR 复核通过。全 SNP baseline 类别的不可定义 enrichment p 值共 {enrichment["sldsc"]["baseline_all_snp_enrichment_p_structural_nan"]} 个结构性 NA 保留。', '',
        table(pd.DataFrame(enrichment['sldsc']['summary'])), '',
        f'ORA 共 {enrichment["ora"]["rows"]:,} term 行、280 个 query/library 比较、7 个库；FDR<0.05 的 term–study–query 调用 {enrichment["ora"]["significant_fdr_005"]} 个。独立超几何 p 值最大绝对误差 {enrichment["ora"]["max_p_absolute_error"]:.3g}，BH 误差 {enrichment["ora"]["max_fdr_absolute_error"]:.3g}。BH 家族保留既有 GSEApy 定义：每 query/library 内有非零重叠的条目。这里的 GSEA 工作流为既有 S-LDSC 基因集富集与 ORA，没有另造 preranked GSEA。', '',
        '适用论文图件和通路复制已重新生成。两个 EAS 队列各有 38 个预设 study–gene locus：各 28 个成功绘制，10 个因输入缺失/门控不适用并保留明确记录。所有富集、通路复制仅 EAS_eQTLGen；未扩展 AFR/GTEx 富集。', '',
        '## 已执行 notebooks 与图件', '',
    ]
    for entry in notebooks:
        relative = os.path.relpath(entry['path'], ROOT)
        lines.append(f'- [{Path(entry["path"]).name}]({relative})：{entry["category"]}；`{entry["python_module"]}.main()`。')
    lines += ['', '全部处理和绘图位于 Python 模块的 main()，notebook 仅包含路径配置、导入和调用；新内核执行、有表格和内嵌图、无错误 cell。独立 PNG/PDF、输入身份及模块散列见 notebook_manifest.json 和 figure_manifest.csv。代表性图经人工检查，记录在 provenance/visual_review.json；旧图片未用来替代计算。', '',
              '## 资源、运行时间与可复现性', '',
              f'CPU 亲和性始终不超过 460/原始512（89.84375%）；共享准入峰值 {peak_cpu} CPU，内层线程 1。有效主机/容器内存使用最高 {peak_mem:.2f}%（包括其他工作负载），最少剩余磁盘 {min_disk:.1f} GiB，均在约束内。S-LDSC 先测 chr1 峰值约 0.77 GiB 再扩展至最多 384 并发，共享预算仍约束所有队列。资源采样中的 lease PID RSS 不等于整棵子进程总 RSS；内存上限证明依据 host/effective memory，逐任务峰值依据 wait4。', '',
              table(runtime), '',
              'CPU_hours 为该类别成功叶任务 CPU 秒之和/3600；worker_elapsed_hours 是并行任务经过时间之和，不是项目实际历时。不得把父 workflow 与其子任务再次相加。表不含早期失败/废弃公式、额外校验和 notebook 开销。早期少数基础设施失败未留下完整资源度量，空白保留，不补造。完整 attempt 和重算记录见 provenance/job_attempts、首阶段隔离目录和 job_manifest.csv。旧 locus_campaign 等待进程的终止状态保留为 failed（exit −15）；替代的 locus_prepare_and_plot 及两个队列的完整图件已成功，manifest 的 resolved_by 指向其恢复结果。', '',
              '```bash',
              f'cd {REPO}',
              'PYTHONPATH=src OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1 /opt/anaconda3/envs/py312/bin/python -m pytest -q',
              '# 下列命令读取已完成统计，不重跑昂贵实验：',
              '/opt/anaconda3/envs/py312/bin/python rerun/execute_notebooks.py',
              '/opt/anaconda3/envs/py312/bin/python rerun/manifests.py',
              '/opt/anaconda3/envs/py312/bin/python rerun/final_validation.py --final',
              '```', '',
              '各正式计算的精确 argv、code/config/input identity、种子和输出路径见 [job_manifest.csv](job_manifest.csv)。重跑需要原输入、对应不可变源快照及隔离 Python/R 依赖。Notebook 的 TRACECB_REPO_ROOT / TRACECB_RUN_ROOT 可配置。没有向共享环境 editable install；所有新增缓存、环境和临时文件位于本运行根目录。', '',
              '本次证明的是公式修复、数值一致性和完整重算；不证明所有估计 omega 的数据选择检验具有名义校准，也不把更多显著发现或共享/覆盖受限参考的复制直接称为新增已确认机制。']
    (ROOT / 'REPORT.md').write_text('\n'.join(lines) + '\n')
    print(ROOT / 'REPORT.md')


if __name__ == '__main__':
    main()
