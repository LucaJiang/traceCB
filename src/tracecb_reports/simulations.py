"""Replicate-level Monte Carlo calibration, power and chr22 architecture panels."""
from pathlib import Path
import re
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from .common import setup,finish,require,METHODS,COLORS

def outside_legend(fig,ax,columns=3,y=1.045):
    handles,labels=ax.get_legend_handles_labels()
    for panel in fig.axes:
        legend=panel.get_legend()
        if legend is not None:legend.remove()
    fig.legend(handles,labels,loc='upper center',bbox_to_anchor=(.5,y),ncol=columns,frameon=False,fontsize=9)

def main(result_root, category='all', **options):
    root=Path(result_root);setup()
    paths=[require(root/'results/simulation/monte_carlo_summary.csv'),require(root/'results/simulation/chr22/monte_carlo_summary.csv'),require(root/'results/simulation/mashr/monte_carlo_summary.csv')]
    small=pd.read_csv(paths[0]);chrom=pd.read_csv(paths[1],keep_default_na=False,na_values=['','nan','NaN']);mash=pd.read_csv(paths[2]);small['label']=small.method.map(METHODS).fillna(small.method)
    figures={}
    setting_keys=[]
    fig,axes=plt.subplots(2,2,figsize=(13,7))
    null=small[(small.metric=='alpha')&small.label.isin(COLORS)]
    for ax,(suite,omega) in zip(axes.flat,[(s,o) for s in ['main','tracecb2'] for o in ['estimated','true']]):
        group=null[(null.suite==suite)&(null.omega==omega)];ids=sorted(group.job_id.unique());assert ids
        for position,job_id in enumerate(ids):
            setting=group.loc[group.job_id==job_id,'setting'].iloc[0]
            parameters=dict(re.findall(r'(h1sq|h2sq|gc|n1|n2|nt1|nt2|nt|propt|pcausal)_([^_]+)',setting))
            setting_keys.append(dict(suite=suite,omega=omega,plot_index=position,job_id=job_id,**parameters))
        methods=['Original','traceC','traceCB']+(['traceCB²'] if suite=='tracecb2' else [])
        for j,method in enumerate(methods):
            d=group[group.label==method].set_index('job_id').reindex(ids)
            assert d['mean'].notna().all(),(suite,omega,method)
            ax.errorbar(np.arange(len(ids))+(j-(len(methods)-1)/2)*.13,d['mean'],yerr=[d['mean']-d.ci_low,d.ci_high-d['mean']],fmt='.',ms=5,alpha=.8,label=method,color=COLORS[method])
        ax.axhline(.05,color='black',ls='--',lw=1);ax.set(title=f'{suite} null: {omega} omega',xlabel='Configured null setting',ylabel='Type-I error (95% replicate MC interval)');ax.legend(fontsize=8)
    outside_legend(fig,axes[1,1],4)
    figures['null_calibration']=fig
    fig,axes=plt.subplots(1,2,figsize=(13,4))
    for ax,(suite,metric,title) in zip(axes,[('robustness','alpha_a','Robustness: causal-null region A'),('masked-omega','rejection_all_snps','Masked omega: all target SNPs (h1² = 0)')]):
        group=small[(small.suite==suite)&(small.metric==metric)]
        ids=sorted(group.job_id.unique());assert ids,(suite,metric)
        for j,method in enumerate(['Original','traceC','traceCB']):
            d=group[group.label==method].set_index('job_id').reindex(ids)
            assert d['mean'].notna().all(),(suite,method)
            ax.errorbar(np.arange(len(ids))+(j-1)*.16,d['mean'],yerr=[d['mean']-d.ci_low,d.ci_high-d['mean']],fmt='.',ms=5,alpha=.8,label=method,color=COLORS[method])
        ax.axhline(.05,color='black',ls='--',lw=1);ax.set(title=title,xlabel='Configured setting; parameters in tables',ylabel='Rejection rate (95% replicate MC interval)');ax.legend()
    outside_legend(fig,axes[0])
    figures['robustness_masked_calibration']=fig
    power=small[(small.metric=='power')&small.label.isin(COLORS)]
    fig,axes=plt.subplots(1,3,figsize=(13,3.6))
    for ax,suite in zip(axes,['main','tracecb2','power-gain']):
        group=power[power.suite==suite]
        for omega,marker in [('estimated','o'),('true','s')]:
            pivot=group[group.omega==omega].pivot(index='job_id',columns='label',values='mean')
            if 'Original' not in pivot:continue
            for method in ['traceC','traceCB','traceCB²']:
                if method in pivot:ax.scatter(pivot.Original,pivot[method],s=15,marker=marker,alpha=.65,color=COLORS[method],label=f'{method}, {omega}')
        ax.plot([0,1],[0,1],':',color='gray');ax.set(title=suite,xlabel='Original power',ylabel='Method power',xlim=(0,1),ylim=(0,1));ax.legend(fontsize=7)
    figures['power_by_setting']=fig
    fig,axes=plt.subplots(1,2,figsize=(12,4))
    for ax,(architecture,metric) in zip(axes,[('null','alpha_null'),('shared','power_shared')]):
        d=chrom[(chrom.architecture==architecture)&(chrom.metric==metric)].copy();d['label']=d.method.map(METHODS).fillna(d.method)
        names=d.runname.unique();assert len(names)==5
        prefixes=['baseline','nt_20000','n2_1000','h2sq_0.2','propt_0.01']
        scenarios=[next(name for name in names if name.startswith(prefix+'_h1sq_')) for prefix in prefixes]
        for j,method in enumerate(['Original','traceC','traceCB']):
            part=d[d.label==method].set_index('runname').reindex(scenarios)
            ax.errorbar(np.arange(5)+(j-1)*.15,part['mean'],yerr=[part['mean']-part.ci_low,part.ci_high-part['mean']],fmt='o',ms=4,capsize=4,label=method,color=COLORS[method])
        ax.set(title=f'chr22: {architecture} genes',ylabel='Mean gene rate per replicate; 95% MC CI',xticks=np.arange(5),xticklabels=['Baseline','Nt=20,000','N2=1,000','h2²=0.2','π=0.01']);ax.tick_params(axis='x',rotation=20);ax.legend(fontsize=8)
        if architecture=='null':ax.axhline(.05,color='gray',ls='--')
    outside_legend(fig,axes[0])
    figures['chr22_calibration_power']=fig
    fig,axes=plt.subplots(1,2,figsize=(11,3.5))
    for ax,metric in zip(axes,['power','actual_fsr_nonzero']):
        for (setting,method),d in mash[mash.metric==metric].groupby(['setting','method']):
            prop='0.8' if 'propt_0.8' in setting else '0.4';ax.plot(d.threshold,d.estimate,label=f'{method}, proportion={prop}');ax.fill_between(d.threshold,d.ci_low,d.ci_high,alpha=.12)
        label='Power' if metric=='power' else 'Sign errors / selected nonzero effects'
        ax.set(xlabel='lfsr selection threshold',ylabel=label,title='mashr: 95% replicate MC intervals');ax.legend(fontsize=7)
        if metric=='actual_fsr_nonzero':ax.plot([0,.15],[0,.15],ls='--',color='gray',lw=1)
    outside_legend(fig,axes[0],2,1.12)
    figures['mashr_diagnostics']=fig
    coverage=small.groupby(['suite','omega','metric','label']).agg(settings=('job_id','nunique'),replicates_per_setting=('nrep','min'),min_rate=('mean','min'),max_rate=('mean','max')).reset_index()
    paired_path=require(root/'results/simulation/paired_formula_comparison.csv');paths.append(paired_path);paired=pd.read_csv(paired_path)
    paired['label']=paired.method.map(METHODS).fillna(paired.method)
    fig,axes=plt.subplots(1,2,figsize=(12,3.8))
    for ax,metric in zip(axes,['alpha','power']):
        data=paired[(paired.metric==metric)&(paired.omega=='estimated')&paired.label.isin(['traceC','traceCB'])]
        ids=sorted(data.corrected_job_id.unique())
        for j,method in enumerate(['traceC','traceCB']):
            d=data[data.label==method].set_index('corrected_job_id').reindex(ids)
            ax.errorbar(np.arange(len(ids))+(j-.5)*.15,d.paired_delta,yerr=[d.paired_delta-d.paired_delta_ci_low,d.paired_delta_ci_high-d.paired_delta],fmt='o',ms=4,capsize=3,label=method,color=COLORS[method])
        ax.axhline(0,color='gray',ls='--');ax.set(title=metric+' change on identical simulation draws',xlabel='Selected matched setting',ylabel='Final − old SE formula (paired 95% MC CI)');ax.legend()
    figures['matched_formula_comparison']=fig
    stage_path=require(root/'results/simulation/tissue_ld_stage_comparison.csv')
    diagnostic_path=require(root/'results/simulation/null_output_diagnostics.csv')
    paths.extend([stage_path,diagnostic_path])
    stage=pd.read_csv(stage_path);diagnostic=pd.read_csv(diagnostic_path)
    conditional=diagnostic.groupby(['suite','omega','job_id','cross_output_changed']).agg(replicates=('rep','size'),original_rejection=('z1_sumstat','mean'),traceC_rejection=('z1_cross','mean'),traceCB_rejection=('z1_tissue','mean')).reset_index()
    fig,axes=plt.subplots(1,2,figsize=(11,3.8))
    for ax,metric in zip(axes,['alpha','power']):
        d=stage[(stage.method=='z1_tissue')&(stage.metric==metric)&(stage.omega=='estimated')]
        for suite,g in d.groupby('suite'):
            ax.scatter(g.mean_pre_ld,g.mean_final,label=suite,s=18,alpha=.65)
        limits=[min(d.mean_pre_ld.min(),d.mean_final.min()),max(d.mean_pre_ld.max(),d.mean_final.max())]
        ax.plot(limits,limits,':',color='gray');ax.set(xlabel='Before tissue LD correction',ylabel='Final traceCB rate',title=metric+'; identical simulated draws');ax.legend(fontsize=8)
    figures['tissue_ld_correction']=fig
    from IPython.display import display,Markdown
    d=small[(small.suite=='main')&(small.metric=='alpha')&(small.omega=='estimated')]
    ranges=d[d.method.isin(['z1_cross','z1_tissue'])].groupby('label')['mean'].agg(['min','max'])
    statements=['固定截距 SE 的公式修正并不自动保证后续估计 omega、数据门控的推断已校准。']
    for method,row in ranges.iterrows():statements.append(f'{method} 主模拟零假设拒绝率范围为 {row["min"]:.2%}–{row["max"]:.2%}。')
    statements.append('条件诊断按输出是否区别于原始 Z 分组；这是结果诊断，不将其等同于记录的门控状态或因果证明。各参数设置共享重复种子，不把设置数量当作独立重复。')
    statements.append('robustness 的 region A 指目标直接因果效应为零的区域；与 region B 的 LD 可使区域 A 的边际效应非零，因此该拒绝率不等同于全局零假设的 I 类错误率。')
    from scipy.stats import norm,t
    # The established chr22 generator uses a through-origin regression and
    # ML residual variance SSE/n. Its Gaussian-null Wald statistic is exactly
    # sqrt(n/(n-1)) * t_(n-1), up to the retained numerical epsilon.
    wald_expected=float(2*t.sf(norm.isf(.025)*np.sqrt(99/100),99))
    native_null=chrom[(chrom.architecture=='null')&(chrom.metric=='alpha_null')&(chrom.method=='pop1_sumstat')].copy()
    native_null['Gaussian_ML_Wald_reference']=wald_expected
    statements.append(f'chr22 原始汇总采用固定零截距、残差方差 SSE/n 和正态 Wald 阈值。n=100 的高斯零假设参考拒绝率为 {wald_expected:.3%}（非退化 SNP），而非有限样本精确的 5%。这是保留的渐近检验约定，可解释部分原始偏差；表中将其与实际 replicate 区间对照，没有改阈值来校准。')
    display(Markdown('\n\n'.join(statements)))
    return finish(root,'simulations',figures,{'coverage_and_ranges':coverage,'null_setting_key':pd.DataFrame(setting_keys),'small_window_MC':small,'chr22_MC':chrom,'chr22_native_Wald_reference':native_null,'mashr_MC':mash,'matched_formula_comparison':paired,'tissue_ld_stage_comparison':stage,'null_conditional_diagnostics':conditional},paths)
