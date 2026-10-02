"""Replicate-level Monte Carlo calibration, power and chr22 architecture panels."""
from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from .common import setup,finish,require,METHODS,COLORS

def main(result_root, category='all', **options):
    root=Path(result_root);setup()
    paths=[require(root/'results/simulation/monte_carlo_summary.csv'),require(root/'results/simulation/chr22/monte_carlo_summary.csv'),require(root/'results/simulation/mashr/monte_carlo_summary.csv')]
    small=pd.read_csv(paths[0]);chrom=pd.read_csv(paths[1]);mash=pd.read_csv(paths[2]);small['label']=small.method.map(METHODS).fillna(small.method)
    figures={}
    fig,axes=plt.subplots(1,2,figsize=(13,4))
    null=small[(small.suite=='main')&(small.metric=='alpha')&small.label.isin(COLORS)]
    for ax,omega in zip(axes,['estimated','true']):
        group=null[null.omega==omega];ids=sorted(group.job_id.unique())
        for j,method in enumerate(['Original','traceC','traceCB']):
            d=group[group.label==method].set_index('job_id').reindex(ids)
            ax.errorbar(np.arange(len(ids))+(j-1)*.16,d['mean'],yerr=[d['mean']-d.ci_low,d.ci_high-d['mean']],fmt='.',ms=5,alpha=.8,label=method,color=COLORS[method])
        ax.axhline(.05,color='black',ls='--',lw=1);ax.set(title=f'Main null: {omega} omega',xlabel='Configured null setting',ylabel='Type-I error (95% replicate MC interval)');ax.legend()
    figures['null_calibration']=fig
    fig,axes=plt.subplots(1,2,figsize=(13,4))
    for ax,(suite,metric,title) in zip(axes,[('robustness','alpha_a','Robustness: null region A'),('masked-omega','rejection_all_snps','Masked omega: all target SNPs (h1² = 0)')]):
        group=small[(small.suite==suite)&(small.metric==metric)]
        ids=sorted(group.job_id.unique());assert ids,(suite,metric)
        for j,method in enumerate(['Original','traceC','traceCB']):
            d=group[group.label==method].set_index('job_id').reindex(ids)
            assert d['mean'].notna().all(),(suite,method)
            ax.errorbar(np.arange(len(ids))+(j-1)*.16,d['mean'],yerr=[d['mean']-d.ci_low,d.ci_high-d['mean']],fmt='.',ms=5,alpha=.8,label=method,color=COLORS[method])
        ax.axhline(.05,color='black',ls='--',lw=1);ax.set(title=title,xlabel='Configured setting; parameters in tables',ylabel='Rejection rate (95% replicate MC interval)');ax.legend()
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
        ax.plot([0,1],[0,1],':',color='gray');ax.set(title=suite,xlabel='Original power',ylabel='Borrowed-information power',xlim=(0,1),ylim=(0,1));ax.legend(fontsize=7)
    figures['power_by_setting']=fig
    fig,axes=plt.subplots(1,2,figsize=(12,4))
    base=chrom[chrom.runname.str.startswith('baseline_')]
    for ax,(architecture,metric) in zip(axes,[('null','alpha_null'),('shared','power_shared')]):
        d=base[(base.architecture==architecture)&(base.metric==metric)].copy();d['label']=d.method.map(METHODS).fillna(d.method)
        d=d[d.label.isin(['Original','traceC','traceCB'])].set_index('label').reindex(['Original','traceC','traceCB'])
        ax.errorbar(d.index,d['mean'],yerr=[d['mean']-d.ci_low,d.ci_high-d['mean']],fmt='o',capsize=5);ax.set(title=f'chr22 baseline: {architecture}',ylabel='Mean gene rate per replicate; 95% MC CI')
        if architecture=='null':ax.axhline(.05,color='gray',ls='--')
    figures['chr22_calibration_power']=fig
    fig,axes=plt.subplots(1,2,figsize=(11,3.5))
    for ax,metric in zip(axes,['power','actual_fsr_nonzero']):
        for (setting,method),d in mash[mash.metric==metric].groupby(['setting','method']):
            prop='0.8' if 'propt_0.8' in setting else '0.4';ax.plot(d.threshold,d.estimate,label=f'{method}, proportion={prop}');ax.fill_between(d.threshold,d.ci_low,d.ci_high,alpha=.12)
        ax.set(xlabel='lfsr selection threshold',ylabel=metric,title='mashr: replicate ratio uncertainty');ax.legend(fontsize=7)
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
    return finish(root,'simulations',figures,{'coverage_and_ranges':coverage,'small_window_MC':small,'chr22_MC':chrom,'mashr_MC':mash,'matched_formula_comparison':paired},paths)
