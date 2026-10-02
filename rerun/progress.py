"""Refresh human-readable progress from durable states without claiming completion."""
import collections,csv,datetime,json,os,time
from pathlib import Path
from config import ROOT
from identity import atomic

def counts(path):
    if not path.exists():return {}
    with path.open() as h:return dict(collections.Counter(row['status'] for row in csv.DictReader(h)))

def refresh():
    now=datetime.datetime.now(datetime.timezone.utc).isoformat()
    resources=json.loads((ROOT/'control/resources/latest.json').read_text())
    current={}
    for name,filename in [('真实数据','real_job_manifest.csv'),('小窗口模拟','simulation_job_manifest.csv'),('chr22 分片','simulation_chr22_job_manifest.csv'),('共定位','downstream_job_manifest.csv'),('论文图表','manuscript_figure_manifest.csv'),('富集阶段','enrichment_job_manifest.csv')]:
        current[name]=counts(ROOT/filename)
    small=collections.Counter()
    for path in (ROOT/'provenance/simulation/jobs').glob('sim_*.json'):
        small[json.loads(path.read_text())['status']]+=1
    small['pending']=606-sum(small.values());current['小窗口模拟']=dict(small)
    real=collections.Counter()
    from identity import real_jobs, resumable
    for job in real_jobs():
        path=Path(job['output'])/'job_state.json'
        if not path.exists():real['pending']+=1
        elif resumable(path,job):real['verified_identity_success']+=1
        else:
            state=json.loads(path.read_text())
            real['obsolete_success' if state['status']=='success' else state['status']]+=1
    current['真实数据']=dict(real)
    notebooks=json.loads((ROOT/'notebook_manifest.json').read_text())['notebooks']
    notebook_count=sum(entry['status']=='success' for entry in notebooks)
    agent=json.loads((ROOT/'control/agent_start.json').read_text())
    session=(ROOT/'control/session_id.txt').read_text().strip()
    text=f'''# 当前状态（进行中）

更新：{now}。agent PID {agent['pid']}；session `{session}`；状态更新 PID {os.getpid()}。

范围：EAS_eQTLGen、EAS_GTEx、AFR_eQTLGen（660 个真实数据任务）；七类正式模拟，包括 chr22 和 mashr。AFR_GTEx 排除。S-LDSC、ORA、GSEA/通路复制仅 EAS_eQTLGen；三队列普通 eSNP 复制与共定位均包含。

核心：111 tests passed；SE-only 试点精确复现 321 基因、GMM 143、tissue 72、traceC eGenes 113、traceCB eGenes 125、traceCB SNP–gene 9981。chr22 快照 `68c1b35`，真实数据回退快照 `1771a89`，同祖源组织 LD 修正后小窗口快照 `fce3454`；身份不同的早期真实数据结果必须重新运行，当前 success 数不能单独视作最终验证。

| 队列 | 持久化状态计数 |
|---|---|
'''
    text+=''.join(f'| {k} | `{json.dumps(v,ensure_ascii=False)}` |\n' for k,v in current.items())
    text+=f'''
资源最新采样：亲和性 {resources['affinity']}/512 CPU，预留 {resources['reserved_cpus']} CPU；主机内存使用 {resources['host_memory_used']/resources['effective_memory_limit']:.1%}；可用磁盘 {resources['disk_free']/1024**4:.2f} TiB。全局准入上限 440 CPU，内层线程 1。

五本 notebook 源码已创建，已成功执行 {notebook_count}/5；所有处理和绘图在 Python main() 内。正式输出齐备后执行独立完整性检查、五本 notebook、图形人工检查、中文报告与最终本地提交。目前不满足最终完成条件。

调度恢复：早期资源 lease 文件消失竞争已修复；队列清空后补齐任务。真实数据的非正 LDSC 工作方差按基因显式回退并记录原因；未使用任意方差截断掩盖问题。完整日志与冻结版本见 provenance/、control/、logs/。
'''
    temp=ROOT/'STATUS.md.tmp';temp.write_text(text);temp.replace(ROOT/'STATUS.md')
    atomic(ROOT/'control/progress.json',dict(updated=now,counts=current,resources=resources,status='in_progress'))
    return current

if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('--watch',action='store_true');a=p.parse_args()
    while True:
        print(json.dumps(refresh(),ensure_ascii=False),flush=True)
        if not a.watch or (ROOT/'control/stop_progress').exists():break
        time.sleep(120)
