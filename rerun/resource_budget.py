"""Global admission budget shared by every computation queue in this run."""
from contextlib import contextmanager
from pathlib import Path
import fcntl,json,os,shutil,time
import psutil
ROOT=Path(os.environ.get('TRACECB_RUN_ROOT','/home/wjiang49/traceCB_core_rerun_20261002'))
CONTROL=ROOT/'control/resources';CONTROL.mkdir(parents=True,exist_ok=True)
MAX_CPU=460

def atomic(path, value):
    temp=path.with_suffix('.tmp');temp.write_text(json.dumps(value,indent=2));temp.replace(path)

def memory_limit():
    limits=[psutil.virtual_memory().total]
    # cgroup v2 may be mounted below a namespace-specific root.
    for line in Path('/proc/self/mountinfo').read_text().splitlines():
        if ' - cgroup2 ' not in line:continue
        base=Path(line.split()[4])
        paths=[base/'memory.max']
        for group in Path('/proc/self/cgroup').read_text().splitlines():
            if group.startswith('0::'):paths.append(base/group[3:].lstrip('/')/'memory.max')
        for p in paths:
            try:
                raw=p.read_text().strip()
                if raw!='max':limits.append(int(raw))
            except OSError:pass
    return min(limits)

@contextmanager
def lease(task_id, memory_gib=4, cpus=1):
    """Reserve measured peak memory, leaving host and cgroup memory headroom."""
    assert len(os.sched_getaffinity(0))<=MAX_CPU
    path=CONTROL/f'lease_{os.getpid()}.json'
    limit=memory_limit();reserve=int(memory_gib*1024**3)
    while True:
        admitted=False
        with (CONTROL/'budget.lock').open('a') as f:
            fcntl.flock(f,fcntl.LOCK_EX)
            active=[]
            for p in CONTROL.glob('lease_*.json'):
                try:
                    entry=json.loads(p.read_text())
                except FileNotFoundError:
                    continue  # a finishing worker released its reservation
                if not psutil.pid_exists(entry['pid']):p.unlink(missing_ok=True);continue
                active.append(entry)
            vm=psutil.virtual_memory()
            committed=sum(x['memory_bytes'] for x in active)
            cpu=sum(x['cpus'] for x in active)
            # Reserve future peaks on top of all currently occupied host memory.
            usage=vm.total-vm.available
            admitted=(cpu+cpus<=440 and committed+reserve<.80*limit
                      and usage+reserve<.85*limit and vm.available>reserve+100*1024**3
                      and shutil.disk_usage(ROOT).free>220*1024**3)
            if admitted:
                atomic(path,dict(task_id=task_id,pid=os.getpid(),cpus=cpus,memory_bytes=reserve,start=time.time()))
        if admitted:break
        time.sleep(3)
    try:yield
    finally:path.unlink(missing_ok=True)

def monitor():
    # Durable resource samples; no signals are sent to unrelated processes.
    with (CONTROL/'monitor.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        while not (ROOT/'control/stop_resource_monitor').exists():
            active=[]
            for path in CONTROL.glob('lease_*.json'):
                try:active.append(json.loads(path.read_text()))
                except (OSError,json.JSONDecodeError):pass
            rss=0;cpu=0
            for item in active:
                try:
                    p=psutil.Process(item['pid']);rss+=p.memory_info().rss;cpu+=sum(p.cpu_times()[:2])
                except psutil.Error:pass
            vm=psutil.virtual_memory()
            record=dict(time=time.time(),active_jobs=len(active),reserved_cpus=sum(x['cpus'] for x in active),rss_bytes=rss,cumulative_active_cpu_seconds=cpu,host_memory_used=vm.total-vm.available,host_memory_total=vm.total,effective_memory_limit=memory_limit(),disk_free=shutil.disk_usage(ROOT).free,affinity=len(os.sched_getaffinity(0)))
            with (CONTROL/'samples.jsonl').open('a') as f:f.write(json.dumps(record)+'\n')
            atomic(CONTROL/'latest.json',record)
            time.sleep(15)
if __name__=='__main__':monitor()
