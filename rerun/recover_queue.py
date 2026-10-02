"""Recover a queue after its old process pool drains; never run two schedulers."""
import json,subprocess,sys,time
from pathlib import Path
import psutil
from config import ROOT,REPO
name=sys.argv[1];path=ROOT/'control'/f'launch_{name}.json';record=json.loads(path.read_text());pid=record['pid']
command=sys.argv[2:] or record['command']
while psutil.pid_exists(pid):
    try:
        if psutil.Process(pid).status()==psutil.STATUS_ZOMBIE:break
    except psutil.Error:break
    time.sleep(15)
subprocess.run([sys.executable,str(REPO/'rerun/launch.py'),name,*command],check=True)
