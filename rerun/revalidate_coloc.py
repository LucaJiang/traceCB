"""Repair only completed coloc outputs rejected by the empty-frame dtype check."""
import datetime
import json
import os
import time
from downstream import ROOT, atomic, definitions, state_path, validate, refresh


def main():
    jobs=definitions()
    archive=ROOT/'provenance/coloc_validation_repair'
    archive.mkdir(exist_ok=True)
    repaired=[]
    while True:
        for job in jobs:
            path=state_path(job)
            if not path.exists():
                continue
            state=json.loads(path.read_text())
            if state.get('status')!='failed' or state.get('exit_code')!=0:
                continue
            if "TypeError: ufunc 'isfinite' not supported" not in state.get('blocker',''):
                continue
            rows=validate(job)
            prior=archive/path.name
            if not prior.exists():
                atomic(prior,state)
            state.update(status='success',rows=rows,
                         revalidated_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
                         validation_note='Explicit float conversion accepts header-only zero-candidate results; finite, range and posterior-sum checks retained.',
                         original_validation_failure=str(prior))
            state.pop('blocker',None)
            atomic(path,state)
            repaired.append(dict(task_id=job['task_id'],rows=rows,output=job['output']))
            print(job['task_id'],rows,flush=True)
        atomic(archive/'summary.json',dict(status='running',pid=os.getpid(),repaired=repaired))
        scheduler=json.loads((ROOT/'control/downstream_scheduler.json').read_text())
        if scheduler['pending']==0 and scheduler['running']==0:
            refresh(jobs)
            atomic(archive/'summary.json',dict(status='complete',repaired=repaired))
            break
        time.sleep(20)


if __name__=='__main__':
    main()
