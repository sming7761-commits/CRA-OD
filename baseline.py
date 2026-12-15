"""Replay the actual CRA-FI streaming algorithm on the paired FI-plan subset."""
from protocol import *
from concurrent.futures import ProcessPoolExecutor
import csv
from hashlib import sha256
if not os.getenv("CRA_FI_DIR"):
    raise SystemExit("Set CRA_FI_DIR to a local CRA-FI checkout. See README.md.")
SOURCE=Path(os.environ["CRA_FI_DIR"]).resolve()
if not (SOURCE/"core.py").is_file() and (SOURCE/"CRA-FI"/"core.py").is_file():
    SOURCE=SOURCE/"CRA-FI"
frozen={'core.py': '136bb512eeebea0d82083fa890ff301ddd5811703ba1ffaab51eb5a0f3b68857', 'joint_evidence.py': 'fd2cc4778bc88481613b246c4271af904720eb00a7f93b49b8e7165e388c59d3'}
for module,expected in frozen.items():
    if sha256((SOURCE/module).read_bytes().replace(b'\r\n',b'\n')).hexdigest()!=expected:
        raise ValueError(f"Unexpected baseline revision of {module}. See README.md.")
sys.path.insert(0,str(SOURCE))
from joint_evidence import diagnose_joint
def run(task):
    law,i=task
    x=sample(law,i)
    rows=[]
    for truth in 'HBG':
        R,L,H=split(x,'FI',truth)
        z=np.column_stack((L,H)).ravel()
        u=np.tile([1.,2.],160)
        out=diagnose_joint(R,z,u,True)
        rows.append((law,i,truth,out['labels'] or 'empty',128+out['time']))
    return rows
if __name__=='__main__':
    tasks=[(law,i) for law in LAWS for i in range(PAIR)]
    path=RESULTS/'cra.csv'
    assert not path.exists()
    first=run(tasks[0])
    with path.open('x',newline='') as f, ProcessPoolExecutor(max_workers=4) as pool:
        writer=csv.writer(f)
        writer.writerow(['law','rep','truth','set','cost'])
        writer.writerows(first)
        for k,rows in enumerate(pool.map(run,tasks[1:],chunksize=4),2):
            writer.writerows(rows)
            if k%64==0:
                f.flush()
                print(k,flush=True)

