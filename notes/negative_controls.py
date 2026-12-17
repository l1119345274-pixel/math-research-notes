"""Optional negative controls for the research notes. No changes to original inputs.
Every expected failure must be an AssertionError at the specified mathematical test.
Run verify_all.py independently for the unmodified data.
"""
from pathlib import Path
from tempfile import TemporaryDirectory
from subprocess import run,PIPE
from shutil import copyfile
import json,sys

BASE=Path(__file__).resolve().parent

def try_case(title,entry,files,mutate,need):
    with TemporaryDirectory() as folder:
        tmp=Path(folder)
        for name in [entry]+files:
            dst=tmp/name
            dst.parent.mkdir(exist_ok=True,parents=True)
            copyfile(BASE/name,dst)
        mutate(tmp)
        p=run([sys.executable,'-B',entry],cwd=tmp,stdout=PIPE,stderr=PIPE,text=True)
        if p.returncode==0 or 'AssertionError' not in p.stderr or need not in p.stderr:
            raise RuntimeError('Incorrect outcome for '+title+'\n'+p.stderr)
        print('REJECTED',title,'at',need,flush=True)

def substitute(path,old,new):
    def change(tmp):
        f=tmp/path
        data=f.read_text()
        assert data.count(old)==1
        f.write_text(data.replace(old,new))
    return change
def json_change(path,fn):
    def change(tmp):
        f=tmp/path
        data=json.loads(f.read_text())
        fn(data)
        f.write_text(json.dumps(data))
    return change
def move_weight(data):
    # Preserve normalization and positivity but change the projected entropies.
    q=data['A'][0][2]//5
    data['A'][0][2]-=q
    data['A'][1][2]+=q
    assert sum(v for _,_,v in data['A'])==data['P']
def perturb_trial(data):
    data[0][1][0]*=-1
def perturb_step(data):
    data['data']['11a1']['0'][0][0]=25000

def main():
    if not __debug__:raise RuntimeError('Keep assertions enabled')
    try_case('004 normalized mass transfer','004_verify.py',['004_data.json','004_Bronder.json'],
             json_change('004_data.json',move_weight),'assert bound>goal')
    for q,a in [('022','68943872'),('100','704202670080')]:
        try_case(q+' one extra configuration','ramsey_verify.py',['022_counts.txt','100_counts.txt'],
                 substitute(q+'_counts.txt',a,str(int(a)+1)),'assert objective(old)==expected')
    try_case('039 insufficient Fourier correction','039_bridge.py',['039_sonny/cert_93a.json'],
             substitute('039_bridge.py','0.0003555512','0.0003554500'),'z+lam*w1>0')
    for method,assertion in [('055_verify.py','assert min(v[:-d*d])'),('055_independent.py','assert min(poly[:-d*d])')]:
        try_case('055 changed weight using '+method,method,['055_weights.json'],
                 json_change('055_weights.json',perturb_step),assertion)
    try_case('076 one sign reversed','076_upper.py',['076_extended.py','076_upper.json'],
             json_change('076_upper.json',perturb_trial),'assert h+err <')
    try_case('097 increased target exponent','097_verify.py',[],
             substitute('097_verify.py','12725583638973314243879427722346','12725583638973314243879427722347'),
             '10**36*gap>270000*F*Q')
    print('PASS: all 8 modified copies were rejected at the designated inequalities.')
if __name__=='__main__':main()
