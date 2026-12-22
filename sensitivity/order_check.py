"""Run in the original R2 workspace with the archived raw inputs and fitted checkpoints."""
from pathlib import Path
import sys, os, csv, itertools, gzip, hashlib, tempfile, shutil, collections
import numpy as np
root=Path(__file__).resolve().parents[1]
os.chdir(root)
out=Path(__file__).resolve().parent
if __name__!='__main__':raise RuntimeError('Run as a script')
source=(root/'cohorts.py').read_text(encoding='utf-8-sig')
prefix=source[:source.index('occupied=collections.')]
sampler=source[source.index('occupied=collections.'):source.index('for split,n in')]
ns={}
exec(prefix,ns)
raw=ns['groups']
splits=['HE','ME','HF','MF']
allnames=['train','val','selector']+splits+['adapt']
sizes=dict(train=5000,val=900,selector=1600,adapt=1000,HE=1400,HF=1400,ME=1400,MF=1400)
def generate(order):
    ns['groups']={k:v.copy() for k,v in raw.items()}
    ns['audit']=collections.Counter()
    exec(sampler,ns)
    for task in ['train','val','selector',*order,'adapt']:
        for _ in range(sizes[task]):
            for y in (0,1):ns['add'](task,y)
    d={key:[] for key in allnames}
    for row in ns['selected']:d[row[0]].append(row)
    return d
orig=generate(splits)
rows=lambda data:[r for n in allnames for r in data[n]]
metadata=list(csv.reader(open('cohort.csv')))
assert [list(map(str,r[:-1]))+[hashlib.sha256(r[-1].encode()).hexdigest()] for r in rows(orig)]==metadata[1:]
sets={}
orders=[]
for order in itertools.permutations(splits):
    d=generate(order)
    for n in ['train','val','selector','adapt']:assert d[n]==orig[n],n
    pair=''.join('E' if order.index(x+'E')<order.index(x+'F') else 'F' for x in 'HM')
    if pair in sets:assert d==sets[pair]
    else:sets[pair]=d
    orders.append([' '.join(order),*list(pair)]+[len(set(d[n])-set(orig[n])) for n in splits])
with open(out/'orders.csv','w',newline='') as f:
    w=csv.writer(f);w.writerow(['order','human_first','mouse_first']+['replaced_'+n for n in splits]);w.writerows(orders)
for k,d in sets.items():
    for n in splits:assert d[n]==sets[k['HM'.index(n[0])]*2][n]
    print(k,[len(set(d[n])-set(orig[n])) for n in splits],flush=True)
ns.clear();del raw
seeds=[13,42,123,2024,3407]
def runname(k,s):return f'lr{k}_cross_{s}_0.1_30'
def saved(k,s):return np.load(root/'runs'/(runname(k,s)+'.npz'))['prob']
origp=np.array([[saved(k,s) for s in seeds] for k in (100,4096)])
with tempfile.TemporaryDirectory(dir=out) as tmp:
    os.chdir(tmp)
    try:
        with open('cohort.csv','w',newline='') as f,gzip.open('windows.txt.gz','wt') as gz:
            w=csv.writer(f);w.writerow(metadata[0])
            for *r,seq in rows(sets['FF']):
                w.writerow(r+[hashlib.sha256(seq.encode()).hexdigest()]);gz.write(seq+'\n')
        sys.path.insert(0,str(root))
        import features as ft
        ft.setup()
        import train as tr
        import torch
        from scipy.special import expit
        swapped=np.empty_like(origp)
        for key,ids in ft.configs():
            if key not in ['lr100','lr4096']:continue
            k=int(key[2:]);i=[100,4096].index(k)
            ft.build(key,ids,tr.x)
            old=np.load(root/'cache'/(key+'_graph.npz'))
            new=np.load(Path('cache')/(key+'_graph.npz'))
            for field in ['V','ids','edges']:np.testing.assert_array_equal(old[field],new[field])
            old.close();new.close()
            X=torch.from_numpy(np.load(Path('cache')/(key+'.npy')))
            for j,seed in enumerate(seeds):
                model=tr.Graph('cross',.1)
                model.load_state_dict(torch.load(root/'runs'/(runname(k,seed)+'.pt'),weights_only=True))
                model.eval()
                with torch.no_grad():swapped[i,j]=expit(model(X)[0].numpy())
        pos={r:i for i,r in enumerate(rows(orig))}
        paired=[(pos[row],i) for i,row in enumerate(rows(sets['FF'])) if row in pos]
        ix,jx=map(list,zip(*paired))
        diff=np.abs(origp[:,:,ix]-swapped[:,:,jx])
        print('Shared rows, max probability error',len(ix),diff.max(),flush=True)
        assert diff.max()<1.e-6
    finally:os.chdir(root)
np.savez_compressed(out/'reversed.npz',prob=swapped)
with open(out/'reversed.csv','w',newline='') as f:
    w=csv.writer(f);w.writerow(metadata[0])
    for *r,seq in rows(sets['FF']):w.writerow(r+[hashlib.sha256(seq.encode()).hexdigest()])
print('Validated all orders',flush=True)
