"""After order_check.py. Same point estimators, seed and resampling scheme as R2 intervals.py."""
from pathlib import Path
import numpy as np, csv, os
from sklearn.metrics import roc_auc_score
out=Path(__file__).resolve().parent
os.chdir(out.parent)
import sys
sys.path.insert(0,str(out.parent))
from block_auc import auc_boot
m=[list(csv.DictReader(open(p))) for p in ['cohort.csv',out/'reversed.csv']]
p=[np.array([[np.load(f'runs/lr{k}_cross_{s}_0.1_30.npz')['prob'] for s in [13,42,123,2024,3407]] for k in [100,4096]]),np.load(out/'reversed.npz')['prob']]
orig={r['contrast']:np.array([float(r[i]) for i in ['estimate','low','high']]) for r in csv.DictReader(open('bootstrap.csv'))}
def point(v):return np.r_[v[0],np.quantile(v[1:],[.025,.975])]
store={}
for tag in ['EE','EF','FE','FF']:
    rng=np.random.default_rng(913)
    vals={}
    for species,letter in zip('HM',tag):
        i=int(letter=='F')
        blocks=lambda r:(r['species'],r['chrom'],int(r['left'])//1000000)
        labels={k:j for j,k in enumerate(sorted({blocks(r) for r in m[i] if r['split'] in [species+'E',species+'F']}))}
        W=rng.multinomial(len(labels),np.full(len(labels),1/len(labels)),size=2000).astype('i2')
        for res in 'EF':
            name=species+res
            idx=[j for j,r in enumerate(m[i]) if r['split']==name]
            w=W[:,[labels[blocks(m[i][j])] for j in idx]]
            w=np.vstack((np.ones((1,len(idx)),dtype='i2'),w))
            y=np.array([int(m[i][j]['y']) for j in idx])
            cache_key=(name,letter,W.shape[1],W[0].tobytes(),W[-1].tobytes())
            if cache_key not in store:
                au=[np.mean([auc_boot(v[idx],y,w) for v in cfgset],axis=0) for cfgset in p[i]]
                store[cache_key]=au[1]-au[0]
            vals[name]=store[cache_key]
    vals['human_F-E']=vals['HF']-vals['HE']
    vals['mouse_F-E']=vals['MF']-vals['ME']
    vals['interaction']=vals['mouse_F-E']-vals['human_F-E']
    if tag=='EE':
        for name,v in vals.items():np.testing.assert_allclose(point(v),orig[name],atol=1e-10)
    with open(out/'sensitivity.csv','w' if tag=='EE' else 'a',newline='') as f:
        w=csv.writer(f)
        if tag=='EE':w.writerow(['human_first','mouse_first','comparison','estimate','lower95','upper95'])
        for name,v in vals.items():w.writerow([*tag,name,*point(v)])
    print(tag,[(k,point(v).round(5).tolist()) for k,v in vals.items()],flush=True)

