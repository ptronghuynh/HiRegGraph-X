"""Exploratory R2 analyses. Run after scores.py and intervals.py from the project root."""
from pathlib import Path
import csv,gzip
import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score
from scores import meta,S,Y
d=pd.read_csv('metrics.csv')
out=Path('sensitivity')
seedlist=[13,42,123,2024,3407]
seq=gzip.open('windows.txt.gz','rt').read().splitlines()
counts=np.array([s.count('G')+s.count('C') for s in seq])
words=Path('cache/lr4096.txt').read_text().splitlines()
ranks={w:i+1 for i,w in enumerate(words)}
first=np.array([min(ranks[s[j:j+6]] for j in range(195)) for s in seq])
sizes=[100,250,500,1000,2000,4096]
for k in sizes:assert words[:k]==Path(f'cache/lr{k}.txt').read_text().splitlines()
zero=pd.DataFrame({k:first>k for k in sizes}).groupby(S).sum()
zero.to_csv(out/'zeros.csv',index_label='split')
def blocks(i):
 r=meta[i];return (r['species'],r['chrom'],int(r['left'])//1000000)
def area(scores,target,weights):
 order=np.argsort(scores)
 y=target[order]
 start=np.flatnonzero(np.r_[True,np.diff(scores[order])!=0])
 values=[]
 for a in range(0,len(weights),100):
    w=weights[a:a+100,order]
    pos=np.add.reduceat(w*y,start,axis=1)
    neg=np.add.reduceat(w*(1-y),start,axis=1)
    values.extend((pos*(neg.cumsum(1)-neg*.5)).sum(1)/pos.sum(1)/neg.sum(1))
 v=np.array(values)
 for j in (0,1,1000,2000):
    np.testing.assert_allclose(v[j],roc_auc_score(target,scores,sample_weight=weights[j]),atol=1e-12,rtol=0)
 return v
rng=np.random.default_rng(913)
records=[]
ref=pd.read_csv('bootstrap.csv',index_col=0)
for species in 'HM':
 bins=sorted({blocks(i) for i in range(len(Y)) if S[i] in [species+'E',species+'F']})
 lookup=dict(zip(bins,range(len(bins))))
 W=rng.multinomial(len(bins),np.full(len(bins),1/len(bins)),size=2000).astype('i2')
 for ds in [species+'E',species+'F']:
    mask=S==ds
    w=W[:,[lookup[blocks(i)] for i in np.flatnonzero(mask)]]
    w=np.vstack([np.ones((1,mask.sum()),dtype='i2'),w])
    rows=d[d.ds==ds]
    def evalset(key,model='cross',ep=30,nonzero=False):
        take=rows[(rows.model==model)&(rows.key.str.startswith('rand') if key=='random' else (rows.key==key))]
        if model=='cross':take=take[(take.alpha==.1)&(take.epoch==ep)]
        take=take.sort_values('seed')
        if model in ('tuned','LR'):assert len(take)==1
        else:assert list(take.seed)==seedlist
        sub=first[mask]<=100 if nonzero else np.ones(mask.sum(),dtype=bool)
        a=np.mean([area(np.load('runs/'+r+'.npz')['prob'][mask][sub],Y[mask][sub],w[:,sub]) for r in take.run],axis=0)
        if not nonzero:np.testing.assert_allclose(a[0],take.AUROC.mean(),atol=1e-10)
        return a
    def save(name,vec):
        ci=np.r_[vec[0],np.quantile(vec[1:],[.025,.975])]
        records.append([ds,name,*ci])
        return ci
    full=evalset('lr4096');small=evalset('lr100')
    np.testing.assert_allclose(save('full-small',full-small),ref.loc[ds].values,atol=1e-10)
    gc=area(counts[mask],Y[mask],w)
    save('gc',gc-full)
    save('word',evalset('lr4096','word')-full)
    save('teacher',full-evalset('lr4096','align'))
    for ep in (20,25):
        base=evalset('lr4096',ep=ep)
        save('gc'+str(ep),gc-base)
        save('gain'+str(ep),base-evalset('lr100',ep=ep))
    for key in ['random','mi100','oracle100']:
        save('source-'+key,small-evalset(key))
    for key,mo in [('lr4096','LR'),('mean','LR'),('onehot','CNN'),('embedding','CNN'),('DNA','LR'),('DNA','tuned'),('NT','LR'),('NT','tuned')]:
        save(key+'_'+mo,evalset(key,mo)-full)
    save('nonzero',evalset('lr4096',nonzero=True)-evalset('lr100',nonzero=True))
    print(ds,'complete',flush=True)
pd.DataFrame(records,columns=['ds','comparison','estimate','low','high']).to_csv(out/'paired.csv',index=False)
