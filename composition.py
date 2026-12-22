from scores import *
import gzip
from sklearn.metrics import roc_auc_score
gc=np.array([s.count('G')+s.count('C') for s in gzip.open('windows.txt.gz','rt')])
def score(ds):
 b=S==ds
 groups=[b&(gc==v) for v in np.unique(gc[b])]
 groups=[g for g in groups if len(set(Y[g]))==2]
 weight=np.array([Y[g].sum()*(1-Y[g]).sum() for g in groups],float)
 row=[ds,int(weight.sum()),roc_auc_score(Y[b],gc[b])]
 for key in ['lr100','lr4096']:
    vals=[]
    for seed in [13,42,123,2024,3407]:
        z=np.load(f'runs/{key}_cross_{seed}_0.1_30.npz')['prob']
        def within(mask):
            y=Y[mask];p=z[mask];d=p[y==1,None]-p[y==0]
            return (np.sum(d>0)+.5*np.sum(d==0))/d.size
        vals.append(np.average([within(g) for g in groups],weights=weight))
    row.append(np.mean(vals))
 return row+[row[-1]-row[-2]]
with open('composition.csv','w',newline='') as f:
 w=csv.writer(f);w.writerow(['ds','pairs','GC_only','within100','within4096','change'])
 for ds in ['HE','HF','ME','MF']:w.writerow(score(ds))

