from scores import *
from scipy.stats import t
from collections import defaultdict
import gzip
seq=gzip.open('windows.txt.gz','rt').read().splitlines()
assert len(seq)==len(meta)==len({min(s,s.translate(str.maketrans('ACGT','TGCA'))[::-1]) for s in seq})
windows=defaultdict(list)
for i,r in enumerate(meta):
 assert hashlib.sha256(seq[i].encode()).hexdigest()==r['sha256']
 windows[r['species'],r['chrom']].append((min(int(r['left']),int(r['start'])),max(int(r['right']),int(r['end']))))
for v in windows.values():
 v.sort()
 assert all(a[1]<=b[0] for a,b in zip(v,v[1:]))
for f in Path('cache').glob('*_graph.npz'):
 q=np.load(f)['idx']
 assert q.max()<10000 and not np.any(q[:10000]==np.arange(10000)[:,None])
print('Cohort and graph checks passed')
seeds=[13,42,123,2024,3407]
ds=['HE','HF','ME','MF'];R=2000
def blocks(i):
 r=meta[i];return (r['species'],r['chrom'],int(r['left'])//1000000)
rng=np.random.default_rng(913)
# share each block draw across assays from the same species
ids=np.array([blocks(i) for i in range(len(Y))],dtype=object)
def auc_boot(scores,target,weights):
 idx=np.argsort(scores)
 y=target[idx]
 ends=np.flatnonzero(np.r_[np.diff(scores[idx])!=0,True])
 out=[]
 for a in range(0,len(weights),100):
    w=weights[a:a+100,idx]
    pos=np.add.reduceat(w*y,ends,axis=1)
    neg=np.add.reduceat(w*(1-y),ends,axis=1)
    out.append((pos*(neg.cumsum(1)-neg*.5)).sum(1)/pos.sum(1)/neg.sum(1))
 return np.concatenate(out)
def calcboot(config,mask,weights):
 pred=[]
 for seed in seeds:
    name=config.replace('SEED',str(seed))
    pred.append(np.load('runs/'+name+'.npz')['prob'][mask])
 return np.mean([auc_boot(z,Y[mask],weights) for z in pred],axis=0)
results={}
for species in 'HM':
 indices=sorted({blocks(i) for i in range(len(Y)) if S[i] in [species+'E',species+'F']})
 labels={k:j for j,k in enumerate(indices)}
 W=rng.multinomial(len(indices),np.full(len(indices),1/len(indices)),size=R).astype('i2')
 for name in [species+'E',species+'F']:
    mask=S==name
    w=W[:,[labels[blocks(i)] for i in np.flatnonzero(mask)]]
    w=np.vstack((np.ones((1,mask.sum()),dtype='i2'),w))
    a,b,c=[calcboot(x+'_cross_SEED_0.1_30',mask,w) for x in ['lr100','lr4096','randSEED']]
    results[name]=b-a
    results[name+'_selected_minus_random']=a-c
    results[name+'_full_minus_mean']=b-auc_boot(np.load('runs/mean_LR_0.npz')['prob'][mask],Y[mask],w)
results['human_F-E']=results['HF']-results['HE']
results['mouse_F-E']=results['MF']-results['ME']
results['interaction']=results['mouse_F-E']-results['human_F-E']
with open('bootstrap.csv','w',newline='') as f:
 writer=csv.writer(f);writer.writerow(['contrast','estimate','low','high'])
 for k,v in results.items():
    row=[k,v[0],*np.quantile(v[1:],[.025,.975])];print(*row);writer.writerow(row)

