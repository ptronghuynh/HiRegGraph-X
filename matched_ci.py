from scores import *
import gzip
gc=np.array([s.count('G')+s.count('C') for s in gzip.open('windows.txt.gz','rt')])
rng=np.random.default_rng(913)
def blocks(i):
 r=meta[i];return (r['species'],r['chrom'],int(r['left'])//1000000)
out={}
for species in 'HM':
 labels={k:j for j,k in enumerate(sorted({blocks(i) for i in range(len(Y)) if S[i] in [species+'E',species+'F']}))}
 W=rng.multinomial(len(labels),np.full(len(labels),1/len(labels)),size=2000).astype('i2')
 for name in [species+'E',species+'F']:
    idx=np.flatnonzero(S==name)
    ii,jj=np.nonzero(gc[idx[Y[idx]==1],None]==gc[idx[Y[idx]==0]])
    a=idx[Y[idx]==1][ii];b=idx[Y[idx]==0][jj]
    def win(k):
        s=[]
        for seed in [13,42,123,2024,3407]:
            z=np.load(f'runs/lr{k}_cross_{seed}_0.1_30.npz')['prob']
            s.append((z[a]>z[b])+.5*(z[a]==z[b]))
        return np.mean(s,axis=0)
    v=win(4096)-win(100)
    left=[labels[blocks(i)] for i in a];right=[labels[blocks(i)] for i in b]
    values=[v.mean()]
    for w in np.array_split(W,40):
        weights=w[:,left]*w[:,right]
        values.extend((weights*v).sum(1)/weights.sum(1))
    out[name]=np.array(values)
out['interaction']=(out['MF']-out['ME'])-(out['HF']-out['HE'])
with open('matched_ci.csv','w',newline='') as f:
 w=csv.writer(f);w.writerow(['ds','estimate','low','high'])
 for k,v in out.items():w.writerow([k,v[0],*np.quantile(v[1:],[.025,.975])])

