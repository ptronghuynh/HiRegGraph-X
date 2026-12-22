from pathlib import Path
import os,csv,gzip,numpy as np
out=Path(__file__).resolve().parent
os.chdir(out.parent)
meta=list(csv.DictReader(open('cohort.csv')))
seq=gzip.open('windows.txt.gz','rt').read().splitlines()
gc=np.array([s.count('G')+s.count('C') for s in seq])
Y=np.array([int(r['y']) for r in meta])
S=np.array([r['split'] for r in meta])
words=set(Path('cache/lr100.txt').read_text().splitlines())
mask=np.array([any(w[i:i+6] in words for i in range(195)) for w in seq])
seed=913
rng=np.random.default_rng(seed)
def blocks(i):
 r=meta[i];return (r['species'],r['chrom'],int(r['left'])//1000000)
with open(out/'joint_gc_nonzero.csv','w',newline='') as f:
 w=csv.writer(f);w.writerow(['cohort','pairs_before','windows_before','windows_nonzero','pairs_after','matched_gain_after','lower95','upper95'])
 for species in 'HM':
    labels={k:j for j,k in enumerate(sorted({blocks(i) for i in range(len(Y)) if S[i] in [species+'E',species+'F']}))}
    W=rng.multinomial(len(labels),np.full(len(labels),1/len(labels)),size=2000).astype('i2')
    for ds in [species+'E',species+'F']:
        pos=np.where((S==ds)&(Y==1))[0]; neg=np.where((S==ds)&(Y==0))[0]
        ii,jj=np.nonzero(gc[pos,None]==gc[neg])
        a=pos[ii];b=neg[jj]
        n=len(a);u=len(np.unique(np.r_[a,b]))
        keep=mask[a]&mask[b];a=a[keep];b=b[keep]
        def win(k):
            vals=[]
            for sd in [13,42,123,2024,3407]:
                v=np.load(f'runs/lr{k}_cross_{sd}_0.1_30.npz')['prob']
                vals.append((v[a]>v[b])+.5*(v[a]==v[b]))
            return np.mean(vals,axis=0)
        diff=win(4096)-win(100)
        ia=[labels[blocks(i)] for i in a];ib=[labels[blocks(i)] for i in b]
        digs=[]
        for block in np.array_split(W,40):
            weight=block[:,ia]*block[:,ib]
            digs.extend((weight*diff).sum(1)/weight.sum(1))
        r=[ds,n,u,mask[S==ds].sum(),len(a),diff.mean(),*np.quantile(digs,[.025,.975])]
        w.writerow(r);print(*r)
