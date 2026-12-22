from pathlib import Path
import numpy as np,csv,gzip,itertools,time
from scipy import sparse as sp
from sklearn.feature_extraction.text import TfidfTransformer
from sklearn.preprocessing import normalize
from sklearn.decomposition import TruncatedSVD
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import mutual_info_score
from threadpoolctl import threadpool_limits
threadpool_limits(3)
cache=Path('cache');cache.mkdir(exist_ok=True)
seeds=[13,42,123,2024,3407]
words=np.array([''.join(v) for v in itertools.product('ACGT',repeat=6)])
meta=list(csv.DictReader(open('cohort.csv')))
Y=np.array([int(r['y']) for r in meta])
S=np.array([r['split'] for r in meta])
tr=S=='train'; sel=S=='selector'
assert np.array_equal(np.flatnonzero(tr),np.arange(10000))
N=sum(tr)
def setup():
 t=time.perf_counter()
 seq=np.frombuffer(gzip.open('windows.txt.gz','rb').read().replace(b'\r',b'').replace(b'\n',b''),dtype='S1').reshape(len(Y),200)
 bases=np.searchsorted(np.array(list('ACGT'),dtype='S1'),seq).astype('int32')
 tokens=np.zeros((len(Y),195),'int32')
 for i in range(6):tokens=tokens*4+bases[:,i:i+195]
 counts=sp.csr_matrix((np.ones(tokens.size,'f'),tokens.ravel().copy(),np.arange(0,tokens.size+1,195)),shape=(len(Y),4096))
 counts.sum_duplicates()
 tf=TfidfTransformer().fit(counts[tr])
 x=tf.transform(counts).astype('f')
 np.savez(cache/'base.npz',bases=bases,tokens=tokens,idf=tf.idf_)
 sp.save_npz(cache/'tfidf.npz',x,compressed=False)
 def rank(idx):
    m=LogisticRegression(C=1,max_iter=300,tol=1e-6).fit(x[idx],Y[idx])
    return m.coef_[0]
 lr=rank(tr);oracle=rank(sel)
 presence=(counts[tr]>0).astype(float)
 a,b=[np.asarray(presence[Y[tr]==k].sum(0)).ravel() for k in [0,1]]
 mi=np.array([mutual_info_score(None,None,contingency=np.array([[i,5000-i],[j,5000-j]])) for i,j in zip(a,b)])
 np.savez(cache/'ranking.npz',lr=lr,oracle=oracle,mi=mi)
 print('setup seconds',time.perf_counter()-t,flush=True)
def configs():
 r=np.load(cache/'ranking.npz')
 for n in [100,500,4096,250,1000,2000]:
    yield 'lr'+str(n),np.argsort(-abs(r['lr']),kind='stable')[:n]
 for key in ['mi','oracle']:yield key+'100',np.argsort(-abs(r[key]),kind='stable')[:100]
 for seed in seeds:yield 'rand'+str(seed),np.random.default_rng(seed).permutation(4096)[:100]
def build(key,ids,x):
 t=time.perf_counter()
 (cache/(key+'.txt')).write_text('\n'.join(words[ids])+'\n')
 X=normalize(x[:,ids].tocsr())
 svd=TruncatedSVD(64,n_iter=5,random_state=42).fit(X[tr])
 V=svd.components_.T.astype('f')
 codes={words[j]:i for i,j in enumerate(ids)}
 links=set()
 for w,i in codes.items():
    for z in [w.translate(str.maketrans('ACGT','TGCA'))[::-1]]+[w[1:]+b for b in 'ACGT']:
        if z in codes and i!=codes[z]:links.update([(i,codes[z]),(codes[z],i)])
 P=sp.eye(len(ids),dtype='f',format='csr')
 if links:
    r,c=zip(*sorted(links));P+=sp.csr_matrix((np.ones(len(r),'f'),(r,c)),shape=P.shape)
 P=normalize(P,norm='l1')
 A=X@V;B=X@(P@V)
 q=normalize(A)
 index=[]
 for l in range(0,len(q),256):
    score=q[l:l+256]@q[:N].T
    np.fill_diagonal(score[:,l:],-2)
    index.append(np.argpartition(-score,9,axis=1)[:,:10])
 idx=np.vstack(index).astype('i')
 G=sp.csr_matrix((np.full(idx.size,.1,'f'),idx.ravel(),np.arange(0,idx.size+1,10)),shape=(len(q),N))
 def scale(z):return (z-z[:N].mean(0))/np.maximum(z[:N].std(0),.0001)
 F=np.stack([scale(z) for z in (A,B,G@A[:N],G@B[:N])],axis=1)
 np.save(cache/(key+'.npy'),F)
 np.savez(cache/(key+'_graph.npz'),idx=idx,ids=ids,V=V,edges=np.asarray(sorted(links)))
 sec=time.perf_counter()-t
 with open('graphs.csv','a',newline='') as file:
    for ds in ['train','HE','ME','HF','MF']:
        mask=S==ds
        csv.writer(file).writerow([key,ds,len(links),mask.sum()*10,(Y[idx[mask]]==Y[mask,None]).mean(),np.mean(np.linalg.norm(A[mask],axis=1)==0),sec])
 print(key,round(sec,2),flush=True)
if __name__=='__main__':
 setup()
 Path('graphs.csv').write_text('key,dataset,word_edges,directed_edges,neighbor_label_agreement,zero_fraction,seconds\n')
 x=sp.load_npz(cache/'tfidf.npz')
 for k,ids in configs():build(k,ids,x)


