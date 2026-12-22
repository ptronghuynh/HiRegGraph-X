"""Weighted AUROC with grouped ties and independent validation."""
import numpy as np
from sklearn.metrics import roc_auc_score
def auc_boot(scores,target,weights):
 idx=np.argsort(scores)
 y=target[idx]
 # reduceat takes the first position of each equal-score group.
 starts=np.flatnonzero(np.r_[True,np.diff(scores[idx])!=0])
 out=[]
 for a in range(0,len(weights),100):
    w=weights[a:a+100,idx]
    pos=np.add.reduceat(w*y,starts,axis=1)
    neg=np.add.reduceat(w*(1-y),starts,axis=1)
    out.append((pos*(neg.cumsum(1)-neg*.5)).sum(1)/pos.sum(1)/neg.sum(1))
 vals=np.concatenate(out)
 # Independent validation includes ties, zero multiplicities and resampled observations.
 for i in (0,1,len(weights)-1):
    assert abs(vals[i]-roc_auc_score(target,scores,sample_weight=weights[i]))<1e-10
 return vals
