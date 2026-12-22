from pathlib import Path
import csv,hashlib,numpy as np
from scipy.special import expit
from sklearn.metrics import roc_auc_score,average_precision_score,auc,precision_recall_curve
meta=list(csv.DictReader(open('cohort.csv')))
Y=np.array([int(r['y']) for r in meta]);S=np.array([r['split'] for r in meta])
def calc(y,p,h):
    tn,fp,fn,tp=np.bincount(2*y+h,minlength=4).astype(float)
    div=lambda a,b:a/b if b else 0.
    acc=(tp+tn)/len(y);precision=div(tp,tp+fp);recall=tp/(tp+fn)
    binary=2*tp/(2*tp+fp+fn);macro=(binary+2*tn/(2*tn+fp+fn))/2
    mr=(recall+tn/(tn+fp))/2;mp=(precision+div(tn,tn+fn))/2
    assert macro<=acc+1e-12 and abs(mr-acc)<1e-12
    pr,rc,_=precision_recall_curve(y,p)
    return [acc,precision,recall,binary,mp,mr,macro,div(tp*tn-fp*fn,((tp+fp)*(tn+fn)*(tp+fn)*(tn+fp))**.5),roc_auc_score(y,p),auc(rc,pr),average_precision_score(y,p),tn,fp,fn,tp]
def sha(f):return hashlib.sha256(Path(f).read_bytes()).hexdigest()
def main():
    timing={v['run']:v for v in csv.DictReader(open('timing.csv'))}
    out=[]
    for f in sorted(Path('runs').glob('*.npz')):
        run=f.stem
        if run not in timing:continue
        params=run.split('_')
        key,model,seed=params[:3]
        alpha,epoch=params[3:] if len(params)==5 else ('0','0')
        v=Path('cache',key+'.txt')
        with np.load(f) as z:
            p,h=z['prob'],z['pred']
            assert np.array_equal(Y,z['y']) and np.array_equal(h,z['logit']>=0) and np.allclose(p,expit(z['logit']))
            assert hashlib.sha256(z['logit'].tobytes()).hexdigest()==timing[run]['logit_sha256']
            if f.with_suffix('.pt').exists():assert sha(f.with_suffix('.pt'))==timing[run]['checkpoint_sha256']
            for ds in ['HE','ME','HF','MF']:
                b=S==ds
                out.append([run,key,model,seed,alpha,epoch,ds,sha(v) if v.exists() else 'NA']+calc(Y[b],p[b],h[b]))
    with open('metrics.csv','w',newline='') as file:
        w=csv.writer(file);w.writerow('run key model seed alpha epoch ds vocab_hash acc precision recall binaryF1 macroP macroR macroF1 MCC AUROC PRAUC AP TN FP FN TP'.split());w.writerows(out)
    print(len(out),'rows')
if __name__=='__main__':main()

