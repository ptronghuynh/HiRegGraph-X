from features import *
import torch,torch.nn as nn,torch.nn.functional as fn,sys,hashlib
from scipy.special import expit
from sklearn.metrics import roc_auc_score
torch.set_num_threads(3)
torch.use_deterministic_algorithms(True)
time0=time.perf_counter
for name in ['runs','teachers']:Path(name).mkdir(exist_ok=True)
def save(run,z,state,fit,infer,batch=11200):
    f='runs/'+run
    torch.save(state,f+'.pt')
    np.savez(f+'.npz',logit=z,prob=expit(z),pred=(z>=0).astype('i1'),y=Y)
    with open('timing.csv','a',newline='') as h:
        csv.writer(h).writerow([run,fit,infer,batch,hashlib.sha256(Path(f+'.pt').read_bytes()).hexdigest(),hashlib.sha256(z.tobytes()).hexdigest()])
def log(run,step,loss,auc):
    with open('training.csv','a',newline='') as h:csv.writer(h).writerow([run,step,loss,auc])
x=sp.load_npz(cache/'tfidf.npz')
def logistic(key,z):
    t=time0(); model=LogisticRegression(max_iter=5000 if key in ("DNA","NT") else 300,tol=1e-6).fit(z[:N],Y[:N]);fit=time0()-t
    logits=model.decision_function(z)
    q=z[test];times=[]
    for _ in range(7):
        t=time0();model.decision_function(q);times.append(time0()-t)
    save(key+'_LR_0',logits,dict(w=torch.tensor(model.coef_),b=torch.tensor(model.intercept_)),fit,np.median(times))
    log(key+'_LR_0',model.n_iter_[0],np.logaddexp(0,(1-2*Y[:N])*logits[:N]).mean(),roc_auc_score(Y[val],logits[val]))
    return torch.tensor(logits,dtype=torch.float)
val=S=='val';ad=S=='adapt';test=np.isin(S,['HE','ME','HF','MF'])
y=torch.tensor(Y[:N],dtype=torch.float)
class Graph(nn.Module):
    def __init__(self,mode,alpha):
        super().__init__()
        self.mode=mode;self.alpha=alpha
        self.a=nn.Linear(128,32);self.b=nn.Linear(64,32)
        self.out=nn.Sequential(nn.Linear(64,32),nn.ReLU(),nn.Dropout(.15),nn.Linear(32,1))
    def forward(self,X):
        A,B,G,H=X.unbind(dim=1)
        a=self.a(torch.cat([A,G],dim=1)).relu()
        b=self.b(B).relu()
        if self.mode=='seq':b=b*0
        elif self.mode=='word':a=a*0
        elif self.mode!='dual':
            b=b+self.alpha*self.b(H).relu()
            a=a+b
        h=torch.cat([a,b],dim=1)
        return self.out(h).flatten(),h
def cov(z):
    z=z-z.mean(0)
    return z.T@z/(len(z)-1)
def run(key,X,teacher,seed,mode='cross',alpha=.1):
    torch.manual_seed(seed)
    m=Graph(mode,alpha)
    opt=torch.optim.AdamW(m.parameters(),lr=.006)
    base=key+'_'+mode+'_'+str(seed)+'_'+str(alpha)
    xt=X[:N];xm=X[ad];xv=X[val];xe=X[test]
    elapsed=0.
    for epoch in range(1,31):
        t=time0()
        m.train();opt.zero_grad()
        z,h=m(xt);loss=fn.binary_cross_entropy_with_logits(z,y)
        if mode in ('cross','align') and epoch>20:
            target=m(xm)[1]
            loss=loss+.2*(cov(h)-cov(target)).square().mean()/4
            if epoch>25 and mode=='cross':loss=loss+.3*4*fn.binary_cross_entropy_with_logits(z/2,(teacher[:N]/2).sigmoid())
        loss.backward();opt.step()
        elapsed+=time0()-t
        if epoch%5==0:
            m.eval()
            with torch.no_grad():log(base,epoch,loss.item(),roc_auc_score(Y[val],m(xv)[0].numpy()))
        if epoch==30 or (mode=='cross' and epoch in [20,25]):
            m.eval()
            with torch.no_grad():
                logits=m(X)[0].numpy()
                times=[]
                for _ in range(7):
                    t=time0();m(xe);times.append(time0()-t)
            save(base+'_'+str(epoch),logits,m.state_dict(),elapsed,np.median(times))
def main():
    Path('training.csv').write_text('run,step,loss,val_auc\n')
    Path('timing.csv').write_text('run,fit_s,forward_s,batch,checkpoint_sha256,logit_sha256\n')
    for key,ids in configs():
        t=time0()
        X=torch.from_numpy(np.load(cache/(key+'.npy')))
        teacher=logistic(key,normalize(x[:,ids].tocsr()))
        for seed in seeds:
            if key.startswith('rand') and key!='rand'+str(seed):continue
            run(key,X,teacher,seed)
            if key in ['lr100','lr500','lr4096']:
                for mode in ['seq','word','dual','plain','align']:run(key,X,teacher,seed,mode)
            if key=='lr100':
                for a in [.01,.5,1.]:run(key,X,teacher,seed,alpha=a)
        print(key,time0()-t,flush=True)
    C=sp.load_npz(cache/'tfidf.npz')
    C.data/=np.load(cache/'base.npz')['idf'][C.indices]
    V=np.load(cache/'lr4096_graph.npz')
    order=np.argsort(V['ids'])
    logistic('mean',normalize(C,norm='l1')@V['V'][order])
if __name__=='__main__':main()


