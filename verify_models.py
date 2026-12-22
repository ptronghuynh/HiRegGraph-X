from train import *
from cnn import CNN
from sklearn.metrics import matthews_corrcoef,f1_score
rows=list(csv.DictReader(open('metrics.csv')))
r={s['run']:s for s in rows if s['ds']=='HF'}
audit=[]
for k,ids in configs():
    X=torch.from_numpy(np.load(cache/(k+'.npy')))
    for name,v in r.items():
        if v['key']!=k or v['model']=='LR':continue
        state=torch.load('runs/'+name+'.pt',weights_only=True)
        m=Graph(v['model'],float(v['alpha']))
        m.load_state_dict(state);m.eval()
        with torch.no_grad():z=m(X)[0].numpy()
        expected=np.load('runs/'+name+'.npz')['logit']
        err=float(np.max(abs(z-expected)));assert err<1e-5
        audit.append([name,err])
for name,v in r.items():
    if v['model']!='CNN':continue
    use=v['key']=='embedding'
    data=torch.tensor(np.load(cache/'base.npz')['tokens' if use else 'bases'],dtype=torch.long)
    m=CNN(use);m.load_state_dict(torch.load('runs/'+name+'.pt',weights_only=True));m.eval()
    with torch.no_grad():z=torch.cat([m(q) for q in data.split(256)]).numpy()
    err=float(np.max(abs(z-np.load('runs/'+name+'.npz')['logit'])));assert err<1e-5
    audit.append([name,err])
for seed in seeds:
    t=[np.load(f'runs/lr100_cross_{seed}_{a}_30.npz')['logit'].tobytes() for a in [.01,.1,.5,1.]]
    assert len(set(t))==4
with open('replay.csv','w',newline='') as h:
 w=csv.writer(h);w.writerow(['checkpoint','max_logit_error']);w.writerows(audit)
print(len(audit),'replayed',max(v[1] for v in audit))

