from train import *
import shutil
for tag in ['DNA','NT']:
 f=Path('cache/'+tag+'.npy')
 if f.exists():
    Z=np.load(f)
    if not Path('runs/'+tag+'_LR_0.npz').exists():logistic(tag,Z)
 f=Path('cache/'+tag+'_tuned.npy')
 if f.exists():
    z=np.load(f);key=tag+'_tuned_42'
    if not Path('runs/'+key+'.npz').exists():
        shutil.copyfile(tag+'_tuned.pt','runs/'+key+'.pt')
        np.savez('runs/'+key+'.npz',logit=z,prob=expit(z),pred=(z>=0).astype('i1'),y=Y)
        with open('timing.csv','a',newline='') as h:
            csv.writer(h).writerow([key,'','',64,hashlib.sha256(Path('runs/'+key+'.pt').read_bytes()).hexdigest(),hashlib.sha256(z.tobytes()).hexdigest()])

