from pathlib import Path
import pandas as pd,numpy as np
from scipy.stats import t
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
out=Path('tables');out.mkdir(exist_ok=True)
d=pd.read_csv('metrics.csv')
assert not d.duplicated(['run','ds']).any()
d.loc[d.key.str.startswith('rand'),'key']='random'
cells=['HE','HF','ME','MF']
names=['Human ENCODE','Human FANTOM5','Mouse ENCODE','Mouse FANTOM5']
cols=['acc','precision','recall','binaryF1','macroP','macroR','macroF1','AUROC','PRAUC','AP','MCC']
sizes=[100,250,500,1000,2000,4096]
keys=['lr'+str(k) for k in sizes]
g=d.query('model=="cross" and alpha==0.1 and epoch==30')
def export(name,frame,groups):
 r=frame.groupby(groups)[cols].agg(['mean','std','count'])
 r.columns=['_'.join(v) for v in r.columns]
 r['halfwidth_seed95']=r.AUROC_std*t.ppf(.975,r.AUROC_count-1)/np.sqrt(r.AUROC_count)
 r.to_csv(out/(name+'.csv'),float_format='%.8f')
 return r
s=export('sweep',g[g.key.isin(keys)],['key','ds'])
export('controls',g[~g.key.isin(keys[1:])],['key','ds'])
ab=d.query("epoch==30 and alpha==0.1 and key in ['lr100','lr500','lr4096']")
export('ablation',ab,['model','key','ds'])
export('phases',d.query("model=='cross' and alpha==0.1 and key in ['lr100','lr500','lr4096']"),['key','epoch','ds'])
export('alpha',d.query("model=='cross' and epoch==30 and key=='lr100'"),['alpha','ds'])
base=pd.concat([d.query("model in ['CNN','LR','tuned'] and key in ['onehot','embedding','lr4096','mean','DNA','NT']"),g.query("key=='lr4096'")])
export('baselines',base,['model','key','ds'])
for f in ['graphs','composition','bootstrap','matched_ci']:pd.read_csv(f+'.csv').to_csv(out/(f+'.csv'),index=False)
b=pd.read_csv('bootstrap.csv',index_col=0)
m=pd.read_csv('matched_ci.csv',index_col=0)
