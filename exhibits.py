from tables import *
import gzip
from matplotlib.ticker import PercentFormatter
from matplotlib.lines import Line2D
from matplotlib.colors import TwoSlopeNorm
from sklearn.metrics import roc_curve,precision_recall_curve
plt.rcParams.update({'font.size':11,'axes.titlesize':12,'axes.titleweight':'bold','axes.titlelocation':'left','axes.labelcolor':'#233647','axes.edgecolor':'#788d9c','text.color':'#152d40','xtick.color':'#233647','ytick.color':'#233647','pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False,'lines.linewidth':2})
P=Path('figures');P.mkdir(exist_ok=True)
c=['#116697','#008478','#b15021','#814b90']
short=['HE','HF','ME','MF']
seeds=[13,42,123,2024,3407]
def save(fig,k):
 for ext in ['pdf','png']:fig.savefig(P/(k+'.'+ext),dpi=325,facecolor='white',pad_inches=.04,bbox_inches='tight')
 plt.close(fig)
def grid(p,y='y'):
 p.grid(axis=y,color='#d9e2e7',lw=.75);p.set_axisbelow(True)
def pair(h=3.9):
 return plt.subplots(1,2,figsize=(9.0,h),layout='constrained')
def panels(ax,labels):
 for i,p in enumerate(ax):
    p.set_title(chr(65+i)+'   '+labels[i],pad=10)
    grid(p)
def sub(ds,key):
 return g[(g.key==key)&(g.ds==ds)].sort_values('seed')
def by(key):return np.array([sub(z,key).AUROC.mean() for z in cells])
sq=pd.read_csv('cohort.csv');mask={z:sq.split.values==z for z in cells}
# Mean performance and variation between initialisations
fig,ax=pair(3.8)
panels(ax,['Human','Mouse'])
for i,z in enumerate(cells):
 p=ax[i//2];v=s.loc[[(k,z) for k in keys]]
 p.errorbar(np.arange(6),v.AUROC_mean,yerr=v.AUROC_std,color=c[i],label=names[i].split()[1],marker=['o','s'][i%2],ls=['-','--'][i%2],capsize=3)
 p.set_xticks(range(6),['100','250','500','1,000','2,000','4,096'],fontsize=9.5);p.set_ylim(.667,.83);p.set_xlabel('Retained hexamers')
 p.legend(loc='upper left',frameon=False,ncol=2,fontsize=10)
ax[0].set_ylabel('Mean AUROC')
save(fig,'sweep')
# Paired changes for each seed
fig,p=plt.subplots(figsize=(9,3.25),layout='constrained')
for i,z in enumerate(cells):
 diff=sub(z,'lr4096').AUROC.values-sub(z,'lr100').AUROC.values
 p.plot([diff.min(),diff.max()],[i,i],color=c[i],alpha=.4,lw=2)
 for j,delta in enumerate(diff):
    p.scatter(delta,i+(j-2)*.092,marker=['o','^','s','D','v'][j],color=c[i],edgecolors='white',linewidths=.65,s=70,zorder=4)
p.set_yticks(range(4),names);p.set_ylim(3.5,-.55);p.set_xlim(0,.075);p.set_xlabel('AUROC gain from 100 to 4,096 words');grid(p,'x')
p.legend(handles=[Line2D([0],[0],marker=x,color='#405567',lw=0,label=str(j)) for x,j in zip('o^sDv',seeds)],loc='lower right',ncol=1,title='Seed',frameon=False,fontsize=9)
save(fig,'seeds')
# Curves from saved probabilities on the four evaluation cohorts
fig,ax=pair(4.05);panels(ax,['Receiver operating characteristic','Precision–recall'])
for i,z in enumerate(cells):
 ys=sq.y.values[mask[z]];gridx=np.linspace(0,1,501);rs=[];ps=[]
 for run in sub(z,'lr4096').run:
    with np.load('runs/'+run+'.npz') as f:prob=f['prob'][mask[z]]
    fp,tp,_=roc_curve(ys,prob,drop_intermediate=False);pr,rec,_=precision_recall_curve(ys,prob)
    rs.append(np.interp(gridx,fp,tp));ps.append(np.interp(gridx,rec[::-1],pr[::-1]))
 for a1,array in zip(ax,[rs,ps]):
    a1.plot(gridx,np.mean(array,0),color=c[i],label=z,ls=['-','--','-.',':'][i],lw=2.2)
ax[0].plot([0,1],[0,1],color='0.45',lw=1,ls='--');ax[1].axhline(.5,color='0.45',lw=1,ls='--')
for a1,x,y in zip(ax,['False positive rate','Recall'],['True positive rate','Precision']):
 a1.set(xlabel=x,ylabel=y,xlim=(0,1),ylim=(0,1.02))
ax[0].legend(loc='lower right',ncol=2,frameon=False,fontsize=9.5)
save(fig,'curves')
# Changes from the 100-word comparator for each of six variants
modes=['seq','word','dual','plain','align','cross']
variants=['Sequence only','Word only','Concatenation','Cross addition','Alignment only','Complete R2']
av=ab.groupby(['model','key','ds']).AUROC.mean()
fig,ax=pair(3.7)
for ix,(q,k) in enumerate(zip(ax,['lr500','lr4096'])):
 values=np.array([[av[mo,k,z]-av[mo,'lr100',z] for z in cells] for mo in modes])
 heat=q.imshow(values,cmap='Blues',vmin=0,vmax=.065,aspect='auto')
 q.set_xticks(range(4),short);q.set_yticks(range(6),variants if ix==0 else ['']*6)
 q.set_title(['A   500 minus 100','B   4,096 minus 100'][ix],pad=9)
 q.tick_params(length=0)
 for y,x in np.ndindex(values.shape):
    q.text(x,y,'%.3f'%values[y,x],color='white' if values[y,x]>.034 else '#172c3f',ha='center',va='center',fontsize=10)
fig.colorbar(heat,ax=ax,shrink=.84,pad=.025,label='AUROC gain',ticks=[0,.02,.04,.06])
save(fig,'ablation')
# Composition, first on all windows and then conditional on exact count
counts=np.array([w.count('G')+w.count('C') for w in gzip.open('windows.txt.gz','rt')])
fig,ax=plt.subplots(2,2,figsize=(9,5.0),layout='constrained',sharex=True,sharey=True)
for i,(q,z) in enumerate(zip(ax.flat,cells)):
 q.set_title(chr(65+i)+'   '+names[i],fontsize=11,pad=5);grid(q)
 for y0,col,sty in [(1,'#185e88','-'),(0,'#b04e27','--')]:
    cnt=counts[mask[z]&(sq.y.values==y0)]
    freq,e=np.histogram(cnt,bins=np.arange(0,206,5))
    q.plot(e[:-1]+2,100*freq/len(cnt),ls=sty,color=col,lw=1.8,label='Promoter' if y0 else 'Enhancer')
 q.set_xlim(0,205);q.set_xticks([0,40,80,120,160,200])
 if i%2==0:q.set_ylabel('Windows (%)')
 if i>=2:q.set_xlabel('G + C bases per window')
ax[0,0].legend(loc='upper left',frameon=False,fontsize=8.5,handlelength=1.6)
save(fig,'gc')
def forest():
 fig,q=plt.subplots(figsize=(9,3.25),layout='constrained')
 for f,col,dy,lab,mark in [(b,c[0],-.13,'All pairs','o'),(m,c[2],.13,'Equal GC count','s')]:
    v=f.loc[cells];q.errorbar(v.estimate,np.arange(4)+dy,xerr=[v.estimate-v.low,v.high-v.estimate],label=lab,fmt=mark,color=col,lw=1.8,capsize=4)
 q.axvline(0,color='#384d60',ls=':');q.set_yticks(range(4),names);q.set_ylim(3.85,-.55)
 q.legend(loc='lower right',ncol=2,frameon=False,fontsize=10);grid(q,'x');q.set_xlabel('Change in concordance from 100 to 4,096 words')
 save(fig,'matched')
forest()
# Auditable differences across classifiers
models=[('lr4096','LR','TF–IDF + LR'),('mean','LR','Mean vectors + LR'),('onehot','CNN','One-hot CNN'),('embedding','CNN','Hexamer CNN'),('DNA','LR','DNABERT frozen'),('DNA','tuned','DNABERT tuned'),('NT','LR','NT-500M frozen'),('NT','tuned','NT-500M tuned'),('lr4096','cross','HiRegGraph-X R2')]
def benchmark(k,mod):
 return base[(base.key==k)&(base.model==mod)].groupby('ds').AUROC.mean().loc[cells].to_numpy()
pairci=pd.read_csv('sensitivity/paired.csv').set_index(['comparison','ds'])
fig,q=plt.subplots(figsize=(9,4.35),layout='constrained')
for i,(k,mo,lab) in enumerate(models[:-1]):
 delta=benchmark(k,mo)-by('lr4096')
 for j,v0 in enumerate(delta):
    row=pairci.loc[(k+'_'+mo,cells[j])]
    assert abs(row.estimate-v0)<1.e-10
    q.errorbar(v0,i+(j-1.5)*.185,xerr=[[v0-row.low],[row.high-v0]],fmt='os^D'[j],color=c[j],ms=4,elinewidth=1.05,capsize=1.5,label=cells[j] if i==0 else None)
q.axvline(0,color='#324959',ls='--',lw=1.2);q.set_yticks(range(8),[row[2] for row in models[:-1]])
q.set_ylim(7.55,-.65);grid(q,'x')
q.legend(loc='upper left',ncol=2,frameon=False,fontsize=9,columnspacing=.4,handletextpad=.25)
q.set_xlabel('AUROC difference relative to HiRegGraph-X R2');save(fig,'modeldiff')
training=pd.read_csv('training.csv')
fig,q=plt.subplots(figsize=(9,3.1),layout='constrained')
for j,k in enumerate([100,500,4096]):
 h=training[training.run.str.fullmatch(fr'lr{k}_cross_\d+_0\.1')].groupby('step').val_auc
 assert (h.size()==5).all()
 q.errorbar(h.mean().index,h.mean(),yerr=h.std(),label=f'{k:,} words',color=c[j],fmt=['o-','s--','^-.'][j],capsize=3)
q.set_xticks(range(5,31,5));q.set_xlabel('Epoch');q.set_ylabel('Validation AUROC');grid(q)
q.legend(loc='lower right',ncol=3,frameon=False,fontsize=9)
save(fig,'validation')

