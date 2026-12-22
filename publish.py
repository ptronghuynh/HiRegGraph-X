
from exhibits import *
from docx import Document
from docx.shared import Pt,Cm,RGBColor
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from lxml import etree as ET
import re,json,hashlib

title='Hexamer vocabulary size and base composition in promoter–enhancer classification across human and mouse datasets'
author='Pham Trong Huynh'
aff=['Faculty of Information Technology, Ho Chi Minh City University of Natural Resources and Environment, 236B Le Van Sy, Ho Chi Minh City, Vietnam','Corresponding author   ·   pthuynh@hcmunre.edu.vn']
def init():
 global doc
 doc=Document();sec=doc.sections[0]
 sec.page_width=Cm(21);sec.page_height=Cm(29.7);sec.left_margin=sec.right_margin=Cm(2.25);sec.top_margin=sec.bottom_margin=Cm(2.05)
 doc.core_properties.title=title;doc.core_properties.author=author
 for style,size in [('Normal',12),('Heading 1',15),('Heading 2',12.5)]:
    st=doc.styles[style];st.font.name='Times New Roman';st.font.size=Pt(size);st.font.color.rgb=RGBColor.from_string('123C4B' if size>12 else '141414')
    st.paragraph_format.space_before=Pt(4 if size>12 else 0);st.paragraph_format.space_after=Pt(5);st.paragraph_format.line_spacing=1.08
def p(x,size=11.5,bold=False,center=False):
 v=doc.add_paragraph();v.alignment=1 if center else 0
 for y in re.split(r'((?:Introduction|Methods|Results|Conclusion)\. )',x):
    if re.search('φ[sw]|[ᵢⱼ]|C_GC',y):
        for piece in re.split('(φ[sw]|cᵢⱼ|dⱼ|pᵢ|pⱼ|C_GC)',y):
            if re.fullmatch('φ[sw]|cᵢⱼ|dⱼ|pᵢ|pⱼ|C_GC',piece):
                r=v.add_run(piece[0]);r.italic=True;r.font.size=Pt(size)
                r=v.add_run(piece[1:].lstrip('_').replace('ᵢ','i').replace('ⱼ','j'));r.italic=True;r.font.subscript=True;r.font.size=Pt(size)
            else:
                r=v.add_run(piece);r.font.size=Pt(size)
        continue
    r=v.add_run(y);r.font.size=Pt(size);r.bold=bold or y in ['Introduction. ','Methods. ','Results. ','Conclusion. ']
 return v
def tex(x):return x.replace('%',r'\%').replace('&',r'\&').replace('_',r'\_').replace('α',r'$\alpha$').replace('−',r'$-$').replace('×',r'$\times$').replace('·',r'$\cdot$')
def v(key,ds,metric='AUROC'):return g[(g.key==key)&(g.ds==ds)][metric].mean()
def vec(k):return [v(k,q) for q in cells]
def f(x):return ('%.4f'%x).replace('-','−')
def span(r):return f(r.low)+' to '+f(r.high)
gc=pd.read_csv('composition.csv',index_col=0)
a=ab.query('ds=="HF" and key=="lr100"').groupby('model').AUROC.mean()
alph=d.query('key=="lr100" and ds=="HF" and model=="cross" and epoch==30').groupby('alpha').AUROC.mean()
phase=d.query('key=="lr100" and ds=="HF" and model=="cross" and alpha==0.1').groupby('epoch').AUROC.mean()
tm=pd.read_csv('timing.csv')
tq=tm[tm.run.str.fullmatch('lr4096_cross_.*_0.1_30')]
gs=pd.read_csv('graphs.csv')
r=[b.loc[z+'_selected_minus_random','estimate'] for z in cells]
numbers={i:b.loc[i,'estimate'] for i in cells}
numbers.update(dict(int=b.loc['interaction','estimate'],il=b.loc['interaction','low'],ih=b.loc['interaction','high'],gc=gc.loc['HF','GC_only'],full=v('lr4096','HF'),mhf=m.loc['HF','estimate'],ml=m.loc['HF','low'],mu=m.loc['HF','high'],mmf=m.loc['MF','estimate'],mml=m.loc['MF','low'],mmu=m.loc['MF','high'],min100=min(vec('lr100')),max100=max(vec('lr100')),minfull=min(vec('lr4096')),maxfull=max(vec('lr4096')),hd=b.loc['human_F-E','estimate'],md=b.loc['mouse_F-E','estimate'],rmin=min(r),rmax=max(r),oracle=v('oracle100','HF'),sel=v('lr100','HF'),abmin=a.min(),abmax=a.max(),word=ab.query('key=="lr4096" and model=="word" and ds=="HF"').AUROC.mean(),amin=alph.min(),amax=alph.max(),ph1=phase[20],ph2=phase[25],equal=gc.loc['HF','within4096'],mequal=gc.loc['MF','within4096'],mean=base.query('key=="mean" and ds=="HF"').AUROC.mean(),prep=gs.query('key=="lr4096"').seconds.iloc[0],infer=tq.forward_s.median()*1000))
args={k:f(j) for k,j in numbers.items()}
fmt=lambda x: ('%.4f'%x).replace('-','−')
metric=lambda df,col: [fmt(df[df.ds==z][col].mean()) for z in cells]
def pm(x):return f'{x.mean():.4f} ± {x.std():.4f}'
def ci(row):return [fmt(row.estimate),fmt(row.low),fmt(row.high)]
def subval(key,mo,ds):return ab.query('model==@mo and key==@key and ds==@ds').AUROC.mean()
def nr(x):return f'{int(x):,}'
tabs={}
def tab(tag,cap,header,rr,notes,widths,div=()):
 assert len(header)==len(widths) and all(len(row)==len(header) for row in rr)
 tabs[tag]=(cap,[header]+rr,notes,widths,div)
 pd.DataFrame(rr,columns=header).to_csv(out/('paper_'+tag+'.csv'),index=False)
rr=[]
for idx,(task,source,chrs) in zip(['train','val','selector','adapt']+cells,[('Training','Human ENCODE','8–22'),('Validation','Human ENCODE','6–7'),('Target selector','Human FANTOM5','8–22'),('Adaptation','Mouse ENCODE','8–19')]+[(z,n,'1–5') for z,n in zip(cells,names)]):
 y=sq[sq.split==idx].y
 rr.append([task,source,chrs,nr(y.sum()),nr(len(y)-sum(y)),nr(len(y))])
tab('cohorts','Cohorts and chromosome partitions',['Role','Resource','Chr.','Promoters','Enhancers','Total'],rr,'HE, HF, ME and MF denote the four evaluation cohorts. The selector supplied labels for one ranking control. Mouse labels determined sampling balance but did not enter the adaptation loss.',[3.1,4.2,1.5,2.6,2.6,2],(4,))
tab('variants','Components retained in each matched-length comparison',['Variant','Sequence','Word','Addition','Alignment','Teacher'],[[n]+['Yes' if j=='1' else '–' for j in code] for n,code in zip(variants,['10000','01000','11000','11100','11110','11111'])],'Addition includes neighbour refinement. Alignment only retains the supervised loss and omits the teacher. A dash indicates that the component was disabled. All variants share the same evaluation rows and training duration.',[4,2.6,1.7,2.5,2.8,2.4])
tab('sweep','AUROC by vocabulary size and cohort',['Words']+short,[[nr(sz)]+[pm(sub(z,key).AUROC) for z in cells] for key,sz in zip(keys,sizes)],'Entries are mean ± sample standard deviation over five initialisations. All rows use the complete classifier at epoch 30 and the source ranking.',[1.75,3.6,3.6,3.6,3.6])
tab('contrasts','Paired gains and resource contrasts',['Comparison','Estimate','Lower 95%','Upper 95%'],[[lab]+ci(b.loc[z]) for z,lab in zip(cells+['human_F-E','mouse_F-E','interaction'],names+['Human FANTOM5 − ENCODE','Mouse FANTOM5 − ENCODE','Mouse − human contrast'])],'Upper rows compare 4,096 with 100 words. Lower rows compare those gains. Bounds are percentile limits from 2,000 paired genomic block samples.',[7,3,3,3],(4,6))
tab('controls','Selection rules at a fixed budget of 100 words',['Ranking']+short,[[label]+list(map(fmt,by(key))) for label,key in [('Source coefficients','lr100'),('Random subset','random'),('Mutual information','mi100'),('Target coefficients','oracle100')]],'Values are mean AUROC. The target ranking used a separate set of human FANTOM5 examples. Random selection changed with the initialisation seed.',[5.5]+[2.6]*4)
gr=gs.set_index(['key','dataset'])
tab('graphs','Graph connectivity and observed label agreement',['Words','Word links','Train']+short,[[nr(sz),nr(gr.loc[(key,'train'),'word_edges']/2)]+[fmt(gr.loc[(key,z),'neighbor_label_agreement']) for z in ['train']+cells] for sz,key in zip(sizes,keys)],'Word links count unique undirected pairs, excluding self-loops. Agreement is the fraction of same-label directed edges to training nodes. The denominator is 100,000 for training queries and 28,000 for each evaluation cohort.',[2.0,3.0]+[2.2]*5)
tab('metrics','Performance at three representative vocabulary sizes',['Cohort','Words','Acc.','F1+','Macro-F1','AUROC','AP','MCC'],[[z,nr(k[2:])]+[fmt(v(k,z,met)) for met in ['acc','binaryF1','macroF1','AUROC','AP','MCC']] for z in cells for k in ['lr100','lr500','lr4096']],'Scores are five-seed means. F1+ denotes promoter F1. AP denotes average precision. Accuracy, both F1 scores and MCC use the same threshold of 0.5.',[1.75,1.6,1.85,1.85,2.45,2.2,2.22,1.9],(3,6,9))
tab('ablation','AUROC across six architectural variants',['Words','Variant']+short,[[nr(key[2:]),lab]+[fmt(av[mo,key,z]) for z in cells] for key in ['lr100','lr500','lr4096'] for mo,lab in zip(modes,variants)],'Five-seed means at epoch 30. Complete R2 uses the same predictions as the main vocabulary comparison. Single-branch variants set the other branch to zero.',[1.85,4.6]+[2.4]*4,(6,12))
ph=d.query('model=="cross" and alpha==0.1').groupby(['key','epoch','ds']).AUROC.mean()
tab('phases','AUROC at successive training checkpoints',['Words','Epoch','Stage']+short,[[nr(k[2:]),str(epoch),obj]+[fmt(ph[k,epoch,z]) for z in cells] for k in ['lr100','lr500','lr4096'] for epoch,obj in zip([20,25,30],['Source','Phase 2','Phase 3'])],'Five-seed means along the same training trajectories. Phase 2 adds alignment after epoch 20. Phase 3 also adds the teacher after epoch 25. These checkpoints differ in duration.',[1.8,1.8,3.6]+[2.2]*4,(3,6))
tab('alpha','Sensitivity to word-neighbour weight at 100 words',['Weight α']+short,[[f'{a0:.2f}']+[f'{x:.6f}' for x in d.query('model=="cross" and epoch==30 and key=="lr100" and alpha==@a0').groupby('ds').AUROC.mean().loc[cells]] for a0 in [.01,.1,.5,1.]],'Mean AUROC at epoch 30. Six decimals expose small rank changes and do not imply that cohort performance is known to that precision.',[3]+[3.2]*4)
tab('comp','GC content, ranking performance and matched pair coverage',['Cohort','Prom.','Enh.','GC','R2','GC − R2','Pairs','Share'],[[z]+[str(int(np.median(counts[mask[z]&(sq.y.values==y)]))) if np.median(counts[mask[z]&(sq.y.values==y)])%1==0 else str(np.median(counts[mask[z]&(sq.y.values==y)])) for y in [1,0]]+[fmt(gc.loc[z,'GC_only']),fmt(v('lr4096',z)),fmt(gc.loc[z,'GC_only']-v('lr4096',z)),nr(gc.loc[z,'pairs']),f"{100*gc.loc[z,'pairs']/1400**2:.2f}%"] for z in cells],'Prom. and Enh. give median GC counts. GC and R2 give AUROC for the count alone and the full vocabulary at epoch 30. Pairs and share refer to equal-GC comparisons among 1,960,000 possible pairs.',[1.7,1.7,1.55,1.9,1.85,2.65,2.4,1.85])
tab('matched','Concordance restricted to identical GC counts',['Cohort','100','4,096','Gain','Lower 95%','Upper 95%'],[[z,fmt(gc.loc[z,'within100']),fmt(gc.loc[z,'within4096'])]+ci(m.loc[z]) for z in cells]+[['Interaction','–','–']+ci(m.loc['interaction'])],'Concordance gives half credit to tied scores. Intervals refer to the paired gains. The last row compares resource contrasts between species.',[3,2.2,2.2,2.4,3,3],(4,))
tab('models','AUROC for alternative classifiers and HiRegGraph-X R2',['Model']+short,[[lab]+list(map(fmt,benchmark(key,mo))) for key,mo,lab in models],'LR denotes logistic regression. Frozen representations use LR. Tuned models update the final encoder block and head. CNNs and R2 use five seeds. Other entries are single fits.',[5.5]+[2.6]*4,(2,4,8))
def time_row(k):
 t0=tm[tm.run.str.fullmatch(k+'_cross_.*_0.1_30')]
 assert len(t0)==5
 return [nr(k[2:]),f"{gr.loc[(k,'train'),'seconds']:.3f}",f'{t0.fit_s.median():.3f}',f'{1000*t0.forward_s.median():.3f}']
tab('runtime','CPU timings at each vocabulary size',['Words','Graph build (s)','Model fit (s)','Forward pass (ms)'],[time_row(k) for k in keys],'One graph build per vocabulary. Fitting and forward times are medians across five initialisations. Each timed forward pass processes all 11,200 cached test inputs.',[2.5,4.5,4,5])
eqs={
'weight':r'x_{ij}^{*}=c_{ij}\left[1+\log\left(\frac{1+N}{1+d_j}\right)\right]',
'graph':r'A=XV,\qquad B=XPV,\qquad V\in\mathbb{R}^{m\times64}',
'neighbours':r'A_{N}=GA_{\mathrm{tr}},\qquad B_{N}=GB_{\mathrm{tr}},\qquad G\in\mathbb{R}^{n\times N}',
'scale':r'u=[S(A)\Vert S(A_N)],\qquad v=S(B),\qquad w=S(B_N)',
'branches':r'a=\phi_s(u),\qquad b=\phi_w(v)+\alpha\,\phi_w(w),\qquad\alpha=0.1',
'fused':r'h=[a+b\Vert b],\qquad h\in\mathbb{R}^{n\times64}',
'loss':r'\mathcal{L}_e=\ell(z,y)+0.2\,\mathbf{1}_{e>20} L_C+0.3\,\mathbf{1}_{e>25} L_T',
'terms':r'L_C=\frac{\Vert D\Vert_F^2}{4\cdot64^2},\qquad L_T=4\,\ell(z/2,\sigma(t/2))',
'metrics':r'F_{1,P}=\frac{2TP}{2TP+FP+FN},\qquad F_{1,\mathrm{macro}}=\frac{F_{1,P}+F_{1,N}}{2}',
'contrast':r'I=(\Delta_{\mathrm{MF}}-\Delta_{\mathrm{ME}})-(\Delta_{\mathrm{HF}}-\Delta_{\mathrm{HE}})',
'matching':r'C_{\mathrm{GC}}=\frac{1}{|\Omega|}\sum_{(i,j)\in\Omega}\left[\mathbf{1}_{p_i>p_j}+\frac{1}{2}\mathbf{1}_{p_i=p_j}\right]'}
extra=dict(smin=fmt(min(sub('ME','lr4096').AUROC.values-sub('ME','lr100').AUROC.values)),smax=fmt(max(sub('ME','lr4096').AUROC.values-sub('ME','lr100').AUROC.values)),rhe=fmt(r[0]),rhf=fmt(r[1]),sourHE=fmt(v('lr100','HE')),targHE=fmt(v('oracle100','HE')),g2=fmt(gr.loc[('lr2000','HF'),'neighbor_label_agreement']),g4=fmt(gr.loc[('lr4096','HF'),'neighbor_label_agreement']),recHF=fmt(v('lr4096','HF','recall')),recME=fmt(v('lr4096','ME','recall')),gapHF=fmt(av['word','lr4096','HF']-v('lr4096','HF')),f20=fmt(ph['lr4096',20,'HF']),align4=fmt(av['align','lr4096','HF']),meanHE=fmt(b.loc['HE_full_minus_mean','estimate']),meanHF=fmt(b.loc['HF_full_minus_mean','estimate']),nrun=nr(d.run.nunique()),nrow=nr(len(d)),nreplay=nr(len(pd.read_csv('replay.csv'))))
args.update(extra)
for ds0 in ['HE','HF']:
    row=b.loc[ds0+'_full_minus_mean']
    args['ci'+ds0]=fmt(-row.high)+' to '+fmt(-row.low)
args.update(mflo=fmt(b.loc['MF','low']),mfhi=fmt(b.loc['MF','high']),prep=time_row('lr4096')[1],infer=time_row('lr4096')[3])
args['diffHE']=fmt(-b.loc['HE_full_minus_mean','estimate'])
args['diffHF']=fmt(-b.loc['HF_full_minus_mean','estimate'])
caps={
'architecture':'HiRegGraph-X R2. The sequence and hexamer branches share the same training neighbours. The two hexamer projections share weights. The classifier concatenates the sum of the branch outputs with the refined hexamer projection. Dropout operates only during training.',
'sweep':'Vocabulary size and ranking performance. Points show five-seed means. Bars show one sample standard deviation across initialisations on the same split. Horizontal spacing is categorical.',
'seeds':'Within-seed changes in AUROC. Each symbol represents one initialisation. Lines connect the smallest and largest changes within a cohort. Vertical offsets separate overlapping observations.',
'curves':'Ranking curves at 4,096 words. Curves average five runs after interpolation on a common grid. The dashed reference lines show random ranking at the observed class balance. AUROC and average precision were calculated before interpolation and averaging.',
'ablation':'AUROC gains over the corresponding 100-word variant. Both panels use the same colour scale. Darker shading indicates larger gains.',
'gc':'Distribution of total GC counts in 200-base windows. Each point shows the percentage of its class in a bin of five consecutive GC counts.',
'matched':'Change in concordance from 100 to 4,096 words. Circles show AUROC gains across all pairs. Squares show gains among pairs with equal GC counts. Bars denote paired 95% genomic block intervals. The dotted line marks zero.',
'modeldiff':'AUROC difference relative to full-vocabulary R2 (comparator minus R2). Values to the right of zero favour the comparator. Symbols distinguish cohorts. Horizontal bars show paired 95% genomic block intervals.',
'validation':'Human ENCODE validation scores from three vocabulary settings. Bars indicate one sample standard deviation over five seeds. The last observation uses the same endpoint as the main results.'}
# Revised analyses. Values remain at full precision until display.
sdir=Path('sensitivity')
pairdf=pd.read_csv(sdir/'paired.csv').set_index(['comparison','ds'])
orderdf=pd.read_csv(sdir/'sensitivity.csv').rename(columns={'lower95':'low','upper95':'high'}).set_index(['human_first','mouse_first','comparison'])
jointdf=pd.read_csv(sdir/'joint_gc_nonzero.csv',index_col='cohort')
zerodf=pd.read_csv(sdir/'zeros.csv',index_col='split')
orderlog=pd.read_csv(sdir/'orders.csv')
def shortci(row):
 return fmt(row.estimate)+' ['+fmt(row.low)+', '+fmt(row.high)+']'
def pc(k,z):return shortci(pairdf.loc[(k,z)])
for z in cells:
    np.testing.assert_allclose(pairdf.loc[('gc',z),'estimate'],gc.loc[z,'GC_only']-v('lr4096',z),atol=1.e-12)
    np.testing.assert_allclose(pairdf.loc[('full-small',z),'estimate'],b.loc[z,'estimate'],atol=1.e-12)
    args['gc'+z]=fmt(gc.loc[z,'GC_only'])
    args['r'+z]=fmt(v('lr4096',z))
    args['dgc'+z]=fmt(pairdf.loc[('gc',z),'estimate'])
    args['dteach'+z]=fmt(pairdf.loc[('teacher',z),'estimate'])
    args['dword'+z]=fmt(pairdf.loc[('word',z),'estimate'])
    args['j'+z]=fmt(jointdf.loc[z,'matched_gain_after'])
    args['g20'+z]=fmt(pairdf.loc[('gain20',z),'estimate'])
args['heDrop']=format(pairdf.loc[('source-oracle100','HE'),'estimate'],'.5f')
args['meDrop']=format(pairdf.loc[('source-oracle100','ME'),'estimate'],'.5f')
args['heEmpty']=nr(zerodf.loc['HE','100'])
args['heNonzero']=fmt(pairdf.loc[('nonzero','HE'),'estimate'])
assert max(cells,key=lambda ds:abs(pairdf.loc[('nonzero',ds),'estimate']-pairdf.loc[('full-small',ds),'estimate']))=='HE'
args['rnglo']=fmt(orderdf.xs('interaction',level=2).estimate.min())
args['rnghi']=fmt(orderdf.xs('interaction',level=2).estimate.max())
args['hrev']=fmt(orderdf.loc[('F','F','human_F-E'),'estimate'])
args['mrev']=fmt(orderdf.loc[('F','F','mouse_F-E'),'estimate'])
args['zlo']=fmt(pairdf.loc['nonzero'].estimate.min())
args['zhi']=fmt(pairdf.loc['nonzero'].estimate.max())
args['hfwordci']=span(pairdf.loc[('word','HF')])
args['mfgcci']=span(pairdf.loc[('gc','MF')])
args['hefroz']=fmt(pairdf.loc[('DNA_LR','HE'),'estimate'])
args['mffroz']=fmt(pairdf.loc[('DNA_LR','MF'),'estimate'])
args['apHF']=fmt(v('lr4096','HF','AP'))
args['apME']=fmt(v('lr4096','ME','AP'))
assert orderlog.groupby(['human_first','mouse_first']).size().tolist()==[6]*4
orders=['EE','EF','FE','FF']
tab('order','Vocabulary gains under all evaluation priorities',['Human first','Mouse first']+short,[[x,y]+[fmt(orderdf.loc[(x,y,z),'estimate']) for z in cells] for x,y in orders],'E denotes ENCODE priority and F denotes FANTOM5 priority within a species. Each cell reports mean AUROC at 4,096 words minus mean AUROC at 100 words across five initialisations.',[3.2,3.2]+[2.5]*4)
o_types=['human_F-E','mouse_F-E','interaction']
tab('orderci','Resource contrasts and interaction by sampling priority',['Contrast','Order','Estimate','Lower 95%','Upper 95%'],[[lab,x+y]+ci(orderdf.loc[(x,y,code)]) for lab,code in zip(['Human F − E','Mouse F − E','Interaction'],o_types) for x,y in orders],'The first and second letters give human and mouse priority, respectively. Each interval uses 2,000 draws within that design. Reordering changes the occupied blocks and may slightly change Monte Carlo limits for an unchanged point estimate.',[4.4,2.1,3.0,3.3,3.3],(4,8))
zrows=[[lab]+[nr(zerodf.loc[q,str(k)]) for k in sizes] for q,lab in zip(['train','val','selector','adapt']+cells,['Training','Validation','Selector','Adaptation']+cells)]
tab('zeros','Windows containing no selected hexamer',['Subset']+[nr(z) for z in sizes],zrows,'Column headings indicate vocabulary size under the source ranking. A zero row has no retained hexamer before scaling. Neighbour averaging and centring can still yield nonzero classifier inputs.',[3.2]+[2.15]*6,(4,))
tab('robust','Sensitivity to representation coverage and exact GC matching',['Cohort','Restriction','Units','Gain','Lower 95%','Upper 95%'],[[z,'Nonzero',nr(jointdf.loc[z,'windows_nonzero'])]+ci(pairdf.loc[('nonzero',z)]) for z in cells]+[[z,'Both',nr(jointdf.loc[z,'pairs_after'])]+[fmt(jointdf.loc[z,j]) for j in ['matched_gain_after','lower95','upper95']] for z in cells],'Nonzero counts windows with a retained top-100 hexamer and reports AUROC gains. Both counts equal-GC pairs among those windows and reports concordance gains. Both models use identical evaluation observations within a row.',[2.0,3.0,2.35,2.2,3.2,3.2],(4,))
def pairtable(name,caption,pairs,note):
 tab(name,caption,['Contrast','Cohort','Estimate','Lower 95%','Upper 95%'],[[lab,z]+[('%.5f'%v0).replace('-','−') for v0 in pairdf.loc[(code,z),['estimate','low','high']]] for code,lab in pairs for z in cells],note,[5.6,2,2.5,3.1,3.1],tuple(range(4,4*len(pairs),4)))
pairtable('fixed','Paired AUROC contrasts at 4,096 words',[('gc','GC − R2'),('word','Word only − R2'),('teacher','R2 − alignment only'),('DNA_LR','Frozen DNABERT − R2'),('DNA_tuned','Tuned DNABERT − R2')],'Each contrast subtracts the second score from the first. The third block estimates the incremental contribution of the teacher at equal duration. Each DNABERT configuration uses a single fit. Intervals condition on the observed scores and are unadjusted.')
pairtable('selectci','Paired AUROC contrasts at 100 words',[('source-random','Source − random'),('source-mi100','Source − mutual information'),('source-oracle100','Source − target')],'Positive estimates favour the source ranking. The target ranking uses labels from the human FANTOM5 selector. Random subsets vary across the five initialisations.')
run_counts=d.drop_duplicates('run').groupby('model').size()
assert run_counts.to_dict()=={'CNN':10,'LR':16,'align':15,'cross':180,'dual':15,'plain':15,'seq':15,'tuned':2,'word':15}
assert pd.read_csv('replay.csv').max_logit_error.max()==0
tab('inventory','Accounting for fitted states and replay checks',['Family','Design','States','Replayed'],[['Complete R2','60 trajectories × 3 epochs','180','180'],['Other graph variants','5 variants × 3 sizes × 5 seeds','75','75'],['CNN','2 inputs × 5 seeds','10','10'],['Logistic regression','13 teachers + 3 comparators','16','0'],['Partial fine-tuning','2 encoders × 1 fit','2','0'],['Total','4 cohorts per state','283','265']],'The 13 vocabulary-specific logistic fits include the full TF–IDF comparator. The other three fits use mean vectors or frozen encoder representations. Replay counts refer to logit regeneration from stored parameters.',[4.7,7.2,2.1,2.4],(5,))

text=Path('manuscript.txt').read_text(encoding='utf-8-sig').format(**args)
lines=text.splitlines()
figs=[v0[1:] for v0 in lines if v0.startswith('!')]
tbls=[v0[1:] for v0 in lines if v0.startswith('@')]
assert set(figs)==set(caps) and set(tbls)==set(tabs)
from references import bibliography
bib=bibliography(lines)
eqorder=[t[1:] for t in lines if t.startswith('=')]
assert set(eqorder)==set(eqs)
for tag,items in [('EQ',eqorder),('FIG',figs),('TAB',tbls)]:
    assert len(items)==len(set(items)) and set(re.findall(tag+r'\[(\w+)\]',text))==set(items),tag
def refs(t,lt):
 def expand(match):
    tag,k=match.groups()
    if tag=='CITE':
        return r'\cite{'+k+'}' if lt else '['+', '.join(str(list(bib).index(j)+1) for j in k.split(','))+']'
    arr,label,prefix={'EQ':(eqorder,'Equation','eq'),'FIG':(figs,'Figure','fig'),'TAB':(tbls,'Table','tab')}[tag]
    number=str(arr.index(k)+1)
    if lt:return label+(r'~\eqref{' if tag=='EQ' else r'~\ref{')+prefix+':'+k+'}'
    return label+' '+('('+number+')' if tag=='EQ' else number)
 return re.sub(r'(FIG|TAB|EQ|CITE)\[([\w,]+)\]',expand,t)
def tx(t):
 return tex(t).replace(r'C\_GC',r'$C_{\mathrm{GC}}$').replace('cᵢⱼ',r'$c_{ij}$').replace('dⱼ',r'$d_j$').replace('pᵢ',r'$p_i$').replace('pⱼ',r'$p_j$').replace('φs',r'$\phi_s$').replace('φw',r'$\phi_w$').replace('±',r'$\pm$').replace('Ω',r'$\Omega$').replace('Δ',r'$\Delta$').replace('ℓ',r'$\ell$')
def wordmath(key):
 path=Path('equations')/(key+'.xml')
 xsl=Path(r'C:\Program Files (x86)\Microsoft Office\root\Office16\MML2OMML.XSL')
 if xsl.exists() and not path.exists():
    from latex2mathml.converter import convert
    transform=ET.XSLT(ET.parse(str(xsl)))
    math=transform(ET.fromstring(convert(eqs[key]).encode()))
    path.parent.mkdir(exist_ok=True)
    path.write_bytes(ET.tostring(math,encoding='UTF-8'))
 return ET.parse(str(path)).getroot()

init()
sec=doc.sections[0]
sec.top_margin=sec.bottom_margin=Cm(2.15)
doc.styles['Normal'].paragraph_format.alignment=3
ls=doc.styles['Line Number'] if 'Line Number' in doc.styles else doc.styles.add_style('Line Number',2)
ls.font.name='Arial';ls.font.size=Pt(8);ls.font.color.rgb=RGBColor.from_string('47636D')
sec.different_first_page_header_footer=True
ln=OxmlElement('w:lnNumType')
for key,value in [('countBy','1'),('start','0'),('restart','continuous'),('distance','230')]:
    ln.set(qn('w:'+key),value)
sec._sectPr.insert_element_before(ln,'w:pgNumType','w:cols','w:titlePg','w:docGrid')
head=sec.header.paragraphs[0];head.alignment=0
r0=head.add_run('PHAM TRONG HUYNH     /     HEXAMER VOCABULARY AND BASE COMPOSITION');r0.font.name='Arial';r0.font.size=Pt(8);r0.font.color.rgb=RGBColor.from_string('42616D')
foot=sec.footer.paragraphs[0];foot.alignment=1
fld=OxmlElement('w:fldSimple');fld.set(qn('w:instr'),'PAGE');foot._p.append(fld)
p(title,18,True,True);p(author,13,True,True)
for l in aff:p(l,10,False,True)
latex=[r'''\ifdefined\pdfminorversion\pdfminorversion=7\relax\fi
\documentclass[12pt,a4paper]{article}
\usepackage[margin=23mm,headheight=16pt,headsep=7mm,footskip=12mm]{geometry}
\usepackage{amsmath,amssymb,mathptmx,graphicx,booktabs,caption,xcolor,fancyhdr,microtype,titlesec}
\usepackage{setspace,needspace}
\usepackage[running]{lineno}
\usepackage[hidelinks]{hyperref}
\renewcommand{\linenumberfont}{\normalfont\sffamily\scriptsize\color{ruleink}}
\setlength{\linenumbersep}{10pt}
\urlstyle{same}\hypersetup{pdfauthor={Pham Trong Huynh}}
\definecolor{ink}{HTML}{153E4C}
\definecolor{ruleink}{HTML}{47636D}
\pagestyle{fancy}\fancyhf{}
\fancyhead[L]{\sffamily\fontsize{8}{9}\selectfont\color{ruleink}PHAM TRONG HUYNH\quad / \quad HEXAMER VOCABULARY AND BASE COMPOSITION}
\fancyfoot[C]{\small\thepage}
\renewcommand{\headrulewidth}{0.3pt}
\titleformat{\section}{\color{ink}\Large\bfseries}{\thesection}{.6em}{}
\titleformat{\subsection}{\color{ink}\large\bfseries}{\thesubsection}{.6em}{}
\titlespacing*{\section}{0pt}{9pt}{5pt}
\titlespacing*{\subsection}{0pt}{7pt}{4pt}
\captionsetup{hypcap=false,font=small,labelfont={bf,color=ink},labelsep=period,justification=justified,singlelinecheck=false,skip=6pt}
\setlength{\parindent}{0pt}\setlength{\parskip}{4pt}
\emergencystretch=2em\clubpenalty=6000\widowpenalty=6000
\setlength{\abovedisplayskip}{6pt}\setlength{\belowdisplayskip}{6pt}
\raggedbottom
\begin{document}\thispagestyle{empty}
\begin{center}{\LARGE\bfseries ''',tx(title),r'}\par \vspace{3pt}{\large '+author+r'}\par {\small '+r'\\'.join(map(tx,aff))+r'}\end{center}',r'\doublespacing\linenumbers']
def wpara(t,size=11.5,bold=False,just=True):
 para=p(t,size,bold);para.alignment=3 if just else 0
 para.paragraph_format.widow_control=True
 return para
def write_table(k):
 cap,rows,note,widths,div=tabs[k]
 pp=wpara('Table '+str(tbls.index(k)+1)+'. '+cap,11,True,False)
 pp.paragraph_format.keep_with_next=True
 t0=doc.add_table(rows=0,cols=len(widths));t0.autofit=False;t0.alignment=1
 for co,w in zip(t0.columns,widths):co.width=Cm(16.45*w/sum(widths))
 left=[0]+([1] if k in ['cohorts','ablation','robust','inventory','order','orderci'] else [2] if k=='phases' else [])
 types=''.join('l' if j in left else 'r' for j in range(len(widths)))
 sz=9.5 if k in ('fixed','inventory','selectci','sweep','ablation','metrics','graphs') else 10
 pad=2.3 if len(rows)>11 else 3.2
 texsize='\\small' if len(widths)<7 and k not in ('sweep','fixed','selectci') else '\\footnotesize'
 latex.extend([r'\par\medskip\noindent\begin{minipage}{\linewidth}\singlespacing',r'\captionsetup{position=top}\captionof{table}{'+tx(cap)+r'}\label{tab:'+k+r'}',texsize+r'\setlength{\tabcolsep}{2pt}\renewcommand{\arraystretch}{1.16}',r'\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}'+types+r'@{}}\toprule'])
 for i,row in enumerate(rows):
    tr=t0.add_row();tr._tr.get_or_add_trPr().append(OxmlElement('w:cantSplit'))
    if i==0:tr._tr.get_or_add_trPr().append(OxmlElement('w:tblHeader'))
    for j,(cl,x,w) in enumerate(zip(tr.cells,row,widths)):
        cl.width=Cm(16.45*w/sum(widths))
        pr=cl.paragraphs[0];pr.alignment=0 if j in left else 2
        pf=pr.paragraph_format;pf.space_before=pf.space_after=Pt(pad);pf.line_spacing=1;pf.keep_with_next=True
        piece=pr.add_run(x);piece.font.size=Pt(sz);piece.bold=i==0
        if not i:piece.font.color.rgb=RGBColor.from_string('FFFFFF')
        sh=OxmlElement('w:shd');sh.set(qn('w:fill'),'204F60' if not i else 'EAF1F4' if (i+sum(i>z for z in div))%2 else 'FFFFFF')
        cl._tc.get_or_add_tcPr().append(sh)
    if i-1 in div:latex.append(r'\midrule')
    latex.append(' & '.join([tx(x) if i else r'\textbf{'+tx(x)+'}' for x in row])+r'\\'+(r'\midrule' if not i else ''))
 latex.extend([r'\bottomrule\end{tabular*}\par\footnotesize '+tx(note),r'\end{minipage}\par\medskip'])
 pn=wpara(note,9.7);pn.paragraph_format.space_before=Pt(4);pn.paragraph_format.space_after=Pt(8)
def write_fig(k):
 img='Architecture/HiRegGraph-X_R2' if k=='architecture' else 'figures/'+k
 width={'architecture':.96,'ablation':.88,'curves':.92,'modeldiff':.97}.get(k,1)
 doc.add_picture(img+'.png',width=Cm(width*16.35))
 v0=doc.paragraphs[-1];v0.alignment=1;v0.paragraph_format.keep_with_next=True
 cp=wpara(f'Figure {figs.index(k)+1}. '+caps[k],10.5);cp.paragraph_format.space_after=Pt(8)
 latex.extend([r'\par\smallskip\noindent\begin{minipage}{\linewidth}\singlespacing',r'\makebox[\linewidth][c]{\includegraphics[width='+str(width)+r'\linewidth]{'+img+r'.pdf}}',r'\captionof{figure}{'+tx(caps[k])+r'}\label{fig:'+k+r'}\end{minipage}\par\smallskip'])
section=subsection=num=0;references=False
for line in lines:
 if not line:continue
 if line=='%':
    continue
 elif line.startswith('#'):
    heading=line.lstrip('#');level=line.count('#')
    number=''
    numbered=heading in ['Introduction','Materials and methods','Results','Discussion','Conclusions'] or level==2
    if numbered:
        if level==1:section+=1;subsection=0;number=str(section)
        else:subsection+=1;number=f'{section}.{subsection}'
    references=heading=='References'
    if heading in ['Introduction']:
        latex.append(r'\clearpage')
    if heading not in ['Abstract','Introduction','References']:latex.append(r'\Needspace{4\baselineskip}')
    if not references:latex.append(('\\section' if level==1 else '\\subsection')+('' if numbered else '*')+'{'+tx(heading)+'}')
    hp=doc.add_heading((number+'  ' if number else '')+heading,level)
    hp.alignment=0
    hp.paragraph_format.page_break_before=heading in ['Introduction']
    hp.paragraph_format.keep_with_next=True
    if references:latex.append(r'\Needspace{5\baselineskip}\begingroup\fontsize{11}{13.2}\selectfont\begin{thebibliography}{99}\setlength{\itemsep}{2pt}\setlength{\parskip}{0pt}\interlinepenalty=10000')
 elif line.startswith('@'):write_table(line[1:])
 elif line.startswith('!'):write_fig(line[1:])
 elif line.startswith('='):
    num+=1;key=line[1:]
    latex.append(r'\nopagebreak[3]\begin{equation}'+eqs[key]+r'\label{eq:'+key+r'}\end{equation}')
    if doc.paragraphs:doc.paragraphs[-1].paragraph_format.keep_with_next=True
    pp=doc.add_paragraph();pp.alignment=1;pp.paragraph_format.space_after=Pt(7)
    mobj=wordmath(key);expr=mobj if mobj.tag==qn('m:oMath') else mobj.find('.//'+qn('m:oMath'))
    pp._p.append(expr);pp.add_run('     ('+str(num)+')').font.size=Pt(10)
 else:
    if line.startswith('https://github.com/'):
        from docx.opc.constants import RELATIONSHIP_TYPE as RT
        pp=wpara('',11,False,False)
        link=OxmlElement('w:hyperlink')
        link.set(qn('r:id'),pp.part.relate_to(line,RT.HYPERLINK,is_external=True))
        rr=pp.add_run(line);rr.font.size=Pt(11);rr.font.color.rgb=RGBColor.from_string('165369')
        link.append(rr._r);pp._p.append(link)
        latex.append(r'{\small\color{ink}\url{'+line+r'}}\par')
        continue
    v0=line.strip('*')
    para=wpara(refs(v0,False),10 if references else 11 if line.startswith('*') else 11.5,line.startswith('*'),not line.startswith('*'))
    para.paragraph_format.line_spacing=2.0
    if references:
        para.paragraph_format.left_indent=Cm(.62);para.paragraph_format.first_line_indent=Cm(-.62)
        para.paragraph_format.space_after=Pt(3)
    t0=refs(tx(v0),True)
    if references:t0=r'\hangindent=1.5em\hangafter=1 '+t0.replace('doi:',r'doi:\allowbreak ')
    if line.startswith('*'):t0=r'{\small\bfseries '+t0+'}'
    if line.startswith('Introduction.'):t0=re.sub(r'(Introduction|Methods|Results|Conclusion)\. ',r'\\textbf{\1.} ',t0)
    latex.append(t0+r'\par')
assert references and lines[-1]=='#References'
from docx.opc.constants import RELATIONSHIP_TYPE as RT
for i,(key,row) in enumerate(bib.items(),1):
    doi,url,entry=row[6],row[7],row[-1]
    latex.append(r'\bibitem{'+key+'} '+tx(entry)+r' DOI~\href{'+url+r'}{\nolinkurl{'+doi+'}}')
    pp=wpara('['+str(i)+'] '+entry+' DOI ',10.5,False,False)
    pf=pp.paragraph_format
    pf.line_spacing=2.0;pf.keep_together=True;pf.left_indent=Cm(.78);pf.first_line_indent=Cm(-.78);pf.space_after=Pt(4)
    link=OxmlElement('w:hyperlink')
    link.set(qn('r:id'),pp.part.relate_to(url,RT.HYPERLINK,is_external=True))
    rr=pp.add_run(doi);rr.font.size=Pt(10.5);rr.font.color.rgb=RGBColor.from_string('165369')
    link.append(rr._r);pp._p.append(link)
latex.append(r'\end{thebibliography}\endgroup')
doc.save('Manuscript.docx')
Path('main.tex').write_text('\n'.join(latex+[r'\end{document}']),encoding='utf8')
print('Exhibits:',len(figs),len(tbls),num,'Words',len(text.split()),'Abstract',len(lines[1].split()))



