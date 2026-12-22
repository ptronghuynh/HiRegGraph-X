import zipfile,hashlib,shutil,subprocess,sys
from pathlib import Path
import pandas as pd
from glob import glob
models = list(pd.read_csv('models.csv').itertuples(index=False,name=None))
def pack(file,patterns):
 paths=sorted({i for pattern in patterns.split() for i in glob(pattern)})
 assert paths
 with zipfile.ZipFile(file,'w',zipfile.ZIP_DEFLATED,compresslevel=3) as z:
    for f in paths:z.write(f)
    if file=='S1.zip':
        from references import DOIS
        for doi in DOIS.values():z.write('DOI_audit/'+doi.replace('/','_')+'.json')
        for _,path,ver,digest in models:
            z.writestr(path+'/hash.txt',digest)
            z.writestr(path+'/version.txt',ver)
 with zipfile.ZipFile(file) as z:assert not z.testzip()
 print(file,len(paths),Path(file).stat().st_size,flush=True)
d=pd.read_csv('metrics.csv')
assert d.run.nunique()==283 and len(d)==1132 and len(pd.read_csv('replay.csv'))==265
assert (d.macroF1<=d.acc+1e-12).all() and (d.macroR-d.acc).abs().max()<1e-12
assert len(pd.read_csv('timing.csv'))==283
assert len(list(Path('runs').glob('*.npz')))==283
pack('S1.zip','README.md *requirements.txt *.csv *.json manuscript.txt cache/*.txt cache/ranking.npz cache/*_graph.npz DNA.log NT.log tables/*.csv cohorts.py features.py train.py cnn.py foundation.py collect.py scores.py composition.py matched_ci.py intervals.py verify_models.py tables.py exhibits.py publish.py references.py additional.py block_auc.py sensitivity/*.py sensitivity/*.csv sensitivity/*.npz sensitivity/README.md equations/*.xml windows.txt.gz Architecture/HiRegGraph-X_R2.pdf Architecture/HiRegGraph-X_R2.png Architecture/figure_R2.tex Architecture/HiRegGraph-X_R2.drawio')
pack('S2.zip','runs/*.npz')
pack('Checkpoints.zip','runs/*.pt')
pack('LaTeX.zip','main.tex DOI_check.csv figures/*.pdf Architecture/HiRegGraph-X_R2.pdf Architecture/HiRegGraph-X_R2.drawio')
