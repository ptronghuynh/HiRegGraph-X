from pathlib import Path
import mmap, re, csv, gzip, hashlib, bisect, random, collections, json
base=Path('../HiRegGraphX_REPRODUCIBILITY/02_Datasets')
other=Path('../HiRegGraphX_DATA_COMPLETE')
def one(pattern): return next(base.glob(pattern))
ref=one('hg38*/hg38.fa/hg38.fa')
handle=ref.open('rb')
genome=mmap.mmap(handle.fileno(),0,access=mmap.ACCESS_READ)
offsets={}
i=0
while i>=0:
    j=genome.find(b'\n',i)
    chrom=genome[i+1:j].split()[0].decode()
    if chrom.startswith('chr') and chrom[3:].isdigit(): offsets[chrom]=j+1
    if len(offsets)==22: break
    i=genome.find(b'>',j)
assert len(offsets)==22 and genome[56:58]==b'\nN'
def fetch(c,b):
    p=offsets[c]+b+b//50
    return genome[p:p+205].replace(b'\n',b'')[:200].decode().upper()
pools=collections.defaultdict(list)
audit=collections.Counter()
hashes={}
def fingerprint(f):
    with f.open('rb') as g:hashes[f.name]=hashlib.file_digest(g,'sha256').hexdigest()
fingerprint(ref)
def accept(d,c,a,b,sid,label,s=None,flag=False):
    audit[d+'_input']+=1
    if c not in offsets or (d[0]=='M' and int(c[3:])>19) or flag:return
    left=(a+b)//2-100
    if left<0:return
    if s is None:s=fetch(c,left)
    if len(s)!=200 or set(s)-set('ACGT'):return
    pools[d,c].append((left,label,a,b,sid,s))
for typ in ['PLS','pELS','FANTOM']:
    f=one('*/GRCh38-cCREs.'+typ+'.bed' if typ!='FANTOM' else '*/F5.hg38.enhancers.bed.gz')
    fingerprint(f)
    with (gzip.open(f,'rt') if typ=='FANTOM' else f.open()) as stream:
        for line in stream:
            c,a,b,sid,*_=line.split()
            accept('HF' if typ=='FANTOM' else 'HE',c,int(a),int(b),sid,int(typ=='PLS'))
for d,name in [('HF','Human_FANTOM5_Promoter'),('ME','Mouse_ENCODE'),('MF','Mouse_FANTOM5')]:
    f=other/(name+'.csv.gz')
    fingerprint(f)
    with gzip.open(f,'rt') as stream:
        for row in csv.DictReader(stream):
            c=row['chromosome'];a=int(row['start']);b=int(row['end'])
            if int(row['window_start'])!=(a+b)//2-100:continue
            s=row['sequence']
            if d=='HF' and c in offsets and audit['matched']<500:
                assert fetch(c,(a+b)//2-100)==s
                audit['matched']+=1
            accept(d,c,a,b,row['sample_id'],int(row['label']=='promoter'),s,row['overlapping_other_label']=='1')
print('Loaded',audit,flush=True)
groups=collections.defaultdict(list)
for (d,c),rows in pools.items():
    z=int(c[3:])
    split=d if z<=5 else ('val' if d=='HE' and z<=7 else 'train' if d=='HE' else 'selector' if d=='HF' and z>=8 else 'adapt' if d=='ME' and z>=8 else None)
    if not split:continue
    # Exclude both sides of any within-resource opposite-label conflict.
    ends=[[],[]]; starts=[[],[]]
    for l,y,a,b,_,_ in rows:
        starts[y].append(min(a,l));ends[y].append(max(b,l+200))
    for v in starts+ends:v.sort()
    for l,y,a,b,sid,s in rows:
        k=1-y
        if bisect.bisect_left(starts[k],max(b,l+200))>bisect.bisect_right(ends[k],min(a,l)):
            audit[d+'_conflict']+=1;continue
        groups[split,y].append((c,l,a,b,sid,s))
pools.clear()
print('eligible',[(k,len(v)) for k,v in groups.items()],flush=True)
rng=random.Random(20261221)
for k in sorted(groups):rng.shuffle(groups[k])
occupied=collections.defaultdict(list);seen=set();selected=[]
complement=str.maketrans('ACGT','TGCA')
def add(split,y):
    sp='M' if split.startswith('M') else 'H'
    while groups[split,y]:
        c,l,a,b,sid,s=groups[split,y].pop()
        key=min(s,s.translate(complement)[::-1])
        if key in seen: audit['duplicates_skipped']+=1;continue
        arr=occupied[sp,c];lo=min(l,a);hi=max(l+200,b)
        i=bisect.bisect_left(arr,(lo,))
        if (i and arr[i-1][1]>lo) or (i<len(arr) and arr[i][0]<hi):
            audit['overlap_skipped']+=1;continue
        seen.add(key);arr.insert(i,(lo,hi))
        selected.append((split,sid,sp,c,a,b,l,l+200,y,s));return
    raise ValueError((split,y))
for split,n in [('train',5000),('val',900),('selector',1600),('HE',1400),('ME',1400),('HF',1400),('MF',1400),('adapt',1000)]:
    for _ in range(n):
        for y in [0,1]:add(split,y)
with open('cohort.csv','w',newline='') as h,gzip.open('windows.txt.gz','wt') as out:
    w=csv.writer(h);w.writerow(['split','sample_id','species','chrom','start','end','left','right','y','sha256'])
    for *row,s in selected:
        out.write(s+'\n');w.writerow(row+[hashlib.sha256(s.encode()).hexdigest()])
Path('qc.json').write_text(json.dumps(dict(counts=audit,sha256=hashes),indent=2))
print(len(selected),audit)



