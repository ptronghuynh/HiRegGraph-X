"""Prepare labeled 200-bp windows. Python 3.10+, standard library, no model training."""
import bisect
import collections
import csv
import datetime
import gzip
import hashlib
import json
import logging
import mmap
import os
from pathlib import Path
import shutil
import subprocess
import struct
import sys
import time
import traceback
import urllib.request
import msvcrt

OUT = Path(__file__).resolve().parent
LOCAL = Path(os.environ.get('HIREG_LOCAL', OUT))
CACHE = Path(os.environ['LOCALAPPDATA']) / 'HiRegGraphX' / 'sources'
BASES = ['https://dbarchive.biosciencedbc.jp/data/fantom5/datafiles/reprocessed/',
         'https://fantom.gsc.riken.jp/5/datafiles/reprocessed/']
RULE = ('BED0 half-open. Center=floor((start+end)/2) for every assay. '
        '200 bp [center-100,center+100), shifted inward at chromosome ends. '
        'Uppercase forward genomic strand for every row. Original strand retained.')
LABEL = ('FANTOM5 reprocessed v6 phase1+2 fair+new CAGE peak matched by full peak ID '
         'to official transcript association with Num_trans>0 and named transcript; '
         'operational transcript-associated promoter. Other CAGE peaks are unclassified.')
MAN = []
QC = collections.Counter()
FILES = []
def utc():
    return datetime.datetime.now(datetime.timezone.utc).isoformat()
def state(value, step, **extra):
    p = OUT/'STATUS.json.tmp'
    p.write_text(json.dumps(dict(status=value,step=step,pid=os.getpid(),updated=utc(),
                                 outputs=FILES,window_rule=RULE,promoter_definition=LABEL,**extra),indent=2),encoding='utf8')
    p.replace(OUT/'STATUS.json')
def csvfile(name, fields, rows):
    p=OUT/(name+'.tmp')
    with p.open('w',newline='',encoding='utf-8-sig') as f:
        w=csv.writer(f); w.writerow(fields); w.writerows(rows)
    p.replace(OUT/name)
def digest(path, kind='sha256'):
    h=hashlib.new(kind)
    with path.open('rb') as f:
        for block in iter(lambda:f.read(4<<20),b''): h.update(block)
    return h.hexdigest()
def record(path,url,version,assembly,role):
    MAN.append((path.name,str(path),url,version,assembly,role,path.stat().st_size,digest(path)))
    csvfile('DATA_MANIFEST.csv','file local_path source_url version assembly role bytes sha256'.split(),MAN)
def valid(p,md5):
    if md5:
        if digest(p,'md5')!=md5: raise ValueError('Invalid reference MD5')
    else:
        with gzip.open(p,'rb') as f:
            first=f.readline()
            if b'\t' not in first: raise ValueError('Expected tab-delimited gzip')
            while f.read(1<<20): pass
def fetch(name,urls,ver,assembly,role,md5=None):
    state('RUNNING','Acquire '+name)
    final=CACHE/name
    for p in [final,*[x for folder in ('Data','Datatk') for x in (LOCAL/folder).rglob(name)]]:
        if p.is_file():
            try: valid(p,md5)
            except (OSError,EOFError,ValueError): continue
            info=final.with_suffix(final.suffix+'.origin')
            url=info.read_text() if p==final and info.exists() else urls[0]
            record(p,url,ver,assembly,role)
            logging.info('Reuse %s',p); return p
    for attempt in range(6):
        url=urls[attempt%len(urls)]
        key=hashlib.sha256(url.encode()).hexdigest()[:12]
        part=CACHE/(name+'.'+key+'.part')
        token=part.with_suffix('.validator')
        size=part.stat().st_size if part.exists() and token.exists() else 0
        headers={'Accept-Encoding':'identity','User-Agent':'HiRegGraphX-data/1.0'}
        if size: headers.update({'Range':f'bytes={size}-','If-Range':token.read_text()})
        try:
            logging.info('GET %s offset=%s',url,size)
            if md5:
                # Native Windows curl uses the OS TLS trust store.
                cmd=[str(Path(os.environ['SystemRoot'])/'System32/curl.exe'),
                     '--fail','--location','--silent','--show-error','--connect-timeout','30',
                     '--speed-limit','1024','--speed-time','90','--continue-at','-',
                     '--output',str(part),'--write-out','%{url_effective}',url]
                proc=subprocess.run(cmd,capture_output=True,text=True)
                if proc.returncode:
                    if proc.returncode==33: part.unlink(missing_ok=True)
                    raise IOError(proc.stderr)
                try: valid(part,md5)
                except ValueError:
                    part.unlink(missing_ok=True); raise
                part.replace(final)
                actual=proc.stdout.strip()
                final.with_suffix(final.suffix+'.origin').write_text(actual)
                record(final,actual,ver,assembly,role); return final
            with urllib.request.urlopen(urllib.request.Request(url,headers=headers),timeout=90) as r:
                append=r.status==206
                if append and not r.headers.get('Content-Range','').startswith(f'bytes {size}-'):
                    raise ValueError('Unexpected byte range')
                validator=r.headers.get('ETag') or r.headers.get('Last-Modified')
                if validator: token.write_text(validator)
                else: token.unlink(missing_ok=True)
                with part.open('ab' if append else 'wb') as f: shutil.copyfileobj(r,f,1<<20)
                actual=r.geturl()
                expected=r.headers.get('Content-Length')
                if expected and part.stat().st_size!=(size if append else 0)+int(expected):
                    raise IOError('Incomplete response')
            try: valid(part,md5)
            except Exception:
                token.unlink(missing_ok=True); raise
            part.replace(final)
            final.with_suffix(final.suffix+'.origin').write_text(actual)
            record(final,actual,ver,assembly,role); return final
        except Exception as e:
            if getattr(e,'code',None)==416: token.unlink(missing_ok=True)
            logging.warning('%s: %s',url,e); last=e
            time.sleep(min(2**attempt,30))
    raise RuntimeError(name) from last

class Genome:
    def __init__(self,path,two=False):
        self.handle=path.open('rb')
        self.buf=b=mmap.mmap(self.handle.fileno(),0,access=mmap.ACCESS_READ)
        self.index={}; self.two=two
        if not two:
            p=0
            while p<len(b):
                assert b[p:p+1]==b'>'
                e=b.find(b'\n',p); name=b[p+1:e].split()[0].decode(); a=e+1
                e=b.find(b'\n',a); width=len(b[a:e].rstrip(b'\r')); stride=e+1-a
                nxt=b.find(b'\n>',a); stop=len(b) if nxt<0 else nxt+1
                n,tail=divmod(stop-a,stride)
                size=n*width+len(b[stop-tail:stop].rstrip(b'\r\n'))
                self.index[name]=(size,a,width,stride); p=stop
            return
        endian='>' if b[:4]==bytes.fromhex('1a412743') else '<'
        def nums(p,n=1): return struct.unpack_from(endian+str(n)+'I',b,p)
        magic,version,count,_=nums(0,4)
        assert magic==0x1a412743 and version==0
        p=16
        for _ in range(count):
            k=b[p]; name=b[p+1:p+1+k].decode(); p+=1+k
            q=nums(p)[0]; p+=4
            length,n=nums(q,2); q+=8
            starts=nums(q,n); sizes=nums(q+4*n,n); q+=8*n
            masks=nums(q)[0]; q+=8+8*masks
            self.index[name]=(length,q,starts,tuple(a+s for a,s in zip(starts,sizes)))
    def seq(self,c,x,y):
        size,off,a,b=self.index[c]
        if not 0<=x<y<=size: raise ValueError((c,x,y,size))
        if not self.two:
            l=off+(x//a)*b+x%a; h=y-1
            return self.buf[l:off+(h//a)*b+h%a+1].replace(b'\r',b'').replace(b'\n',b'').upper().decode()
        packed=self.buf[off+x//4:off+(y+3)//4]
        seq=bytearray(b''.join(DECODE[v] for v in packed)[x%4:x%4+y-x])
        i=bisect.bisect_right(b,x)
        while i<len(a) and a[i]<y:
            l=max(a[i],x)-x; h=min(b[i],y)-x; seq[l:h]=b'N'*(h-l); i+=1
        return seq.decode()
DECODE=[bytes(b'TCAG'[(v>>shift)&3] for shift in (6,4,2,0)) for v in range(256)]
def ft(asm,folder,name,role):
    return fetch(name,[base+f'{asm}_v6/extra/{folder}/{name}' for base in BASES],'FANTOM5 reprocessed v6',asm,role)
def tab(path):
    op=gzip.open if path.suffix=='.gz' else open
    with op(path,'rt',encoding='utf-8-sig') as f:
        for line in f:
            if line.strip() and not line.startswith(('#','track ','browser ')): yield line.rstrip('\r\n').split('\t')
def build(dataset,asm,genome,sources):
    state('RUNNING',dataset)
    # Retain all qualified rows. Exact sequence and overlap checks include every retained row.
    rows=[]; seen=collections.Counter(); byloc=collections.defaultdict(list)
    for kind,path,assoc in sources:
        before=len(rows)
        for a in tab(path):
            QC[dataset,'input_'+kind]+=1
            c,x,y,sid=a[:4]; x=int(x); y=int(y)
            strand,score,secondary,trans,dist='.','','','',''
            if kind=='ENCODE':
                secondary,category=a[4:6]
                if category not in ('PLS','pELS'): continue
                label={'PLS':'promoter','pELS':'enhancer'}[category]
            else:
                score,strand=a[4:6]; category=kind; label=kind
                if kind=='promoter':
                    if sid not in assoc:
                        QC[dataset,'CAGE_without_verified_transcript']+=1; continue
                    trans,dist=assoc[sid]
            if c not in genome.index or not 0<=x<y<=genome.index[c][0] or genome.index[c][0]<200:
                raise ValueError(f'Unresolvable source interval {sid} {c}:{x}-{y}')
            center=(x+y)//2
            lo=max(0,min(center-100,genome.index[c][0]-200)); hi=lo+200
            seq=genome.seq(c,lo,hi)
            if len(seq)!=200: raise ValueError(f'Invalid window length {sid}')
            amb=bool(set(seq)-set('ACGT'))
            i=len(rows); seen[seq]+=1
            byloc[c,label].append((x,y,i))
            rows.append([sid,'human' if asm=='hg38' else 'mouse',kind if kind=='ENCODE' else 'FANTOM5 CAGE',asm,c,x,y,strand,lo,hi,seq,label,path.name,score,category,secondary,trans,dist,int(amb)])
            QC[dataset,'ambiguous_sequence']+=amb
            QC[dataset,'window_shifted']+=lo!=center-100
            QC[dataset,'rows_'+label]+=1
        if len(rows)==before: raise ValueError('No verified rows: '+str(path))
    conflict=set()
    for (chrom,label),items in list(byloc.items()):
        other=sorted(byloc.get((chrom,'enhancer' if label=='promoter' else 'promoter'),[]))
        starts=[x for x,y,i in other]; ends=[]; high=-1
        for x,y,i in other:
            high=max(high,y); ends.append(high)
        for x,y,i in items:
            j=bisect.bisect_left(starts,y)-1
            if j>=0 and ends[j]>x: conflict.add(i)
    cols='sample_id species assay assembly chromosome start end strand window_start window_end sequence label source_file registry_score source_class secondary_id associated_transcript tss_distance ambiguous_sequence duplicate_sequence overlapping_other_label'.split()
    p=OUT/(dataset+'.csv.gz'); tmp=p.with_suffix('.part')
    with gzip.open(tmp,'wt',newline='',encoding='utf8',compresslevel=6) as f:
        w=csv.writer(f); w.writerow(cols)
        for i,r in enumerate(rows): w.writerow([*r,int(seen[r[10]]>1),int(i in conflict)])
    QC[dataset,'rows_written']=len(rows)
    QC[dataset,'rows_with_duplicate_sequence']=sum(v for v in seen.values() if v>1)
    QC[dataset,'rows_overlapping_opposite_label_original_interval']=len(conflict)
    tmp.replace(p); FILES.append(p.name)
    record(p,'','derived',asm,RULE+' '+LABEL if 'FANTOM' in dataset else RULE+' PLS=promoter; pELS=enhancer.')
def fantom(asm):
    name=asm+'_liftover+new_CAGE_peaks_phase1and2_trans.txt.gz'
    trans=ft(asm,'CAGE_peaks_annotation',name,'transcript association')
    assoc={}
    for r in tab(trans):
        if int(r[3])>0 and r[1].strip() and r[2].lstrip('+-').isdigit(): assoc[r[0]]=(r[1],r[2])
    if not assoc: raise ValueError('No annotated transcripts in '+name)
    peaks=ft(asm,'CAGE_peaks',asm+'_fair+new_CAGE_peaks_phase1and2.bed.gz','fair+new robust peaks')
    return 'promoter',peaks,assoc
def main():
    state('RUNNING','initialization')
    CACHE.mkdir(parents=True,exist_ok=True)
    log=logging.getLogger(); log.setLevel(logging.INFO)
    for name,level in [('download.log',logging.INFO),('error.log',logging.WARNING)]:
        h=logging.FileHandler(OUT/name,encoding='utf8'); h.setLevel(level)
        h.setFormatter(logging.Formatter('%(asctime)s %(levelname)s %(message)s')); log.addHandler(h)
    problems={}
    for dataset in ('Human_FANTOM5_Promoter','Mouse_ENCODE','Mouse_FANTOM5'):
        try:
            if dataset.startswith('Human'):
                p=LOCAL/'Data/hg38_reference_genome/hg38.fa/hg38.fa'
                record(p,'https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/','local hg38','hg38','reference FASTA')
                build(dataset,'hg38',Genome(p),[fantom('hg38')])
            elif dataset=='Mouse_ENCODE':
                p=fetch('mm10.2bit',['https://hgdownload.soe.ucsc.edu/goldenPath/mm10/bigZips/mm10.2bit','https://hgdownload.cse.ucsc.edu/goldenPath/mm10/bigZips/mm10.2bit'],'UCSC Dec 2011 GRCm38','mm10','reference 2bit','fcfcc276799031793a513e2e9c07adad')
                mouse=Genome(p,True)
                bed=LOCAL/'Data/encode_screen_v4_mouse_mm10_all_ccres/mm10-cCREs.bed'
                record(bed,'https://downloads.wenglab.org/Registry-V4/mm10-cCREs.bed','SCREEN v4','mm10','local cCRE registry')
                build(dataset,'mm10',mouse,[('ENCODE',bed,None)])
            else:
                peaks=fantom('mm10')
                enh=ft('mm10','enhancer','F5.mm10.enhancers.bed.gz','enhancer atlas')
                build(dataset,'mm10',mouse,[peaks,('enhancer',enh,None)])
        except Exception as err:
            problems[dataset]=str(err); logging.exception('Failed %s',dataset)
        finally:
            csvfile('DATA_QC.csv',['dataset','metric','count'],[(d,k,v) for (d,k),v in sorted(QC.items())])
    state('FAILED' if problems else 'COMPLETED','finished',errors=problems)
    return int(bool(problems))
if __name__=='__main__':
    lock=(CACHE if CACHE.exists() else OUT)
    # The lock is released by Windows even when the process is interrupted.
    with (OUT/'.run.lock').open('a+b') as lf:
        lf.seek(0); msvcrt.locking(lf.fileno(),msvcrt.LK_NBLCK,1)
        try: sys.exit(main())
        except Exception:
            (OUT/'error.log').open('a',encoding='utf8').write(traceback.format_exc())
            state('FAILED','fatal',error=traceback.format_exc()); raise

