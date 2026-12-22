"""Build numbered references from publisher deposits archived with S1."""
import csv, html, json, re
from pathlib import Path

DOIS=dict(line.split() for line in """encode 10.1038/s41586-020-2493-4
registry 10.1038/s41586-025-09909-9
promoter 10.1038/nature13182
enhancer 10.1038/nature12787
remap 10.1038/sdata.2017.107
mouse 10.1038/nature13992
colbran 10.1534/genetics.118.301895
chen 10.1371/journal.pcbi.1006484
gkm 10.1371/journal.pcbi.1003711
deepsea 10.1038/nmeth.3547
basenji 10.1101/gr.227819.117
enformer 10.1038/s41592-021-01252-x
dna 10.1093/bioinformatics/btab083
nt 10.1038/s41592-024-02523-z
leak 10.1016/j.patter.2023.100804
genomics 10.1038/s41576-021-00434-9
svd 10.1137/090771806
coral 10.1007/978-3-319-49409-8_35
distill 10.1007/s11263-021-01453-z
roc 10.1148/radiology.143.1.7063747
pr 10.1145/1143844.1143874
saito 10.1371/journal.pone.0118432
metrics 10.1016/j.ipm.2009.03.002
mcc 10.1186/s12864-019-6413-7
ecorr 10.1038/s41586-021-04226-3
gcorr 10.1371/journal.pcbi.1004035
kunsch 10.1214/aos/1176347265
block 10.1093/bioinformatics/btad190""".splitlines())

def reference(k):
    doi=DOIS[k]
    x=json.loads((Path('DOI_audit')/(doi.replace('/','_')+'.json')).read_text(encoding='utf-8-sig'))
    assert x['DOI'].lower()==doi.lower()
    corrections={'ecorr':'encode','gcorr':'gkm'}
    if k in corrections:
        assert any(a['type']=='correction' and a['DOI']==DOIS[corrections[k]] for a in x['update-to'])
    else:assert all(a['type']=='new_version' and a['DOI']==doi for a in x.get('update-to') or [])
    def short(a):
        if 'name' in a:return a['name']
        initials=''.join(s[0] for s in re.findall(r'[^\W\d_]+',a['given']))
        return a['family']+' '+initials
    authors=x['author']
    if k=='enhancer':authors=[a for a in authors if 'family' in a]
    if k in ['encode','ecorr']:authors=authors[:1]
    auth=', '.join(short(a) for a in authors[:3])+(', et al' if len(authors)>3 else '')
    if k=='kunsch':auth='Künsch HR'
    yr=str((x['published-print'] or x['published'])['date-parts'][0][0])
    title=html.unescape(x['title'][0]).rstrip('.')
    journal=html.unescape(x['container-title'][0])
    if k=='coral':journal='Computer Vision – ECCV 2016 Workshops'
    if k=='pr':journal='Proceedings of the 23rd International Conference on Machine Learning'
    vol=x['volume'] or ''
    pages=x['page'] or x['article-number'] or ''
    if k=='ecorr':pages='E3'
    if k=='remap':pages='170107'
    if k=='coral':vol='9915'
    assert pages or k=='registry'
    out=auth+'. '+title+'. '+journal+'. '+yr+('. Vol. '+vol if vol else '')+(', '+pages.replace('-','–') if pages else '')+'.'
    assert '�' not in out
    return [auth,title,journal,yr,vol,pages,doi,'https://doi.org/'+doi,x['publisher'],out]

def bibliography(lines):
    occurrences={}
    for t in lines:
        if t.startswith('#'):section=t.strip('#')
        for group in re.findall(r'CITE\[([a-z,]+)\]',t):
            for k in group.split(','):
                occurrences.setdefault(k,{})[section]=None
    assert set(occurrences)==set(DOIS) and len(set(DOIS.values()))==len(DOIS)
    rows={k:reference(k) for k in occurrences}
    with open('DOI_check.csv','w',newline='',encoding='utf-8-sig') as h:
        w=csv.writer(h)
        w.writerow(['No','Key','Authors (short)','Title','Source','Year','Volume','Pages or article','DOI','Resolver','Publisher','Cited in','Crossref record'])
        for n,(k,row) in enumerate(rows.items(),1):
            w.writerow([n,k,*row[:-1],' | '.join(occurrences[k]),'https://api.crossref.org/works/'+DOIS[k]])
    return rows
