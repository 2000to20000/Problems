"""Independent family-conditioned test. Retain only public identifiers and summary features."""
import csv, hashlib, re, sys
from collections import Counter, defaultdict
from pathlib import Path
import requests
import numpy as np
from fetch163 import cache

def obtain():
    q='(xref:pfam-PF03738 OR xref:pfam-PF06693) AND (taxonomy_id:2) AND (keyword:KW-1185)'
    fields='accession,organism_name,organism_id,gene_names,length,xref_pfam,xref_proteomes,sequence'
    path=cache/'genes.tsv'
    if not path.exists():
        r=requests.get('https://rest.uniprot.org/uniprotkb/stream',params={'query':q,'fields':fields,'format':'tsv'},timeout=120)
        r.raise_for_status()
        print(r.headers.get('X-UniProt-Release'))
        path.write_bytes(r.content)
    print('source SHA-256',hashlib.sha256(path.read_bytes()).hexdigest())
    return list(csv.reader(path.open(encoding='utf8'),delimiter='\t'))[1:]

def loci(s):
    return [(m[1],int(m[2])) for t in s.split() if (m:=re.fullmatch(r'(.+?)(\d{3,})',t))]

def features():
    rows=obtain()
    lig=defaultdict(list)
    tails=[]
    for k,org,tax,g,len_,pf,up,s in rows:
        ids=re.findall(r'UP\d+',up)
        if len(ids)!=1:continue
        if 'PF03738' in pf:
            if 'PF05257' in pf: kind='chap'
            elif 300<=len(s)<=520:kind='lig'
            else:continue
            lig[ids[0]].append((kind,k,loci(g)))
        if 'PF06693' in pf:
            tails.append((k,org.split()[0],ids[0],loci(g),s))
    print('input',len(rows),Counter(ty for v in lig.values() for ty,k,loc in v),len(tails))
    out=[]
    for k,genus,up,tags,s in tails:
        d={}
        for kind in ['lig','chap']:
            group=[(u,v) for ty,u,v in lig.get(up,[]) if ty==kind]
            diffs=[(abs(n-m),u) for u,v in group for pref,n in tags for pr,m in v if pref==pr]
            d[kind]=min(diffs) if diffs else (-1 if group else -2,'')
        gap,match=d['lig']
        motif=int(bool(re.search('GG[FYW]G',s[-60:-3])))
        category='near' if gap in [1,5] else 'absent' if gap==-2 else 'other'
        out.append([k,genus,up,match,gap,d['chap'][0],category,motif,int(s[-1] in 'GS'),sum(c in 'GS' for c in s[-12:-3]),int(s.endswith('GG')),len(s)])
    Path('results').mkdir(exist_ok=True)
    with open('results/families.csv','w',newline='') as f:
        w=csv.writer(f)
        w.writerow('entry genus proteome ligase distance chap_distance category motif terminalGS internalGS terminalGG length'.split())
        w.writerows(out)

def summarize():
    data=list(csv.reader(open('results/families.csv')))[1:]
    print('distances',Counter(x[4] for x in data).most_common(10),Counter(x[5] for x in data).most_common(10))
    for cat in ['near','absent','other','all']:
        for motif in [None,1,0]:
            rows=[x for x in data if (cat=='all' or x[6]==cat) and (motif is None or int(x[7])==motif)]
            groups=defaultdict(list)
            for x in rows:
                groups[x[1]].append([int(x[7]),int(x[8]),int(x[9])/9,int(x[10])])
            if not groups:continue
            means=np.array([np.mean(g,axis=0) for g in groups.values()])
            print(cat,motif,len(rows),len(groups),np.sum([[int(r[i]) for i in [7,8,10]] for r in rows],axis=0),
                  means.mean(axis=0).round(4),'positive contrasts',sum(means[:,1]>means[:,2]))
    print('multiple ligase proteomes',Counter(len(set(x[3] for x in data if x[2]==up and x[6]=='near')) for up in set(x[2] for x in data)))

if __name__=='__main__':
    if '--offline' not in sys.argv:features()
    summarize()
