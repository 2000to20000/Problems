"""Target and reversed-peptide screen of CLIO; no use of immonium ions in scoring."""
from ions136 import *
from Bio import SeqIO
import pyrodigal, gzip, re
import numpy as np
from collections import Counter, defaultdict

def database():
    finder=pyrodigal.GeneFinder(meta=True)
    for path in sorted(pub.glob('GCA*.fna.gz')):
        with gzip.open(path,'rt') as h:
            for r in SeqIO.parse(h,'fasta'):
                for gene in finder.find_genes(bytes(r.seq)):
                    seq=gene.translate().rstrip('*')
                    yield (path.name.split('.')[0],r.id,gene.begin,gene.end,gene.strand),seq

def digest(seq):
    ix=[0]+[x.end() for x in re.finditer('[RK](?!P)',seq)]
    for i in range(len(ix)-1):
        for k in ix[i+1:i+3]:
            s=seq[ix[i]:k]
            if 6<=len(s)<=38 and ('F' in s or 'W' in s) and all(x in aa for x in s):
                yield s,ix[i]

def parse(file):
    for spec in file.read_text().split('BEGIN IONS')[1:]:
        lines=spec.strip().splitlines()
        meta={}
        for i,l in enumerate(lines):
            if '=' not in l:break
            k,v=l.split('=',1)
            meta[k]=v
        peaks=np.fromstring(' '.join(lines[i:-1]),sep=' ').reshape(-1,2)
        if not len(peaks):continue
        z=int(meta['CHARGE'].rstrip('+'))
        yield (meta['TITLE'],float(meta['RTINSECONDS'])/60,z,(float(meta['PEPMASS'].split()[0])-H)*z,peaks[:,0].tolist(),peaks[:,1].tolist())

def quick(s,j,peaks):
    m=[aa[x]+(I if k==j else 0)+(CAM if x=='C' else 0) for k,x in enumerate(s)]
    a=list(accumulate(m))
    y=a[-1]+water+H
    return sum((match(peaks,b+H)>=0)+(match(peaks,y-b)>=0) for b in a[:-1])

def screen(files):
    db={}
    with (out/'predicted.tsv').open('w',newline='') as f:
        w=csv.writer(f,delimiter='\t')
        w.writerow(['genome','contig','begin','end','strand','seq'])
        for gid,seq in database():
            w.writerow([*gid,seq])
            for s,start in digest(seq):
                db.setdefault(s,(*gid,start+1))
    index=sorted((mz(s,CAM),s) for s in db)
    masses=[v for v,s in index]
    print('peptides',len(db),flush=True)
    result=[]; metrics=[]; diagnostics=[]
    for file in files:
        count=Counter()
        for title,rt,z,m,pk,inten in parse(file):
            count['spectra']+=1
            for a,x in imm.items():
                pos=match(pk,x)
                if pos>=0:
                    count[a]+=1
                    diagnostics.append(dict(title=title,aa=a,mz=pk[pos],pct=round(100*inten[pos]/max(inten),2)))
            low=bisect_left(masses,m-I-m*5e-6)
            high=bisect_left(masses,m-I+m*5e-6)
            for mass,s in index[low:high]:
                for decoy,p in enumerate((s,s[-2::-1]+s[-1])):
                    for j,c in enumerate(p):
                        if c not in 'WF':continue
                        n=quick(p,j,pk)
                        if n<5 or n<.25*(2*len(p)-2):continue
                        loc=localize(p,pk,j,CAM)
                        im=match(pk,imm[c])
                        result.append(dict(title=title,z=z,rt=round(rt,3),ppm=round(1e6*(m-mass-I)/m,3),
                            decoy=decoy,seq=p,site=c+str(j+1),**loc,
                            imm_pct=round(100*inten[im]/max(inten),2) if im>=0 else 0,
                            genome=db[s][0],contig=db[s][1],begin=db[s][2],end=db[s][3],strand=db[s][4],aa_start=db[s][5]))
        print(file.name,count,flush=True)
        metrics.append(dict(run=file.name.split('.')[0],**{k:count[k] for k in ('spectra','W','F','Y','H')}))
    save('sea_screen.tsv',sorted(result,key=lambda r:-r['n']))
    save('sea_counts.tsv',metrics)
    save('sea_diagnostics.tsv',diagnostics)
    selected={r['seq'] for r in result if not r['decoy'] and r['n']>=7 and r['margin']>=0}
    print('selected',selected)
    return selected

def paired(files,selected):
    rows=[]
    targets=sorted((mz(s,CAM)+d,s,label) for s in selected for label,d in [('native',0),('iodine',I),('di',2*I)])
    masses=[m for m,s,label in targets]
    for file in files:
        for title,rt,z,m,pk,inten in parse(file):
            for iso in (0,1):
                adj=m-iso*1.003355
                for theo,s,label in targets[bisect_left(masses,adj-m*10e-6):bisect_left(masses,adj+m*10e-6)]:
                    ks=[-1] if label=='native' else [k for k,a in enumerate(s) if a in 'FW']
                    for k in ks:
                        hit=hits(pk,ions(s,k,I if label=='iodine' else 2*I,CAM))
                        rows.append(dict(seq=s,form=label,site=k+1,title=title,rt=round(rt,3),z=z,iso=iso,
                                     ppm=round(1e6*(adj-theo)/theo,3),n=len(hit),ions=','.join(hit)))
    save('sea_pairs.tsv',rows)

if __name__=='__main__':
    files=sorted(pub.glob('*.MGF'))
    assert len(files)==10 or '--partial' in sys.argv
    selected=screen(files)
    paired(files,selected)
