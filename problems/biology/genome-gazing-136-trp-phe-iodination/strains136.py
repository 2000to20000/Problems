"""Look for natural separations of the substrate and enzyme candidates in RefSeq."""
from ions136 import *
from Bio import SeqIO, Align
import re, gzip, requests, hashlib
from concurrent.futures import ThreadPoolExecutor
from collections import defaultdict
from fetch136 import get
import pyhmmer as hm

assemblies='000468615.2 000477035.2 900102165.1 014077645.1 947500175.1 947493105.1 024606445.1 044542395.1 947497515.1 947492315.1 018861125.1 000468595.1 000468575.2 965366555.1'.split()

def fetch(acc):
    url='https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/'+'/'.join(re.findall('...',acc[:9]))+'/'
    match=re.search(r'href="(GCF_'+re.escape(acc)+r'_[^"]+)/"',requests.get(url,timeout=40).text)
    name=match[1]
    return [get((url+name+'/'+name+'_'+typ+'.gz',None)) for typ in ('protein.faa','genomic.gff')]

with ThreadPoolExecutor(3) as pool:
    files=list(pool.map(fetch,assemblies))
(pub/'strains.tsv').write_text('sha256\tbytes\turl\n'+''.join(r for pair in files for r in pair))

alphabet=hm.easel.Alphabet.amino()
db={}
orders=defaultdict(list)
for acc in assemblies:
    with gzip.open(next(pub.glob(f'GCF_{acc}_*protein.faa.gz')),'rt') as f:
        for r in SeqIO.parse(f,'fasta'):
            db[r.id]=str(r.seq)
    with gzip.open(next(pub.glob(f'GCF_{acc}_*genomic.gff.gz')),'rt') as f:
        for line in f:
            c=line.split('\t')
            if len(c)!=9 or c[2]!='CDS':continue
            m=re.search(r';protein_id=([^;\s]+)',c[8])
            orders[acc].append((c[0],c[3],c[6],m[1] if m else ''))
def digital(name):
    return hm.easel.TextSequence(name=name.encode(),sequence=db[name]).digitize(alphabet)
block=hm.easel.DigitalSequenceBlock(alphabet,[digital(x) for x in db])
def name(hit):return hit.name if isinstance(hit.name,str) else hit.name.decode()
susd='WP_029444996.1'
vhpo='WP_029444998.1'
def relatives(query):
    top=next(hm.phmmer([digital(query)],block,incE=1e-25,cpus=3))
    return {name(t):t.score for t in top if t.included}
targets=relatives(susd)
enz=relatives(vhpo)
with hm.plan7.HMMFile(str(pub/'PF07593.hmm')) as f:
    prop={name(t) for t in next(hm.hmmsearch(f.read(),block,bit_cutoffs='gathering',cpus=3)) if t.included}
aligner=Align.PairwiseAligner(mode='global',match_score=2,mismatch_score=-1,open_gap_score=-10,extend_gap_score=-.5)
def identity(q,p):
    if not p:return 0
    a=aligner.align(db[q],db[p])[0]
    return round(100*a.counts().identities/max(len(db[q]),len(db[p])),1)
rows=[]
for acc,order in orders.items():
    i=max(range(len(order)),key=lambda j:targets.get(order[j][3],0))
    ct,start,strand,p=order[i]
    near=lambda collection:','.join(f'{j-i:+}' for j,(contig,_,_,v) in enumerate(order) if abs(j-i)<=5 and ct==contig and v in collection)
    best=max((v for *_,v in order),key=lambda v:enz.get(v,0))
    if best not in enz:best=''
    pos=aligner.align(db[susd],db[p])[0].inverse_indices[0]
    ali=aligner.align(db[susd],db[p])[0][1]
    row=dict(assembly='GCF_'+acc,contig=ct,start=start,strand=strand,best_SusD=p,
        identity=identity(susd,p),aligned=ali[pos[87]:pos[97]+1],exact=sum(sus in db.get(v,'') for *_,v in order),
        best_VHPO=best,VHPO_identity=identity(vhpo,best),VHPO_offsets=near(enz),
        PF07593_count=sum(v in prop for *_,v in order),PF07593_offsets=near(prop))
    print(row)
    rows.append(row)
save('strains.tsv',rows)
