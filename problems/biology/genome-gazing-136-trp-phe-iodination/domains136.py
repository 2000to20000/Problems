"""Check the annotated candidate neighborhood against Clio carrier proteins."""
from ions136 import *
from Bio import SeqIO
import pyhmmer as hm, gzip, requests, hashlib
from collections import defaultdict

alphabet=hm.easel.Alphabet.amino()
data=[]
def add(key,seq):
    data.append(hm.easel.TextSequence(name=key.encode(),sequence=seq).digitize(alphabet))

for r in SeqIO.parse(next((base/'identify284').glob('GCF*2_ASM*.faa')),'fasta'):
    add(r.id,str(r.seq))
carriers=[]
neighborhood=defaultdict(list)
targets=['GFVGNDNFLTTGR','SDGGAGAWNSPVTSR','STDGWGGLQSVR','AQNVSSAGGWPEPTNK','VDNVYVNEYAGGDLGQLWR','FAEDLLFRLR']
for r in csv.DictReader(open(out/'predicted.tsv'),delimiter='\t'):
    k=':'.join(r[a] for a in ['genome','contig','begin','end','strand'])
    add(k,r['seq'])
    contig=neighborhood[r['contig']]
    for s in targets:
        if s in r['seq']:carriers.append((s,r['contig'],len(contig),r['seq'].index(s)+1))
    contig.append(k)
block=hm.easel.DigitalSequenceBlock(alphabet,data)
rows=[]; labels=defaultdict(list)
def collect(hits,label):
    for hit in hits:
        if not hit.included:continue
        name=hit.name if isinstance(hit.name,str) else hit.name.decode()
        dom=hit.best_domain
        rows.append(dict(protein=name,query=label,score=round(hit.score,2),evalue=hit.evalue,
                         start=dom.alignment.target_from,end=dom.alignment.target_to))
        labels[name].append(label)
        if name.startswith('WP_') and label in ('PF07593','VHPO_query'):print(rows[-1])

manifest=[]
for profile in ('PF07593','PF01569','PF22778','PF07980','PF00593','PF13385','PF07691','PF13416','PF00532','PF13407','PF00496'):
    path=pub/(profile+'.hmm')
    url=f'https://www.ebi.ac.uk/interpro/api/entry/pfam/{profile}/?annotation=hmm'
    if not path.exists():
        r=requests.get(url,timeout=35)
        if r.status_code==404:
            print('profile not available:',profile)
            continue
        r.raise_for_status()
        path.write_bytes(gzip.decompress(r.content))
    with hm.plan7.HMMFile(str(path)) as f:model=f.read()
    manifest.append(dict(id=profile,name=model.name,url=url,sha256=hashlib.sha256(path.read_bytes()).hexdigest()))
    print(profile,model.name,flush=True)
    for hits in hm.hmmsearch(model,block,bit_cutoffs='gathering',cpus=3):
        collect(hits,profile)
for hits in hm.phmmer([next(x for x in data if x.name in ('WP_029444998.1',b'WP_029444998.1'))],block,cpus=3,incE=1e-8):
    collect(hits,'VHPO_query')
save('profiles.tsv',manifest)
save('domains.tsv',rows)
checks=[]
for peptide,c,i,pos in carriers:
    genes=neighborhood[c]
    k=genes[i]
    nearby=[f"{j-i}:{','.join(labels[g])}" for j,g in enumerate(genes) if 0<abs(j-i)<=5 and labels[g]]
    checks.append(dict(peptide=peptide,start=pos,protein=k,domains=','.join(labels[k]),neighbors=';'.join(nearby)))
    print(checks[-1])
save('carriers.tsv',checks)
