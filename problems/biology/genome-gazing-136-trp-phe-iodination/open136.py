"""Open-mass alternative explanations of two groups, using only their consensus precursor,
not the iodine mass, any marker or a restriction on which residue can carry the shift."""
from challenge136 import reference
from sea136 import *
from Bio import SeqIO

def culture_db():
    seqs=set()
    for r in SeqIO.parse(next((base/'identify284').glob('GCF*2_ASM*.faa')),'fasta'):
        seq=str(r.seq)
        cuts=[0]+[x.end() for x in re.finditer('[RK](?!P)',seq)]
        for i,left in enumerate(cuts):
            for right in cuts[i+1:i+3]:
                s=seq[left:right]
                if 6<=len(s)<=38 and all(a in aa for a in s):seqs.add(s)
    return [(mz(s),s) for s in seqs]

def score(data,scans,cam,name):
    med=np.median([m for m,p in scans])
    # Merge tolerance intervals within a spectrum so each b or y position
    # counts at most once per spectrum. Sum over replicates by binary search.
    starts=[];ends=[]
    for m,p in scans:
        prev=-1
        for x in p:
            l=x/(1+15e-6)
            r=x/(1-15e-6)
            if l<=prev:ends[-1]=r
            else:starts.append(l);ends.append(r)
            prev=r
    edges=np.r_[starts,ends]
    ix=np.argsort(edges)
    cumul=np.r_[0,np.cumsum(np.r_[np.ones(len(starts),dtype=int),-np.ones(len(ends),dtype=int)][ix])]
    edges=edges[ix]
    def count(x):return cumul[np.searchsorted(edges,x)]
    buckets=defaultdict(list)
    for m,s in data:
        if abs(med-m)<=300:buckets[len(s)].append(s)
    n=sum(map(len,buckets.values()))
    sites=sum(k*len(v) for k,v in buckets.items())
    w=np.zeros(256)
    for a,m in aa.items():w[ord(a)]=m+(cam if a=='C' else 0)
    top=[]
    for k,seqs in buckets.items():
        matrix=np.frombuffer(''.join(seqs).encode(),dtype=np.uint8).reshape(-1,k)
        prefixes=w[matrix].cumsum(axis=1)
        delta=(med-water-prefixes[:,-1])[:,None]
        b=prefixes[:,:-1]+H
        y=med+2*H-b-delta
        before=count(b)+count(y+delta)
        after=count(b+delta)+count(y)
        scores=after.sum(axis=1)[:,None]+np.c_[np.zeros(len(seqs),int),(before-after).cumsum(axis=1)]
        for i in np.argsort(-scores.max(axis=1))[:20]:
            best=scores[i].max()
            positions=','.join(seqs[i][j]+str(j+1) for j in np.where(scores[i]==best)[0])
            top.append(dict(group=name,spectra=len(scans),median_mass=round(med,6),sequences=n,
                            placements=sites,seq=seqs[i],delta=round(delta[i,0],6),positions=positions,hits=best))
    result=sorted(top,key=lambda x:-x['hits'])[:20]
    for r in result[:4]:print(r,flush=True)
    return result

if __name__=='__main__':
    peaks=defaultdict(list)
    for row in csv.DictReader(open(base/'identify284/target_peaks.tsv'),delimiter='\t'):
        peaks[row['run'],row['scan']].append(float(row['mz']))
    w=[(float(r['M']),sorted(peaks[r['run'],r['scan']])) for r in
       csv.DictReader(open(base/'identify284/target_scans.tsv'),delimiter='\t') if abs(float(r['M'])-1387.444)<.01]
    fkeys={r['title']:int(r['iso']) for r in csv.DictReader(open(out/'sea_pairs.tsv'),delimiter='\t')
           if r['seq']=='GFVGNDNFLTTGR' and r['form']=='iodine' and int(r['n'])>=10}
    f=[(m-fkeys[t]*1.003355,p) for file in sorted(pub.glob('*.MGF')) for t,rt,z,m,p,y in parse(file) if t in fkeys]
    assert len(w)==6 and len(f)==8
    save('open.tsv',score(culture_db(),w,0,'SusD')+score(reference(),f,CAM,'Clio'))
