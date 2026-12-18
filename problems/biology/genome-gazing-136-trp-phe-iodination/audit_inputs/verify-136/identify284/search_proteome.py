# Full-proteome targeted search: C. baltica 18 RefSeq GCF_000468615.1 + .2 plus common contaminants.
# Peptides: fully tryptic and semi-tryptic, 0-2 missed cleavages, length 5-35.
# States: unmodified, +I (each W/Y/F/H), +2I, +I+Ox(M), +I+deamidation (N/Q), +deamidation.
# For each extracted MS2 (targets + all 284.988>=5% scans), precursor match +-15 ppm (and M+1 isotope offset), b/y 1+/2+ +-20 ppm.
import pandas as pd, numpy as np, itertools, json, sys
from collections import defaultdict
AA={'G':57.02146372,'A':71.03711378,'S':87.03202840,'P':97.05276385,'V':99.06841391,'T':101.04767847,'C':103.00918478,'L':113.08406398,'I':113.08406398,'N':114.04292744,'D':115.02694302,'Q':128.05857751,'K':128.09496301,'E':129.04259309,'M':131.04048491,'H':137.05891186,'F':147.06841391,'R':156.10111102,'Y':163.06332853,'W':186.07931295}
P=1.00727646677; H2O=18.01056468
IOD=125.89664; OX=15.994915; DEAM=0.984016
def readfa(f,tag):
    d={};h=None
    for l in open(f):
        if l.startswith('>'): h=tag+'|'+l[1:].split()[0]; d[h]=[l[1:].strip(),'']
        else: d[h][1]+=l.strip()
    return d
prot={}
prot.update(readfa('GCF_000468615.1_Cbal18_1.0.faa','v1'))
prot.update(readfa('GCF_000468615.2_ASM46861v2.faa','v2'))
prot.update(readfa('contaminants.fa','cont'))
# unique sequences
seqs=defaultdict(list)
for h,(desc,s) in prot.items(): seqs[s].append(desc)
print('proteins',len(prot),'unique sequences',len(seqs),file=sys.stderr)
wins=[]
_sc=pd.read_csv('target_scans.tsv',sep='\t')
for M in _sc.M:
    for off in (0.0,1.003355):
        wins.append(M-off)
for M in (1261.5476,1262.5316,1318.5691,1319.5531):
    wins.append(M)
wins=np.array(sorted(wins))
def near(m):
    k=np.searchsorted(wins,m)
    for kk in (k-1,k):
        if 0<=kk<len(wins) and abs(m-wins[kk])/wins[kk]<=16e-6: return True
    return False
peps=defaultdict(set)  # peptide -> set of (protein, start, tryptic_class), only mass-relevant
for s,descs in seqs.items():
    n=len(s)
    cuts=[-1]+[i for i,c in enumerate(s) if c in 'KR' and not (i+1<n and s[i+1]=='P')]+([n-1] if s[-1] not in 'KR' else [])
    cuts=sorted(set(cuts))
    for ai in range(len(cuts)-1):
        for mc in range(3):
            bi=ai+1+mc
            if bi>=len(cuts): break
            a=cuts[ai]+1; b=cuts[bi]+1
            # fully tryptic a..b, and semi-tryptic subpeptides
            for st in range(a,b):
                for en in range(st+5,min(b,st+35)+1):
                    pep=s[st:en]
                    if any(c not in AA for c in pep): continue
                    cls='tryptic' if (st==a and en==b) else 'semi'
                    mm=sum(AA[c] for c in pep)+H2O
                    if not (near(mm) or near(mm+IOD) or near(mm+2*IOD) or near(mm+IOD+OX) or near(mm+IOD+DEAM) or near(mm+DEAM)): continue
                    for d in descs: peps[pep].add((d,st,cls))
print('peptides',len(peps),file=sys.stderr)
mass={p:sum(AA[c] for c in p)+H2O for p in peps}
# build candidate states
rows=[]
for p,m in mass.items():
    wyfh=[i for i,c in enumerate(p) if c in 'WYFH']
    mets=[i for i,c in enumerate(p) if c=='M']
    nq=[i for i,c in enumerate(p) if c in 'NQ']
    rows.append((m,p,'unmod',()))
    for i in wyfh:
        rows.append((m+IOD,p,'+I@%s%d'%(p[i],i+1),(i,)))
        for j in mets: rows.append((m+IOD+OX,p,'+I@%s%d+OxM%d'%(p[i],i+1,j+1),(i,)))
        for j in nq: rows.append((m+IOD+DEAM,p,'+I@%s%d+deam%s%d'%(p[i],i+1,p[j],j+1),(i,)))
    for a_,b_ in itertools.combinations(wyfh,2):
        rows.append((m+2*IOD,p,'+2I@%d,%d'%(a_+1,b_+1),(a_,b_)))
    for i in wyfh:
        if wyfh.count(i)>0: pass
    for i in set(wyfh):
        if p[i] in 'WYFH': rows.append((m+2*IOD,p,'+2I@%s%d'%(p[i],i+1),(i,i)))
    for j in nq: rows.append((m+DEAM,p,'+deam%s%d'%(p[j],j+1),()))
cm=np.array([r[0] for r in rows])
order=np.argsort(cm); cm=cm[order]
print('candidate states',len(rows),file=sys.stderr)
scans=pd.read_csv('target_scans.tsv',sep='\t')
pk=pd.read_csv('target_peaks.tsv',sep='\t')
def ions(p,sites):
    n=len(p); out=[]
    cum=0
    for k in range(1,n):
        cum+=AA[p[k-1]]+IOD*sum(1 for i in sites if i<k)
        out.append(('b%d'%k,cum+P)); out.append(('b%d++'%k,(cum+2*P)/2))
    cum=H2O
    for k in range(1,n):
        cum+=AA[p[n-k]]+IOD*sum(1 for i in sites if i>=n-k)
        out.append(('y%d'%k,cum+P)); out.append(('y%d++'%k,(cum+2*P)/2))
    return out
res=[]
for r in scans.itertuples():
    s=pk[(pk.run==r.run)&(pk.scan==r.scan)]
    mz=s.mz.values; inten=s.pct_base.values
    for off,offname in ((0.0,'mono'),(1.003355,'M+1')):
        M=r.M-off
        lo=np.searchsorted(cm,M*(1-15e-6)); hi=np.searchsorted(cm,M*(1+15e-6))
        for idx in range(lo,hi):
            m,p,state,sites=rows[order[idx]]
            io=ions(p,sites)
            matched=set(); det=[]
            for nm,t in io:
                k=np.argmin(np.abs(mz-t))
                if abs(mz[k]-t)/t*1e6<=20:
                    matched.add(nm.replace('++','')); det.append(nm)
            n=len(p); frac=len(matched)/(2*(n-1))
            prots=sorted(peps[p])
            res.append(dict(run=r.run,scan=r.scan,kind=r.kind,target=r.target,precM=round(r.M,4),offset=offname,peptide=p,state=state,calcmass=round(m,4),ppm=round((M-m)/m*1e6,2),length=n,matched=len(matched),possible=2*(n-1),by_frac=round(frac,3),ions=' '.join(det),cls='/'.join(sorted(set(x[2] for x in prots))),proteins='; '.join(sorted(set(x[0].split(' ',1)[0]+' '+x[0].split(' ',1)[1][:60] for x in prots)))[:300]))
df=pd.DataFrame(res)
df.to_csv('proteome_search_all_candidates.tsv',sep='\t',index=False)
print(len(df),'precursor-matched candidates')
