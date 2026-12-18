"""Independent evidence for the inferred F carriers and other sites within them."""
from sea136 import *

target='GFVGNDNFLTTGR'
def norm(s):return s.replace('I','L')
carriers=defaultdict(set)
for r in csv.DictReader(open(out/'predicted.tsv'),delimiter='\t'):
    if target not in r['seq']:continue
    for s,start in digest(r['seq']):carriers[norm(s)].add(r['genome'])
all_proteins=Counter()
for r in csv.DictReader(open(out/'predicted.tsv'),delimiter='\t'):
    protein=norm(r['seq'])
    for s in carriers:
        if s in protein:all_proteins[s]+=1
index=[]
for s in carriers:
    for j,d,state in [(-1,0,'native')]+[(i,I,'I') for i,a in enumerate(s) if a in 'WF']+[(i,15.994915,'ox') for i,a in enumerate(s) if a=='M']:
        for rev,seq in enumerate((s,s[-2::-1]+s[-1])):
            pos=len(seq)-2-j if rev and j>=0 else j
            index.append((mz(seq,CAM)+d,seq,state,pos,rev,s,ions(seq,pos,d,CAM)))
index.sort(key=lambda t:t[0])
masses=[r[0] for r in index]
rows=[]
for file in sorted(pub.glob('*.MGF')):
    for t,rt,z,m,p,y in parse(file):
        for iso in [0,1]:
            v=m-iso*1.003355
            for mass,s,label,j,rev,orig,calc in index[bisect_left(masses,v-m*5e-6):bisect_left(masses,v+m*5e-6)]:
                h=hits(p,calc)
                if len(h)<6:continue
                rows.append(dict(title=t,seq=s,state=label,site=j+1,n=len(h),rev=rev,z=z,iso=iso,
                                 ppm=round((v/mass-1)*1e6,3),rt=round(rt,3),carriers=','.join(sorted(carriers[orig])),
                                 copies=all_proteins[orig],ions=','.join(h)))
save('carrier_controls.tsv',rows)
import pandas as pd
d=pd.DataFrame(rows)
print(d.groupby(['seq','state','site','rev','carriers','copies']).n.agg(['max','size']).to_string())
print(d[d.n>=10].groupby(['seq','state']).n.size())
