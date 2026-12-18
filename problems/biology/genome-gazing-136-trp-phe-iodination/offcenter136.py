"""Look outside assigned precursor and digestion boundaries for F immonium scans."""
from sea136 import *
import pandas as pd

marker=pd.read_csv(out/'markers.tsv',sep='\t')
ids=set(marker[marker.iF.notna()].title)
observed={}
for path in sorted(pub.glob('*.MGF')):
    for t,rt,z,m,p,y in parse(path):
        if t not in ids:continue
        key=(t.split('-')[0],t.split('_')[-1])
        observed.setdefault(key,(t,rt,m/z+H,p,y))
rows=[]
massbins=defaultdict(list)
for key,(t,rt,x,p,y) in observed.items():
    h=hits(p,ions('GFVGNDNFLTTGR',1))
    def peak(v):
        i=match(p,v)
        return p[i] if i>=0 else ''
    rows.append(dict(run=key[0],scan=key[1],rt=round(rt,3),mz=round(x,6),marker=peak(imm['F']),
                     y1F=peak(ions('GF',1)['y1']),y2GF=peak(ions('AGF',2)['y2']),
                     known_hits=len(h),known_ions=','.join(h)))
    if len(h)>=8:continue
    for z in (2,3):
        m=(x-H)*z-I
        for b in range(int(m-2*z),int(m+2*z)+1):
            massbins[b].append((key,z,m))
save('offcenter.tsv',rows)
print(pd.DataFrame(rows).to_string(index=False),flush=True)
print('target scans excluded',sum(r['known_hits']>=8 for r in rows),flush=True)
results=[]
seen=set()
maxmass=max(massbins)+1
for r in csv.DictReader(open(out/'predicted.tsv'),delimiter='\t'):
    seq=r['seq']
    # No enzyme assumption. Test every contiguous peptide of length 5–32 with F.
    a=np.r_[0,np.cumsum([aa.get(c,0)+(CAM if c=='C' else 0) for c in seq])]
    for i,c in enumerate(seq):
        if c!='F':continue
        for left in range(max(0,i-31),i+1):
            base_mass=water-float(a[left])
            for right in range(max(i+1,left+5),min(len(seq),left+32)+1):
                nm=base_mass+float(a[right])
                if nm>maxmass:break
                if int(nm) not in massbins:continue
                s=seq[left:right]
                if (s,i-left) in seen or not all(x in aa for x in s):continue
                seen.add((s,i-left))
                theory=ions(s,i-left,I,CAM)
                for key,z,m in massbins[int(nm)]:
                    if abs(m-nm)>2*z:continue
                    t,rt,x,p,y=observed[key]
                    h=hits(p,theory)
                    if len(h)<5:continue
                    results.append(dict(title=t,seq=s,F=i-left+1,z=z,offset=round((nm-m)/z,5),
                                        n=len(h),ions=','.join(h),genome=r['genome']))
save('offcenter_candidates.tsv',sorted(results,key=lambda r:-r['n']))
if results:print(pd.DataFrame(results).nlargest(10,'n').to_string(index=False))
