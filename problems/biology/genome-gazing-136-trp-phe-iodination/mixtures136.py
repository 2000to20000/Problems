"""Can ordinary peptides inside the same isolation band account for the W91 evidence?"""
from open136 import culture_db
from ions136 import *
from collections import defaultdict
from Bio import SeqIO

peaks=defaultdict(list)
for row in csv.DictReader(open(base/'identify284/target_peaks.tsv'),delimiter='\t'):
    peaks[row['run'],row['scan']].append(float(row['mz']))
proteins=list(SeqIO.parse(next((base/'identify284').glob('GCF*2_ASM*.faa')),'fasta'))
db=sorted(culture_db())
masses=[m for m,s in db]
data=[]
for r in csv.DictReader(open(base/'identify284/target_scans.tsv'),delimiter='\t'):
    m=float(r['M'])
    if not (1387.43<m<1388.45 or 1444.34<m<1444.38):continue
    run,scan=r['run'],r['scan']
    center=H+m/(3 if m>1400 else 2)
    p=sorted(peaks[run,scan])
    ref=ions(sus,3,I,extra=(6,deam if 1388<m<1400 else 0))
    ref['marker']=imm['W']
    observed=hits(p,ref)
    choices=[]
    for z in (1,2,3,4):
        for mass,s in db[bisect_left(masses,(center-H-1)*z):bisect_left(masses,(center-H+1)*z)]:
            h=hits(p,ions(s))
            choices.append((len(h),s,z,mass/z+H,h))
    n,s,z,x,h=max(choices)
    unique=','.join(k for k,i in observed.items() if i not in h.values())
    data.append(dict(run=run,scan=scan,target=r['target'],center=round(center,5),seq=s,
                     proteins=','.join(a.id for a in proteins if s in a.seq),mz=round(x,6),z=z,
                     n=n,ions=','.join(h),remaining_SusD=unique))
save('mixtures.tsv',data)
for r in data:print(r['run'],r['scan'],r['target'],r['seq'],r['n'],r['remaining_SusD'])
