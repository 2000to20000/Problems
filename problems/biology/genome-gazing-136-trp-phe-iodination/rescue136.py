"""Search for missed Phe peptides independent of gene calls and audit the recurrent W+HNCO tag."""
from sea136 import *
from Bio.Seq import translate, reverse_complement
from concurrent.futures import ProcessPoolExecutor
from challenge136 import score
import pandas as pd

def segments(file):
    with gzip.open(file,'rt') as h:
        for record in SeqIO.parse(h,'fasta'):
            for strand in [record.seq,reverse_complement(record.seq)]:
                for frame in range(3):
                    part=strand[frame:]
                    for orf in str(translate(part[:len(part)//3*3],table=11)).split('*'):
                        if len(orf)>=40 and 'F' in orf:
                            yield orf

def broader(files):
    db={}
    for f in files:
        for seq in segments(f):
            idx=[0]+[i.end() for i in re.finditer('[RK]',seq)]
            for k,left in enumerate(idx):
                for right in idx[k+1:k+4]:
                    if not 5<=right-left<=42:continue
                    s=seq[left:right]
                    if 'F' in s and all(x in aa for x in s):db.setdefault(s,f.name.split('.')[0])
    index=sorted((mz(s,CAM),s) for s in db)
    masses=[t for t,s in index]
    print(files[0].name,len(index),flush=True)
    results=[]
    for path in sorted(pub.glob('*.MGF')):
        for t,rt,z,m,pk,y in parse(path):
            if len(pk)<9:continue
            im=match(pk,imm['F'])
            for iso in (0,1):
                v=m-I-iso*1.003355
                for mass,s in index[bisect_left(masses,v-m*5e-6):bisect_left(masses,v+m*5e-6)]:
                    for j,a in enumerate(s):
                        if a!='F':continue
                        h=score(s,j,I,pk,z)
                        if len(h)<(4 if im>=0 else max(7,.35*(2*len(s)-2))):continue
                        results.append(dict(title=t,genome=db[s],seq=s,site=j+1,iso=iso,ppm=round((v-mass)*1e6/m,3),n=len(h),marker=int(im>=0),ions=','.join(h)))
    return results

def variant():
    # Test all single replacements of AFHTLTGQAATWR which can explain -CH2, not only T6S.
    original='AFHTLTGQAATWR'
    delta=I+43.005814
    variants={original}
    for i,a in enumerate(original):
        for b in aa:
            if abs(aa[a]-aa[b]-14.01565)<.001:
                variants.add(original[:i]+b+original[i+1:])
    print(sorted(variants))
    variants.update(('DVVGGGGNPVAWWER','QLIAQETGWQPVR'))
    rows=[]
    for file in sorted(pub.glob('*.MGF')):
        for title,rt,z,m,pk,y in parse(file):
            if len(pk)<9:continue
            for s in sorted(variants):
                d=I+14.01565 if s=='DVVGGGGNPVAWWER' else delta
                for label,shift in [('native',0),('I',I),('combined',d)]:
                    diff=m-mz(s)-shift
                    iso=round(diff/1.003355)
                    ppm=(diff-iso*1.003355)/m*1e6
                    if iso not in (0,1) or abs(ppm)>5:continue
                    j=s.rfind('W')
                    h=score(s,j,shift,pk,z)
                    im=match(pk,imm['W']-I+shift)
                    rows.append(dict(title=title,rt=round(rt,3),z=z,seq=s,form=label,n=len(h),iso=iso,
                                     ppm=round(ppm,3),ions=','.join(h),imm=pk[im] if im>=0 else '',
                                     pct=round(100*y[im]/max(y),2) if im>=0 else 0))
    save('variants.tsv',rows)
    frame=pd.DataFrame(rows)
    print(frame.groupby(['seq','form']).n.agg(['max','size','sum']))

if __name__=='__main__':
    files=sorted(pub.glob('GCA*.fna.gz'))
    with ProcessPoolExecutor(3) as pool:
        jobs=[pool.submit(broader,files[i::3]) for i in range(3)]
        variant()
        rows=[r for job in jobs for r in job.result()]
    save('sixframe.tsv',sorted(rows,key=lambda r:-r['n']))
