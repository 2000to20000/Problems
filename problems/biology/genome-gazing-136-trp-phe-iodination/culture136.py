"""Independent, targeted re-search of PXD010000 original mzML; conventional proteome competitors."""
from ions136 import *
import numpy as np
import base64, gzip, re, hashlib
from Bio import SeqIO
from collections import Counter
from concurrent.futures import ProcessPoolExecutor

def candidates():
    records=set()
    for r in SeqIO.parse(next((base/'identify284').glob('GCF*2_ASM*.faa')),'fasta'):
        seq=str(r.seq)
        cuts=[0]+[m.end() for m in re.finditer('[RK](?!P)',seq)]
        for i,left in enumerate(cuts):
            for right in cuts[i+1:i+3]:
                s=seq[left:right]
                if not 7<=len(s)<=32 or not all(x in aa for x in s):continue
                mass=mz(s)
                records.add((mass,s,'native',-1,0))
                if 'C' in s:records.add((mz(s,CAM),s,'CAM',-1,0))
                for j,a in enumerate(s):
                    if a in 'WF':records.add((mass+I,s,'I',j,I))
                    if a=='M':records.add((mass+15.994915,s,'ox',j,15.994915))
    for label,d in [('deam',deam),('I_deam',I+deam),('di',2*I),('Br',77.910513),('Cl',33.961028),('I_CH2',I+14.01565),('I_HNCO',I+43.005814)]:
        for j in [3,9] if label not in ('deam','di') else [3]:
            records.add((mz(sus)+d,sus,label,j,d))
    return sorted(records)

def theoretical(s,label,j,d):
    if label=='deam':return ions(s,6,deam)
    if label=='I_deam':return ions(s,j,I,extra=(6,deam))
    if label=='di':return ions(s,3,I,extra=(9,I))
    return ions(s,j,d,CAM if label=='CAM' else 0)

def spectra(f):
    with gzip.open(f) as h:
        remainder=b''
        while buf:=h.read(2**20):
            parts=(remainder+buf).split(b'</spectrum>')
            remainder=parts.pop()
            for s in parts:
                yield s.split(b'<spectrum ')[-1]

def value(s,key,default=None):
    tag=b'name="'+key+b'" value="'
    pos=s.find(tag)
    if pos<0:return default
    a=pos+len(tag)
    return float(s[a:s.index(b'"',a)])

def arrays(sp):
    arrays=[]
    for part in sp.split(b'<binaryDataArray ')[1:]:
        assert b'MS:1000576' in part
        dtype='<f4' if b'MS:1000521' in part else '<f8'
        raw=part.split(b'<binary>')[-1].split(b'</binary>')[0] if b'<binary>' in part else b''
        arrays.append(np.frombuffer(base64.b64decode(raw),dtype=dtype))
    return arrays[:2]

def analyze(file):
    run=file.name.split('_T240_')[1].split('_27')[0]
    with file.open('rb') as f:sha=hashlib.file_digest(f,'sha256').hexdigest()
    assert re.search(sha+r'\s+'+run+r' mzML.gz',(base/'report.md').read_text(encoding='utf8'))
    index=candidates()
    mass=[a[0] for a in index]
    rows=[]; trace=[]; ct=Counter(); coisolated=[]; early=[]; decoys=[]
    targets=[(label,(mz(sus)+d)/z+H,z,theoretical(sus,label,j,d))
             for label,d,j in [('native',0,-1),('deam',deam,6),('I',I,3),('I_deam',I+deam,3)] for z in (2,3)]
    for sp in spectra(file):
        scan=int(sp.split(b'scan=',1)[1].split(b'"')[0])
        rt=round(value(sp,b'scan start time'),4)
        if value(sp,b'ms level')==1:
            pk,y=arrays(sp)
            if 25<=rt<=29:
                def nearby(x):
                    a,b=np.searchsorted(pk,[x-.010,x+.010])
                    return float(np.max(y[a:b],initial=0))
                early.append(dict(run=run,scan=scan,rt=rt,parent=nearby(631.2884),
                                  next_peak=nearby(631.786),third_peak=nearby(632.287)))
            for label,d in [('native',0),('I',I),('deam',deam),('I_deam',I+deam),('di',2*I)]:
                x=(mz(sus)+d)/2+H
                j=match(pk,x,10)
                if j<0:continue
                k=match(pk,x+1.003355/2,10)
                if k>=0:
                    trace.append(dict(run=run,scan=scan,rt=rt,state=label,mz=pk[j],intensity=y[j],m1=y[k]))
            continue
        ct['ms2']+=1
        prec=value(sp,b'selected ion m/z')
        center=value(sp,b'isolation window target m/z',prec)
        if center and any(abs(center-x)<1.1 for _,x,_,_ in targets):
            lower=center-value(sp,b'isolation window lower offset',1)
            upper=center+value(sp,b'isolation window upper offset',1)
            p,y=arrays(sp)
            for label,x,charge,theory in targets:
                if not lower<=x<=upper:continue
                h=hits(p.tolist(),theory)
                k=match(p.tolist(),imm['W'])
                coisolated.append(dict(run=run,scan=scan,rt=rt,state=label,charge=charge,
                                      center=center,n=len(h),ions=','.join(h),
                                      marker_pct=round(100*float(y[k])/max(y),2) if k>=0 else 0))
        z=int(value(sp,b'charge state',0))
        if not prec or z not in (2,3,4):continue
        m=(prec-H)*z
        opts=[]
        for iso in (0,1):
            x=m-iso*1.003355
            for a,s,label,j,d in index[bisect_left(mass,x-x*1e-5):bisect_left(mass,x+x*1e-5)]:
                opts.append((a,s,label,j,d,iso,round((x-a)*1e6/a,3)))
        if not opts:continue
        p,y=arrays(sp)
        pk=p.tolist()
        if not pk:continue
        scores=[]
        for a,s,label,j,d,iso,ppm in opts:
            h=hits(pk,theoretical(s,label,j,d))
            scores.append((len(h),s,label,j,iso,ppm,h))
            if label in ('CAM','I') or (label=='native' and 'C' in s):
                rev=s[-2::-1]+s[-1]
                j2=len(s)-2-j if j>=0 else -1
                dec=hits(pk,theoretical(rev,label,j2,d))
                if len(dec)>=max(7,.4*(2*len(s)-2)):
                    decoys.append(dict(run=run,scan=scan,state=label,n=len(dec),seq=rev))
        best=max(n for n,*_ in scores)
        for n,s,label,j,iso,ppm,h in scores:
            top=n==best and n>=7 and n>=.4*(2*len(s)-2)
            if not top and s!=sus:continue
            im=match(pk,imm[s[j]] if s[j] in imm and j>=0 else imm['W'])
            rows.append(dict(run=run,scan=scan,rt=rt,z=z,prec=round(prec,6),seq=s,state=label,site=j+1,
                             isotope=iso,ppm=ppm,n=n,best=best,pass_filter=int(top),
                             ions=','.join(h),marker_pct=round(100*float(y[im])/float(max(y)),2) if im>=0 else 0))
    save(run+'_ms2.tsv',rows)
    save(run+'_trace.tsv',trace)
    save(run+'_windows.tsv',coisolated)
    save(run+'_early.tsv',early)
    save(run+'_decoys.tsv',decoys)
    print(run,ct,len(rows),flush=True)
    return dict(run=run,sha256=sha,ms2=ct['ms2'])

if __name__=='__main__':
    files=sorted(pub.glob('Biodiv*.mzML.gz'))
    assert len(files)==6 or '--partial' in sys.argv
    with ProcessPoolExecutor(3) as pool:save('culture_counts.tsv',pool.map(analyze,files))
