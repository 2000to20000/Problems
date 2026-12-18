"""Mass conventions and independent, singly charged fragment-ion scoring."""
import sys, csv
from itertools import accumulate
from pathlib import Path
from bisect import bisect_left
sys.path.insert(0,'.analysis_deps')

pub=Path('public136')
out=Path('results136')
out.mkdir(exist_ok=True)
base=Path('audit_inputs/verify-136')
aa=dict(zip("ARNDCEQGHILKMFPSTWYV",[
    71.037114,156.101111,114.042927,115.026943,103.009185,129.042593,
    128.058578,57.021464,137.058912,113.084064,113.084064,128.094963,
    131.040485,147.068414,97.052764,87.032028,101.047679,186.079313,
    163.063329,99.068414]))
H=1.007276467
water=18.010564684
I=126.9044719-1.007825032
CAM=57.021464
deam=.984015583
imm={k:aa[k]-27.99491462+H+I for k in 'WFYH'}
sus='GTDWGDNGVWR'

def save(name,rows):
    rows=list(rows)
    with (out/name).open('w',newline='') as f:
        if rows:
            w=csv.DictWriter(f,rows[0],delimiter='\t')
            w.writeheader()
            w.writerows(rows)

def mz(seq,cam=0):
    return water+sum(map(aa.get,seq))+cam*seq.count('C')

def match(peaks,x,tol=15):
    lo=bisect_left(peaks,x*(1-tol*1e-6))
    return lo if lo<len(peaks) and peaks[lo]<=x*(1+tol*1e-6) else -1

def ions(seq,j=-1,delta=I,cam=0,extra=None):
    m=[aa[x]+(cam if x=='C' else 0)+(delta if i==j else 0) for i,x in enumerate(seq)]
    if extra:
        k,d=extra
        m[k]+=d
    a=list(accumulate(m))
    return {**{'b'+str(i+1):x+H for i,x in enumerate(a[:-1])},
            **{'y'+str(len(seq)-1-i):a[-1]+water+H-x for i,x in enumerate(a[:-1])}}

def hits(peaks,theory,tol=15):
    return {k:i for k,v in theory.items() if (i:=match(peaks,v,tol))>=0}

def localize(seq,peaks,j,cam=0,extra=None,delta=I):
    allhits=[hits(peaks,ions(seq,k,delta,cam,extra)) for k in range(len(seq))]
    top=allhits[j]
    rival=max((k for k in range(len(seq)) if k!=j),key=lambda k:len(allhits[k]))
    def separate(k):
        return ','.join(label for label,idx in top.items() if idx not in allhits[k].values())
    return dict(n=len(top),ions=','.join(top),rival=seq[rival]+str(rival+1),
                margin=len(top)-len(allhits[rival]),distinguish=separate(rival),
                vs_same=';'.join(seq[k]+str(k+1)+':'+separate(k) for k in range(len(seq)) if seq[k]==seq[j] and k!=j))
