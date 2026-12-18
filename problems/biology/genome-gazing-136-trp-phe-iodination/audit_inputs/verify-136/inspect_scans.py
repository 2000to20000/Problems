import gzip, base64, sys
import numpy as np
from lxml import etree
NS='{http://psi.hupo.org/ms/mzml}'
PROTON=1.00727646677; H2O=18.01056468; I1=125.89664
AA={'G':57.02146372,'A':71.03711378,'S':87.03202840,'P':97.05276385,'V':99.06841391,'T':101.04767847,'C':103.00918478,'L':113.08406398,'I':113.08406398,'N':114.04292744,'D':115.02694302,'Q':128.05857751,'K':128.09496301,'E':129.04259309,'M':131.04048491,'H':137.05891186,'F':147.06841391,'R':156.10111102,'Y':163.06332853,'W':186.07931295}
D='/workspace/genome-gazing/verify-136/data/Biodiversity_C_Baltica_T240_'
def get(run, scans):
    fn=D+run+'_27Jan16_Arwen_15-07-13.mzML.gz'; out={}
    with gzip.open(fn,'rb') as fh:
        for _, el in etree.iterparse(fh, events=('end',), tag=NS+'spectrum'):
            sc=int(el.get('id').split('scan=')[-1])
            if sc in scans:
                pre={}
                for cp in el.iter(NS+'cvParam'):
                    if cp.get('accession')=='MS:1000744': pre['mz']=float(cp.get('value'))
                    if cp.get('accession')=='MS:1000041': pre['z']=cp.get('value')
                arrs={}
                for bda in el.iter(NS+'binaryDataArray'):
                    accs=[c.get('accession') for c in bda.findall('{*}cvParam')]
                    raw=base64.b64decode(''.join((bda.findtext('{*}binary') or '').split()))
                    a=np.frombuffer(raw, dtype='<f8' if 'MS:1000523' in accs else '<f4')
                    arrs['mz' if 'MS:1000514' in accs else 'int']=a
                out[sc]=(pre, arrs['mz'], arrs['int'])
            el.clear()
            if len(out)==len(scans): break
    return out
def ladder(seq, shift_sites):
    res=[AA[a]+shift_sites.get(i,0) for i,a in enumerate(seq)]; n=len(seq); L=[]
    cum=0
    for k in range(1,n):
        cum+=res[k-1]; L.append(('b%d'%k, cum+PROTON))
    cum=H2O
    for k in range(1,n):
        cum+=res[n-k]; L.append(('y%d'%k, cum+PROTON))
    return L
def annotate(run, sc, seq, shift_sites, label):
    pre, mz, it = DATA[(run,sc)]
    base=it.max(); o=np.argsort(-it)
    print('\n### %s %s scan %d precursor m/z %.4f z=%s | %s %s | peaks %d' % (run, label, sc, pre['mz'], pre['z'], seq, shift_sites, len(mz)))
    L=ladder(seq, shift_sites)
    rows=[]
    assigned=0
    for j in o[:25]:
        m=mz[j]; tags=[]
        for nm, tm in L:
            for z in (1,2):
                t=(tm+(z-1)*PROTON)/z
                if abs(m-t)/t*1e6 <= 20: tags.append('%s%s(%+.1fppm)'%(nm,'' if z==1 else '++',(m-t)/t*1e6))
        if m < 300:
            for nm, tm in (('Trpimm',159.0917),('ITrpimm',284.9883),('Tyrimm',136.0757),('Pheimm',120.0808)):
                if abs(m-tm)/tm*1e6 <= 20: tags.append(nm)
        rows.append('  %9.4f %6.1f%%  %s' % (m, it[j]/base*100, ' '.join(tags)))
    print('\n'.join(rows))
    tot=0
    for nm, tm in L:
        for z in (1,2):
            t=(tm+(z-1)*PROTON)/z
            if np.any(np.abs(mz-t)/t*1e6 <= 20): tot+=1; break
    print('  ladder ions matched (1+ or 2+):', tot, 'of', len(L))

jobs = [
 ('R1_C', 33717, 'LELSFEGIRWYDIAR', {9: I1}, 'candidate +I'),
 ('R1_C', 29375, 'LELSFEGIRWYDIAR', {}, 'unmodified'),
 ('R1_C', 29257, 'LELSFEGIRWYDIAR', {}, 'unmodified'),
]
DATA={}
for run in ('R1_C','R1_Inf'):
    scs=set(j[1] for j in jobs if j[0]==run)
    if scs:
        for sc, v in get(run, scs).items(): DATA[(run,sc)]=v
for j in jobs: annotate(*j)
