# Usage: python3 inspect_imm.py RUN:SCAN[:SEQ] ...   prints top 30 peaks and precursor; optional b/y annotation for SEQ
import gzip, base64, sys
import numpy as np
from lxml import etree
NS='{http://psi.hupo.org/ms/mzml}'
PROTON=1.00727646677; H2O=18.01056468
AA={'G':57.02146372,'A':71.03711378,'S':87.03202840,'P':97.05276385,'V':99.06841391,'T':101.04767847,'C':103.00918478,'L':113.08406398,'I':113.08406398,'N':114.04292744,'D':115.02694302,'Q':128.05857751,'K':128.09496301,'E':129.04259309,'M':131.04048491,'H':137.05891186,'F':147.06841391,'R':156.10111102,'Y':163.06332853,'W':186.07931295}
def get(run, scans):
    fn='/workspace/genome-gazing/verify-136/data/Biodiversity_C_Baltica_T240_%s_27Jan16_Arwen_15-07-13.mzML.gz' % run
    out={}
    with gzip.open(fn,'rb') as fh:
        for _, el in etree.iterparse(fh, events=('end',), tag=NS+'spectrum'):
            sc=int(el.get('id').split('scan=')[-1])
            if sc in scans:
                pre={}; rt=None
                for cp in el.iter(NS+'cvParam'):
                    if cp.get('accession')=='MS:1000744': pre['mz']=float(cp.get('value'))
                    if cp.get('accession')=='MS:1000041': pre['z']=cp.get('value')
                    if cp.get('accession')=='MS:1000016': rt=float(cp.get('value'))
                arrs={}
                for bda in el.iter(NS+'binaryDataArray'):
                    accs=[c.get('accession') for c in bda.findall('{*}cvParam')]
                    raw=base64.b64decode(''.join((bda.findtext('{*}binary') or '').split()))
                    a=np.frombuffer(raw, dtype='<f8' if 'MS:1000523' in accs else '<f4')
                    arrs['mz' if 'MS:1000514' in accs else 'int']=a
                out[sc]=(pre, rt, np.asarray(arrs['mz'],float), np.asarray(arrs['int'],float))
            el.clear()
            if len(out)==len(scans): break
    return out
def ladder(seq):
    n=len(seq); L=[]; cum=0
    for k in range(1,n):
        cum+=AA[seq[k-1]]; L.append(('b%d'%k, cum+PROTON))
    cum=H2O
    for k in range(1,n):
        cum+=AA[seq[n-k]]; L.append(('y%d'%k, cum+PROTON))
    return L
jobs=[a.split(':') for a in sys.argv[1:]]
for run in sorted(set(j[0] for j in jobs)):
    data=get(run, set(int(j[1]) for j in jobs if j[0]==run))
    for j in jobs:
        if j[0]!=run: continue
        sc=int(j[1]); pre, rt, mz, it = data[sc]
        base=it.max(); o=np.argsort(-it)
        z=int(pre['z']); pm=(pre['mz']*z - z*PROTON)
        print('\n### %s scan %d RT %.2f min precursor m/z %.4f z=%d -> M %.4f, peaks %d' % (run, sc, rt, pre['mz'], z, pm, len(mz)))
        L=ladder(j[2]) if len(j)>2 else []
        for k in o[:30]:
            m=mz[k]; tags=[]
            for nm, tm in L:
                for zz in (1,2):
                    t=(tm+(zz-1)*PROTON)/zz
                    if abs(m-t)/t*1e6<=20: tags.append(nm+('' if zz==1 else '++'))
            if abs(m-284.98834)/284.98834*1e6<=15: tags.append('IW-imm')
            if abs(m-159.0917)/159.0917*1e6<=15: tags.append('W-imm')
            print('  %9.4f %6.1f%%  %s' % (m, it[k]/base*100, ' '.join(tags)))
        if L:
            tot=sum(1 for nm,tm in L if any(np.any(np.abs(mz-(tm+(zz-1)*PROTON)/zz)/tm*1e6<=20) for zz in (1,2)))
            print('  ladder matched', tot, 'of', len(L))
