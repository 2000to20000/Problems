# Extract MS2 peak lists (all peaks) for the three recurring precursors and for every MS2 with m/z 284.988 +-15 ppm >= 5% base peak,
# across all 6 runs; plus MS1 isotope envelope from the preceding MS1 scan.
import gzip, base64, sys, csv, glob
import numpy as np
from lxml import etree
NS='{http://psi.hupo.org/ms/mzml}'
PROTON=1.00727646677
RUNS=['R1_C','R1_Inf','R2_C','R2_Inf','R3_C','R3_Inf']
TARG=[(1387.444,2),(1388.427,2),(1444.362,3)]
rows=[]; peaks=[]; env=[]
for run in RUNS:
    fn='../data/Biodiversity_C_Baltica_T240_%s_27Jan16_Arwen_15-07-13.mzML.gz'%run
    lastms1=None
    with gzip.open(fn,'rb') as fh:
        for _, el in etree.iterparse(fh, events=('end',), tag=NS+'spectrum'):
            sc=int(el.get('id').split('scan=')[-1])
            lvl=None; rt=None; pre={}
            for cp in el.iter(NS+'cvParam'):
                a=cp.get('accession')
                if a=='MS:1000511': lvl=cp.get('value')
                elif a=='MS:1000016': rt=float(cp.get('value'))
                elif a=='MS:1000744': pre['mz']=float(cp.get('value'))
                elif a=='MS:1000041': pre['z']=int(cp.get('value'))
            arrs={}
            for bda in el.iter(NS+'binaryDataArray'):
                accs=[c.get('accession') for c in bda.findall('{*}cvParam')]
                raw=base64.b64decode(''.join((bda.findtext('{*}binary') or '').split()))
                arrs['mz' if 'MS:1000514' in accs else 'int']=np.asarray(np.frombuffer(raw, dtype='<f8' if 'MS:1000523' in accs else '<f4'),float)
            mz,it=arrs['mz'],arrs['int']
            if lvl=='1':
                lastms1=(sc,rt,mz,it)
            else:
                z=pre.get('z'); pmz=pre.get('mz')
                if z and pmz:
                    M=pmz*z-z*PROTON
                    tgt=None
                    for tm,tz in TARG:
                        if z==tz and abs(M-tm)/tm*1e6<=15: tgt=tm
                        # isotope-offset selection: M+1
                        if z==tz and abs(M-1.003355-tm)/tm*1e6<=15: tgt=tm
                    base=it.max() if len(it) else 0
                    imm=0.0
                    if base>0:
                        sel=np.abs(mz-284.98834)/284.98834*1e6<=15
                        if sel.any(): imm=it[sel].max()/base*100
                    if tgt is not None or imm>=5.0:
                        kind='target' if tgt is not None else 'imm5'
                        rows.append(dict(run=run,scan=sc,rt=round(rt,3),premz=round(pmz,4),z=z,M=round(M,4),target=tgt or '',kind=kind,imm284_pct=round(imm,2),npeaks=len(mz),base=base))
                        for m,i in zip(mz,it):
                            if i/base>=0.01:
                                peaks.append((run,sc,round(float(m),4),float(i),round(float(i)/base*100,2)))
                        if lastms1 is not None:
                            s1,r1,m1,i1=lastms1
                            sel=np.where((m1>pmz-1.6)&(m1<pmz+2.6))[0]
                            for k in sel:
                                env.append((run,sc,s1,round(r1,3),round(float(m1[k]),4),float(i1[k]),round(float(m1[k]-pmz),4)))
            el.clear()
    print(run,'done',file=sys.stderr)
with open('target_scans.tsv','w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0].keys()),delimiter='\t'); w.writeheader(); w.writerows(rows)
with open('target_peaks.tsv','w',newline='') as f:
    w=csv.writer(f,delimiter='\t'); w.writerow(['run','scan','mz','intensity','pct_base']); w.writerows(peaks)
with open('target_ms1_envelope.tsv','w',newline='') as f:
    w=csv.writer(f,delimiter='\t'); w.writerow(['run','ms2scan','ms1scan','ms1rt','ms1mz','ms1int','dmz_from_precursor']); w.writerows(env)
print(len(rows),'scans', len(peaks),'peaks')
