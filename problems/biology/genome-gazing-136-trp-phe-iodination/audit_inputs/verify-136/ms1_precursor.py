# Usage: python3 ms1_precursor.py RUN MS2SCAN M/Z Z
# Finds the MS1 scan preceding the MS2 scan and lists MS1 peaks near M/Z (isotope envelope), plus the MS1 peaks near co-isolated m/z.
import gzip, base64, sys
import numpy as np
from lxml import etree
NS='{http://psi.hupo.org/ms/mzml}'
run, ms2, mz0, z = sys.argv[1], int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4])
fn='data/Biodiversity_C_Baltica_T240_%s_27Jan16_Arwen_15-07-13.mzML.gz' % run
last=None
with gzip.open(fn,'rb') as fh:
    for _, el in etree.iterparse(fh, events=('end',), tag=NS+'spectrum'):
        sc=int(el.get('id').split('scan=')[-1])
        lvl=[cp.get('value') for cp in el.iter(NS+'cvParam') if cp.get('accession')=='MS:1000511'][0]
        if lvl=='1':
            arrs={}; rt=None
            for cp in el.iter(NS+'cvParam'):
                if cp.get('accession')=='MS:1000016': rt=float(cp.get('value'))
            for bda in el.iter(NS+'binaryDataArray'):
                accs=[c.get('accession') for c in bda.findall('{*}cvParam')]
                raw=base64.b64decode(''.join((bda.findtext('{*}binary') or '').split()))
                arrs['mz' if 'MS:1000514' in accs else 'int']=np.asarray(np.frombuffer(raw, dtype='<f8' if 'MS:1000523' in accs else '<f4'),float)
            last=(sc, rt, arrs['mz'], arrs['int'])
        if sc==ms2:
            break
        el.clear()
sc, rt, mz, it = last
print('%s MS2 %d: preceding MS1 scan %d RT %.2f' % (run, ms2, sc, rt))
sel=np.where((mz>mz0-2.5)&(mz<mz0+3.5))[0]
for k in sel: print('  %10.4f %12.0f  dmz from target %+.4f' % (mz[k], it[k], mz[k]-mz0))
