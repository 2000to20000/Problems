"""Retrieve public mzML up to a specified retention time; preserve numeric peak data."""
import base64, gzip, json, re, sys, zlib
import numpy as np
from lxml import etree as et
import requests
from fetch163 import cache, saved

names = {
    'ec38':'BBM_428_P110_31_MIA_009_30', 'ec14':'BBM_429_P110_31_MIA_009',
    'ec80':'BBM_428_P110_31_MIA_009_10', 'ferg38':'BBM_445_P110_31_MIA_073_30',
    'se38':'BBM_445_P110_31_MIA_042_30', 'kp38':'BBM_440_P110_31_MIA_004_30',
    'ferg14':'BBM_441_P110_31_MIA_037', 'se14':'BBM_446_P110_31_MIA_042',
    'kp14':'BBM_441_P110_31_MIA_004',
    **{str(i):f'BBM_749_P110_38_MIA_{i:03d}' for i in range(1,97)}
}

def readspec(el):
    p = {c.get('accession')[3:]: c.get('value') for c in el.iter('{*}cvParam')}
    sn = int(re.search(r'scan=(\d+)',el.get('id'))[1])
    arr = {}
    for a in el.iter('{*}binaryDataArray'):
        types = {c.get('accession')[3:] for c in a.iter('{*}cvParam')}
        b = base64.b64decode(a.find('{*}binary').text or '')
        if '1000574' in types:
            b = zlib.decompress(b)
        arr['x' if '1000514' in types else 'y'] = np.frombuffer(b,dtype='<f8' if '1000523' in types else '<f4').tolist()
    return [sn,float(p['1000016']),int(p['1000511']),float(p.get('1000744',0)),int(p.get('1000041',0)),arr['x'],arr['y']]

def get(key):
    meta = next(a for a in saved('files_096603.json') if a['name']==names[key]+'.mzML')
    url = 'https://massive.ucsd.edu/ProteoSAFe/DownloadResultFile?file='+meta['file_descriptor']+'&forceDownload=true'
    stop = 99 if key=='ec80' else 3
    path = cache/(key+'.jsonl.gz')
    if path.exists():
        return
    with requests.get(url,stream=True,timeout=60) as r:
        print(key,r.status_code,flush=True)
        r.raise_for_status()
        with gzip.open(path.with_suffix('.tmp'),'wt',compresslevel=1) as out:
            for _,el in et.iterparse(r.raw,events=('end',),tag='{*}spectrum'):
                row = readspec(el)
                if row[1] > stop:
                    break
                print(json.dumps(row,separators=(',',':')),file=out)
                el.clear()
                while el.getprevious() is not None:
                    del el.getparent()[0]
        print(row[:3],flush=True)
        if stop==99:
            assert r.raw.tell()==meta['size']
        path.with_suffix('.tmp').replace(path)

def load(key):
    with gzip.open(cache/(key+'.jsonl.gz'),'rt') as f:
        for line in f:
            yield json.loads(line)

if __name__=='__main__':
    for key in sys.argv[1:]:
        get(key)
