
import gzip, base64, zlib, glob
import numpy as np
from lxml import etree
from multiprocessing import Pool

PROT=1.007276466621; NEU=1.00335483507
# Fixed: always extract same iso range -3..+5 for every target so columns align
ISO_LO, ISO_HI = -3, 5
TARGETS=[("1I_z2",694.72940,2),("1I_deam_z2",695.22141,2),("X1444_z3",482.46130,3)]
RTWIN=(55.0,70.0)

def decode(elem):
    mzs=ints=None
    for bda in elem.iter("{*}binaryDataArray"):
        is_mz=is_int=is64=isz=False; bt=None
        for ch in bda:
            t=ch.tag.split("}")[-1]
            if t=="cvParam":
                a=ch.attrib.get("accession")
                if a=="MS:1000514": is_mz=True
                elif a=="MS:1000515": is_int=True
                elif a=="MS:1000523": is64=True
                elif a=="MS:1000574": isz=True
            elif t=="binary": bt=ch.text
        if not bt: continue
        raw=base64.b64decode(bt)
        if isz: raw=zlib.decompress(raw)
        arr=np.frombuffer(raw,dtype=np.float64 if is64 else np.float32)
        if is_mz: mzs=arr
        elif is_int: ints=arr
    return mzs,ints

def pick(mzs,ints,target,ppm=12.0):
    tol=target*ppm*1e-6
    lo=np.searchsorted(mzs,target-tol); hi=np.searchsorted(mzs,target+tol)
    if hi<=lo: return 0.0,float('nan')
    j=lo+int(np.argmax(ints[lo:hi]))
    return float(ints[j]), float(mzs[j])

def work(fn):
    short=fn.split("_T240_")[1].split("_27Jan")[0]
    out=[]
    with gzip.open(fn,"rb") as f:
        ctx=etree.iterparse(f,events=("end",),tag="{*}spectrum")
        for _,elem in ctx:
            lvl=None; rt=0.0
            for cv in elem.findall("{*}cvParam"):
                if cv.attrib.get("accession")=="MS:1000511": lvl=int(cv.attrib["value"])
            if lvl==1:
                for cv in elem.findall("{*}scanList/{*}scan/{*}cvParam"):
                    if cv.attrib.get("accession")=="MS:1000016": rt=float(cv.attrib["value"])
                if RTWIN[0]<=rt<=RTWIN[1]:
                    mzs,ints=decode(elem)
                    if mzs is not None and len(mzs):
                        for name,m0,z in TARGETS:
                            row=[short,name,elem.attrib.get("id",""),"%.4f"%rt]
                            for k in range(ISO_LO,ISO_HI+1):
                                i,obs=pick(mzs,ints,m0+k*NEU/z)
                                row.append("%.1f"%i)
                                row.append("%.5f"%obs if obs==obs else "nan")
                            out.append("\t".join(row))
            elem.clear()
            while elem.getprevious() is not None: del elem.getparent()[0]
    return short,out

if __name__=="__main__":
    files=sorted(glob.glob("/workspace/genome-gazing/verify-136/data/*.mzML.gz"))
    with Pool(6) as p:
        res=p.map(work,files)
    hdr=["run","target","scan","rt"]
    for k in range(ISO_LO,ISO_HI+1):
        hdr += ["i%d"%k,"mz%d"%k]
    with open("/workspace/genome-gazing/verify-136/check3_ms1_envelopes.tsv","w") as o:
        o.write("\t".join(hdr)+"\n")
        for short,rows in res:
            for r in rows: o.write(r+"\n")
    print("done", sum(len(r[1]) for r in res))
