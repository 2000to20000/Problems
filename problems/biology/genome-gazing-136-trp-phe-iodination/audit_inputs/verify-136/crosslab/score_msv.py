
import base64, zlib
import numpy as np
from lxml import etree

PROT=1.007276466621; NEU=1.00335483507
H=1.00782503223; I=126.9044719; N=14.00307400443; O=15.99491461957
AA={'G':57.021463735,'T':101.047678485,'D':115.026943031,'W':186.079312953,'N':114.042927446,'V':99.068413915,'R':156.101111026}
SEQ='GTDWGDNGVWR'
BASE=sum(AA[a] for a in SEQ)+2*H+O
MOD_I=I-H; MOD_DEAM=O-N-H
STATES={'unmod':BASE,'unmod_deam':BASE+MOD_DEAM,'1I':BASE+MOD_I,'1I_deam':BASE+MOD_I+MOD_DEAM,'2I':BASE+2*MOD_I}

def theo(state):
  masses=[AA[a] for a in SEQ]
  if state in ('1I','1I_deam','2I'): masses[3]+=MOD_I
  if state=='2I': masses[9]+=MOD_I
  if state in ('unmod_deam','1I_deam'): masses[6]+=MOD_DEAM
  b=[]; cum=0.0
  for i in range(len(SEQ)-1):
    cum+=masses[i]; b.append((i+1,cum+PROT))
  y=[]; cum=2*H+O
  for i in range(len(SEQ)-1,0,-1):
    cum+=masses[i]; y.append((len(SEQ)-i,cum+PROT))
  return b,y
THEO={k:theo(k) for k in STATES}
TARGETS=[(k,z,(m+z*PROT)/z) for k,m in STATES.items() for z in (2,3)]

def decode(elem):
  mzs=ints=None
  for bda in elem.iter('{*}binaryDataArray'):
    is_mz=is_int=is64=isz=False; bt=None
    for ch in bda:
      t=ch.tag.split('}')[-1]
      if t=='cvParam':
        a=ch.attrib.get('accession')
        if a=='MS:1000514': is_mz=True
        elif a=='MS:1000515': is_int=True
        elif a=='MS:1000523': is64=True
        elif a=='MS:1000574': isz=True
      elif t=='binary': bt=ch.text
    if not bt: continue
    raw=base64.b64decode(bt)
    if isz: raw=zlib.decompress(raw)
    arr=np.frombuffer(raw,dtype=np.float64 if is64 else np.float32)
    if is_mz: mzs=arr
    elif is_int: ints=arr
  return mzs,ints

def score_ms2(mzs,ints,state):
  if mzs is None or len(mzs)==0: return 0,0,0.0
  b,y=THEO[state]; nb=ny=0
  for _,tmz in b:
    tol=tmz*20e-6
    idx=np.searchsorted(mzs,tmz-tol)
    if idx<len(mzs) and abs(mzs[idx]-tmz)<=tol: nb+=1
  for _,tmz in y:
    tol=tmz*20e-6
    idx=np.searchsorted(mzs,tmz-tol)
    if idx<len(mzs) and abs(mzs[idx]-tmz)<=tol: ny+=1
  imm=0.0; base=float(ints.max()) if len(ints) else 1.0
  tol=284.988*15e-6
  idx=np.searchsorted(mzs,284.988-tol)
  if idx<len(mzs) and abs(mzs[idx]-284.988)<=tol and base>0:
    imm=float(ints[idx])/base
  return nb,ny,imm

fn='/workspace/genome-gazing/verify-136/crosslab/msv98485/20211207_Sullivan_CBA_control_T300_R1_3ug_1D_RP180_QE1_s21.mzML'
ms1_traces={(k,z):[] for k,z,_ in TARGETS}
ms2_hits={k:[] for k in STATES}
n_ms1=n_ms2=0
# also track Cys CAM vs unmod precursors roughly via common peptide? skip - look for carbamidomethyl in file text later
with open(fn,'rb') as f:
  ctx=etree.iterparse(f,events=('end',),tag='{*}spectrum')
  for _,elem in ctx:
    lvl=None; rt=0.0
    for cv in elem.findall('{*}cvParam'):
      if cv.attrib.get('accession')=='MS:1000511': lvl=int(cv.attrib['value'])
    for cv in elem.findall('{*}scanList/{*}scan/{*}cvParam'):
      if cv.attrib.get('accession')=='MS:1000016':
        unit=cv.attrib.get('unitName','')
        rt=float(cv.attrib['value'])
        if unit=='second': rt/=60.0
    if lvl==1:
      n_ms1+=1
      mzs,ints=decode(elem)
      if mzs is not None and len(mzs):
        for k,z,tmz in TARGETS:
          tol=tmz*10e-6
          lo=np.searchsorted(mzs,tmz-tol); hi=np.searchsorted(mzs,tmz+tol)
          if hi>lo:
            pk=float(ints[lo:hi].max())
            tmz1=tmz+NEU/z
            lo1=np.searchsorted(mzs,tmz1-tmz1*10e-6); hi1=np.searchsorted(mzs,tmz1+tmz1*10e-6)
            pk1=float(ints[lo1:hi1].max()) if hi1>lo1 else 0.0
            ms1_traces[(k,z)].append((rt,pk,pk1))
    elif lvl==2:
      n_ms2+=1
      prec_mz=None; prec_z=None
      for si in elem.findall('{*}precursorList/{*}precursor/{*}selectedIonList/{*}selectedIon/{*}cvParam'):
        acc=si.attrib.get('accession')
        if acc=='MS:1000744': prec_mz=float(si.attrib['value'])
        elif acc=='MS:1000041': prec_z=int(float(si.attrib['value']))
      if prec_mz is not None:
        matched=[]
        for k,z,tmz in TARGETS:
          if prec_z is not None and prec_z!=z: continue
          for iso in (0,1):
            tmz_i=tmz+iso*NEU/z
            ppm=(prec_mz-tmz_i)/tmz_i*1e6
            if abs(ppm)<=10:
              matched.append((k,z,iso,ppm)); break
        if matched:
          mzs,ints=decode(elem)
          sid=elem.attrib.get('id','')
          for k,z,iso,ppm in matched:
            nb,ny,imm=score_ms2(mzs,ints,k)
            if nb+ny>=4:
              ms2_hits[k].append((sid,rt,z,iso,ppm,nb,ny,imm))
    elem.clear()
    while elem.getprevious() is not None:
      del elem.getparent()[0]

print('MS1 scans',n_ms1,'MS2 scans',n_ms2)
print('\n=== MS2 hits >=4 b/y ===')
for k in STATES:
  h=ms2_hits[k]
  print(k,len(h))
  for x in sorted(h,key=lambda t:-(t[5]+t[6]))[:5]:
    print('  RT=%.2f z=%d iso=%d err=%+.2f b=%d y=%d imm=%.1f%% %s'%(x[1],x[2],x[3],x[4],x[5],x[6],x[7]*100,x[0][:60]))

print('\n=== MS1 apex (with M+1) ===')
for k in STATES:
  tr=ms1_traces[(k,2)]
  tr_iso=[x for x in tr if x[2]>0]
  if tr_iso:
    best=max(tr_iso,key=lambda x:x[1])
    print('%s apex=%.1f @RT=%.2f n=%d'%(k,best[1],best[0],len(tr_iso)))
  else:
    # any signal
    if tr:
      best=max(tr,key=lambda x:x[1])
      print('%s NO M+1; max=%.1f @RT=%.2f n=%d'%(k,best[1],best[0],len(tr)))
    else:
      print('%s absent'%k)

# save
with open('/workspace/genome-gazing/verify-136/crosslab/msv98485/score_T300_R1.tsv','w') as o:
  o.write('state\tn_ms2_ge4\tms1_z2_apex\tms1_rt\n')
  for k in STATES:
    h=ms2_hits[k]
    tr=[x for x in ms1_traces[(k,2)] if x[2]>0]
    if tr:
      best=max(tr,key=lambda x:x[1]); o.write('%s\t%d\t%.1f\t%.2f\n'%(k,len(h),best[1],best[0]))
    else:
      o.write('%s\t%d\t0\t0\n'%(k,len(h)))
print('saved')
