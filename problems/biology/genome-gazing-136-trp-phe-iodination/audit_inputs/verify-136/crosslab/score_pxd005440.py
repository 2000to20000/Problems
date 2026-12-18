
import re, math, sys
from collections import defaultdict

# masses
H=1.00782503223; PROT=1.007276466621; NEU=1.00335483507
I=126.9044719; N=14.00307400443; O=15.99491461957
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
  b=[]; cum=0
  for i in range(len(SEQ)-1):
    cum+=masses[i]; b.append((i+1,cum+PROT))
  y=[]; cum=2*H+O
  for i in range(len(SEQ)-1,0,-1):
    cum+=masses[i]; y.append((len(SEQ)-i,cum+PROT))
  return b,y
THEO={k:theo(k) for k in STATES}
TARGETS=[(k,z,(m+z*PROT)/z) for k,m in STATES.items() for z in (2,3)]

# Also Cys CAM vs unmod diagnostic peptides - count precursors matching common Cys
# We'll just report precursor matches with b/y score for SusD peptide

def score(mzs,ints,state,tol_ppm=20):
  b,y=THEO[state]
  nb=ny=0
  for _,tmz in b:
    tol=tmz*tol_ppm*1e-6
    # linear search since mgf peaks unsorted sometimes
    if any(abs(mz-tmz)<=tol for mz in mzs): nb+=1
  for _,tmz in y:
    tol=tmz*tol_ppm*1e-6
    if any(abs(mz-tmz)<=tol for mz in mzs): ny+=1
  imm=0.0
  base=max(ints) if ints else 1.0
  for mz,inten in zip(mzs,ints):
    if abs(mz-284.988)<=284.988*15e-6:
      imm=max(imm,inten/base)
  return nb,ny,imm

def parse_mgf(path):
  title=None; pepmass=None; charge=None; rt=None; peaks=[]
  with open(path,errors='ignore') as f:
    for line in f:
      line=line.strip()
      if line=='BEGIN IONS':
        title=None; pepmass=None; charge=None; rt=None; peaks=[]
      elif line.startswith('TITLE='): title=line[6:]
      elif line.startswith('PEPMASS='):
        pepmass=float(line.split('=')[1].split()[0])
      elif line.startswith('CHARGE='):
        c=line.split('=')[1].replace('+','').replace('-','')
        charge=int(c.split()[0]) if c else None
      elif line.startswith('RTINSECONDS='):
        rt=float(line.split('=')[1])/60.0
      elif line=='END IONS':
        yield title,pepmass,charge,rt,peaks
      elif line and line[0].isdigit():
        parts=line.split()
        if len(parts)>=2:
          peaks.append((float(parts[0]),float(parts[1])))

def analyze(path, out_prefix):
  hits=defaultdict(list)
  nspec=0
  for title,pmz,z,rt,peaks in parse_mgf(path):
    nspec+=1
    if pmz is None: continue
    mzs=[p[0] for p in peaks]; ints=[p[1] for p in peaks]
    for k,tz,tmz in TARGETS:
      if z is not None and z!=tz: continue
      for iso in (0,1):
        tmz_i=tmz+iso*NEU/tz
        ppm=(pmz-tmz_i)/tmz_i*1e6
        if abs(ppm)<=12:
          nb,ny,imm=score(mzs,ints,k)
          if nb+ny>=4:
            hits[k].append((title,rt,tz,iso,ppm,nb,ny,imm,pmz))
          break
  print('===',path.split('/')[-1],'nspec',nspec,'===')
  for k in STATES:
    h=hits[k]
    print('  %s: %d hits >=4 b/y'%(k,len(h)))
    for x in sorted(h,key=lambda t:-(t[5]+t[6]))[:5]:
      print('    RT=%.2f z=%d iso=%d err=%+.2fppm b=%d y=%d imm=%.1f%% mz=%.4f'%(x[1] or -1,x[2],x[3],x[4],x[5],x[6],x[7]*100,x[8]))
  with open(out_prefix+'_hits.tsv','w') as o:
    o.write('state\ttitle\trt\tz\tiso\tppm\tb\ty\timm\tpepmass\n')
    for k,h in hits.items():
      for x in h:
        o.write('%s\t%s\t%s\t%d\t%d\t%.2f\t%d\t%d\t%.4f\t%.4f\n'%(k,x[0],x[1],x[2],x[3],x[4],x[5],x[6],x[7],x[8]))
  return hits

for fn in [
 'CBT_MS_HV_H18_38_1_T240_C1_27AUG15_15-07-17.mgf',
 'CBT_MS_HV_H18_38_1_T240_C2_28AUG15_15-07-17.mgf',
 'CBT_MS_HV_H18_38_1_T240_I1_28AUG15_15-07-17.mgf',
]:
  path='/workspace/genome-gazing/verify-136/crosslab/pxd005440/'+fn
  analyze(path, '/workspace/genome-gazing/verify-136/crosslab/pxd005440/'+fn.replace('.mgf',''))
