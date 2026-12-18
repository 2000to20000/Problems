
# Score the specific mgf spectra whose precursors matched 1I / unmod
import glob, re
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
    cum+=masses[i]; b.append(cum+PROT)
  y=[]; cum=2*H+O
  for i in range(len(SEQ)-1,0,-1):
    cum+=masses[i]; y.append(cum+PROT)
  return b,y
THEO={k:theo(k) for k in STATES}
TARGETS=[(k,z,(m+z*PROT)/z) for k,m in STATES.items() for z in (2,3)]

def score(mzs,ints,state):
  b,y=THEO[state]; nb=ny=0; matched=[]
  for i,tmz in enumerate(b):
    if any(abs(mz-tmz)<=tmz*20e-6 for mz in mzs): nb+=1; matched.append('b%d'%(i+1))
  for i,tmz in enumerate(y):
    if any(abs(mz-tmz)<=tmz*20e-6 for mz in mzs): ny+=1; matched.append('y%d'%(i+1))
  imm=0; base=max(ints) if ints else 1
  for mz,inten in zip(mzs,ints):
    if abs(mz-284.988)<=284.988*15e-6: imm=max(imm,inten/base)
    if abs(mz-159.092)<=159.092*20e-6: pass
  return nb,ny,imm,matched

def parse_all(path):
  title=None; pepmass=None; charge=None; peaks=[]
  with open(path,errors='ignore') as f:
    for line in f:
      line=line.strip()
      if line.startswith('TITLE='): title=line[6:]
      elif line.startswith('PEPMASS='): pepmass=float(line.split('=')[1].split()[0])
      elif line.startswith('CHARGE='):
        c=line.split('=')[1].replace('+','').replace('-',''); charge=int(c.split()[0]) if c else None
      elif line=='BEGIN IONS':
        title=None; pepmass=None; charge=None; peaks=[]
      elif line=='END IONS':
        yield title,pepmass,charge,peaks
      elif line and line[0].isdigit():
        p=line.split(); peaks.append((float(p[0]),float(p[1])))

for path in sorted(glob.glob('/workspace/genome-gazing/verify-136/crosslab/pxd005440/*.mgf')):
  print('===',path.split('/')[-1],'===')
  for title,pmz,z,peaks in parse_all(path):
    if pmz is None: continue
    mzs=[p[0] for p in peaks]; ints=[p[1] for p in peaks]
    for k,tz,tmz in TARGETS:
      if z is not None and z!=tz: continue
      for iso in (0,1):
        tmz_i=tmz+iso*NEU/tz
        ppm=(pmz-tmz_i)/tmz_i*1e6
        if abs(ppm)<=10:
          nb,ny,imm,matched=score(mzs,ints,k)
          print('  %s z=%d iso=%d err=%+.2fppm b=%d y=%d imm=%.1f%% ions=%s title=%s'%(k,tz,iso,ppm,nb,ny,imm*100,','.join(matched), (title or '')[-40:]))
          break
