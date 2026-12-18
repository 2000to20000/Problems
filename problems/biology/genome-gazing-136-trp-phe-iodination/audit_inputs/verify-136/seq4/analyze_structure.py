import math
from collections import defaultdict
atoms=[]
with open("A0A1G7GZQ1_v6.pdb") as f:
  for line in f:
    if line.startswith("ATOM"):
      name=line[12:16].strip()
      resname=line[17:20].strip()
      resseq=int(line[22:26])
      x,y,z=float(line[30:38]),float(line[38:46]),float(line[46:54])
      b=float(line[60:66])
      atoms.append((resseq,name,x,y,z,b,resname))
ca={r:(x,y,z,b) for r,n,x,y,z,b,rn in atoms if n=="CA"}
def sidechain(res):
  return [(n,x,y,z,b) for r,n,x,y,z,b,rn in atoms if r==res and n not in ("N","CA","C","O") and not n.startswith("H")]
print("n residues with CA",len(ca),"max res",max(ca))
for w in (91,97):
  print("W%d CA pLDDT=%.1f coords=%s"%(w,ca[w][3],tuple(round(v,3) for v in ca[w][:3])))
  sc=sidechain(w)
  print("  sidechain atoms",len(sc),"mean pLDDT",sum(a[4] for a in sc)/len(sc))
def neighbor_count(res, cutoff=4.5):
  sc=sidechain(res)
  sc_pts=[(x,y,z) for n,x,y,z,b in sc]
  nearby=set()
  for r,n,x,y,z,b,rn in atoms:
    if r==res: continue
    if n.startswith("H"): continue
    for sx,sy,sz in sc_pts:
      if (x-sx)**2+(y-sy)**2+(z-sz)**2 <= cutoff**2:
        nearby.add(r); break
  return len(nearby), sorted(nearby)[:25]
for w in (91,97):
  n,nb=neighbor_count(w)
  print("W%d neighbors within 4.5A of sidechain: %d  e.g. %s"%(w,n,nb))
def dist(a,b):
  return math.sqrt(sum((a[i]-b[i])**2 for i in range(3)))
print("CA-CA W91-W97: %.2f A"%dist(ca[91],ca[97]))

def parse_pdb(path, chain=None):
  out=[]
  with open(path) as f:
    for line in f:
      if line.startswith("ATOM") or line.startswith("HETATM"):
        ch=line[21]
        if chain and ch!=chain: continue
        name=line[12:16].strip(); resname=line[17:20].strip()
        resseq=int(line[22:26])
        x,y,z=float(line[30:38]),float(line[38:46]),float(line[46:54])
        out.append((ch,resseq,name,resname,x,y,z,line.startswith("HETATM")))
  return out

a3=parse_pdb("3CK8.pdb")
print("\n3CK8 n atoms",len(a3))
hets=[a for a in a3 if a[7]]
lig=[a for a in hets if a[3] not in ("HOH",)]
print("non-water HETATM types",sorted(set(a[3] for a in lig)))
trps=sorted(set((a[0],a[1]) for a in a3 if a[3]=="TRP" and a[2]=="CA"))
print("3CK8 TRP CA:",trps)
lig_pts=[(a[4],a[5],a[6],a[3],a[1],a[0]) for a in lig]
for ch,r in trps:
  sc=[a for a in a3 if a[0]==ch and a[1]==r and a[3]=="TRP" and a[2] not in ("N","CA","C","O")]
  mind=1e9; closest=None
  for a in sc:
    for lx,ly,lz,ln,lr,lc in lig_pts:
      d=math.sqrt((a[4]-lx)**2+(a[5]-ly)**2+(a[6]-lz)**2)
      if d<mind: mind=d; closest=(ln,lr,lc,a[2])
  print("  TRP %s%d min dist to ligand: %.2f A via %s"%(ch,r,mind,closest))

aE=parse_pdb("3EJN.pdb")
print("\n3EJN HET types",sorted(set(a[3] for a in aE if a[7] and a[3]!="HOH")))
trpsE=sorted(set((a[0],a[1]) for a in aE if a[3]=="TRP" and a[2]=="CA"))
print("3EJN TRP",trpsE)
ligE=[a for a in aE if a[7] and a[3] not in ("HOH",)]
for ch,r in trpsE:
  sc=[a for a in aE if a[0]==ch and a[1]==r and a[3]=="TRP" and a[2] not in ("N","CA","C","O")]
  mind=1e9; closest=None
  for a in sc:
    for b in ligE:
      d=math.sqrt((a[4]-b[4])**2+(a[5]-b[5])**2+(a[6]-b[6])**2)
      if d<mind: mind=d; closest=(b[3],b[1],b[0],a[2])
  print("  TRP %s%d min dist to ligand: %.2f A via %s"%(ch,r,mind,closest))

def seq_from_ca(atoms, chain):
  seen=[]; seq=[]
  aa={"ALA":"A","ARG":"R","ASN":"N","ASP":"D","CYS":"C","GLU":"E","GLN":"Q","GLY":"G","HIS":"H","ILE":"I","LEU":"L","LYS":"K","MET":"M","PHE":"F","PRO":"P","SER":"S","THR":"T","TRP":"W","TYR":"Y","VAL":"V"}
  for a in atoms:
    if a[0]==chain and a[2]=="CA" and not a[7]:
      if not seen or seen[-1]!=a[1]:
        seen.append(a[1]); seq.append(aa.get(a[3],"X"))
  return "".join(seq), seen

seq3, idx3 = seq_from_ca(a3,"A")
print("\n3CK8 chain A length",len(seq3))
q=open("WP_029444996.fa").read().split("\n",1)[1].replace("\n","")

def nw(a,b,match=2,mismatch=-1,gap=-2):
  n,m=len(a),len(b)
  dp=[[0]*(m+1) for _ in range(n+1)]
  ptr=[[0]*(m+1) for _ in range(n+1)]
  for i in range(1,n+1):
    dp[i][0]=i*gap; ptr[i][0]=1
  for j in range(1,m+1):
    dp[0][j]=j*gap; ptr[0][j]=2
  for i in range(1,n+1):
    ai=a[i-1]
    dpi=dp[i]; dpim=dp[i-1]; ptri=ptr[i]
    for j in range(1,m+1):
      s=match if ai==b[j-1] else mismatch
      opts=(dpim[j-1]+s, dpim[j]+gap, dpi[j-1]+gap)
      best=opts[0]; p=0
      if opts[1]>best: best=opts[1]; p=1
      if opts[2]>best: best=opts[2]; p=2
      dpi[j]=best; ptri[j]=p
  i,j=n,m; map_ab={}
  while i>0 or j>0:
    p=ptr[i][j]
    if p==0: map_ab[i-1]=j-1; i-=1; j-=1
    elif p==1: i-=1
    else: j-=1
  return map_ab

qsub=q[39:350]; qoff=39
mapab=nw(qsub, seq3)
for wq in (91,97):
  li=wq-1-qoff
  if li in mapab:
    j=mapab[li]
    r3=idx3[j]
    print("AF W%d maps to 3CK8 A residue %d (%s)"%(wq,r3,seq3[j]))
    sc=[a for a in a3 if a[0]=="A" and a[1]==r3 and a[2] not in ("N","CA","C","O") and not a[7]]
    mind=1e9
    for a in sc:
      for b in lig:
        d=math.sqrt((a[4]-b[4])**2+(a[5]-b[5])**2+(a[6]-b[6])**2)
        if d<mind: mind=d
    print("  mapped residue min sidechain-ligand dist: %.2f A"%mind)
  else:
    print("AF W%d not aligned"%wq)
ids=sum(1 for i,j in mapab.items() if qsub[i]==seq3[j])
print("aligned positions",len(mapab),"identity",ids, "=%.1f%%"%(100*ids/max(1,len(mapab))))

# Also report solvent exposure proxy: count CA within 10A
for w in (91,97):
  n=sum(1 for r,(x,y,z,b) in ca.items() if r!=w and (x-ca[w][0])**2+(y-ca[w][1])**2+(z-ca[w][2])**2 < 100)
  print("W%d CA neighbors within 10A: %d"%(w,n))
