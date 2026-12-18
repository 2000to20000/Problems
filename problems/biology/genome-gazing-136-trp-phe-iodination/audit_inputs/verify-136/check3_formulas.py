
import json
M = {'C':12.0,'H':1.00782503223,'N':14.00307400443,'O':15.99491461957,'P':30.97376199842,
 'S':31.9720711744,'Na':22.9897692820,'K':38.9637064864,'Fe':55.93493633,'Ca':39.962590863,
 'Mg':23.985041697,'Zn':63.92914201,'Cu':62.92959772,'Cl':34.968852682,'Br':78.9183376,
 'F':18.99840322,'I':126.9044719}
METALS=['Na','K','Fe','Ca','Mg','Zn','Cu']; HAL=['F','Cl','Br','I']
TARGET=125.89664687; PEP=1387.44425
def tol(p): return PEP*p*1e-6
cands=[]
import itertools
for C in range(0,11):
 for N in range(0,6):
  for O in range(0,9):
   for P in range(0,3):
    for S in range(0,4):
     base=C*M['C']+N*M['N']+O*M['O']+P*M['P']+S*M['S']
     if base>TARGET+6.1: continue
     for met,nm in [(None,0)]+[(m,n) for m in METALS for n in (1,)]:
      bm=base+(M[met]*nm if met else 0)
      if bm>TARGET+6.1: continue
      for F in range(0,3):
       for Cl in range(0,3):
        for Br in range(0,2):
         for I in range(0,2):
          if F+Cl+Br+I>2: continue
          bh=bm+F*M['F']+Cl*M['Cl']+Br*M['Br']+I*M['I']
          if bh>TARGET+6.1: continue
          for H in range(-6,21):
           m=bh+H*M['H']
           if abs(m-TARGET)>tol(5): continue
           # chemical sanity
           if met and H>0: continue           # metal must substitute H, not add it
           if met and H<-3: continue
           if not met and H<-2: continue      # covalent mod: at most -2 H (e.g. halogenation -1H)
           rdbe=C-(H+F+Cl+Br+I)/2.0+N/2.0
           if rdbe< -0.5 or rdbe>8: continue
           if C==0 and H<=0 and not met and (F+Cl+Br+I)==0 and (N+O+P+S)>0 and H<0: pass
           comp={'C':C,'H':H,'N':N,'O':O,'P':P,'S':S,'F':F,'Cl':Cl,'Br':Br,'I':I}
           if met: comp[met]=nm
           cands.append((comp,m,(m-TARGET)/PEP*1e6,rdbe))
def fmt(c):
    o=['C','H','N','O','P','S','F','Cl','Br','I','Na','K','Mg','Ca','Fe','Cu','Zn']
    return ''.join(f"{e}{c[e]}" for e in o if c.get(e))
cands.sort(key=lambda x:abs(x[2]))
print("Net-modification formulas matching +%.5f Da, |ppm| computed on peptide mass %.5f"%(TARGET,PEP))
print("Constraints: C<=10 N<=5 O<=8 P<=2 S<=3, <=1 metal (Na K Fe Ca Mg Zn Cu), <=2 halogens, I<=1,")
print("  H in [-6,20] with H<=0 and >=-3 if a metal is present (substitution), H>=-2 if purely covalent, -0.5<=RDBE<=8")
print()
print("%-22s %14s %8s %6s %s"%("formula","mass(Da)","ppm","RDBE","within 2ppm"))
for c,m,p,r in cands:
    print("%-22s %14.6f %8.2f %6.1f %s"%(fmt(c),m,p,r,"YES" if abs(p)<=2 else "no"))
print()
print("candidates <=5ppm:",len(cands)," <=2ppm:",sum(1 for x in cands if abs(x[2])<=2))
json.dump([{'formula':fmt(c),'mass':m,'ppm':p,'rdbe':r} for c,m,p,r in cands],open('check3_formula_candidates.json','w'),indent=1)
