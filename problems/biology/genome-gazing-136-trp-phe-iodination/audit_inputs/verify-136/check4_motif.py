
import re
faa="/workspace/genome-gazing/verify-136/identify284/GCF_000468615.2_ASM46861v2.faa"
seqs={}
cur=None; buf=[]
with open(faa) as f:
    for line in f:
        if line.startswith(">"):
            if cur: seqs[cur]="".join(buf)
            cur=line[1:].split()[0]; buf=[]
        else: buf.append(line.strip())
    if cur: seqs[cur]="".join(buf)
print("proteins",len(seqs))
pids=[]
section=False
for line in open("seq4/neighborhood_full.out"):
    if "All RagB/SusD" in line: section=True; continue
    if section:
        if line.startswith("==="): break
        if line.startswith("WP_"): pids.append(line.split("\t")[0])
print("SusD pids",len(pids))

MOTIF="GTDWGDNGVWR"
print("\n=== Motif GTDWGDNGVWR exact matches ===")
for p in pids:
    s=seqs.get(p,"")
    if MOTIF in s:
        i=s.index(MOTIF)
        print(p,"len",len(s),"motif_at",i+1,"context",s[max(0,i-10):i+len(MOTIF)+10])
    else:
        hits=[]
        for m in re.finditer(r"GTDW.{0,8}WR", s):
            hits.append((m.start()+1,m.group()))
        for m in re.finditer(r".{0,2}DWGD.G.WR", s):
            hits.append((m.start()+1,m.group()))
        if hits:
            print(p,"NO exact; near:",hits)
        else:
            print(p,"NO motif; W count=%d len=%d"%(s.count("W"),len(s)))

print("\n=== WP_029444996.1 sequence details ===")
s=seqs["WP_029444996.1"]
print("len",len(s))
i=s.index(MOTIF)
print("peptide residues",i+1,"to",i+len(MOTIF))
print("W4 absolute 1-based index",i+4)
print("W10 absolute 1-based index",i+10)
print(s)
open("seq4/WP_029444996.fa","w").write(">WP_029444996.1\n"+s+"\n")
open("seq4/WP_029444998_VHPO.fa","w").write(">WP_029444998.1 vanadium-dependent haloperoxidase\n"+seqs["WP_029444998.1"]+"\n")
print("VHPO len",len(seqs["WP_029444998.1"]))
