
from collections import defaultdict
gff="seq4/GCF_000468615.2_ASM46861v2_genomic.gff"
# parse CDS features by contig, sorted by start
feats=[]
with open(gff) as f:
    for line in f:
        if line.startswith("#"): continue
        p=line.rstrip("\n").split("\t")
        if len(p)<9 or p[2]!="CDS": continue
        attrs={}
        for a in p[8].split(";"):
            if "=" in a:
                k,v=a.split("=",1); attrs[k]=v
        feats.append({
            "contig":p[0],"start":int(p[3]),"end":int(p[4]),"strand":p[6],
            "pid":attrs.get("protein_id",""),"locus":attrs.get("locus_tag",""),
            "product":attrs.get("product",""),"gene":attrs.get("gene",""),
            "name":attrs.get("Name",""),
        })
print("CDS count",len(feats))
# group by contig, sort
byc=defaultdict(list)
for ft in feats: byc[ft["contig"]].append(ft)
for c in byc: byc[c].sort(key=lambda x:x["start"])

# find target
idx=None; contig=None
for c,lst in byc.items():
    for i,ft in enumerate(lst):
        if ft["pid"]=="WP_029444996.1":
            idx=i; contig=c; break
print("target contig",contig,"index",idx,"of",len(byc[contig]))
lst=byc[contig]
# +/- 15 neighbors
lo=max(0,idx-15); hi=min(len(lst),idx+16)
print("\n=== Neighborhood +/-15 of WP_029444996.1 ===")
print("%-4s %-14s %-6s %9s %9s %-5s %-70s"%("rel","locus","pid","start","end","str","product"))
for j in range(lo,hi):
    ft=lst[j]
    rel=j-idx
    mark=" <<<" if rel==0 else ""
    pid_short=ft["pid"].replace("WP_","")
    print("%+4d %-14s %-14s %9d %9d %-5s %s%s"%(rel,ft["locus"],ft["pid"],ft["start"],ft["end"],ft["strand"],ft["product"][:70],mark))

# Save neighborhood TSV
with open("seq4/neighborhood_WP_029444996.tsv","w") as o:
    o.write("rel\tlocus\tprotein_id\tstart\tend\tstrand\tproduct\n")
    for j in range(lo,hi):
        ft=lst[j]
        o.write("%d\t%s\t%s\t%d\t%d\t%s\t%s\n"%(j-idx,ft["locus"],ft["pid"],ft["start"],ft["end"],ft["strand"],ft["product"]))

# All 28 SusD/RagB
print("\n=== All RagB/SusD family proteins ===")
susd=[]
for c,lst2 in byc.items():
    for i,ft in enumerate(lst2):
        prod=ft["product"].lower()
        if "susd" in prod or "ragb" in prod:
            susd.append((c,i,ft))
print("count",len(susd))
for c,i,ft in susd:
    print("%s\t%s\t%s\t%s"%(ft["pid"],ft["locus"],ft["strand"],ft["product"][:80]))

# For each SusD, check neighbors +/-5 and +/-10 for keywords
KEYS=["haloperoxidase","halogenase","vanadium","heme","peroxidase","radical SAM","radical S-adenosyl",
      "PF07593","CRTAC","UnbV","beta-propeller","beta propeller","flavin","FAD-dependent",
      "glycoside hydrolase","glycosyl hydrolase","SusC","TonB","carbohydrate-binding",
      "iodinase","brominase","chlorinase","halo","iod"]
print("\n=== Neighbor scan for each SusD (+/-5, +/-10) ===")
rows=[]
for c,i,ft in susd:
    lst2=byc[c]
    for window in (5,10):
        neigh=[]
        for j in range(max(0,i-window),min(len(lst2),i+window+1)):
            if j==i: continue
            p=lst2[j]["product"]
            hits=[k for k in KEYS if k.lower() in p.lower()]
            if hits:
                neigh.append((j-i,lst2[j]["pid"],lst2[j]["locus"],p,hits))
        rows.append((ft["pid"],window,len(neigh),"; ".join("%+d %s [%s]"%(d,p[:50],",".join(h)) for d,pid,loc,p,h in neigh)))
        if neigh or ft["pid"]=="WP_029444996.1":
            print("%s window+/-%d : %d keyword hits"%(ft["pid"],window,len(neigh)))
            for d,pid,loc,p,h in neigh:
                print("   %+3d %s %s | %s | hits=%s"%(d,loc,pid,p[:70],h))

with open("seq4/susd_neighbor_scan.tsv","w") as o:
    o.write("susd_pid\twindow\tn_hits\tdetails\n")
    for r in rows: o.write("%s\t%d\t%d\t%s\n"%r)

# Also dump raw +/-5 product lists for WP_029444996 and any that have hits
print("\n=== Full +/-10 product list for WP_029444996.1 ===")
for j in range(max(0,idx-10),min(len(lst),idx+11)):
    print("%+3d %s %s %s"%(j-idx,lst[j]["locus"],lst[j]["pid"],lst[j]["product"]))
