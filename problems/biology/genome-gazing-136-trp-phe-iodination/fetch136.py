"""Retrieve public data for the repeat analysis. From the workspace: python fetch136.py sea genomes culture"""
import sys, re, hashlib, requests, concurrent.futures as cf
from pathlib import Path

data = Path("public136")
data.mkdir(exist_ok=True)
gcas = "964508175 965215345 938091905 003972865 022451045 002693325 965243025 965206595 002722645".split()
pride = "https://ftp.pride.ebi.ac.uk/pride/data/archive/"

def resume(url):
    """Finish a large interrupted PRIDE file in disjoint ranges; verify before renaming."""
    path=data/url.split('/')[-1]
    if path.exists():return
    partial=path.with_suffix('.part')
    start=partial.stat().st_size if partial.exists() else 0
    with requests.get(url,headers={'Range':'bytes=0-1'},timeout=60,stream=True) as r:
        assert r.status_code==206
        total=int(r.headers['Content-Range'].split('/')[-1])
    chunk=12*1024**2
    def piece(a):
        end=min(a+chunk,total)-1
        for attempt in range(6):
            try:
                with requests.get(url,headers={'Range':f'bytes={a}-{end}'},timeout=(25,80)) as r:
                    r.raise_for_status()
                    assert r.headers['Content-Range']==f'bytes {a}-{end}/{total}'
                    assert len(r.content)==end-a+1
                    return r.content
            except Exception as e:
                print(a,e,flush=True)
                if attempt==5:raise
    with cf.ThreadPoolExecutor(4) as pool,partial.open('ab') as writer:
        for block in pool.map(piece,range(start,total,chunk)):
            writer.write(block)
            writer.flush()
            print(path.name[28:34],writer.tell(),total,flush=True)
    with partial.open('rb') as h: sha=hashlib.file_digest(h,'sha256').hexdigest()
    assert sha in Path('audit_inputs/verify-136/report.md').read_text(encoding='utf8')
    partial.replace(path)

def get(job):
    url, size = job
    if len(url)==9:
        root = "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/"+"/".join(re.findall("...",url))+"/"
        name = re.search(r'href="(GCA_'+url+r'\.1_[^"]+)/"',requests.get(root,timeout=40).text)[1]
        url = root+name+"/"+name+"_genomic.fna.gz"
    dest = data / url.split("/")[-1]
    if not dest.exists():
        partial=dest.with_suffix(".part")
        for attempt in range(5):
            try:
                offset=partial.stat().st_size if partial.exists() else 0
                headers={'Range':f'bytes={offset}-'} if offset else {}
                with requests.get(url, headers=headers,stream=True, timeout=(20,120)) as r:
                    r.raise_for_status()
                    if r.status_code==206:
                        assert r.headers['Content-Range'].startswith(f'bytes {offset}-')
                    else:
                        offset=0
                    with partial.open("ab" if offset else "wb") as f:
                        for b in r.iter_content(262144):
                            f.write(b)
                    actual = partial.stat().st_size
                    assert actual == (size or offset+int(r.headers.get('Content-Length',actual-offset))), actual
                    partial.replace(dest)
                break
            except Exception as e:
                print(dest,e,flush=True)
                if attempt==4: raise
    if size:assert size==dest.stat().st_size
    with dest.open("rb") as f:
        sha=hashlib.file_digest(f,"sha256").hexdigest()
    print(dest,dest.stat().st_size,sha,flush=True)
    return f"{sha}\t{dest.stat().st_size}\t{url}\n"

if __name__=="__main__":
    for group in sys.argv[1:]:
        if group=="genomes":
            jobs=[(n,None) for n in gcas]
        elif group=="sea":
            listing=requests.get("https://www.ebi.ac.uk/pride/ws/archive/v2/projects/PXD018067/files",timeout=45).json()
            jobs=[(next(loc['value'].replace('ftp://','https://') for loc in entry['publicFileLocations'] if loc['value'].startswith("ftp://")),entry["fileSizeBytes"]) for entry in listing if entry['fileName'].endswith('.MGF')]
            assert len(jobs)==10
        elif group in ("culture","resume"):
            jobs=[(pride+"2018/06/PXD010000/Biodiversity_C_Baltica_T240_R"+str(i)+"_"+t+"_27Jan16_Arwen_15-07-13.mzML.gz",None) for i in (1,2,3) for t in ("C","Inf")]
            if group=="resume":
                with cf.ThreadPoolExecutor(2) as pool:
                    list(pool.map(resume,[url for url,_ in jobs]))
                group="culture"
        else: raise ValueError(group)
        with cf.ThreadPoolExecutor(4) as pool:
            result=list(pool.map(get,jobs))
        (data/(group+".tsv")).write_text("sha256\tbytes\turl\n"+"".join(result))
