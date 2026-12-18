"""Targeted public data retrieval; cache outside the research folder."""
from pathlib import Path
from ftplib import FTP_TLS
from contextlib import closing
import hashlib, io, json, sys, tempfile, time, zipfile
import requests

cache = Path(tempfile.gettempdir()) / "gg163-data"
cache.mkdir(exist_ok=True)
archive = zipfile.ZipFile(Path(__file__).with_name("conjecture-163-artifacts.zip"))

def saved(name):
    return json.loads(archive.read("verify-163/" + name))

def parser():
    api = "https://api.github.com/repos/compomics/ThermoRawFileParser/releases/tags/v2.0.0-dev"
    r = requests.get(api, timeout=30)
    if r.status_code == 404:
        r = requests.get(api.rsplit("/tags", 1)[0]+"/latest", timeout=30)
    a = next(a for a in r.json()["assets"] if a["name"].endswith("-win.zip"))
    data = requests.get(a["browser_download_url"],timeout=90).content
    digest = "sha256:"+hashlib.sha256(data).hexdigest()
    print(a["name"],digest,a.get("digest"))
    assert len(data) == a["size"] and (not a.get("digest") or a["digest"] == digest)
    zipfile.ZipFile(io.BytesIO(data)).extractall(cache/"parser")
    print(cache)

def raw(name):
    meta = next(m for m in saved("files_091610.json") if m["name"] == name)
    path = cache/name
    # Only read early scans. A sparse copy supplies header, early packets and
    # end-of-file indices to the vendor reader. Never treat the gap as data.
    total = meta["size"]
    start = time.monotonic()
    with closing(FTP_TLS("massive-ftp.ucsd.edu", timeout=60)) as ftp:
        ftp.login()
        ftp.prot_p()
        ftp.voidcmd("TYPE I")
        target = "/v05/MSV000091610/raw/"+name
        assert ftp.size(target) == total
        with path.open("wb") as out:
            for pos, end in [(total-64*1024**2,total), (0,96*1024**2)]:
                out.seek(pos)
                with ftp.transfercmd("RETR "+target, rest=pos) as conn:
                    while out.tell() < end:
                        data = conn.recv(min(end-out.tell(),256*1024))
                        if not data:
                            raise IOError("short transfer")
                        out.write(data)
                print(name,pos,end,round(time.monotonic()-start,2),flush=True)
                if pos:
                    ftp.voidresp()

if __name__ == "__main__":
    for arg in sys.argv[1:]:
        if arg == "parser":
            parser()
        else:
            raw(f"Ecoli_FAIMS_AC_bio{arg[0]}_tech{arg[1]}.raw")
