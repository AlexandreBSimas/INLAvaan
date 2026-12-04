# Read-only recursive inventory in user-supplied roots. Exact SHA256
# match required before listing members. No archive extraction.
import sys,zipfile,hashlib,pathlib,os
expected={
"inlavaan-local-results-20261201T184129Z-10625.zip":"16abcacfc24715020fbd27cff7e5291e4fdae0e5f347693a2bdebb1a0f561e03",
"inlavaan-local-results-20261201T190240Z-12482.zip":"02e06db56be0ef670c51f0b4c04fcea32b34fd61e5bbe85cbf165fc1b30727a1",
"inlavaan-local-results-20261202T071325Z-50241.zip":"baab2a731d14057deaa2737121ee5ff2ef7f3b8f066a62ecdbb6ea150a0c5833"}
seen=set();found=set()
def err(e): print("SCAN_ERROR",str(e),sep="\t")
for root in sys.argv[1:]:
    if not pathlib.Path(root).is_dir(): continue
    for parent,dirs,files in os.walk(root,onerror=err,followlinks=False):
        dirs[:]=[d for d in dirs if not d.startswith(".") and d not in ("node_modules","renv",".git")]
        for name in files:
            if not name.lower().endswith(".zip") or not ("inlavaan" in name.lower() or any(k[:-4] in name for k in expected)): continue
            p=pathlib.Path(parent)/name
            try:
                key=p.resolve()
                if key in seen: continue
                seen.add(key);a=hashlib.sha256()
                with p.open("rb") as f:
                    for b in iter(lambda:f.read(1048576),b""):a.update(b)
                h=a.hexdigest()
                for original,checksum in expected.items():
                    if h!=checksum:continue
                    found.add(original)
                    print("MATCH",original,str(p),h,sep="\t")
                    with zipfile.ZipFile(p) as z:
                        for v in z.infolist():
                            if not v.is_dir() and not any(x.startswith("._") for x in v.filename.split("/")):
                                print("MEMBER",original,v.filename,v.file_size,sep="\t")
            except (OSError,zipfile.BadZipFile) as e:err(e)
for k in expected:
    if k not in found:print("MISSING",k,sep="\t")
