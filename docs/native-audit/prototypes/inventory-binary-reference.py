# Inspect archive names only, do not read or rerun reference simulations.
# This is a read-only manifest of original accepted reference artifacts.
import sys,zipfile,hashlib,pathlib
expected={
"inlavaan-local-results-20261201T184129Z-10625.zip":"16abcacfc24715020fbd27cff7e5291e4fdae0e5f347693a2bdebb1a0f561e03",
"inlavaan-local-results-20261201T190240Z-12482.zip":"02e06db56be0ef670c51f0b4c04fcea32b34fd61e5bbe85cbf165fc1b30727a1",
"inlavaan-local-results-20261202T071325Z-50241.zip":"baab2a731d14057deaa2737121ee5ff2ef7f3b8f066a62ecdbb6ea150a0c5833"}
root=pathlib.Path(sys.argv[1])
for name,h in expected.items():
    p=root/name
    if not p.is_file():
        print("MISSING",name,sep="\t");continue
    with p.open("rb") as f:
        a=hashlib.sha256()
        for b in iter(lambda:f.read(1048576),b""):a.update(b)
    actual=a.hexdigest()
    print("ARCHIVE",name,actual,"MATCH" if actual==h else "MISMATCH",sep="\t")
    if actual!=h:continue
    with zipfile.ZipFile(p) as z:
        for v in z.infolist():
            if not v.is_dir() and not any(x.startswith("._") for x in v.filename.split("/")):
                print("MEMBER",name,v.filename,v.file_size,sep="\t")
