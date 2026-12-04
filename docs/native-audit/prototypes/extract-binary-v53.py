# Recover exact members to temporary staging only; no MCMC, no mutation.
# Verify the archive and individual member hashes against its own manifest.
import sys,pathlib,hashlib,zipfile
home=pathlib.Path(sys.argv[1]);stage=pathlib.Path(sys.argv[2]);stage.mkdir(parents=True,exist_ok=True)
spec=[
("v11","inlavaan-local-results-20261201T184129Z-10625.zip","16abcacfc24715020fbd27cff7e5291e4fdae0e5f347693a2bdebb1a0f561e03","candidate/binary-refinement-rare.rds","rare-v11.rds"),
("v11","inlavaan-local-results-20261201T184129Z-10625.zip","16abcacfc24715020fbd27cff7e5291e4fdae0e5f347693a2bdebb1a0f561e03","candidate/binary-refinement-balanced.rds","balanced-v11.rds"),
("v12","inlavaan-local-results-20261201T190240Z-12482.zip","02e06db56be0ef670c51f0b4c04fcea32b34fd61e5bbe85cbf165fc1b30727a1","candidate/binary-fresh-balanced.rds","balanced-v12.rds"),
("v12","inlavaan-local-results-20261201T190240Z-12482.zip","02e06db56be0ef670c51f0b4c04fcea32b34fd61e5bbe85cbf165fc1b30727a1","candidate/binary-fresh-rare.rds","rare-v12.rds")]
def digest(p):
    h=hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda:f.read(1048576),b""):h.update(b)
    return h.hexdigest()
print("label\tarchive_sha256\tmember\tmember_sha256\tbytes\tstatus")
failed=False
for v,name,sha,member,out in spec:
    p=home/"Downloads"/("INLAvaan-local-verification-"+v)/name
    try:
        if digest(p)!=sha:raise ValueError("archive checksum mismatch")
        with zipfile.ZipFile(p) as z:
            entries={}
            for l in z.read("SHA256SUMS").decode().splitlines():
                h,n=l.split(None,1);entries[n.strip().removeprefix("./")]=h
            raw=z.read(member);h=hashlib.sha256(raw).hexdigest()
            if entries.get(member)!=h:raise ValueError("member checksum mismatch")
            (stage/out).write_bytes(raw)
            print(v,sha,member,h,len(raw),"MATCH",sep="\t")
    except (OSError,ValueError,KeyError,zipfile.BadZipFile) as e:
        print(v,sha,member,"NA",0,"ERROR: "+str(e).replace("\t"," "),sep="\t")
        failed=True
sys.exit(int(failed))
