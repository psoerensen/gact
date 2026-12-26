"""Seal a complete aligned collection. Run once from the private workspace."""
import hashlib, json, os, sys
from pathlib import Path


def digest(path):
    h=hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda:f.read(4<<20),b""):
            h.update(chunk)
    return h.hexdigest()


if not __debug__: raise RuntimeError("Enable assertions")
root=Path("manifests")
output=root/"packed-v1.json"
assert not output.exists()
data=dict(format="packed-ld-v1",record="10.5281/zenodo.14614207",license="CC-BY-4.0",
          source=digest(root/"zenodo.json"),catalogue=digest(root/"sources.tsv"),
          backbone=json.loads((root/"backbone.json").read_text())["sha"],
          converter=digest(Path(__file__).with_name("prepare.py")),panels={})
for line in (root/"sources.tsv").read_text().splitlines():
    name,size,md5,url=line.split()
    panel=name[:-7]
    archive=Path("archives")/name
    assert archive.stat().st_size==int(size)
    sha=(root/(name+".sha256")).read_text().split()[0]
    assert digest(archive)==sha
    report=dict(bytes=int(size),md5=md5,sha256=sha,url=url,chromosomes={},
                source_variants=0,retained=0,blocks=0,codes=0)
    for c in range(1,23):
        d=Path("aligned")/panel/str(c)
        receipt=d/"manifest.json"
        m=json.loads(receipt.read_text())
        assert (m["archive_sha256"],m["panel"],m["chromosome"],m["scale"])==(sha,panel,c,127)
        assert set(m["sha256"])=={"markers.tsv","blocks.tsv","r.i8"}
        for file,h in m["sha256"].items():
            assert digest(d/file)==h
            (d/file).chmod(0o400)
        for key in ("source_variants","retained","blocks","codes"): report[key]+=m[key]
        for key in ("source_n","advertised_n"): assert report.setdefault(key,m[key])==m[key]
        report["chromosomes"][c]=digest(receipt)
        receipt.chmod(0o400)
    data["panels"][panel]=report
    print(panel,*[report[k] for k in ("source_n","advertised_n","source_variants","retained","blocks","codes")],flush=True)
assert len(data["panels"])==7
stage=output.with_suffix(".partial")
stage.write_text(json.dumps(data,sort_keys=True,indent=2)+"\n")
stage.chmod(0o400)
os.link(stage,output)
stage.unlink()
print(digest(output))
