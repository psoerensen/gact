"""Consolidate only fully verified frozen benchmarks. No matrix publication."""
import hashlib, json, os, subprocess
from pathlib import Path
assert __debug__
q=Path(os.environ["q"])
root=q/"runs"
checks={}
def sha(path):
    h=hashlib.sha256()
    with path.open("rb") as f:
        for buf in iter(lambda:f.read(4<<20),b""):h.update(buf)
    return h.hexdigest()
for token in os.environ["evidence"].split(","):
    job,rev,kind,expected=token.split(":")
    assert job.isdigit() and job not in checks
    d=root/job
    subprocess.run(["sha256sum","--quiet","-c","verified"],cwd=d,check=True)
    subprocess.run(["sha256sum","--quiet","-c","inputs"],cwd=d,check=True)
    script=root/rev/"benchmarks/zabad"/(kind+".py")
    assert sha(script)+"  "+str(script) in (d/"inputs").read_text()
    with (d/"results.jsonl").open() as f:
        a=[json.loads(line) for line in f]
    assert len(a)==int(expected)
    tar=root/("drivers-"+rev+".tar")
    with tar.open("rb") as f:
        git=subprocess.check_output(["git","get-tar-commit-id"],stdin=f,text=True).strip()
    assert git.startswith(rev)
    checks[job]=dict(code=git,driver=kind,rows=len(a),transfer=sha(tar),
                     hashes={name:sha(d/name) for name in ("verified","results.jsonl","build","inputs","1.json","22.json","pan.json") if (d/name).exists()})
pan=root/os.environ["pan_run"]
assert {x["driver"] for x in checks.values()}==set("diagnose precision pan matched regional density joint r7".split())
data=json.loads((pan/"pan.json").read_text())
for name,(n,h) in data["files"].items():
    path=q/"pan"/name.replace("/","_")
    assert path.stat().st_size==n and sha(path)==h
    path.chmod(0o400)
for job in checks:
    for name in checks[job]["hashes"]:(root/job/name).chmod(0o400)
manifest=dict(version="ld-qualification-v1",status="bounded research controls only",runs=checks,
              packed=sha(Path(os.environ["w"])/"manifests/packed-v1.json"),pan=data,
              restrictions="No raw inverse, replication, ranking release, automatic repair or default change",
              pan_terms="https://pan.ukbb.broadinstitute.org/downloads/",
              packed_terms="https://zenodo.org/records/14614207")
target=q/"manifests/qualification-v1.json"
payload=json.dumps(manifest,sort_keys=True,indent=2)+"\n"
if target.exists():assert target.read_text()==payload
else:
    stage=Path("index.partial")
    stage.write_text(payload)
    stage.chmod(0o400)
    os.link(stage,target)
    stage.unlink()
print(json.dumps(dict(sha256=sha(target),runs=len(checks))))
