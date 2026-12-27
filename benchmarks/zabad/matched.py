"""Blinded paired synthetic checks using the frozen K v2 executable."""
import csv, hashlib, json, os, struct, subprocess, sys, tempfile
from pathlib import Path
import numpy as np
from precision import axis, normdiag, transforms, report, q, wide
from pan import decode, receipts

K=Path(os.environ["kroot"])
worker=K/"v2/run-14501613/bin/qualify"
sys.path.insert(0,str(K))
from generate import write_bank
src=q/"runs"/os.environ["pan_run"]
sha=lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
assert sha(src/"pan.json")=="ab018fd266cd373ca5114f2fc4875fe3e29dae9bd791e99cd76dcd1d8357f36c"
assert sha(worker)=="ebc0956e0ecac24fb8407679ac23fea2d22e03a39c228a44ed49a34491b155f1"
assert sha(K/"generate.py")=="8cdfb95c81438227e942d0d6f22ebe038c6365242771f27fbbf8eee0ebcd0cf2"
env=dict(os.environ,LD_LIBRARY_PATH=f"{K}/v2/installed/lib:{K}/v2/sdk/lib:"+os.environ["LD_LIBRARY_PATH"])
subprocess.run(["sha256sum","--quiet","-c","installed/approved","run-14501613/approved"],
               cwd=K/"v2",check=True)
libs=subprocess.check_output(["ldd",worker],env=env,text=True)
Path("build").write_text(libs+"".join(sha(Path(l.split()[2]))+"  "+l.split()[2]+"\n"
    for l in libs.splitlines() if l.strip().startswith("libg") and "=>" in l))


def tile(c,panel="EUR"):
    f=src/(c+".json")
    assert sha(f)=={"22":"0b95b768f64aca563d473122f7abc27baaea054c118dbf2730ae2d6225b00b8c",
                    "1":"6169bff3462984bd96446a3c8d44e3cfeb888f1a9f1de942c87efa66e026ef72"}[c]
    data=json.loads(f.read_text())
    stream=decode(data["key"])
    assert receipts[data["key"]]==json.loads((src/"pan.json").read_text())["files"][data["key"]]
    n,m,row=struct.unpack("<ii?",stream.read(9))
    A=np.frombuffer(stream.read(),"<f8").reshape(n,m,order="C" if row else "F")
    if not np.any(np.tril(A,-1)):A=A+np.triu(A,1).T
    if not np.any(np.triu(A,1)):A=A+np.tril(A,-1).T
    assert np.max(abs(A-A.T))<1e-10
    lookup={(r[5],r[2]):(i,r[3],r[4]) for i,r in enumerate(data["markers"])}
    matches={}
    path=Path(os.environ["w"])/"aligned"/panel/c/"markers.tsv"
    for r in csv.DictReader(path.open(),delimiter="\t"):
        rs=r["rsid"]
        hit=lookup.get((rs,int(r["source_bp"])))
        if hit is None:continue
        i,ref,alt=hit
        pair=alt+ref
        if r["reversed"]=="TRUE":pair=pair.translate(str.maketrans("ACGT","TGCA"))
        dosage=r["ea"]+r["nea"]
        assert pair in (dosage,dosage[::-1])
        matches[rs]=(i,1 if pair==dosage else -1,r)
    return A,matches


def evaluate(M,z,reg,truth,context):
    with tempfile.TemporaryDirectory(dir=".") as scratch:
        d=Path(scratch)
        try:write_bank(d/"bank",M,z,reg,np.arange(len(z)))
        except np.linalg.LinAlgError:
            report(kind="rejected",**context)
            return
        proc=subprocess.run([worker,d/"bank",d,"300","1200","1","fixedC","fixedR","rc"],
                            env=env,capture_output=True,text=True)
        if proc.returncode:raise ValueError(proc.stderr)
        for line in proc.stdout.splitlines():
            if not line.startswith("FIT,"):continue
            _,mode,n,threads,elapsed,drift,swap,accepted,flags,passed=line.split(",")
            tab=np.loadtxt(d/(mode+".private"),delimiter=",",skiprows=1)
            pip,mu,spread=tab[:,1:].T
            active=truth!=0
            called=pip>=.9
            stats=list(csv.DictReader((d/(mode+".csv")).open()))
            ok=all(t["status"]=="available" and float(t["rhat"])<=1.01 and
                   float(t["ess"])>=400 for t in stats)
            assert bool(stats) and ok==bool(int(passed)) and len(pip)==len(z)
            report(kind="posterior",mode=mode,**context,seconds=float(elapsed),converged=ok,
                   unstable=int(sum(spread>.1)),brier=np.mean((pip-active)**2),
                   mse=np.mean((mu-truth)**2),calls=int(sum(called)),false=int(sum(called&~active)),
                   causal=int(sum(active)),hits=int(sum(called&active)),mean_pip=pip.mean(),
                   best_rank=int(np.where(active[np.argsort(-pip)])[0][0]+1) if active.any() else None)


def run(c):
    G,panels,pos,reg,j,bim=axis(c)
    A,matches=tile(c)
    keep=[];idx=[];sign=[]
    for h,k in enumerate(j):
        ch,rs,_,bp,a,b=bim[k]
        if rs not in matches:continue
        i,s,r=matches[rs]
        assert int(bp)==int(r["pos"]) and {a,b}=={r["ea"],r["nea"]}
        keep.append(h);idx.append(i);sign.append(s*(1 if a==r["ea"] else -1))
    P=normdiag(A[np.ix_(idx,idx)]*np.outer(sign,sign))
    assert len(keep)>=12
    for scope in ("regional","tile"):
        ix=np.arange(len(G)) if scope=="regional" else np.asarray(keep)
        B=G[np.ix_(ix,ix)]
        n=len(B)
        banks={"503":B,"503q":np.rint(B*127)/127}
        for p,L in panels.items():
            R=L[np.ix_(ix,ix)]
            banks[p]=R
            if p=="EUR":
                for method,M in transforms(R,pos[ix]):
                    if method in ("floor","shrink"): banks[method]=M
        if scope=="tile":
            banks["Pan"]=P
            banks["Panq"]=np.rint(P*127)/127
        for p,M in banks.items():
            e=np.linalg.eigvalsh(M)
            report(kind="axis",chrom=c,scope=scope,panel=p,n=n,minimum=e[0],
                   rms503=np.mean((M-B)**2)**.5)
        rng=np.random.default_rng(62501)
        prior=np.where(reg[ix],.24,.02)
        prior*=.1/prior.mean()
        assert prior.max()<1
        for case in ("null","sparse","polygenic","enriched"):
            beta=np.zeros(n)
            if case=="sparse":beta[rng.choice(n,3,replace=False)]=rng.normal(0,4,3)
            if case=="polygenic":beta=rng.normal(0,.35,n)
            if case=="enriched":beta=(rng.random(n)<prior)*rng.normal(0,2,n)
            eps=rng.normal(size=n)
            for gen in (["503","Pan"] if scope=="tile" else ["503"]):
                D=banks[gen]
                z=D@beta+np.linalg.cholesky(D)@eps
                for p,M in banks.items():
                    evaluate(M,z,reg[ix],beta,dict(chrom=c,case=case,scope=scope,gen=gen,panel=p))


if __name__=="__main__":
    for c in ("22","1"):run(c)
