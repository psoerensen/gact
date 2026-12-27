"""Cross-reference LD products and Gaussian recovery on matched EUR tiles."""
import csv, fcntl, hashlib, os, subprocess, time
from pathlib import Path
import numpy as np
from matched import tile, q
from precision import transforms, normdiag, report, wide
from score_likelihood import gaussian
import compare

root=Path(os.environ["regions"]).parent.parent/"14503424"
db=Path(os.environ["db"])/"marker"
g=Path(os.environ["g"])
Zpath=g/"collection/gstat/matrix/z.f64.bin"
assert __debug__
subprocess.run(["sha256sum","--quiet","-c","approved"],cwd=root,check=True)
tiles={c:tile(c) for c in ("22","1")}
wanted={s for A,d in tiles.values() for s in d}
refs={}
with (db/"g1000_eur.bim").open() as f:
    for i,line in enumerate(f):
        ch,s,cm,bp,a,b=line.split()
        if s in wanted:
            assert s not in refs
            refs[s]=(i,ch,bp,a,b)
Path("size").write_bytes((root/"size").read_bytes())
Path("axis.tsv").write_text("index\n"+"".join(str(v[0])+"\n" for v in refs.values()))
subprocess.run([root/"read",db/"g1000_eur.bed","503","dose"],check=True)
D=np.fromfile("dose","i1").reshape(len(refs),503)
dosage=dict(zip(refs,D))
Path("dose").unlink()


def simulate(c,P,banks):
    rng=np.random.default_rng(481091)
    # Pan is the simulation reference only, with the original G-MT covariance.
    d,U=np.linalg.eigh(P)
    assert d[0]>0
    H=np.array([[.9,.54],[.54,.9]])
    factors={}
    for name,M in banks.items():
        e,V=np.linalg.eigh(M)
        if e[0]>=1e-5:factors[name]=(e,V.T/np.sqrt(e[:,None]))
    for rho in (0.,.25):
        O=np.array([[1.,rho],[rho,1.]])
        for rep in range(24):
            b=rng.normal(size=(len(d),2))@np.linalg.cholesky(H).T
            noise=rng.normal(size=b.shape)@np.linalg.cholesky(O).T
            z=P@b+U@(np.sqrt(d[:,None])*noise)
            for name,(e,W) in factors.items():
                o,h,se,ok,loss=gaussian(e,W@z)
                result=dict(kind="gmt",chrom=c,panel=name,rho=rho,rep=rep,ok=ok)
                if ok:
                    result.update(biasO=o[0,1]-rho,biasH=h[0,1]-.54,
                                  coverO=bool(abs(o[0,1]-rho)<=1.96*se[1]),
                                  coverH=bool(abs(h[0,1]-.54)<=1.96*se[4]))
                report(**result)


def region(c,Z):
    compare.c=c
    A,matches=tiles[c]
    bim=[];X=[];idx=[];sign=[];rows=[];blocks=[];missing=0
    for s,(i,orient,r) in matches.items():
        if s not in refs:continue
        axis,ch,bp,a,b=refs[s]
        assert ch in (c,"chr"+c) and bp==r["pos"] and {a,b}=={r["ea"],r["nea"]}
        v=dosage[s].astype(float)
        missing+=int(sum(v<0))
        v[v<0]=np.nan
        v=np.nan_to_num(v-np.nanmean(v))
        if v@v==0:continue
        X.append(v*(1 if a==r["ea"] else -1))
        bim.append([c,s,0,bp,r["ea"],r["nea"]])
        rows.append(int(r["row"])-1)
        idx.append(i);sign.append(orient);blocks.append(int(r["block"]))
    X=np.array(X)
    G=normdiag(X@X.T)
    P=normdiag(A[np.ix_(idx,idx)]*np.outer(sign,sign))
    L,label=compare.extract("EUR",bim)
    B,label2=compare.extract(wide,bim)
    assert np.all(label>0) and np.all(label2>0)
    pos=np.array([int(m[3]) for m in bim])
    banks={"503":G,"Pan":P,"Panq":np.rint(P*127)/127,"EUR":L,"wide":B,
           "boundary":P*(label[:,None]==label[None,:])}
    banks.update({k:v for k,v in transforms(L,pos) if k in ("floor","shrink","load","roundScale")})
    report(kind="selection",chrom=c,matched=len(X),available=len(matches),missing=missing,
           blocks=len(set(blocks)),between=int(sum((label[:,None]!=label[None,:]).ravel())//2))
    for name,M in banks.items():
        t=time.perf_counter()
        e=np.linalg.eigvalsh(M)
        report(kind="matrix",chrom=c,panel=name,minimum=e[0],negative=int(sum(e< -1e-10)),
               cond=e[-1]/e[0] if e[0]>1e-10 else None,rmsPan=np.mean((M-P)**2)**.5,
               eig_s=time.perf_counter()-t)
    for k in (4,6,25,100):
        z=Z[rows,:k]
        ok=np.isfinite(z).all(1)
        ref=P[np.ix_(ok,ok)]@z[ok]
        for name,M in banks.items():
            value=M[np.ix_(ok,ok)]@z[ok]
            report(kind="products",chrom=c,panel=name,k=k,n=int(sum(ok)),missing=int(sum(~np.isfinite(z.ravel()))),
                   rel=np.linalg.norm(value-ref)/np.linalg.norm(ref))
    return P,banks


with (g/"writer.lock").open() as lock:
    fcntl.flock(lock,fcntl.LOCK_SH)
    sha=hashlib.sha256()
    with Zpath.open("rb") as f:
        for i in range(100):
            col=f.read(11968809*8)
            assert len(col)==11968809*8
            sha.update(col)
            if i==24: assert sha.hexdigest()=="9eebec86c40dbf72a7a05c7c7f62bb1e2873f8e6d428c395aa504753cdf8e5a0"
        assert not f.read(1) and sha.hexdigest()=="348264483107e7adf10c7c285a7c913901ff1c14117fffa9b79e3c0b7ff97337"
    Z=np.memmap(Zpath,"<f8","r",shape=(11968809,100),order="F")
    cases={c:region(c,Z) for c in tiles}
    del Z
for c,(P,banks) in cases.items():simulate(c,P,banks)
