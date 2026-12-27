"""Prespecified paired diagnostics. No replication or observed ranking input."""
import os, json, time, subprocess
from pathlib import Path
import numpy as np
from compare import extract, wide
import compare

assert __debug__
q=Path(os.environ["q"])


def report(**data):
    print(json.dumps(data,default=float,allow_nan=False),flush=True)


def normdiag(A):
    d=np.sqrt(A.diagonal())
    assert np.all(d>0)
    B=A/d[:,None]/d[None,:]
    return np.tril(B,-1)+np.tril(B,-1).T+np.eye(len(A))


def transforms(L,pos):
    d,U=np.linalg.eigh(L)
    I=np.eye(len(L))
    yield "raw",L
    for name,t in (("load",.01),("shrink",.05/.95),
                   ("roundScale",2*np.sqrt(len(L)/12)/127)):
        yield name,normdiag(L+t*I)
    for name,e in (("floor",np.maximum(d,.01)),("psd",np.maximum(d,0)),
                   ("retain",d*(d>.05))):
        yield name,normdiag((U*e)@U.T)
    dist=abs(pos[:,None]-pos[None,:])
    yield "taper",L*np.maximum(0,1-dist/250000)
    yield "structured",.95*L+.05*np.exp(-dist/50000)


def axis(c):
    compare.c=c
    src=Path(os.environ["regions"])/c
    subprocess.run(["sha256sum","--quiet","-c","approved"],cwd=src,check=True)
    bim=[r.split() for r in (src/"data.bim").read_text().splitlines()]
    X=np.fromfile(src/"dose","<f8").reshape(128,503)
    M={}
    mask=np.ones(128,bool)
    for p in ("EUR",wide):
        M[p],labels=extract(p,bim)
        mask &= labels>0
    j=np.flatnonzero(mask)
    X=X[j]
    X-=X.mean(1,keepdims=True)
    G=normdiag(X@X.T)
    return (G,{p:A[np.ix_(j,j)] for p,A in M.items()},np.array([int(bim[i][3]) for i in j]),
            np.fromfile(src/"reg","<f8")[j],j,bim)


def assess(A,G,noise,Y,truth):
    t=time.perf_counter()
    d,V=np.linalg.eigh(A)
    elapsed=time.perf_counter()-t
    ok=d>len(A)*np.finfo(float).eps*d[-1]
    ref=np.linalg.eigvalsh(G)
    err=lambda X,Y:np.linalg.norm(X-Y)/np.linalg.norm(Y)
    result=dict(minimum=d[0],negative=int(sum(d< -1e-10)),rank=int(sum(ok)),eig_s=elapsed,
                eig_error=max(abs(d-ref)),distortion=err(A,G),product=err(A@noise,G@noise))
    try: np.linalg.cholesky(A)
    except np.linalg.LinAlgError: result["chol"]=False
    else: result["chol"]=True
    if d[0]<-1e-10:return result
    u=V[:,ok]
    W=u.T/np.sqrt(d[ok,None])
    Q=W.T@W
    Q0=np.linalg.inv(G)
    beta=lambda P:np.eye(len(P))-P/P.diagonal()[:,None]
    wh=W@G@W.T
    result.update(cond=d[-1]/d[ok][0],whiten=err(wh,np.eye(len(u.T))),
                  inverse=err(Y.T@Q@Y,Y.T@Q0@Y),
                  posterior_mse=np.mean((np.linalg.solve(A+np.eye(len(A)),Y)-truth)**2))
    if ok.all():result["conditional"]=err(beta(Q),beta(Q0))
    return result


if __name__=="__main__":
    for c in ("22","1"):
        G,panels,pos,reg,j,bim=axis(c)
        assert np.linalg.eigvalsh(G)[0]>0
        # Independent training and evaluation. L2 posterior risk for unit prior.
        for split,seed in (("train",74139),("test",974139)):
            rng=np.random.default_rng(seed+int(c))
            truth,noise=rng.normal(size=(2,len(G),256))
            Y=G@truth+np.linalg.cholesky(G)@noise
            controls={"FP64":G,"FP32":G.astype("f4").astype(float),
                      "INT16":np.rint(G*32767)/32767,"INT8":np.rint(G*127)/127}
            for p,L in {**controls,**panels}.items():
                for name,A in transforms(L,pos):
                    if name!="raw" and p in ("FP64","FP32","INT16"): continue
                    assert np.max(abs(A-A.T))<1e-12 and np.allclose(A.diagonal(),1)
                    out=assess(A,G,noise,Y,truth)
                    change=np.linalg.norm(A-L)/np.linalg.norm(L)
                    eligible=(out["chol"] and out["rank"]==len(A) and out["cond"]<=1e4
                              and change<=.1 and out["whiten"]<=.5 and out["inverse"]<=.5)
                    report(kind="precision",chrom=c,split=split,panel=p,method=name,
                           change=change,eligible=eligible,**out)
        # Exact collinearity as a separate positive-semidefinite control.
        J=np.r_[np.arange(len(G)),0]
        report(kind="duplicate",chrom=c,rank=np.linalg.matrix_rank(G[np.ix_(J,J)]),n=len(J))
