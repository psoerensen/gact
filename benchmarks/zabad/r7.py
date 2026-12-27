"""Bounded R7 score-moment controls on common nonoverlapping Pan groups."""
import os,sys,hashlib
from pathlib import Path
import numpy as np
from matched import tile
from precision import report, normdiag
import compare

oracle=Path(os.environ["oracle"])
assert hashlib.sha256((oracle/"reference.py").read_bytes()).hexdigest()=="cb8caa3fc24cd80f1504346702f6558835dc5a1dc06862bbd5f2dd2b2ad0220b"
sys.path.insert(0,str(oracle))
from reference import audit
panels=[]
for c in ("22","1"):
    compare.c=c
    A,matches=tile(c)
    idx,s,meta=zip(*matches.values())
    P=normdiag(A[np.ix_(idx,idx)]*np.outer(s,s))
    bim=[[c,r["rsid"],0,r["pos"],r["ea"],r["nea"]] for r in meta]
    L,labels=compare.extract("EUR",bim)
    assert np.all(labels>0)
    for start in range(0,len(L)-31,32):
        ix=slice(start,start+32)
        D=P[ix,ix]
        if np.linalg.eigvalsh(D).min()>1e-5:panels.append((D,L[ix,ix]))
P,L=map(np.stack,zip(*panels))
I=np.eye(32)
m=len(P)*32
bid=np.repeat(np.arange(len(P)),32)
n1,n2=50000,30000
d,V=np.linalg.eigh(L)
F=(V*np.maximum(d,.01)[:,None,:])@V.transpose(0,2,1)
scores={name:(M*M).sum(2).ravel() for name,M in
        dict(Pan=P,Panq=np.rint(P*127)/127,EUR=L,shrink=.95*L+.05*I,
             floor=np.stack([normdiag(a) for a in F])).items()}
for seed in (481091,62501):
    for case,pi,rho in (("matched",1,0),("sparse",.05,0),("overlap",1,.25)):
        rng=np.random.default_rng(seed)
        def pair(c):
            x,y=rng.normal(size=(2,len(P),32,400))
            return np.stack((x,c*x+np.sqrt(1-c*c)*y))
        b=pair(.8)*(rng.random((len(P),32,400))<pi)*np.sqrt(.2/m/pi)
        z=(P@b)*np.sqrt([n1,n2])[:,None,None,None]+np.linalg.cholesky(P)@pair(rho)
        for name,l in scores.items():
            samples=[]
            for x,y in z.reshape(2,m,400).transpose(2,0,1):
                coef,se,_,_=audit(x,y,l,l,n1,np.full(m,n2),m,bid)
                samples.append([*coef,*se])
            a,h,u,v=np.array(samples).T
            assert np.isfinite(samples).all()
            report(kind="R7",case=case,seed=seed,panel=name,n=m,draws=len(a),
                   biasA=a.mean()-rho,biasG=h.mean()-.16,coverageA=np.mean(abs(a-rho)<=1.96*u),
                   coverageG=np.mean(abs(h-.16)<=1.96*v),rejectA=np.mean(abs(a)>1.96*u))
