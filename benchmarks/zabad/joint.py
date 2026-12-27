"""Exercise unchanged R-MT2, gcorr and profile-capable adaptive controls."""
import os, subprocess
from pathlib import Path
import numpy as np
from matched import tile
from precision import axis, normdiag, transforms, report, wide
import compare

assert __debug__
sdk=Path(os.environ["sdk"])
compiler=Path.home()/"miniconda3/envs/gsuite/bin/x86_64-conda-linux-gnu-c++"
subprocess.run([compiler,"-std=c++17","-O3","-I"+str(sdk/"include"),
                Path(__file__).with_name("covariance.cpp"),"-L"+str(sdk/"lib"),
                "-lgcorr","-lgsolve","-lgmat","-o","covariance"],check=True)
os.environ["SWEEPS"]="1500"
native=os.environ["LD_LIBRARY_PATH"]
profile=os.environ["profile_sdk"]
os.environ["R_LIBS_USER"]=profile+"/../rlib"
for c in ("22","1"):
    compare.c=c
    G,panels,pos,reg,j,bim=axis(c)
    A,matches=tile(c)
    ids=[];s=[];rows=[]
    for h,k in enumerate(j):
        ch,rs,_,bp,a,b=bim[k]
        if rs not in matches:continue
        i,t,r=matches[rs]
        assert int(bp)==int(r["pos"]) and {a,b}=={r["ea"],r["nea"]}
        ids.append(h);s.append(t*(1 if a==r["ea"] else -1));rows.append(i)
    ix=np.ix_(ids,ids)
    P=normdiag(A[np.ix_(rows,rows)]*np.outer(s,s))
    banks={"503":G[ix],"Pan":P,"EUR":panels["EUR"][ix],"wide":panels[wide][ix]}
    banks.update({k:v for k,v in transforms(banks["EUR"],pos[ids]) if k in ("shrink","floor")})
    ann=reg[ids][None,:]
    for i in range(3):
        rng=np.random.default_rng(271115+i)
        active=rng.random(ann.shape)<.15
        var=1+6*ann
        truth=compare.paired(rng,ann.shape,.6)*np.sqrt(var[...,None]/var.mean()/.15)*active[...,None]
        z=P@truth+np.linalg.cholesky(P)@compare.paired(rng,ann.shape,.25)
        for name,L in banks.items():
            if np.linalg.eigvalsh(L)[0]<1e-5:
                report(kind="hold",panel=name,chrom=c)
                continue
            for adaptive in (False,True):
                os.environ["ADAPTIVE_ONLY"]=str(int(adaptive))
                os.environ["LD_LIBRARY_PATH"]=profile+"/lib:"+os.environ["renv"]+"/lib" if adaptive else native
                compare.fit(name,L[None,:,:],z,ann,truth,active,271115+i,"Pan")
            os.environ["LD_LIBRARY_PATH"]=native
