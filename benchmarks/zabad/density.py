"""Nested marker-density and precision controls on official Pan EUR tiles."""
import os, subprocess, time
from pathlib import Path
import numpy as np
from matched import tile
from precision import report, normdiag, wide
import compare

assert __debug__
header=Path(os.environ["w"])/"runs/gmat-3ac93c9"
sdk=Path(os.environ["sdk"])
compiler=Path.home()/"miniconda3/envs/gsuite/bin/x86_64-conda-linux-gnu-c++"
import hashlib
assert hashlib.sha256((header/"packed_ld.hpp").read_bytes()).hexdigest()=="2ffb455056bbe3dfe2c4e2f482eefa98371f9b8b83869dd7cbc9991357585af5"
subprocess.run([compiler,"-std=c++17","-O3","-I"+str(sdk/"include"),"-I"+str(header),
                Path(__file__).with_name("kernel.cpp"),"-L"+str(sdk/"lib"),
                "-lgmat","-lgbits","-o","kernel"],check=True)
for c in ("22","1"):
    compare.c=c
    _,hm=tile(c)
    A,large=tile(c,wide)
    for density,subset in (("nested",[s for s in large if s in hm]),("wide",list(large))):
        markers=[large[s] for s in subset]
        idx,sign,meta=zip(*markers)
        bim=[[c,r["rsid"],0,r["pos"],r["ea"],r["nea"]] for r in meta]
        L,labels=compare.extract(wide,bim)
        assert np.all(labels>0)
        P=normdiag(A[np.ix_(idx,idx)]*np.outer(sign,sign))
        rng=np.random.default_rng(62501)
        X=rng.normal(size=(len(P),100))
        Y=P@X
        for k in (1,100):compare.kernel(L,X[:,:k])
        for method in ("Pan","FP32","INT16","INT8","boundary","boundaryINT8","Zabad"):
            if method=="Pan":M=P
            if method=="FP32":M=P.astype("f4").astype(float)
            if method=="INT16":M=np.rint(P*32767)/32767
            if method=="INT8":M=np.rint(P*127)/127
            if method=="boundary":M=P*(labels[:,None]==labels[None,:])
            if method=="boundaryINT8":M=np.rint(M*127)/127
            if method=="Zabad":M=L
            t=time.perf_counter()
            e=np.linalg.eigvalsh(M)
            tol=len(P)*np.finfo(float).eps*e[-1]
            report(kind="density",chrom=c,scope=density,panel=method,n=len(P),
                   negative=int(sum(e< -tol)),rank=int(sum(abs(e)>tol)),minimum=e[0],
                   eig_s=time.perf_counter()-t,product=np.linalg.norm(M@X-Y)/np.linalg.norm(Y),
                   rms=np.mean((P-M)**2)**.5)
