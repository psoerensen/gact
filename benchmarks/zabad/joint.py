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
    A,matches=tile(c)
    root=Path(os.environ["regions"]).parent/"14503424"
    subprocess.run(["sha256sum","--quiet","-c","approved"],cwd=root,check=True)
    axis_data=np.loadtxt(root/"axis.tsv",skiprows=1)
    dose=np.memmap(root/"eur.bin","i1","r",shape=(len(axis_data),503))
    by_position={int(r["pos"]):rs for rs,(_,_,r) in matches.items()}
    select={int(v[0]):h for h,v in enumerate(axis_data) if v[1]==int(c) and int(v[2]) in by_position}
    bim=[];X=[];rows=[];s=[];labels=[]
    with (Path(os.environ["db"])/"marker/g1000_eur.bim").open() as f:
        for index,line in enumerate(f):
            if index not in select: continue
            ch,rs,cm,bp,a,b=line.split()
            if rs not in matches:continue
            i,t,r=matches[rs]
            assert bp==r["pos"] and {a,b}=={r["ea"],r["nea"]} and ch=="chr"+c
            h=select[index]
            v=dose[h].astype(float)
            if np.min(v)<0 or not v.std():continue
            X.append((v-v.mean())*(1 if a==r["ea"] else -1))
            rows.append(i);s.append(t);labels.append(axis_data[h,4])
            bim.append([c,rs,cm,bp,r["ea"],r["nea"]])
    G=normdiag(np.array(X)@np.array(X).T)
    P=normdiag(A[np.ix_(rows,rows)]*np.outer(s,s))
    banks={"503":G,"Pan":P,"EUR":compare.extract("EUR",bim)[0],"wide":compare.extract(wide,bim)[0]}
    I=np.arange(len(X)//4*4).reshape(-1,4)
    for name,M in banks.items():
        banks[name]=M[I[:,:,None],I[:,None,:]]
    good=np.logical_and.reduce([np.linalg.eigvalsh(M).min(1)>=1e-5 for M in banks.values()])
    ann=np.array(labels)[I[good]]
    report(kind="groups",chrom=c,accepted=int(sum(good)),total=len(I),reg=int(ann.sum()))
    assert np.unique(ann).size==2
    banks={k:M[good] for k,M in banks.items()}
    P=banks["Pan"]
    banks["shrink"]=.95*banks["EUR"]+.05*np.eye(4)
    banks["floor"]=np.stack([dict(transforms(M,np.arange(4)))["floor"] for M in banks["EUR"]])
    for i in range(3):
        rng=np.random.default_rng(271115+i)
        active=rng.random(ann.shape)<.15
        var=1+6*ann
        truth=compare.paired(rng,ann.shape,.6)*np.sqrt(var[...,None]/var.mean()/.15)*active[...,None]
        z=P@truth+np.linalg.cholesky(P)@compare.paired(rng,ann.shape,.25)
        for name,L in banks.items():
            if np.linalg.eigvalsh(L).min()<1e-5:
                report(kind="hold",panel=name,chrom=c)
                continue
            for adaptive in (False,True):
                os.environ["ADAPTIVE_ONLY"]=str(int(adaptive))
                os.environ["LD_LIBRARY_PATH"]=profile+"/lib:"+os.environ["renv"]+"/lib" if adaptive else native
                compare.fit(name,L,z,ann,truth,active,271115+i,"Pan")
            os.environ["LD_LIBRARY_PATH"]=native
