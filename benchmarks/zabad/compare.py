"""Bounded paired qualification on owner-frozen regional inputs."""
import csv, json, os, sys, subprocess, time
from pathlib import Path
import numpy as np

controls = Path(os.environ["controls"])
sys.path.insert(0,str(controls.parent))
from score_likelihood import project
base = Path(os.environ["w"])/"aligned"
wide = "EUR_18m_variants"


def emit(kind, **data):
    print(json.dumps(dict(kind=kind,chrom=c,**data),allow_nan=False,default=float),flush=True)


def extract(panel, bim):
    d = base/panel/c
    wanted = {row[1]:row for row in bim}
    assert len(wanted)==len(bim)
    blocks = np.loadtxt(d/"blocks.tsv",skiprows=1,dtype=np.int64)
    found = {}
    with open(d/"markers.tsv") as f:
        for i,row in enumerate(csv.DictReader(f,delimiter="\t")):
            key=row["rsid"]
            if key not in wanted: continue
            ch,_,_,bp,a,b=wanted[key]
            assert ch in (c,"chr"+c) and int(bp)==int(row["pos"])
            assert {a,b}=={row["ea"],row["nea"]}
            block=int(row["block"])
            _,_,_,_,_,first,n,offset=blocks[block-1]
            found[key]=(block,i+1-first,n,offset,1 if a==row["ea"] else -1)
    q=np.memmap(d/"r.i8","i1","r")
    L=np.eye(len(bim))
    labels=np.zeros(len(bim),int)
    for i,(_,key,*_) in enumerate(bim):
        if key not in found: continue
        block,j,n,off,s=found[key]
        labels[i]=block
        for h in range(i):
            if labels[h]!=block: continue
            _,k,_,_,t=found[bim[h][1]]
            a,b=sorted([j,k])
            assert 0<=a<b<n
            L[h,i]=L[i,h]=int(q[off+a*(2*n-a-1)//2+b-a-1])*s*t/127
    emit("coverage",panel=panel,n=len(found))
    return L,labels


def kernel(L,X):
    n,k=X.shape
    codes=np.rint(127*L[np.triu_indices(n,1)]).astype("i1")
    proc=subprocess.run(["./kernel",str(n),str(k)],input=codes.tobytes()+X.astype("<f8").tobytes(),
                        capture_output=True,check=True)
    y,z,s,u=np.split(np.frombuffer(proc.stdout,"<f8"),[n*k,2*n*k,2*n*k+n])
    a,b,size=map(float,proc.stderr.split())
    ref=(L@X).ravel()
    errors=[np.max(abs(y-ref)),np.max(abs(z-ref)),np.max(abs(s-(L*L).sum(1))),np.max(abs(u+.25*L[:,n//2]))]
    assert np.all(np.array(errors)<[1e-9,1e-4,1e-9,1e-12])
    emit("kernel",n=n,k=k,packed_s=a,csr_s=b,packed_bytes=codes.size,csr_bytes=size,errors=errors)


def paired(rng,shape,rho):
    z=rng.normal(size=shape+(2,))
    z[...,1]=rho*z[...,0]+np.sqrt(1-rho*rho)*z[...,1]
    return z


def fit(panel,L,Z,ann,truth,active,seed,cell):
    d,F,W,T,U,err=project(L,Z)
    if os.getenv("ADAPTIVE_ONLY")=="1":
        cmd=[os.environ["renv"]+"/bin/Rscript","--vanilla",
             str(Path(__file__).with_name("adaptive.R")),str(L.shape[1]),str(len(L))]
        raw=b"".join(v.astype("<f8").tobytes() for v in (L,Z[...,0],ann,active))
        brier,reg,bg,converged=map(float,subprocess.check_output(cmd,input=raw).split())
        emit("adaptive",panel=panel,cell=cell,seed=seed,brier=brier,
             regulatory=reg,background=bg,converged=converged)
        return
    raw=L.astype("<f8").tobytes()+Z.astype("<f8").tobytes()
    cov=subprocess.check_output(["./covariance",str(L.shape[1]),str(len(L))],input=raw)
    H,A=map(float,cov.split())
    emit("ldsc",panel=panel,cell=cell,seed=seed,H=H,A=A)
    sweeps=int(os.getenv("SWEEPS","120"))
    for mode in ("eigen","csr","R","RC"):
        parts=[L,F.transpose(0,2,1),W.reshape(-1,2).T,Z.reshape(-1,2).T,
               U if mode=="csr" else T,np.eye(2),ann]
        cmd=[str(controls/"joint"),str(L.shape[1]),str(len(L)),mode,str(seed),"0.15",str(sweeps)]
        data=b"".join(np.asarray(v,"<f8").tobytes() for v in parts)
        a=np.fromstring(subprocess.check_output(cmd,input=data),sep=" ")
        assert len(a)==16+2*Z.size and np.isfinite(a).all()
        if mode=="eigen": ref=a[1:]
        h=a[1:16].reshape(3,5)
        mu,pip=a[16:].reshape(*Z.shape,2).transpose(3,0,1,2)
        emit("joint",panel=panel,cell=cell,seed=seed,mode=mode,seconds=a[0],sweeps=sweeps,
             A=a[1],H=a[6],rg=a[11],rhat=h[:,3].max(),ess=h[:,4].min(),
             coverage=bool(a[2]<=.25<=a[3]),mse=np.mean((mu-truth)**2),
             brier=np.mean((pip-active[...,None])**2),quad_error=err,
             delta=np.max(abs(a[1:]-ref)) if mode=="csr" else None)


def run():
    d=Path(os.environ["regions"])/c
    bim=[line.split() for line in (d/"data.bim").read_text().splitlines()]
    X=np.fromfile(d/"dose","<f8").reshape(128,503)
    assert np.all((X>=0)&(X<=2))
    Z=np.fromfile(d/"z","<f8").reshape(102,128).T
    ann=np.fromfile(d/"reg","<f8")
    # The dense annotation engine requires bitwise symmetry. Form the
    # standardized Gram once and check it against the Pearson reference.
    centered=X-X.mean(axis=1,keepdims=True)
    unit=centered/np.linalg.norm(centered,axis=1,keepdims=True)
    L=unit@unit.T
    assert np.max(abs(L-np.corrcoef(X)))<1e-13
    L=np.tril(L,-1)+np.tril(L,-1).T+np.eye(len(X))
    refs={"503":L,"503q":np.rint(L*127)/127}
    good=np.ones(128,bool)
    for panel in ("EUR",wide):
        refs[panel],labels=extract(panel,bim)
        good &= labels>0
    ix=np.flatnonzero(good)
    assert len(ix)>=8
    for name,M in refs.items():
        R=M[np.ix_(ix,ix)]
        r=R[np.triu_indices(len(ix),1)]
        if name=="503": baseline=r
        t=time.perf_counter()
        e=np.linalg.eigvalsh(R)
        emit("dense",panel=name,n=len(ix),min=e.min(),max=e.max(),negative=(e<0).sum(),
             eig_s=time.perf_counter()-t,cor=np.corrcoef(r,baseline)[0,1],
             rmse=np.mean((r-baseline)**2)**.5,shift_to_1e5=max(0,1e-5-e.min()))
        if name=="EUR":
            for k in (1,4,6,25,100): kernel(R,Z[ix,:k])
    groups=[b[good[b]] for b in np.arange(128).reshape(16,8)]
    I=np.array([b[:4] for b in groups if len(b)>=4])
    assert len(I)>1
    mats={name:M[I[:,:,None],I[:,None,:]] for name,M in refs.items()}
    keep=np.logical_and.reduce([np.linalg.eigvalsh(M).min(1)>=1e-5 for M in mats.values()])
    I=I[keep]
    assert len(I)>1
    emit("blocks",accepted=len(I),total=16)
    for name,M in mats.items():
        mats[name]=M[keep]
        for label,j in (("pan",4),("kaiser",100)):
            _,_,W,_,_,err=project(M[keep],Z[I,j:j+2])
            emit("sensitivity",panel=name,source=label,whitened_corr=np.corrcoef(W.reshape(-1,2).T)[0,1],error=err)
    for i in range(int(os.getenv("REPLICATES","12"))):
        seed=271115+i
        rng=np.random.default_rng(seed)
        active=rng.random(I.shape)<.15
        var=1+6*ann[I]
        theta=paired(rng,I.shape,.6)*np.sqrt(var[...,None]/var.mean()/.15)*active[...,None]
        noise=paired(rng,I.shape,.25)
        for cell in ("503","EUR"):
            G=mats[cell]
            z=G@theta+np.linalg.cholesky(G)@noise
            for name,M in mats.items():
                fit(name,M,z,ann[I],theta,active,seed,cell)


if not __debug__: raise RuntimeError("Enable assertions")
if __name__=="__main__":
    for c in ("22","1"):
        run()
