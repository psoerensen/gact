"""Independently compare native Zarr rows to their GRCh38 projections."""
import csv, json, os
from pathlib import Path
import numpy as np
from prepare import chunks, digest, nc

root=Path(os.environ["w"])
receipt=json.loads((root/"manifests/packed-v1.json").read_text())
assert __debug__


def spectrum(A,**info):
    assert np.array_equal(A,A.T) and np.all(A.diagonal()==1)
    e=np.linalg.eigvalsh(A)
    tol=len(A)*np.finfo(float).eps*e[-1]
    try:
        np.linalg.cholesky(A)
        chol=True
    except np.linalg.LinAlgError:
        chol=False
    print(json.dumps(dict(**info,n=len(A),neg=int(sum(e < -tol)),rank=int(sum(abs(e)>tol)),
                          chol=chol,condition=e[-1]/e[0] if e[0]>tol else None,
                          quantiles=np.quantile(e,[0,.01,.1,.5,.9,.99,1]).tolist())),flush=True)


def audit(panel,c,sha):
    d=root/"aligned"/panel/c
    assert digest(d/"manifest.json")==sha
    meta=json.loads((d/"manifest.json").read_text())
    for name,h in meta["sha256"].items():
        assert digest(d/name)==h
    raw=root/"raw"/panel
    raw=(raw/"int8" if panel.endswith("variants") else raw)/("chr_"+c)
    assert digest(raw/".zattrs")==meta["attrs_sha256"]
    blocks=np.loadtxt(d/"blocks.tsv",skiprows=1,dtype=np.int64)
    ptr=np.concatenate(list(chunks(raw/"matrix/indptr"))).astype(np.int64)
    codes=np.memmap(d/"r.i8","i1","r")
    matrix=raw/"matrix/data"
    spec=json.loads((matrix/".zarray").read_text())
    assert spec["dtype"]=="|i1" and ptr[-1]==spec["shape"][0]
    width=spec["chunks"][0]
    first=offset=0
    for b,start,end,lo,hi,row,n,off in blocks:
        assert start==first+1 and off==offset
        assert np.array_equal(np.diff(ptr[start-1:end+1]),np.arange(end-start,-1,-1))
        first=end
        offset+=n*(n-1)//2
    assert first==len(ptr)-1 and offset==len(codes)
    assert codes.min()>=-127
    # Choose the first block with 128 aligned markers, before viewing spectra.
    b,start,end,lo,hi,row,n,off=next(t for t in blocks if t[6]>=128)
    with (d/"markers.tsv").open() as f:
        import itertools
        markers=list(itertools.islice(csv.DictReader(f,delimiter="\t"),int(row-1),int(row+127)))
    j=np.array([int(m["source_index"])-1 for m in markers])
    sign=np.array([int(m["sign"]) for m in markers])
    assert np.all(np.diff(j)>0) and start-1<=j[0]<=j[-1]<end
    def prefix(key):
        a=[]
        for x in chunks(raw/"metadata"/key):
            a.extend(x)
            if len(a)>j[-1]: break
        return np.asarray(a)[j]
    snps,bp,a1,a2=map(prefix,("snps","bp","a1","a2"))
    for i,m in enumerate(markers):
        assert snps[i]==m["rsid"] and bp[i]==int(m["source_bp"])
        pair=a1[i]+a2[i]
        if m["reversed"] in ("TRUE","1","True"): pair=pair.translate(str.maketrans("ACGT","TGCA"))
        assert pair[::sign[i]]==m["ea"]+m["nea"],m["reversed"]
    x,y=np.triu_indices(128,1)
    index=ptr[j[x]]+j[y]-j[x]-1
    v=np.empty(len(x),dtype="i1")
    for k in np.unique(index//width):
        z=np.frombuffer(nc.blosc.decompress((matrix/str(k)).read_bytes()),"i1")
        mask=index//width==k
        v[mask]=z[index[mask]%width]
    projected=codes[off+x*(2*n-x-1)//2+y-x-1]
    assert np.array_equal(v*sign[x]*sign[y],projected)
    A=np.eye(128)
    A[x,y]=A[y,x]=v/127.
    spectrum(A,panel=panel,chrom=c,block=int(b),origin="source",zeros=int(sum(v==0)))
    if n<=1024:
        M=np.eye(n)
        ix=np.triu_indices(n,1)
        M[ix]=M.T[ix]=codes[off:off+n*(n-1)//2]/127.
        spectrum(M,panel=panel,chrom=c,block=int(b),origin="complete")


if __name__=="__main__":
    for c in ("22","1"):
        for i,p in enumerate(("EUR","EUR_18m_variants","EAS"),1):
            f=root/"runs/14506955"/(c+"-"+str(i)+".f64")
            assert digest(f)+"  "+f.name in (f.parent/"verified").read_text()
            spectrum(np.fromfile(f,"<f8").reshape(512,512),panel=p,chrom=c,origin="replay")
    for panel,r in receipt["panels"].items():
        for c,h in r["chromosomes"].items():
            audit(panel,c,h)
