"""Bounded reader for the released EUR Hail 0.2.64 LZ4HC layout."""
import ctypes, gzip, hashlib, io, json, os, struct, subprocess
from pathlib import Path
import numpy as np

url="https://pan-ukb-us-east-1.s3.amazonaws.com/ld_release/UKBB.EUR.ldadj."
dest=Path(os.environ["q"])/"pan"
assert __debug__
lib=ctypes.CDLL("liblz4.so.1")
receipts={}


def fetch(key):
    path=dest/key.replace("/","_")
    if not path.exists():
        part=path.with_suffix(".partial")
        subprocess.run(["curl","-fsS","--retry","2","--max-filesize","140000000",
                        "-o",str(part),url+key],check=True)
        part.rename(path)
    buf=path.read_bytes()
    receipts[key]=[len(buf),hashlib.sha256(buf).hexdigest()]
    return buf


def decode(key):
    f=io.BytesIO(fetch(key))
    out=bytearray()
    while head:=f.read(8):
        n,m=struct.unpack("<II",head)
        assert 4<n<100000 and 0<m<=32768
        data=f.read(n-4)
        buf=ctypes.create_string_buffer(m)
        assert len(data)==n-4 and lib.LZ4_decompress_safe(data,buf,n-4,m)==m
        out.extend(buf.raw)
    return io.BytesIO(out)


def integer(f):
    n=0
    for i in range(10):
        b=f.read(1)[0]
        n|=(b&127)<<(7*i)
        if b<128: return n
    raise ValueError("invalid LEB128")


def string(f):
    return f.read(integer(f)).decode()


def metadata(key):
    return json.loads(gzip.decompress(fetch("variant.ht/"+key+"metadata.json.gz")))


def variants(i):
    f=decode("variant.ht/rows/parts/"+rows["_partFiles"][i])
    for j in range(counts[i]):
        assert f.read(1)==b"\1"
        mask=f.read(1)[0]
        assert mask in (0,4)
        chrom=string(f)
        pos=integer(f)
        assert integer(f)==2 and f.read(1)==b"\0"
        ref,alt=string(f),string(f)
        rs=string(f) if not mask else ""
        af,=struct.unpack("<d",f.read(8))
        idx=integer(f)
        assert idx==int(ends[i]-counts[i]+j) and 0<=af<=1
        yield idx,chrom,pos,ref,alt,rs,af
    assert f.read()==b"\0"


if __name__=="__main__":
    mat=json.loads(fetch("bm/metadata.json"))
    rows=metadata("rows/")
    tab=metadata("")
    counts=tab["components"]["partition_counts"]["counts"]
    ends=np.cumsum(counts)
    assert mat["nRows"]==mat["nCols"]==ends[-1]==23960350
    assert "Locus(GRCh37)" in tab["table_type"] and tab["hail_version"].startswith("0.2.64")
    g=decode("variant.ht/globals/parts/"+metadata("globals/")["_partFiles"][0])
    assert g.read(1)==b"\1"
    samples=integer(g)
    assert string(g)=="EUR" and g.read()==b"\0"
    size=mat["blockSize"]
    stride=(mat["nRows"]+size-1)//size
    for c,tile in (("22",5584),("1",10)):
        lo=tile*size
        start,last=np.searchsorted(ends,[lo+1,lo+size])
        markers=[r for i in range(start,last+1) for r in variants(i) if lo<=r[0]<lo+size]
        assert len(markers)==size and all(r[1]==c for r in markers)
        part=mat["partFiles"][mat["maybeFiltered"].index(tile*(stride+1))]
        f=decode("bm/parts/"+part)
        n,m,rowmajor=struct.unpack("<ii?",f.read(9))
        assert n==m==size
        A=np.frombuffer(f.read(),"<f8").reshape(n,m,order="C" if rowmajor else "F")
        assert np.isfinite(A).all()
        if np.count_nonzero(np.tril(A,-1))==0: A=A+np.triu(A,1).T
        if np.count_nonzero(np.triu(A,1))==0: A=A+np.tril(A,-1).T
        assert np.max(abs(A-A.T))<1e-10
        diag=A.diagonal()
        assert diag.min()>0 and diag.max()<1.01
        print(json.dumps(dict(chrom=c,tile=tile,samples=samples,min_diag=diag.min(),max_diag=diag.max(),
                              span=markers[-1][2]-markers[0][2],bytes=receipts["bm/parts/"+part][0])),flush=True)
        # Retain exact file coordinates and diagonal values. Reuse compressed input.
        Path(c+".json").write_text(json.dumps(dict(markers=markers,key="bm/parts/"+part)))
    Path("pan.json").write_text(json.dumps(dict(base=url,files=receipts,n=samples),sort_keys=True))
