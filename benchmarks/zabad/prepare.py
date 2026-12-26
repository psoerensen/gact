"""One-time conversion of verified Zarr v2 UKB archives. No analysis dependency."""
from decimal import Decimal
import csv
import gzip
import hashlib
import json
import os
from collections import Counter
from pathlib import Path
import sys
import numpy as np
import numcodecs as nc

nc.blosc.set_nthreads(1)
root = Path(os.environ["db"]) / "marker/liftover-grch37-grch38"
matrix = Path(os.environ["g"]) / "collection/gstat/matrix"
lift = json.loads((root / "manifest.json").read_text())
assert lift["source_build"] == "GRCh37" and lift["build"] == "GRCh38"
sizes = dict(EUR=362446, AFR=6255, AMR=987, CSA=8284, EAS=2700, MID=1567)


def digest(path, algo="sha256"):
    h = hashlib.new(algo)
    with path.open("rb") as f:
        for buf in iter(lambda: f.read(4 << 20), b""):
            h.update(buf)
    return h.hexdigest()


def chunks(path):
    meta = json.loads((path / ".zarray").read_text())
    assert meta["zarr_format"] == 2 and meta["compressor"]["id"] == "blosc"
    n, = meta["shape"]
    width, = meta["chunks"]
    for i, start in enumerate(range(0, n, width)):
        payload = nc.blosc.decompress((path / str(i)).read_bytes())
        if meta["filters"]:
            assert meta["filters"] == [{"id": "vlen-utf8"}]
            x = nc.VLenUTF8().decode(payload)
        else:
            x = np.frombuffer(payload, dtype=meta["dtype"])
        assert len(x) == width
        yield x[:min(width, n-start)]


def backbone():
    # Keep a reusable per-chromosome byte range index, not another marker table.
    path = matrix / "markers.tsv"
    out = {}
    with path.open("rb") as f:
        assert f.readline().strip() == b"rsids\tchr\tpos\tea\tnea"
        last = None
        offset = f.tell()
        for row, line in enumerate(f, 1):
            c = line.split(b"\t", 2)[1].decode()
            if c != last:
                assert c not in out
                out[c] = [row, offset, 0]
                last = c
            out[c][2] += 1
            offset += len(line)
    assert row == 11968809
    return out


def mapping(c, region):
    path = root / ("chr" + c + ".tsv.gz")
    info, = [x for x in lift["chromosomes"] if x["chromosome"] == c]
    assert digest(path, "md5") == info["md5"]
    first, offset, count = region
    target = {}
    with (matrix / "markers.tsv").open("rb") as f:
        f.seek(offset)
        for i in range(count):
            rs, chrom, pos, ea, nea = f.readline().decode().strip().split("\t")
            assert chrom == c and rs not in target
            coordinate = Decimal(pos)
            assert coordinate == int(coordinate)
            target[rs] = (str(int(coordinate)), ea, nea, first+i)
    result = {}
    with gzip.open(path, "rt") as f:
        next(f)
        for line in f:
            chrom, pos, ref, alt, dest, nea, ea, rev, rs = line.strip().split("\t")
            assert chrom == c and target[rs][:3] == (dest, ea, nea), (chrom, c, target[rs][:3],dest,ea,nea,rs)
            key = (int(pos), ref, alt)
            assert key not in result
            result[key] = (rs, target[rs][3], dest, ea, nea, rev)
    return result


def convert(panel, c, lookup, source):
    root = Path("raw") / panel
    if panel == "EUR_18m_variants":
        root = root / "int8"
    d = root / ("chr_" + c)
    a = json.loads((d / ".zattrs").read_text())
    ancestry = panel.split("_")[0]
    assert a["Ancestry"] == ancestry and a["Genome build"] == "GRCh37"
    assert str(a["Chromosome"]) == c and a["LD estimator"] == "block"
    out = Path("aligned") / panel / c
    out.parent.mkdir(parents=True, exist_ok=True)
    if out.exists():
        receipt = json.loads((out / "manifest.json").read_text())
        assert receipt["archive_sha256"] == source
        for file, sha in receipt["sha256"].items():
            assert digest(out / file) == sha
        return
    stage = out.with_name(c + ".partial")
    stage.mkdir(exist_ok=True)
    ids, bp, a1, a2 = [np.concatenate(list(chunks(d / "metadata" / k)))
                       for k in ("snps", "bp", "a1", "a2")]
    ptr = np.concatenate(list(chunks(d / "matrix/indptr")))
    n = len(ids)
    assert len(bp) == len(a1) == len(a2) == n and len(ptr) == n+1 and ptr[0] == 0
    assert np.all(np.diff(bp) >= 0) and np.all(np.diff(ptr) >= 0)
    end = np.flatnonzero(np.diff(ptr) == 0) + 1
    assert end[-1] == n
    bounds = a["Estimator properties"]["LD blocks"]
    spectrum = a.get("Spectral properties", {}).get("Eigenvalues per block")
    if spectrum:
        assert np.array_equal(end, spectrum["block_end"])
    freq = Counter(ids)
    qc = Counter()
    seen = set()
    data = iter(chunks(d / "matrix/data"))
    buf = np.empty(0, dtype=np.int8)
    total = start = offset = retained = 0
    with (stage / "markers.tsv").open("w") as mf, (stage / "blocks.tsv").open("w") as bf, (stage / "r.i8").open("wb") as f:
        markers = csv.writer(mf, delimiter="\t", lineterminator="\n")
        blocks = csv.writer(bf, delimiter="\t", lineterminator="\n")
        markers.writerow("rsid row pos ea nea source_index source_bp sign reversed block".split())
        blocks.writerow("block source_first source_last bp_start bp_end first count offset".split())
        for b, stop in enumerate(end, 1):
            stop = int(stop)
            assert np.array_equal(np.diff(ptr[start:stop+1]), np.arange(stop-start-1,-1,-1))
            candidates = [(lo,hi) for lo,hi in bounds if lo <= bp[start] and bp[stop-1] <= hi]
            assert len(candidates)==1, (c,b,bp[start],bp[stop-1])
            lo,hi = candidates[0]
            kept, signs = [], []
            for j in range(start,stop):
                rs, p, x, y = ids[j], int(bp[j]), a1[j], a2[j]
                if freq[rs] != 1:
                    qc["duplicate_id"] += 1
                    continue
                if x+y in ("AT","TA","CG","GC"):
                    qc["ambiguous"] += 1
                    continue
                if len(x)!=1 or len(y)!=1 or x not in "ACGT" or y not in "ACGT" or x==y:
                    qc["unsupported"] += 1
                    continue
                direct, swapped = lookup.get((p,y,x)), lookup.get((p,x,y))
                if (direct is None) == (swapped is None):
                    qc["unresolved"] += 1
                    continue
                mapped, row, pos, ea, nea, rev = direct or swapped
                if mapped != rs:
                    qc["id_mismatch"] += 1
                    continue
                assert row not in seen
                seen.add(row)
                sign = 1 if direct else -1
                qc["flipped" if swapped else "direct"] += 1
                kept.append(j)
                signs.append(sign)
                markers.writerow((rs,row,pos,ea,nea,j+1,p,sign,rev,b))
            k = len(kept)
            blocks.writerow((b,start+1,stop,lo,hi,retained+1,k,offset))
            kept = np.asarray(kept,dtype=np.int64)
            signs = np.asarray(signs,dtype=np.int8)
            # Stream consecutive upper-triangle rows. Retain only aligned pairs.
            i = 0
            for j in range(start,stop):
                length = stop-j-1
                if length > len(buf):
                    chunk = next(data)
                    assert chunk.dtype == np.int8 and not np.any(chunk == -128)
                    buf = np.concatenate((buf,chunk))
                assert len(buf)>=length
                if i < k and kept[i]==j:
                    values = buf[kept[i+1:]-j-1]*signs[i]*signs[i+1:]
                    f.write(values.tobytes())
                    i += 1
                buf = buf[length:]
                total += length
            assert i == k
            offset += k*(k-1)//2
            retained += k
            start = stop
    assert total == ptr[-1] and not len(buf) and next(data,None) is None
    assert offset == (stage / "r.i8").stat().st_size and retained>0
    assert sum(qc.values()) == n
    meta = dict(format="packed-ld-v1", panel=panel, chromosome=int(c), ancestry=ancestry,
                source_build="GRCh37", build="GRCh38", scale=127, source_n=a["Sample size"],
                advertised_n=sizes[ancestry], source_variants=n, retained=retained,
                blocks=len(end), codes=offset, qc=dict(qc), archive_sha256=source,
                liftover_md5=next(x["md5"] for x in lift["chromosomes"] if x["chromosome"]==c), attrs_sha256=digest(d / ".zattrs"),
                sha256={k:digest(stage / k) for k in ("markers.tsv","blocks.tsv","r.i8")})
    (stage / "manifest.json").write_text(json.dumps(meta,sort_keys=True,indent=2,default=int))
    stage.rename(out)
    print(panel,c,n,retained,offset,dict(qc),flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    index = Path("manifests/backbone.json")
    if not index.exists():
        index.write_text(json.dumps(dict(sha=digest(matrix/"markers.tsv"),index=backbone())))
    receipt = json.loads(index.read_text())
    assert receipt["sha"] == digest(matrix/"markers.tsv")
    for chrom in os.getenv("CHROMOSOMES","22 1 "+" ".join(map(str,range(2,22)))).split():
        lift_rows = mapping(chrom,receipt["index"][chrom])
        for name in sys.argv[1:]:
            sha = Path("manifests",name+".tar.gz.sha256").read_text().split()[0]
            convert(name,chrom,lift_rows,sha)
        del lift_rows
