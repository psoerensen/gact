"""Refresh versioned public metadata. Optionally extract a few bounded ZIP members."""

import argparse
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
import struct
from urllib.request import Request, urlopen
import zipfile
import zlib


ROOT = Path(__file__).resolve().parents[1]
SOURCES = ROOT / "website/data/sources"
API = "https://zenodo.org/api/records/"
FILES = {
    "grch37-gwas.csv": "10462496/files/GWAS_information.csv/content",
    "grch38-nygc.tsv": "24292610/files/panel_summary.tsv/content",
}
ANNOTATIONS = [
    "GRCh37_genesplus_annotation.rds", "GRCh38_genesplus_annotation.rds",
    "go.rds", "reactome2ensg.rds", "string2ensg.rds", "stitch2ensg.rds", "drug2ensg.rds",
]


def bounded(url, limit):
    with urlopen(url, timeout=30) as response:
        body = response.read(limit + 1)
    if len(body) > limit:
        raise ValueError(f"{url} exceeds the metadata size limit")
    return body


def fetch_range(url, start, end, size):
    request = Request(url, headers={"Range": f"bytes={start}-{end}"})
    with urlopen(request, timeout=30) as response:
        if response.status != 206 or response.headers.get("Content-Range") != f"bytes {start}-{end}/{size}":
            raise ValueError("The provider did not return the requested bounded byte range")
        body = response.read(end - start + 2)
    if len(body) != end - start + 1:
        raise ValueError("Incomplete byte range")
    return body


def member_bytes(info, range_reader, tail_offset):
    offset = info.header_offset + tail_offset
    header = range_reader(offset, offset + 29)
    if header[:4] != b"PK\x03\x04":
        raise ValueError("Unexpected ZIP header")
    filename, extra = struct.unpack_from("<HH", header, 26)
    start = offset + 30 + filename + extra
    payload = range_reader(start, start + info.compress_size - 1)
    if info.compress_type == zipfile.ZIP_DEFLATED:
        payload = zlib.decompress(payload, -15)
    elif info.compress_type != zipfile.ZIP_STORED:
        raise ValueError("Unsupported ZIP compression")
    if len(payload) != info.file_size or zlib.crc32(payload) != info.CRC:
        raise ValueError(f"ZIP CRC differs for {info.filename}")
    return payload


def main(output):
    SOURCES.mkdir(parents=True, exist_ok=True)
    for name, resource in FILES.items():
        (SOURCES / name).write_bytes(bounded(API + resource, 10000))
    archive = json.loads(bounded(API + "14238575", 100000))["files"][0]
    size = archive["size"]
    offset = size - 262144

    def read_range(start, end):
        return fetch_range(archive["links"]["self"], start, end, size)

    with zipfile.ZipFile(BytesIO(read_range(offset, size - 1))) as index:
        rows = [{"file": info.filename, "bytes": info.file_size} for info in index.infolist() if not info.is_dir()]
        (SOURCES / "grch37-annotation-members.json").write_text(json.dumps(rows, indent=2) + "\n", encoding="utf-8")
        if output is not None:
            output.mkdir(parents=True, exist_ok=True)
            members = [index.getinfo(name) for name in ANNOTATIONS]
            if sum(item.file_size for item in members) > 8 * 1024**2:
                raise ValueError("Selected members exceed the 8 MiB extraction limit")
            for item in members:
                payload = member_bytes(item, read_range, offset)
                (output / item.filename).write_bytes(payload)
                print(item.filename, len(payload), sha256(payload).hexdigest())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--annotation-scratch", type=Path, help="directory for up to 8 MiB of selected RDS members")
    args = parser.parse_args()
    main(args.annotation_scratch)
