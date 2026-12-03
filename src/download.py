"""Fetch and verify the four versioned inputs, or verify existing local copies.

With file names as arguments, only those inputs from data/sources.tsv are handled.
"""
import csv
import hashlib
from pathlib import Path
import sys
import tempfile
from urllib.request import Request, urlopen
import shutil
import time

DATA = Path(__file__).resolve().parents[1] / "data"


def matches(path, row):
    if not path.is_file() or path.stat().st_size != int(row["bytes"]):
        return False
    digest = hashlib.sha256()
    with path.open("rb") as file:
        for chunk in iter(lambda: file.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest() == row["sha256"]


def retrieve(row):
    target = DATA / "raw" / row["filename"]
    if matches(target, row):
        print(f"Verified {target.name}")
        return
    for attempt in range(3):
        with tempfile.NamedTemporaryFile(dir=target.parent, delete=False) as temp:
            path = Path(temp.name)
        try:
            request = Request(row["url"], headers={"User-Agent": "BME603-course-project/1.0"})
            with urlopen(request, timeout=90) as response, path.open("wb") as output:
                shutil.copyfileobj(response, output, length=1024 * 1024)
            if not matches(path, row):
                raise ValueError(f"Size or SHA-256 mismatch for {target.name}")
            path.replace(target)
            print(f"Downloaded and verified {target.name}")
            return
        except (OSError, ValueError):
            if attempt == 2:
                raise
            time.sleep(2**attempt)
        finally:
            path.unlink(missing_ok=True)


if __name__ == "__main__":
    with (DATA / "sources.tsv").open() as file:
        entries = list(csv.DictReader(file, delimiter="\t"))
    wanted = set(sys.argv[1:])
    unknown = wanted - {entry["filename"] for entry in entries}
    if unknown:
        sys.exit("Not listed in data/sources.tsv: " + ", ".join(sorted(unknown)))
    (DATA / "raw").mkdir(exist_ok=True)
    for entry in entries:
        if not wanted or entry["filename"] in wanted:
            retrieve(entry)
