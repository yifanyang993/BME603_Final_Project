import csv
import hashlib
import shutil
import sys
import time
from pathlib import Path
from urllib.request import Request, urlopen


def matches(path, row):
    if not path.is_file() or path.stat().st_size != int(row["bytes"]):
        return False
    digest = hashlib.sha256()
    with path.open("rb") as file:
        for chunk in iter(lambda: file.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest() == row["sha256"]


def retrieve(row, raw):
    # Keep a verified copy; otherwise download up to three times.
    target = raw / row["filename"]
    part = target.with_name(target.name + ".part")
    for attempt in range(3):
        if matches(target, row):
            return
        print(f"Downloading {target.name}")
        try:
            request = Request(row["url"], headers={"User-Agent": "BME603-course-project/1.0"})
            with urlopen(request, timeout=90) as response, part.open("wb") as output:
                shutil.copyfileobj(response, output, length=1 << 20)
            if matches(part, row):
                part.replace(target)
        except OSError:
            time.sleep(2 ** attempt)
    part.unlink(missing_ok=True)


if __name__ == "__main__":
    data = Path(__file__).resolve().parents[1] / "data"
    with (data / "sources.tsv").open() as file:
        entries = list(csv.DictReader(file, delimiter="\t"))
    (data / "raw").mkdir(exist_ok=True)
    for entry in entries:
        if len(sys.argv) == 1 or entry["filename"] in sys.argv[1:]:
            retrieve(entry, data / "raw")
