"""Download only frozen GDC pairs. Every cached input is rechecked before reuse."""

import argparse
import concurrent.futures as cf
import threading
import time
from datetime import UTC, datetime

import requests
from common import CACHE, MAN, read, require, sha

ap = argparse.ArgumentParser(description=__doc__)
ap.add_argument("--workers", type=int, default=4, choices=range(1, 9))
ap.add_argument("--offline", action="store_true")
args = ap.parse_args()
cat = read(MAN / "catalogue.tsv.gz")
pair = read(MAN / "pairs.tsv")
jobs = cat[cat.disposition.eq("selected")].sort_values(["kind", "file_id"])
require(set(jobs.file_id) == set(pair.rna) | set(pair.dna), "pair list mismatch")
for d in ("dna", "rna"):
    (CACHE / d).mkdir(exist_ok=True)
local = threading.local()


def fetch(row):
    dest = CACHE / row.kind / row.file_id

    def ok(f):
        return f.is_file() and f.stat().st_size == row.size and sha(f, "md5") == row.md5

    if ok(dest):
        return
    require(not args.offline, "missing or corrupt " + str(dest))
    if not hasattr(local, "session"):
        local.session = requests.Session()
    temp = dest.with_suffix(".part")
    for i in range(7):
        try:
            with local.session.get(
                "https://api.gdc.cancer.gov/data/" + row.file_id, timeout=(15, 110), stream=True
            ) as r:
                r.raise_for_status()
                with temp.open("wb") as h:
                    for b in r.iter_content(262144):
                        h.write(b)
            require(ok(temp), "wrong MD5 or size")
            temp.replace(dest)
            return
        except (requests.RequestException, OSError, ValueError) as err:
            if i == 6:
                raise
            if i > 2:
                print(row.file_id, "retry", i + 1, str(err)[:120], flush=True)
            time.sleep(min(60, 2 ** (i + 1)))


print("Start", datetime.now(UTC), len(jobs), "files", flush=True)
failures = []
with cf.ThreadPoolExecutor(args.workers) as pool:
    tasks = {pool.submit(fetch, row): row for row in jobs.itertuples()}
    for n, t in enumerate(cf.as_completed(tasks), 1):
        try:
            t.result()
        except (requests.RequestException, OSError, ValueError) as e:
            failures.append(tasks[t].file_id)
            print("Failed", failures[-1], str(e)[:160], flush=True)
        if n % 100 == 0:
            print(n, datetime.now(UTC), flush=True)
require(not failures, "Failed UUIDs " + str(failures))
print("Verified all files", len(jobs), "bytes", jobs["size"].sum(), datetime.now(UTC))
