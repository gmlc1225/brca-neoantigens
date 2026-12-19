"""Record a fresh GDC discovery snapshot. Routine reruns use the included frozen manifest."""

import argparse
import json
import time
from datetime import UTC, datetime
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from common import CACHE, dump, require, write

ap = argparse.ArgumentParser(description=__doc__)
ap.add_argument("--discover", required=True, action="store_true")
ap.add_argument("--destination", type=Path, default=CACHE / "discovery")
args = ap.parse_args()
dest = args.destination
dest.mkdir(parents=True, exist_ok=True)
api = "https://api.gdc.cancer.gov/"
fields = "file_id,file_name,data_type,experimental_strategy,analysis.workflow_type,analysis.workflow_version,platform,md5sum,file_size,cases.case_id,cases.submitter_id,cases.samples.submitter_id,cases.samples.sample_type,cases.samples.tissue_type,cases.samples.portions.analytes.aliquots.submitter_id"
session = requests.Session()


def query(endpoint, **params):
    for i in range(6):
        try:
            r = session.get(api + endpoint, params=params, timeout=90)
            r.raise_for_status()
            return r.json()
        except (requests.RequestException, ValueError):
            if i == 5:
                raise
            time.sleep(2**i)


status = query("status")
queries = {}
records = []
for kind, data, strategy, workflow in [
    (
        "dna",
        "Masked Somatic Mutation",
        "WXS",
        "Aliquot Ensemble Somatic Variant Merging and Masking",
    ),
    ("rna", "Gene Expression Quantification", "RNA-Seq", "STAR - Counts"),
]:
    options = {
        "cases.project.project_id": "TCGA-BRCA",
        "data_type": data,
        "access": "open",
        "experimental_strategy": strategy,
        "analysis.workflow_type": workflow,
    }
    filt = {
        "op": "and",
        "content": [
            {"op": "in", "content": {"field": k, "value": [v]}} for k, v in options.items()
        ],
    }
    params = dict(filters=json.dumps(filt, separators=(",", ":")), size=5000, fields=fields)
    queries[kind] = params
    obj = query("files", **params)
    require(not obj.get("warnings"), str(obj.get("warnings")))
    hits = obj["data"]["hits"]
    require(len(hits) == obj["data"]["pagination"]["total"], "incomplete result")
    print(kind, len(hits), flush=True)
    for h in hits:
        require(len(h["cases"]) == 1, "multi-case file")
        c = h["cases"][0]
        samples = c["samples"]
        primary = [
            s
            for s in samples
            if s.get("tissue_type") == "Tumor"
            and s.get("sample_type") == "Primary Tumor"
            and s["submitter_id"][13:15] == "01"
        ]
        use = primary[0] if len(primary) == 1 else None
        aliquots = sorted(
            set(
                a["submitter_id"]
                for p in (use or {}).get("portions", [])
                for t in p.get("analytes", [])
                for a in t.get("aliquots", [])
            )
        )
        records.append(
            dict(
                kind=kind,
                case=c["submitter_id"],
                case_uuid=c["case_id"],
                sample=use["submitter_id"] if use else "",
                aliquots=";".join(aliquots),
                sample_types=";".join(sorted(s["sample_type"] for s in samples)),
                n_primary=len(primary),
                file_id=h["file_id"],
                name=h["file_name"],
                md5=h["md5sum"],
                size=h["file_size"],
                strategy=h["experimental_strategy"],
                platform=h["platform"],
                workflow=h["analysis"]["workflow_type"],
                version=h["analysis"].get("workflow_version", "unknown"),
            )
        )
df = pd.DataFrame(records).sort_values(["case", "sample", "kind", "file_id"])
require(df.file_id.is_unique, "duplicate file ID")
ok = df[(df.n_primary == 1) & df.aliquots.ne("")].copy()
ok = ok.sort_values(["case", "sample", "kind", "aliquots", "file_id"])
one = ok.drop_duplicates(["case", "sample", "kind"])
pairs = (
    one.pivot(index=["case", "sample"], columns="kind", values="file_id").dropna().reset_index()
)
pairs = pairs.sort_values(["case", "sample"]).drop_duplicates("case").reset_index(drop=True)
require(
    pairs["case"].is_unique and pairs["sample"].is_unique and len(pairs) > 0,
    "empty or duplicate selection",
)
selected = set(pairs.dna) | set(pairs.rna)
df["disposition"] = np.select(
    [
        df.n_primary.ne(1),
        df.aliquots.eq(""),
        df.file_id.isin(selected),
        df["sample"].isin(pairs["sample"]),
        df["case"].isin(pairs["case"]),
    ],
    ["not_one_primary", "no_aliquot", "selected", "duplicate_file", "other_vial"],
    default="no_exact_pair",
)
print(df.groupby(["kind", "disposition"]).size())
print(df[df.disposition == "selected"].groupby("kind")["size"].agg(["count", "sum", "max"]))
print("versions", df.version.value_counts())
print("multiple aliquots", ok.aliquots.str.contains(";").sum())
write(df, dest / "catalogue.tsv.gz")
write(pairs, dest / "pairs.tsv")
dump(
    dict(api=api, status=status, utc=datetime.now(UTC).isoformat(), queries=queries),
    dest / "gdc.json",
)
