"""Build the offline explorer from recurrent comparisons, with optional literature links."""

import json
from collections import defaultdict

from common import OUT, ROOT, read, require


def build():
    v = read(OUT / "integrated_variants.tsv.gz").query("Carriers>=2").set_index("VariantID")
    evidence = read(OUT / "matched_events.tsv.gz")
    ev = evidence[evidence.VariantID.isin(v.index)]
    reads = ev[
        (ev.MatchedTPM >= 1)
        & (ev.t_depth >= 20)
        & (ev.t_alt_count >= 5)
        & (ev.t_alt_count >= 0.05 * ev.t_depth)
    ]
    support = reads.groupby("VariantID").size()
    quality = ev.groupby("VariantID").MatchedTPM.agg(["min", "max"])
    support_by_analyte = read(OUT / "recurrent_support.tsv").set_index("VariantID")
    flags = defaultdict(list)
    for row in read(OUT / "literature_checks.tsv").itertuples():
        flags[(row.VariantID, row.HLA, row.Start)].append(row.LiteratureID)
    # Metadata are stored once per allele of DNA. No specimen IDs are embedded.
    ids = {variant: i for i, variant in enumerate(v.index)}
    variants = []
    for name, r in v.iterrows():
        variants.append(
            dict(
                id=name,
                g=r.GeneName,
                p=r.HGVSp_Short[2:],
                protein=r.HGVSp,
                c=r.HGVSc,
                n=int(r.Carriers),
                ge=int(r.CarriersGE1),
                tpm=r.CarrierMedianTPM,
                baseline=r.GeneLevelTPM,
                supported=int(support.get(name, 0)),
                nda=int(support_by_analyte.at[name, "D_GE1"]),
                nwa=int(support_by_analyte.at[name, "W_GE1"]),
                lo=quality.at[name, "min"],
                hi=quality.at[name, "max"],
                canonical=int(r.Canonical),
            )
        )
    model = read(OUT / "affinity_overlap.tsv.gz").set_index(["VariantID", "HLA", "Start"])
    rows = []
    for label in ["I", "II"]:
        pairs = read(OUT / f"all_recurrent_{label}.tsv.gz")
        for r in pairs.itertuples():
            key = (r.VariantID, r.HLA, r.Start)
            a = variants[ids[r.VariantID]]
            a["tx"] = r.ReferenceTranscript
            a["en"] = r.ReferenceProtein
            a["symbol"] = r.GeneID
            exposure = None
            if label == "I":
                rec = model.loc[key]
                exposure = int(rec.MTTrainExact > 0 or rec.WTTrainExact > 0)
            rows.append(
                [
                    ids[r.VariantID],
                    r.HLA,
                    r.Start,
                    r.MutPos,
                    r.WT,
                    r.MT,
                    r.WTRank,
                    r.MTRank,
                    getattr(r, "WTnM", None),
                    getattr(r, "MTnM", None),
                    getattr(r, "Fold", None),
                    getattr(r, "MTPrimeRank", None),
                    getattr(r, "MTCoreStart", None),
                    r.ReferenceMatch,
                    r.SharedScreen,
                    exposure,
                    ",".join(flags.get(key, [])),
                    r.WTScore,
                    r.MTScore,
                    getattr(r, "WTPrimeRank", None),
                    getattr(r, "WTCoreStart", None),
                ]
            )
    data = json.dumps([variants, rows], separators=(",", ":"), allow_nan=False).replace(
        "<", "\\u003c"
    )
    template = (ROOT / "src" / "explorer_template.html").read_text()
    require(template.count("__PAYLOAD__") == 1, "missing data token")
    (ROOT / "explorer.html").write_text(template.replace("__PAYLOAD__", data))
    print("Exported", len(variants), "recurrent variants and", len(rows), "comparisons")


if __name__ == "__main__":
    build()
