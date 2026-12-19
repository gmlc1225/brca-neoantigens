"""Prespecified exploratory rules, independent of sample size and identity."""


def gates(df, k):
    """Incremental predicates. Later stages require the same window and HLA."""
    if k == 9:
        gates = {
            "presentation": df.MTRank.le(0.5),
            "WTcontrast": df.WTRank.gt(2),
            "immunogenicity": df.MTPrimeRank.le(0.5),
            "affinity": df.MTnM.le(500) & df.Fold.ge(2),
        }
    elif k == 15:
        gates = {
            "presentation": df.MTRank.le(1),
            "WTcontrast": df.WTRank.gt(5),
            "in_core": df.MutPos.between(df.MTCoreStart, df.MTCoreStart + 8),
        }
    else:
        raise ValueError("unsupported length")
    gates["no_self_match"] = df.ReferenceMatch.eq(0)
    gates["expression"] = df.CarrierMedianTPM.ge(1)
    return gates


def rank_rows(df):
    return df.sort_values(
        ["MTRank", "WTRank", "VariantID", "HLA", "Start"],
        ascending=[True, False, True, True, True],
        kind="stable",
    )
