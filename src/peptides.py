"""Shared, pure helpers. Source positions and exported peptide starts are one-based."""

AA = frozenset("ACDEFGHIKLMNPQRSTVWY")
I = ["A0101", "A0201", "A0301", "A2402", "B0702"]
II = ["DRB1_01_01", "DRB1_04_01", "DRB1_15_01"]


def hla(a):
    if a.startswith("DRB1_"):
        return "HLA-DRB1*" + a[5:7] + ":" + a[8:]
    return "HLA-" + a[0] + "*" + a[1:3] + ":" + a[3:]


def windows(protein, m, ref, alt, k):
    if (
        k not in (9, 15)
        or not 1 <= m <= len(protein)
        or protein[m - 1] != ref
        or ref == alt
        or alt not in AA
    ):
        raise ValueError("inconsistent substitution or length")
    # zero-based, half-open slices
    for start in range(max(0, m - k), min(m, len(protein) - k + 1)):
        wt = protein[start : start + k]
        j = m - 1 - start
        mt = wt[:j] + alt + wt[j + 1 :]
        if k == 15:
            up = protein[max(0, start - 3) : start].rjust(3, "-")
            down = protein[start + k : start + k + 3].ljust(3, "-")
            up = "".join(ch if ch in AA or ch == "-" else "X" for ch in up)
            down = "".join(ch if ch in AA or ch == "-" else "X" for ch in down)
            cw = up + wt[:3] + wt[-3:] + down
            cm = up + mt[:3] + mt[-3:] + down
        else:
            cw = cm = "-"
        yield (start + 1, j + 1, wt, mt, cw, cm)
