"""MHCflurry IC50 estimates on exactly the class I peptide panel."""

import os
import time

import numpy as np
import pandas as pd
from assets import staged, unpack_verified, verified_asset
from common import CACHE, OUT, read, require, sha, write
from peptides import I, hla

os.environ["MHCFLURRY_DATA_DIR"] = str(CACHE / "flurry")
import mhcflurry
import torch
from mhcflurry import Class1AffinityPredictor
from mhcflurry.common import get_pytorch_device

torch.set_num_threads(3)
torch.manual_seed(123)
require(mhcflurry.__version__ == "2.3.0", "use locked MHCflurry release")
url = "https://github.com/openvax/mhcflurry/releases/download/2.3.0/models_class1_pan.selected.20260928.tar.bz2"
source = CACHE / "mhcflurry-pan.tar.bz2"
verified_asset(source, url, "cad3f90a84ef532b72758c00e98513421de3a74d2e0c81bfe1c3de46565d05ef")
dest = CACHE / "flurry"
dest.mkdir(exist_ok=True)
unpack_verified(source, dest / "models.combined", subtree="models.combined")
net = Class1AffinityPredictor.load(str(dest / "models.combined"))
print("MHCflurry inference device", get_pytorch_device(), flush=True)
alleles = list(map(hla, I))
batches = read(OUT / "batch_inputs.tsv")
validation = []
for row in batches.query("Length==9").itertuples():
    t = time.time()
    f = CACHE / "windows" / (row.Batch + ".tsv")
    require(sha(f) == row.InputSHA256, "batch changed")
    pairs = read(f)
    peptides = sorted(set(pairs.MT) | set(pairs.WT))
    matrix = net.predict_cartesian_pan_allele(
        peptides=peptides, alleles=alleles, model_kwargs={"batch_size": 2048}
    )
    require(
        matrix is not None
        and matrix.shape == (len(peptides), len(I))
        and np.isfinite(matrix).all()
        and matrix.min() > 0,
        "affinity matrix",
    )
    # Check ordinary per-allele API on distributed test points.
    idx = np.linspace(0, len(peptides) - 1, num=13, dtype=int)
    for j, a in enumerate(alleles):
        checks = net.predict(peptides=[peptides[i] for i in idx], allele=a)
        np.testing.assert_allclose(matrix[idx, j], checks, rtol=1e-4, atol=1e-5)
        validation.append([row.Batch, a, len(idx), max(abs(matrix[idx, j] / checks - 1))])
    scores = pd.DataFrame(matrix, columns=I)
    scores.insert(0, "Peptide", peptides)
    with staged(dest / (row.Batch + ".tsv")) as output:
        write(scores, output, float_format="%.9g")
    print(row.Batch, len(peptides), round(time.time() - t, 2), "seconds", flush=True)
with staged(OUT / "affinity_checks.tsv") as report:
    write(
        pd.DataFrame(validation, columns=["Batch", "HLA", "Tested", "MaxRelativeError"]),
        report,
        float_format="%.8g",
    )
