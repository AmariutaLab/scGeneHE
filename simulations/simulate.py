"""Generate paired causal and shuffled phenotypes for one cis region."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

IDS = ["fid", "iid"]
PCS = [f"PC{i}" for i in range(1, 7)]


def panel(raw, pcs, donors, seed):
    """Use PLINK 1.9 additive dosages and PCs, or a small synthetic panel."""
    if raw is None:
        rng = np.random.default_rng(seed)
        ids = [f"D{i:04d}" for i in range(donors)]
        x = rng.binomial(2, rng.uniform(0.1, 0.5, 256), (donors, 256))
        geno = pd.DataFrame(x, columns=[f"snp{i}" for i in range(x.shape[1])])
        cov = pd.DataFrame({"fid": ids, "iid": ids})
        cov[PCS] = np.linalg.svd(x - x.mean(axis=0), full_matrices=False)[0][:, :6]
    else:
        data = pd.read_csv(raw, sep=r"\s+", dtype={"FID": str, "IID": str})
        if list(data.columns[:2]) != ["FID", "IID"]:
            raise ValueError("Expected a PLINK .raw header beginning with FID IID")
        ids = data.iloc[:, :2].set_axis(IDS, axis=1)
        geno = data.iloc[:, 6:].astype(float)
        pc = pd.read_csv(pcs, sep=r"\s+", header=None, dtype={0: str, 1: str})
        pc.columns = IDS + PCS
        cov = ids.merge(pc, on=IDS, how="left", validate="one_to_one", sort=False)
    if cov.iid.duplicated().any() or cov.isna().any().any() or not np.isfinite(cov[PCS]).all().all():
        raise ValueError("Each donor needs one unique IID and six finite PCs")
    # Sample SD across donors. Missing doses become the SNP mean after centering.
    sd = geno.std()
    z = ((geno - geno.mean()) / sd).loc[:, sd > 0].fillna(0)
    return z, cov


def simulate(z, cov, rng, h2, causal, cells, groups, sparsity):
    snps = rng.choice(z.columns, causal, replace=False)
    beta = rng.normal(0, np.sqrt(h2 / causal), causal)
    genetic = z[snps].to_numpy() @ beta
    noise_sd = np.sqrt(genetic.var(ddof=1) * (1 - h2) / h2)
    if not np.isfinite(noise_sd) or noise_sd <= 0:
        raise ValueError("The simulated genetic component needs positive variance")

    # K shared environmental effects within each donor. K=1 in Figure 2.
    env = rng.normal(0, noise_sd, size=(len(cov), groups))
    expr = np.empty((len(cov), cells))
    for i in range(len(cov)):
        group = rng.permutation(np.arange(cells) % groups)
        expr[i] = np.exp(genetic[i] + env[i, group])
        expr[i, rng.choice(cells, int(cells * sparsity), replace=False)] = 0

    frame = cov.loc[cov.index.repeat(cells)].reset_index(drop=True)
    frame.insert(2, "cid", np.arange(1, len(frame) + 1))
    frame["percent.mt"] = rng.uniform(size=len(frame))
    frame["sc"] = expr.ravel()
    # Shuffle the final expression vector ONCE. All IDs and covariates stay fixed.
    shuffled = frame.copy()
    shuffled["sc"] = rng.permutation(frame["sc"].to_numpy())
    effects = pd.DataFrame({"variant": snps, "beta": beta})
    return frame, shuffled, effects


def pseudobulk(frame):
    sums = frame.groupby(IDS, sort=False)["sc"].sum()
    sd = sums.std(ddof=1)
    if not np.isfinite(sd) or sd <= 0:
        raise ValueError("Cannot standardize constant or nonfinite donor sums")
    return ((sums - sums.mean()) / sd).rename("expression").reset_index()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path, help="New directory for a single replicate")
    p.add_argument("--raw", type=Path, help="PLINK 1.9 --recode A output")
    p.add_argument("--pcs", type=Path, help="Headerless FID, IID, PC1 through PC6")
    p.add_argument("--donors", type=int, default=100, help="Synthetic panel size")
    p.add_argument("--panel-seed", type=int, default=42)
    p.add_argument("--seed", type=int, default=1, help="Expression replicate seed")
    p.add_argument("--h2", type=float, default=0.10)
    p.add_argument("--causal", type=int, default=5)
    p.add_argument("--cells", type=int, default=50)
    p.add_argument("--groups", type=int, default=1, help="K environmental groups per donor")
    p.add_argument("--sparsity", type=float, default=0.8)
    a = p.parse_args()
    if bool(a.raw) != bool(a.pcs) or (not a.raw and a.donors < 8):
        p.error("Pass --raw and --pcs together, or simulate at least 8 donors")
    if not (0 < a.h2 < 1 and 0 <= a.sparsity < 1 and 1 <= a.groups <= a.cells):
        p.error("Require 0 < h2 < 1, 0 <= sparsity < 1 and 1 <= groups <= cells")
    z, cov = panel(a.raw, a.pcs, a.donors, a.panel_seed)
    if not 1 <= a.causal <= z.shape[1]:
        p.error("Choose between 1 and the number of variable SNPs for --causal")
    x, y, effects = simulate(z, cov, np.random.default_rng(a.seed), a.h2, a.causal,
                             a.cells, a.groups, a.sparsity)
    a.out.mkdir(parents=True, exist_ok=False)
    cov.to_csv(a.out / "pcs.qcovar", sep="\t", index=False, header=False)
    effects.to_csv(a.out / "effects.tsv", sep="\t", index=False)
    (a.out / "genes.txt").write_text("causal\nshuffled\n")
    for name, frame in [("causal", x), ("shuffled", y)]:
        folder = a.out / name
        folder.mkdir()
        frame.to_csv(folder / f"{name}_cells.txt", index=False)
        pseudobulk(frame).to_csv(folder / "pb.phen", sep="\t", index=False, header=False)


if __name__ == "__main__":
    main()
