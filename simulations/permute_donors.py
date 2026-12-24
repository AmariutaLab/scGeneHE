"""Apply one donor permutation to two GRMs for the measured-expression null."""
import argparse
from pathlib import Path
import shutil

import numpy as np


def permute(grm, sample_ids, out, seed):
    rows = [line.split() for line in Path(grm + ".grm.id").read_text().splitlines()]
    sc = [line.strip() for line in sample_ids.read_text().splitlines()]
    if any(len(row) != 2 for row in rows):
        raise ValueError("Expected FID and IID in the GCTA ID file")
    ids = [row[1] for row in rows]
    if len(set(ids)) != len(ids) or len(ids) < 2 or sorted(ids) != sorted(sc):
        raise ValueError("Both GRMs need the same unique donor IIDs")

    # Keep FID and IID together. The two matrices can have different donor orders.
    rng = np.random.default_rng(seed)
    order = rng.permutation(len(ids))
    if np.array_equal(order, np.arange(len(ids))):
        raise ValueError("Identity permutation, choose another seed")
    mapping = {old: rows[i] for old, i in zip(ids, order)}
    out.mkdir(parents=True, exist_ok=False)
    shutil.copyfile(grm + ".grm.gz", out / "null.grm.gz")
    (out / "null.grm.id").write_text("".join(
        "\t".join(mapping[iid]) + "\n" for iid in ids))
    (out / "null.sampleIDs.txt").write_text("".join(
        mapping[iid][1] + "\n" for iid in sc))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path, help="New directory for this gene")
    p.add_argument("--grm", required=True, help="Original GCTA GRM prefix")
    p.add_argument("--sample-ids", required=True, type=Path, help="One scGeneHE IID per line")
    p.add_argument("--seed", type=int, required=True, help="Use a distinct seed for each gene")
    a = p.parse_args()
    permute(a.grm, a.sample_ids, a.out, a.seed)
