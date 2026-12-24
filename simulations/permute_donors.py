"""Apply one donor permutation to two GRMs for the measured-expression null."""
import argparse
from pathlib import Path
import shutil

import numpy as np


def read_rows(path, width):
    rows = [line.split() for line in path.read_text().splitlines() if line.strip()]
    if not rows or any(len(row) != width for row in rows):
        raise ValueError(f"Expected {width} columns per row")
    return rows


def permute(grm, sample_ids, out, seed=None, mapping_file=None):
    if (seed is None) == (mapping_file is None):
        raise ValueError("Supply either a seed or a saved mapping")
    sc = [iid for iid, in read_rows(sample_ids, 1)]
    if len(set(sc)) != len(sc) or len(sc) < 2:
        raise ValueError("Expected at least two unique donor IDs, with no duplicates")
    rows = read_rows(Path(grm + ".grm.id"), 2) if grm else None
    ids = [row[1] for row in rows] if rows else sc
    if sorted(ids) != sorted(sc):
        raise ValueError("Both GRMs must contain the same donors")

    # Keep FID and IID together. The two matrices can have different donor orders.
    if mapping_file is not None:
        saved = read_rows(mapping_file, 4)
        before = [r[:2] for r in saved]
        after = [r[2:] for r in saved]
        if sorted(before) != sorted(after) or sorted(r[1] for r in before) != sorted(sc):
            raise ValueError("Mapping must permute every donor exactly once")
        if rows and sorted(before) != sorted(rows):
            raise ValueError("Mapping and GCTA family or individual IDs differ")
        mapping = {r[1]: r[3] for r in saved}
    else:
        mapping = dict(zip(ids, np.random.default_rng(seed).permutation(ids)))
    if all(mapping[iid] == iid for iid in ids):
        raise ValueError("The assignment did not change any donor")

    out.mkdir(mode=0o700, parents=True, exist_ok=False)
    if rows:
        pairs = {row[1]: row for row in rows}
        shutil.copyfile(grm + ".grm.gz", out / "null.grm.gz")
        (out / "null.grm.id").write_text("".join(
            "\t".join(pairs[mapping[iid]]) + "\n" for iid in ids))
    (out / "null.sampleIDs.txt").write_text("".join(
        mapping[iid] + "\n" for iid in sc))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path, help="New directory for this gene")
    p.add_argument("--grm", help="Original GCTA GRM prefix, omit for scGeneHE alone")
    p.add_argument("--sample-ids", required=True, type=Path, help="One scGeneHE IID per line")
    source = p.add_mutually_exclusive_group(required=True)
    source.add_argument("--seed", type=int, help="Generate a new donor permutation")
    source.add_argument("--mapping", type=Path, help="Headerless old FID, old IID, new FID, new IID")
    a = p.parse_args()
    permute(a.grm, a.sample_ids, a.out, a.seed, a.mapping)
