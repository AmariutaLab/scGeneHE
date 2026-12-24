"""Fit one pseudobulk phenotype by unconstrained REML and test positive h2."""
import argparse
import csv
import math
from pathlib import Path
import subprocess


def read_ids(path, ncols):
    rows = [line.split() for line in path.read_text().splitlines() if line.strip()]
    ids = {(r[0], r[1]) for r in rows if len(r) == ncols}
    if not ids or len(ids) != len(rows):
        raise ValueError(f"Expected unique FID/IID pairs and {ncols} columns in {path}")
    return ids


def read_hsq(path, donors):
    if not path.is_file():
        raise ValueError("GCTA did not write a fit. See stdout.log for the REML diagnostic")
    values = {}
    for line in path.read_text().splitlines():
        if line.strip():
            name, *fields = line.split()
            values[name] = fields
    if int(values["n"][0]) != donors:
        raise ValueError("GCTA did not use every phenotype donor")
    h2, se = map(float, values["V(G)/Vp"][:2])
    if not math.isfinite(h2) or not math.isfinite(se) or se <= 0:
        raise ValueError("Missing estimate or nonpositive standard error")
    # Use the signed estimate. The Pval row is a different test.
    p = 0.5 * math.erfc(h2 / (se * math.sqrt(2)))
    return h2, se, p


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path, help="New directory for one fit")
    p.add_argument("--grm", required=True, help="Prefix of .grm.gz and .grm.id")
    p.add_argument("--pheno", type=Path, required=True, help="FID IID phenotype, no header")
    p.add_argument("--qcovar", type=Path, help="FID IID and six genotype PCs")
    p.add_argument("--gcta", default="gcta64")
    a = p.parse_args()
    donors = read_ids(a.pheno, 3)
    if not donors <= read_ids(Path(a.grm + ".grm.id"), 2):
        p.error("Phenotype donors are missing from the GRM")
    if not Path(a.grm + ".grm.gz").is_file():
        p.error("Missing .grm.gz file")
    cmd = [a.gcta, "--grm-gz", a.grm, "--pheno", a.pheno,
           "--reml", "--reml-no-constrain", "--thread-num", "1", "--out", a.out / "fit"]
    if a.qcovar:
        if donors != read_ids(a.qcovar, 8):
            p.error("Donor IDs differ between the phenotype and genotype PCs")
        cmd.extend(["--qcovar", a.qcovar])
    a.out.mkdir(parents=True, exist_ok=False)
    with (a.out / "stdout.log").open("w") as log:
        result = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT)
    try:
        result.check_returncode()
        record = (*read_hsq(a.out / "fit.hsq", len(donors)), "ok")
    except subprocess.CalledProcessError as err:
        record = ("", "", "", f"failed: GCTA exit {err.returncode}, see stdout.log")
    except (FileNotFoundError, KeyError, ValueError, IndexError):
        # Keep paths and the full command in local logs only.
        record = ("", "", "", "failed: no usable fit, see stdout.log and check donor count")
    with (a.out / "result.csv").open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["estimate", "se", "p_one_sided", "status"])
        writer.writerow(record)
    if record[-1] != "ok":
        raise SystemExit(record[-1])


if __name__ == "__main__":
    main()
