"""Summarize one method and one simulation setting, retaining failed attempts."""
import argparse
import math

import numpy as np
import pandas as pd


def scores(rows):
    h, se = rows.estimate, rows.se
    ok = np.isfinite(h) & np.isfinite(se) & (se > 0)
    z = h / se.where(ok)
    p = z.map(lambda x: 0.5 * math.erfc(x / math.sqrt(2)))
    # Zero over zero gets a ranking score only. Its test p-value stays undefined.
    return z.mask((h == 0) & (se == 0), 0), p


def auc(causal, shuffled):
    if not len(causal) or not len(shuffled):
        return math.nan
    a, b = causal.to_numpy()[:, None], shuffled.to_numpy()[None, :]
    return (a > b).mean() + 0.5 * (a == b).mean()


def summarize(rows, attempts):
    if attempts <= 0 or set(rows.arm) != {"causal", "shuffled"}:
        raise ValueError("Expected causal and shuffled arms with positive sample size")
    ranks = {}
    result = {}
    for arm, group in rows.groupby("arm"):
        if len(group) != attempts or set(group.replicate) != set(range(attempts)):
            raise ValueError(f"Include every replicate from 0 to {attempts - 1} once per arm")
        ranks[arm], p = scores(group)
        result[arm + "_estimates"] = int(np.isfinite(group.estimate).sum())
        result[arm + "_mean_h2"] = group.estimate[np.isfinite(group.estimate)].mean()
        # Undefined p-values do not pass the threshold but remain in the denominator.
        rate = "power" if arm == "causal" else "type_I_error"
        result[rate] = (p < 0.05).sum() / attempts
    c, s = ranks["causal"], ranks["shuffled"]
    result["AUROC"] = auc(c.dropna(), s.dropna())
    result["AUROC_all"] = auc(c.fillna(-np.inf), s.fillna(-np.inf))
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("csv", help="One row per arm and replicate, including failures")
    parser.add_argument("--attempts", type=int, default=100)
    args = parser.parse_args()
    data = pd.read_csv(args.csv, dtype={"estimate": float, "se": float})
    print(pd.DataFrame([summarize(data, args.attempts)]).to_csv(index=False), end="")
