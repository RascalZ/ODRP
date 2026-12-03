from functools import lru_cache
import numpy as np
from scipy.stats import rankdata

BOOTSTRAPS = 1000


def score_arm(genes, db):
    indices, missing = [], []
    for s in genes:
        i = db["index"].get(s, db["folded"].get(s.upper()))
        if i is None:
            missing.append(s)
        else:
            indices.append(i)
    n = db["backgrounds"]
    subset = db["ranks"][indices]
    mapped = np.count_nonzero(subset, axis=0)
    detected = np.count_nonzero(subset >= db["detection"], axis=0)
    m = mapped.astype(float)
    good = (m >= 5) & (detected > 0) & (n > m)
    scores = np.full(len(n), np.nan)
    scores[good] = ((2 * subset.sum(axis=0)[good] - m[good] * (m[good] + 1))
                    / (2 * m[good] * (n[good] - m[good])))
    return scores, mapped, detected, missing


def rho_rows(x, y):
    a, b = rankdata(x, axis=-1), rankdata(y, axis=-1)
    a -= a.mean(axis=-1, keepdims=True)
    b -= b.mean(axis=-1, keepdims=True)
    denom = np.sqrt((a * a).sum(axis=-1) * (b * b).sum(axis=-1))
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.clip((a * b).sum(axis=-1) / denom, -1, 1)


def interval(values):
    good = values[np.isfinite(values)]
    return np.quantile(good, [0.025, 0.975]).tolist() if len(good) > 1 else [None, None]


@lru_cache(maxsize=40)
def resamples(size):
    return np.random.default_rng(20361203 + size).integers(size, size=(BOOTSTRAPS, size))


def statistics(points):
    empty = dict(rho=None, cindex=None, rho_ci=[None, None], cindex_ci=[None, None], pairs=0)
    if len(points) < 3:
        return empty, "Fewer than three complete donors"
    x, y = np.array([(p["score"], p["response"]) for p in points]).T
    if np.ptp(x) == 0 or np.ptp(y) == 0:
        return empty, "Constant score or response"
    i, j = np.triu_indices(len(x), 1)
    keep = y[i] != y[j]
    i, j = i[keep], j[keep]
    credit = (1 + np.sign(x[i] - x[j]) * np.sign(y[i] - y[j])) / 2
    drawn = resamples(len(x))
    boot_rho = rho_rows(x[drawn], y[drawn])
    # Counts weight donor pairs in resamples; repeated copies of one donor have tied outcomes.
    freq = np.zeros((BOOTSTRAPS, len(x)), dtype=np.int16)
    np.add.at(freq, (np.arange(BOOTSTRAPS)[:, None], drawn), 1)
    weights = freq[:, i] * freq[:, j]
    den = weights.sum(axis=1)
    weighted = np.einsum("ij,j->i", weights, credit)
    boot_c = np.divide(weighted, den, out=np.full(BOOTSTRAPS, np.nan), where=den > 0)
    return dict(rho=float(rho_rows(x, y)), cindex=float(credit.mean()), pairs=len(i),
                rho_ci=interval(boot_rho), cindex_ci=interval(boot_c)), "Estimated"
