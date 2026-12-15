# SPDX-License-Identifier: MIT
"""Profile REML for Gaussian study and nested reactor random intercepts."""
from itertools import product
from math import erfc, sqrt

import numpy as np


def group_sums(values, index, n):
    out = np.zeros((n, values.shape[1]))
    np.add.at(out, index, values)
    return out


def mixed_fit(y, design, studies, reactors):
    """Return the last fixed slope; use two block inverse updates (reactor, then study)."""
    n, p = design.shape
    if n <= p or np.linalg.matrix_rank(design) < p or len(set(studies)) < 2:
        return dict(status="insufficient independent groups, rank or residual df")
    _, study = np.unique(studies, return_inverse=True)
    groups, first, reactor = np.unique(reactors, return_index=True, return_inverse=True)
    nr = np.bincount(reactor)
    ns = len(set(studies))
    nested = len(groups) > ns and np.any(nr > 1)
    if np.all(nr == 1) and len(groups) == ns:
        return dict(status="no repeated observations")
    reactor_study = study[first]
    matrix = np.column_stack((design, y))
    sums = group_sums(matrix, reactor, len(groups))
    gram = matrix.T @ matrix

    def profile(params, details=False):
        # Variance ratios are relative to residual variance; zero is an admissible boundary.
        st = np.expm1(params[0])
        re = np.expm1(params[1]) if nested else 0.0
        scale_r = 1.0 + nr * re
        reduced = gram - sums.T @ ((re / scale_r)[:, None] * sums)
        st_sums = group_sums(sums / scale_r[:, None], reactor_study, ns)
        st_n = np.bincount(reactor_study, weights=nr / scale_r, minlength=ns)
        scale_s = 1.0 + st_n * st
        reduced -= st_sums.T @ ((st / scale_s)[:, None] * st_sums)
        info, xy = reduced[:-1, :-1], reduced[:-1, -1]
        sign, logdet = np.linalg.slogdet(info)
        if sign <= 0:
            return np.inf
        try:
            beta = np.linalg.solve(info, xy)
        except np.linalg.LinAlgError:
            return np.inf
        sigma2 = (reduced[-1, -1] - xy @ beta) / (n - p)
        if sigma2 <= 1e-14 or not np.isfinite(sigma2):
            return np.inf
        if details:
            se = sqrt(sigma2 * np.linalg.inv(info)[-1, -1])
            b = float(beta[-1])
            return dict(status="ok", beta=b, se=se, ci_low=b-1.959964*se,
                        ci_high=b+1.959964*se, p=erfc(abs(b/se)/sqrt(2)),
                        study_var=st*sigma2, reactor_var=re*sigma2 if nested else "",
                        residual_var=sigma2, random_structure="study+reactor" if nested else "study",
                        boundary=bool(st == 0 or (nested and re == 0)))
        return np.log(scale_r).sum() + np.log(scale_s).sum() + logdet + (n-p)*np.log(sigma2)

    dim = 2 if nested else 1
    grid = (0., 0.25, 1., 3., 6., 10., 14.)
    point = np.array(min(product(grid, repeat=dim), key=profile))
    best = profile(point)
    if not np.isfinite(best):
        return dict(status="degenerate likelihood")
    step = 1.
    moves = [np.array(v) for v in product((-1, 0, 1), repeat=dim) if any(v)]
    while step > 1e-4:
        trial = [np.clip(point + step * move, 0, 14) for move in moves]
        values = [profile(candidate) for candidate in trial]
        k = int(np.argmin(values))
        if values[k] < best - 1e-9:
            point, best = trial[k], values[k]
        else:
            step /= 2
    if np.any(point >= 14):
        return dict(status="variance upper boundary; inference withheld")
    return profile(point, details=True)


def bh(rows):
    ok = sorted([r for r in rows if r.get("status") == "ok"], key=lambda r: r["p"])
    q = 1.
    for i in range(len(ok)-1, -1, -1):
        # Include planned but non-estimable tests in the family, conservatively.
        q = min(q, len(rows)*ok[i]["p"]/(i+1))
        ok[i]["q_bh"] = q
