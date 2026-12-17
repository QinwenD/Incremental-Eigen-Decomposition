"""Incremental symmetric eigendecomposition after Deng et al. (2024).

The budget rule controls total Frobenius error across insertions.
See ILRED_Math.pdf, Lemmas 1 through 3. Reference DOI 10.1109/TSP.2024.3438676."""

import time

import numpy as np
from numpy.linalg import norm, eigh
from scipy.linalg import block_diag
from sklearn.datasets import make_blobs, load_digits
from sklearn.metrics.pairwise import rbf_kernel
from threadpoolctl import threadpool_limits


# Generate the same data streams for all methods.
def data(kind, seed, n=200):
    rng = np.random.default_rng(seed)
    if kind in ("Exp", "Deng"):
        P, _ = np.linalg.qr(rng.standard_normal((n, n)))
        if kind == "Exp":
            return (P * np.exp(-0.06 * np.arange(n))) @ P.T
        G = rng.random((n, n))
        w, U = eigh((G + G.T) / 2)
        return (U * abs(w)) @ U.T
    if kind == "RBF":
        X, _ = make_blobs(n_samples=n, centers=4, n_features=3, random_state=seed)
    elif kind == "Digits":
        X = load_digits().data / 16.0
        X = X[rng.permutation(len(X))[:n]]
    else:
        raise ValueError(kind)
    return rbf_kernel(X, gamma=0.1)


def pairs(A):
    w, Q = eigh(A)
    order = np.argsort(-abs(w))
    return w[order], Q[:, order]


def tail(w):
    # Entry k equals the absolute error of truncating the current model to k pairs.
    return np.sqrt(np.r_[np.cumsum(w[::-1] ** 2)[::-1], 0.0])


def first(x, limit):
    feasible = np.flatnonzero(x <= limit)
    if not feasible.size:
        raise ArithmeticError("No certified rank in the available basis")
    return int(feasible[0])


# F is the squared Frobenius norm of the true matrix. b bounds prior error.
# delta is the norm of the discarded column residual. T[k] is the spectral tail.
# The paper variant uses threshold-based rank growth with our test settings.
def choose(w, rule, tol, F, b, delta, K, old_r, eps):
    if rule in ("fixed", "tuned"):
        return min(K, len(w)), 0.0
    if rule == "paper":
        return old_r + int(abs(w[old_r]) >= eps), 0.0
    T = tail(w)
    # Local control applies to the current model only.
    if rule == "local":
        return first(T, tol * T[0]), 0.0
    if rule == "budget":
        # Lemma 3. Propagate the old error before adding the new tail.
        bounds = np.hypot(b, np.sqrt(2) * delta) + T
        r = first(bounds, tol * np.sqrt(F))
        return r, bounds[r]
    raise ValueError(rule)


# Q = LR, H = inverse of R. Use the inverse update in III.16 only for safe square W.
def rotate(L, R, H, u, U):
    if u is not None:
        L = np.column_stack((L, u))
        R, H = block_diag(R, 1.0), block_diag(H, 1.0)
    m, j = len(R), U.shape[1]
    if j == m + 1:
        return block_diag(L, 1.0), block_diag(R, 1.0) @ U, U.T @ block_diag(H, 1.0), 0
    W, w = U[:-1], U[-1]
    R1 = R @ W
    denom = 1 - w @ w
    if j == m and j > 0 and denom > 1e-7:
        Winv = W.T + np.outer(w, W @ w) / denom
        H1 = Winv @ H
        if norm(R1) * norm(H1) < 1e5 and norm(H1 @ R1 - np.eye(j)) < 1e-9:
            return np.vstack((L, w @ H1)), R1, H1, 0
    # Rectangular W or unstable inverse. Rebuild the basis and reset the small factors.
    return np.vstack((L @ R1, w)), np.eye(j), np.eye(j), 1


def small_step(L, R, lam, a, d, eps):
    g = R.T @ (L.T @ a)
    e = a - L @ (R @ g)
    c = R.T @ (L.T @ e)
    e -= L @ (R @ c)
    g += c
    p = norm(e)
    u = e / p if len(lam) < len(a) and p > eps else None
    h = g if u is None else np.r_[g, p]
    Y = np.zeros((len(h) + 1, len(h) + 1))
    Y[: len(lam), : len(lam)] = np.diag(lam)
    Y[-1, :-1] = Y[:-1, -1] = h
    Y[-1, -1] = d
    w, U = pairs(Y)
    return w, U, u, (p if u is None else 0.0)


def start(A0, rule, tol, K):
    w, Q = pairs(A0)
    if rule in ("fixed", "tuned", "paper"):
        j = min(K, len(w))
        b, F = 0.0, 0.0
    else:
        T = tail(w)
        j = first(T, tol * T[0])
        b, F = T[j], T[0] ** 2
    if rule == "full":
        return Q[:, :j], w[:j], None, None, 0.0, 0.0, 0.0
    eps = 0.1 * w[j - 1] if rule == "paper" else None
    if rule == "paper" and eps <= 0:
        raise ValueError("Paper-style comparison requires a positive initial threshold")
    return Q[:, :j].copy(), w[:j].copy(), np.eye(j), np.eye(j), b, F, eps


# Per-step audit columns: n, working rank, true relative error, rebuild indicator,
# size of the reduced problem, orthogonality defect, discrepancy of the basis
# relative to an explicit update and the normalized error bound (budget only).
# Only the full baseline and the separate audit access the old matrix entries.
def iterate(A, cols, state, rule, tol, K, audit=False):
    L, lam, R, H, b, F, eps0 = state
    n0 = len(L)
    history = []
    for m, (a, d) in enumerate(cols, n0 + 1):
        if rule == "full":
            w, V = pairs(A[:m, :m])
            T = tail(w)
            j = first(T, tol * T[0])
            L, lam = V[:, :j], w[:j]
            explicit, small_size = 0, m
        else:
            eps = eps0 if rule == "paper" else 1e-12 * max(1.0, norm(a))
            w, U, u, delta = small_step(L, R, lam, a, d, eps)
            if rule == "budget":
                F += 2 * (a @ a) + d * d
            j, b = choose(w, rule, tol, F, b, delta, K, len(lam), eps)
            if audit:
                B = L @ R
                if u is not None:
                    B = np.column_stack((B, u))
                reference = block_diag(B, 1.0) @ U[:, :j]
            L, R, H, explicit = rotate(L, R, H, u, U[:, :j])
            lam, small_size = w[:j], len(w)
        if audit:
            Q = L if rule == "full" else L @ R
            defect = norm(Q.T @ Q - np.eye(j))
            gap = 0.0 if rule == "full" else norm(Q - reference)
            assert gap < 1e-7 and defect < 1e-7, (rule, m, gap, defect)
            p = min(K, j) if rule == "paper" else j
            M = A[:m, :m]
            err = norm(M - (Q[:, :p] * lam[:p]) @ Q[:, :p].T) / norm(M)
            if rule == "budget":
                assert abs(F / norm(M) ** 2 - 1) < 1e-10
                assert err <= b / np.sqrt(F) + 1e-8 and b / np.sqrt(F) <= tol + 1e-10
            if rule == "full":
                assert err <= tol + 1e-10 and (j == 0 or T[j - 1] > tol * T[0])
            history.append([m, j, err, explicit, small_size, defect, gap, b / norm(M)])
    p = min(K, len(lam)) if rule == "paper" else len(lam)
    Qout = L[:, :p] if rule == "full" else L @ R[:, :p]
    return lam[:p], Qout, np.array(history)


def inputs(A, steps):
    n0 = len(A) - steps
    return A[:n0, :n0].copy(), [(A[:i, i].copy(), A[i, i]) for i in range(n0, len(A))]


def audit_run(A, steps, rule, tol, K):
    A0, cols = inputs(A, steps)
    s = start(A0, rule, tol, K)
    lam, Q, x = iterate(A, cols, s, rule, tol, K, True)
    assert abs(norm(A - (Q * lam) @ Q.T) / norm(A) - x[-1, 2]) < 1e-10
    return x


def calibrate(kind, tol=0.02):
    # Select a fixed rank on a separate training stream. Never time the search as an update.
    A = data(kind, 17)
    for K in range(10, 181, 10):
        trial = audit_run(A, 20, "tuned", tol, K)
        if np.max(trial[:, 2]) <= tol + 1e-10:
            return K
    return None


def measure(A, seed, steps, rules, ks, tol, repeats):
    A0, cols = inputs(A, steps)
    rows = {}
    timings = {rule: [] for rule in rules}
    # This independent audit also warms up the numerical routines.
    for rule in rules:
        x = audit_run(A, steps, rule, tol, ks.get(rule, 100))
        rows[rule] = dict(hist=x.tolist())
    rng = np.random.default_rng(seed + 123)
    for rep in range(repeats):
        for rule in rng.permutation(rules).tolist():
            K = ks.get(rule, 100)
            t0 = time.perf_counter_ns()
            s = start(A0, rule, tol, K)
            t1 = time.perf_counter_ns()
            lam, Q, _ = iterate(A, cols, s, rule, tol, K, False)
            t2 = time.perf_counter_ns()
            timings[rule].append([(t1 - t0) / 1e6, (t2 - t1) / 1e6, (t2 - t0) / 1e6])
            del s, lam, Q
    for rule in rules:
        rows[rule]["times"] = timings[rule]
    return rows


def benchmark(repeats=5):
    tol, steps = 0.02, 20
    families = ["Exp", "Deng", "RBF", "Digits"]
    tests = []
    with threadpool_limits(limits=1):
        for kind in families:
            K = calibrate(kind, tol)
            rules = ["fixed", "paper", "local", "budget", "full"]
            if K is not None:
                rules.append("tuned")
            for seed in range(5):
                A = data(kind, seed)
                runs = measure(A, seed, steps, rules, {"tuned": K}, tol, repeats)
                for tau in (0.01, 0.05, 0.10):
                    for mode in ("local", "budget"):
                        tr = audit_run(A, steps, mode, tau, 100)
                        runs[f"{mode}{int(100*tau)}"] = dict(hist=tr.tolist())
                tests.append(dict(kind=kind, seed=seed, n=200, K=K, runs=runs))
        for n in (400, 600):
            for seed in range(3):
                A = data("RBF", seed, n)
                rows = measure(A, seed, steps, ["fixed", "budget", "full"], {}, tol, repeats)
                tests.append(dict(kind="RBF", seed=seed, n=n, K=None, runs=rows))
    return tests


def summary(tests, kind, mode, n=200):
    group = [a for a in tests if a["kind"] == kind and a["n"] == n and mode in a["runs"]]
    hist = np.array([a["runs"][mode]["hist"] for a in group])
    err = hist[:, :, 2] * 100
    out = dict(
        n=n,
        kind=kind,
        method=mode,
        K=group[0]["K"],
        rmean=np.mean(hist[:, :, 1]),
        rmed=np.median(hist[:, -1, 1]),
        maxrank=np.max(hist[:, :, 1]),
        fin=np.median(err[:, -1]),
        maxerr=np.max(err),
        miss=int(np.sum(err > 2 + 1e-8)),
        assembly=np.sum(hist[:, :, 3]),
        gap=np.max(hist[:, :, 6]),
        orth=np.max(hist[:, :, 5]),
        cert=np.median(hist[:, -1, 7]) * 100,
    )
    if "times" in group[0]["runs"][mode]:
        values = np.array([a["runs"][mode]["times"] for a in group])
        times = np.median(values, axis=1)
        init, stream, total = np.median(times, axis=0)
        q1, q3 = np.percentile(times[:, 1], [25, 75])
        out.update(dict(init=init, stream=stream, total=total, q1=q1, q3=q3))
    return out


def traces(tests, kind, mode):
    return np.array([a["runs"][mode]["hist"] for a in tests if a["kind"] == kind and a["n"] == 200])


def load_runs(path=None):
    """Read the recorded trials, or another run produced by this script."""
    import gzip
    import json
    from pathlib import Path

    if path is None:
        path = Path(__file__).parent / "data" / "ILRED_runs.json.gz"
    with gzip.open(path, "rt", encoding="utf-8") as fp:
        return json.load(fp)


if __name__ == "__main__":
    import gzip
    import json
    from pathlib import Path

    path = Path(__file__).parent / "data" / "new_runs.json.gz"
    with gzip.open(path, "wt", encoding="utf-8") as fp:
        json.dump(benchmark(repeats=5), fp)
    print(f"New timings saved to {path}")
