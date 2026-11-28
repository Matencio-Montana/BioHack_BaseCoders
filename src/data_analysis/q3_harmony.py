"""Harmony (Korsunsky et al. 2019) for a single categorical batch variable.

Same algorithm and defaults as harmonypy, but the one-hot batch design is exploited so the ridge
correction costs O(N*d) per cluster instead of O(N*B^2). harmonypy 0.0.10 took ~1 min per iteration
on 7k cells with 343 donors here, which is unusable for 60k myeloid cells.
"""

import numpy as np
from sklearn.cluster import KMeans


def _normalize_cols(m):
    return m / np.linalg.norm(m, axis=0, keepdims=True)


def run_harmony(pcs: np.ndarray, batch: np.ndarray, theta: float = 2.0, lamb: float = 1.0, sigma: float = 0.1,
                nclust: int | None = None, block_size: float = 0.05, max_iter_harmony: int = 10,
                max_iter_kmeans: int = 20, eps_cluster: float = 1e-5, eps_harmony: float = 1e-4,
                random_state: int = 0, verbose: bool = True) -> np.ndarray:
    rng = np.random.default_rng(random_state)
    _, b_idx = np.unique(batch, return_inverse=True)
    n, _ = pcs.shape
    n_b = b_idx.max() + 1
    K = nclust or int(min(round(n / 30), 100))
    Z_orig = pcs.T.astype(np.float64)
    Z_corr = Z_orig.copy()
    Z_cos = _normalize_cols(Z_corr)
    pr_b = np.bincount(b_idx, minlength=n_b) / n

    def batch_sum(M):
        out = np.zeros((M.shape[0], n_b))
        for k in range(M.shape[0]):
            out[k] = np.bincount(b_idx, weights=M[k], minlength=n_b)
        return out

    km = KMeans(n_clusters=K, init="k-means++", n_init=10, max_iter=25, random_state=random_state).fit(Z_cos.T)
    Y = _normalize_cols(km.cluster_centers_.T)
    dist = 2 * (1 - Y.T @ Z_cos)
    R = np.exp(-dist / sigma - (-dist / sigma).max(axis=0))
    R /= R.sum(axis=0)
    E = np.outer(R.sum(axis=1), pr_b)
    O = batch_sum(R)

    def objective():
        ent = R * np.log(np.where(R > 0, R, 1))
        cross = theta * np.log((O + 1) / (E + 1))
        return np.sum(R * dist) + sigma * np.sum(ent) + sigma * np.sum(R * cross[:, b_idx])

    obj_h = [objective()]
    for it in range(max_iter_harmony):
        dist = 2 * (1 - Y.T @ Z_cos)
        obj_k = []
        for _ in range(max_iter_kmeans):
            Y = _normalize_cols(Z_cos @ R.T)
            dist = 2 * (1 - Y.T @ Z_cos)
            scale = np.exp(-dist / sigma - (-dist / sigma).max(axis=0))
            order = rng.permutation(n)
            for blk in np.array_split(order, int(np.ceil(1 / block_size))):
                Rb = R[:, blk]
                E -= np.outer(Rb.sum(axis=1), pr_b)
                np.subtract.at(O.T, b_idx[blk], Rb.T)
                penalty = ((E + 1) / (O + 1)) ** theta
                Rb = scale[:, blk] * penalty[:, b_idx[blk]]
                Rb /= Rb.sum(axis=0)
                R[:, blk] = Rb
                E += np.outer(Rb.sum(axis=1), pr_b)
                np.add.at(O.T, b_idx[blk], Rb.T)
            obj_k.append(objective())
            if len(obj_k) > 3 and abs(sum(obj_k[-4:-1]) - sum(obj_k[-3:])) / abs(sum(obj_k[-4:-1])) < eps_cluster:
                break
        Z_corr = Z_orig.copy()
        for k in range(K):
            rk = R[k]
            o = np.bincount(b_idx, weights=rk, minlength=n_b)
            r0 = Z_orig @ rk
            rb = batch_sum(Z_orig * rk).T
            d_inv = 1.0 / (o + lamb)
            # arrow-shaped ridge system [[sum r, o^T], [o, diag(o)+lamb]] solved by Schur complement
            s = rk.sum() - np.sum(o * o * d_inv)
            w0 = (r0 - (o * d_inv) @ rb) / s
            wb = d_inv[:, None] * (rb - np.outer(o, w0))
            Z_corr -= wb.T[:, b_idx] * rk
        Z_cos = _normalize_cols(Z_corr)
        obj_h.append(obj_k[-1])
        if verbose:
            print(f"harmony iteration {it + 1}: objective {obj_h[-1]:.2f}", flush=True)
        if (obj_h[-2] - obj_h[-1]) / abs(obj_h[-2]) < eps_harmony:
            break
    return Z_corr.T
