from ..parameters import DEFAULT_RANDOM_SEED
"""Shared local embedding and neighbor routines for B1/B2."""
import warnings
import numpy as np
import scipy.sparse as sp
from sklearn.decomposition import TruncatedSVD
from sklearn.neighbors import NearestNeighbors
from sklearn.preprocessing import normalize


def local_embedding(X_rows, n_components=20, random_state=DEFAULT_RANDOM_SEED, **svd_options):
    X = X_rows.T.tocsr()
    if X.shape[0] < 2 or X.shape[1] < 2:
        return normalize(X.toarray(), norm='l2', axis=1)
    limit = min(X.shape[0] - 1, X.shape[1])
    if svd_options.get('algorithm', 'randomized') == 'arpack':
        limit = min(limit, min(X.shape) - 1)
    used = max(1, min(int(n_components), limit))
    if used != n_components:
        warnings.warn(f'Local n_pcs={n_components} capped at {used} for {X.shape[0]} cells x {X.shape[1]} genes', UserWarning)
    svd = TruncatedSVD(n_components=used, random_state=random_state, **svd_options)
    return normalize(svd.fit_transform(X), norm='l2', axis=1, copy=False)


def cosine_graph(X, k=20, mode='union', n_jobs=1, row_normalize=True):
    n = X.shape[0]
    if n <= 1:
        return sp.csr_matrix((n, n), dtype=float)
    neighbors = NearestNeighbors(n_neighbors=min(k + 1, n), metric='cosine', n_jobs=n_jobs).fit(X)
    distances, indices = neighbors.kneighbors(X)
    rows, cols, values = [], [], []
    for i, (idx, dist) in enumerate(zip(indices, distances)):
        # Identical profiles may put self anywhere in a tied neighbor list.
        keep = idx != i
        idx, dist = idx[keep][:k], dist[keep][:k]
        rows.extend([i] * len(idx)); cols.extend(idx)
        values.extend(np.maximum(1.0 - dist, 0.0))
    A = sp.csr_matrix((values, (rows, cols)), shape=(n, n))
    if mode == 'union':
        A = A.maximum(A.T)
    elif mode == 'mutual':
        A = A.minimum(A.T)
    else:
        raise ValueError('Local knn mode must be union or mutual')
    A.setdiag(0); A.eliminate_zeros()
    if row_normalize:
        sums = np.asarray(A.sum(axis=1)).ravel()
        A = sp.diags(1 / np.maximum(sums, 1e-12)) @ A
    return A
