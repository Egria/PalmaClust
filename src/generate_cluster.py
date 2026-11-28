import os
import numpy as np
import pandas as pd
from sklearn.cluster import DBSCAN
from .clustering.leiden import leiden_from_radius_graph_inplace
from .clustering.louvain import louvain_from_radius_graph_inplace


def affinity_to_distance(graph):
    """Relative affinity distance on existing edges only; absent edges stay absent.

    d=1-w/max(w) supports unnormalised fused weights. A stored zero distance is
    retained, including the diagonal, for DBSCAN's precomputed sparse metric.
    This is not claimed to be the original per-band Jaccard/Euclidean metric.
    """
    distance = graph.astype(float, copy=True).tocsr()
    if distance.nnz:
        scale = float(distance.data.max())
        if scale > 0:
            distance.data = 1.0 - distance.data / scale
            np.clip(distance.data, 0, 1, out=distance.data)
    distance.setdiag(0.0)
    return distance


def generate_clusters(params, G, cells):
    # Clustering wrappers mutate their argument; protect the graph used by B2.
    graph = G.copy()
    if not np.isfinite(graph.data).all() or np.any(graph.data < 0):
        raise ValueError('Clustering requires finite nonnegative affinities')
    if params.clustering == 'dbscan':
        labels = DBSCAN(metric='precomputed', eps=params.dbscan_eps,
                        min_samples=params.dbscan_minpts, n_jobs=params.threads).fit_predict(affinity_to_distance(graph))
    elif params.clustering == 'leiden':
        labels = leiden_from_radius_graph_inplace(
            graph, is_distance=False, seed=params.random_seed,
            resolution=params.leiden_resolution, n_iterations=params.leiden_n_iterations,
            batch_edges=params.clustering_batch_edges,
        )
    elif params.clustering == 'louvain':
        labels, _ = louvain_from_radius_graph_inplace(
            graph, is_distance=False, seed=params.random_seed,
            resolution_like=params.louvain_resolution_like,
            loops_strategy=params.louvain_loops_strategy, batch_edges=params.clustering_batch_edges,
        )
    else:
        raise ValueError(f'Unknown clustering: {params.clustering}')
    pd.DataFrame({'labels': labels}, index=cells).to_csv(os.path.join(params.output_folder, 'cluster_output.csv'))
    return labels
