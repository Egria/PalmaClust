"""All graph builders in the main pipeline return similarities."""
from .jaccard_radius_graph import jaccard_radius_graph_blockwise
from .knn_graph import knn_graph_from_binary_B


def make_graph(params, B):
    if params.graph_method == 'radius':
        eps = params.dbscan_eps if params.radius_eps is None else params.radius_eps
        graph = jaccard_radius_graph_blockwise(B, eps=eps, block=params.radius_block_size)
        # Convert stored distances before eliminating zeros: d=0 is a real edge.
        graph.data = 1.0 - graph.data
        graph.setdiag(0)
        graph.eliminate_zeros()
        return graph
    if params.graph_method == 'knn':
        return knn_graph_from_binary_B(
            B.T, k=params.knn_k, metric=params.distance_metric,
            return_distance=False, mode=params.knn_mode,
            sym_weight=params.knn_sym_weight, block_size=params.knn_block_size,
            ensure_binary=params.knn_ensure_binary,
            euclidean_similarity=params.euclidean_similarity,
            euclidean_sigma=params.euclidean_sigma, n_jobs=params.threads,
        )
    raise ValueError(f'Unknown graph_method: {params.graph_method}')
