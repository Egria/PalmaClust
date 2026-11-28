from pathlib import Path
import pandas as pd
from .parameters import Parameters
from .preprocess import preprocess
from .filter import filter_counts
from .calc_stat import calc_gene_stats
from .detrend import detrend
from .generate_cluster import generate_clusters
from .comparison import compare_clusters_filtered
from .channels import make_channel_graphs
from .refine_cluster import refine_cluster
from .runtime import reproducible_runtime, write_run_metadata


def cell_identify(config_filename):
    params = Parameters(config_filename)
    with reproducible_runtime(params):
        matrix, cells, genes, labels = preprocess(params)
        write_run_metadata(params)
        matrix_f, genes_f, cells_f = filter_counts(params, matrix, genes, cells, False)
        gene_stats = detrend(params, calc_gene_stats(params, matrix_f, genes_f))
        graph, band_genes = make_channel_graphs(params, gene_stats, matrix_f, genes_f, labels, cells_f, cells)
        initial = generate_clusters(params, graph, cells_f)
        refined = refine_cluster(params, matrix_f, genes_f, initial, band_genes, graph)
        pd.DataFrame({'label': refined}, index=cells_f).to_csv(Path(params.output_folder) / 'refined_cluster_output.csv')
        _, breakdown, ari, nmi = compare_clusters_filtered(params, refined, labels, cells_f, cells)
    return dict(initial_labels=initial, refined_labels=refined, cells=cells_f,
                ARI=ari, NMI=nmi, target_metrics=breakdown)
