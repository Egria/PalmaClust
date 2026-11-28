# Configuration reference

All accepted canonical fields and defaults. Values are validated by `Parameters`; unknown fields fail.

For meanings, precedence, examples and historical experiments, see [调参指南](TUNING_GUIDE_ZH.md).

The defaults below are library defaults, not the dataset-specific values in config_102580.json or config_94820.json.

| Field | Default |
|---|---|
| `raw_filename` | `""` |
| `output_folder` | `"result"` |
| `cell_type_column` | `"cell_type"` |
| `gene_name_column` | `"Gene"` |
| `random_seed` | `1453` |
| `threads` | `1` |
| `overwrite_output` | `false` |
| `min_cells` | `3` |
| `min_genes` | `1000` |
| `expression_cutoff` | `0.0` |
| `log2_cutoffl` | `0.0` |
| `log2_cutoffh` | `20.0` |
| `mir_regex` | `"MIR\|Mir"` |
| `filter_log2_eps` | `0.1` |
| `gini_unbiased` | `true` |
| `log2_eps` | `0.0` |
| `palma_alpha` | `1e-06` |
| `palma_upper` | `0.1` |
| `palma_lower` | `0.4` |
| `palma_winsor` | `0.0` |
| `detrend_gini` | `true` |
| `detrend_palma` | `true` |
| `gini_lowess_span` | `0.9` |
| `gini_lowess_outlier` | `0.75` |
| `palma_lowess_span` | `0.9` |
| `palma_lowess_outlier` | `0.75` |
| `lowess_iterations` | `0` |
| `fano_nfeatures` | `500` |
| `gini_nfeatures` | `500` |
| `palma_nfeatures` | `500` |
| `b2_nfeatures` | `500` |
| `b1_nfeatures` | `500` |
| `b2_gini` | `0.45` |
| `b2_palma` | `0.55` |
| `b1_gini` | `0.6` |
| `b1_palma` | `0.4` |
| `fano_balance` | `0.35` |
| `gini_balance` | `0.4` |
| `palma_balance` | `0.25` |
| `bands` | `null` |
| `band_weights` | `null` |
| `activation` | `"binarize"` |
| `jaccard_gamma` | `0.9` |
| `graph_method` | `"knn"` |
| `distance_metric` | `"jaccard"` |
| `knn_k` | `30` |
| `knn_mode` | `"union"` |
| `knn_sym_weight` | `"max"` |
| `knn_block_size` | `4096` |
| `knn_ensure_binary` | `true` |
| `euclidean_similarity` | `"reciprocal"` |
| `euclidean_sigma` | `null` |
| `radius_eps` | `null` |
| `radius_block_size` | `2048` |
| `graphmix_normalize` | `"none"` |
| `graphmix_symmetrize` | `"none"` |
| `graphmix_clip_range` | `null` |
| `graphmix_prune_topk` | `null` |
| `clustering` | `"leiden"` |
| `leiden_resolution` | `1.0` |
| `leiden_n_iterations` | `-1` |
| `clustering_batch_edges` | `1000000` |
| `louvain_resolution_like` | `null` |
| `louvain_loops_strategy` | `"degree"` |
| `dbscan_eps` | `0.3` |
| `dbscan_minpts` | `3` |
| `refine_b2_enabled` | `true` |
| `refine_b1_enabled` | `true` |
| `npca_b2` | `20` |
| `knn_b2` | `20` |
| `resolution_b2` | `1.5` |
| `mix_alpha_b2` | `0.7` |
| `size_min_abs_b2` | `null` |
| `size_min_b2` | `0.001` |
| `size_min_floor_b2` | `10` |
| `size_min_fraction_total_b2` | `0.003` |
| `conn_b2` | `0.5` |
| `auc_min_b2` | `0.8` |
| `n_markers_min_b2` | `1` |
| `stab_bootstrap_b2` | `20` |
| `stab_frac_b2` | `0.8` |
| `stab_b2` | `0.5` |
| `npca_b1` | `15` |
| `knn_b1` | `20` |
| `seed_top_frac_b1` | `0.005` |
| `seed_mad_k_b1` | `3.0` |
| `grow_q_b1` | `0.95` |
| `min_comp_size_b1` | `5` |
| `s_mad_accept_b1` | `1.0` |
| `parent_min_size_b1` | `20` |
| `parent_size_margin_b1` | `5` |
| `conn_b1` | `0.5` |
| `auc_min_b1` | `0.85` |
| `n_markers_min_b1` | `1` |
| `stab_bootstrap_b1` | `20` |
| `stab_frac_b1` | `0.8` |
| `stab_b1` | `0.5` |
| `stability_resolution_b1` | `1.5` |
| `propagate_border_b1` | `false` |
| `prop_steps_b1` | `2` |
| `prop_pmin_b1` | `0.8` |
| `use_arctan_b2` | `false` |
| `gene_weights_b2` | `null` |
| `knn_mode_b2` | `"union"` |
| `knn_row_normalize_b2` | `true` |
| `leiden_n_iterations_b2` | `-1` |
| `svd_algorithm_b2` | `"randomized"` |
| `svd_n_iter_b2` | `5` |
| `svd_n_oversamples_b2` | `10` |
| `svd_power_iteration_normalizer_b2` | `"auto"` |
| `svd_tol_b2` | `0.0` |
| `use_arctan_b1` | `false` |
| `gene_weights_b1` | `null` |
| `knn_mode_b1` | `"union"` |
| `knn_row_normalize_b1` | `true` |
| `leiden_n_iterations_b1` | `-1` |
| `svd_algorithm_b1` | `"randomized"` |
| `svd_n_iter_b1` | `5` |
| `svd_n_oversamples_b1` | `10` |
| `svd_power_iteration_normalizer_b1` | `"auto"` |
| `svd_tol_b1` | `0.0` |

JSON aliases: n_pcs/n_pcs_b2 → npca_b2; n_pcs_b1 → npca_b1; mix_alpha → mix_alpha_b2.

Group shortcuts: ngeneral (B5/B4/B3 per-band gene count), nrefine (B2/B1 per-band gene count).

Explicit bands / band_weights take precedence over per-band shorthand / balance fields. Keep them null to use shorthand fields. See the guide for CLI override rules.
