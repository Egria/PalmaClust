# PalmaClust 调参指南

本指南对应“图语义与 detrending 修复、统一随机种子、完整 cfg 控制”版本。

- 全部 **121 个配置字段及默认值**：[CONFIG_REFERENCE.md](CONFIG_REFERENCE.md)。
- 可复制的完整配置：[config_all_parameters.json](../cfg/config_all_parameters.json)。
- 配置读取和校验的唯一来源：[src/parameters.py](../src/parameters.py)。
- 下文历史范围来自此前保存的调参脚本，不代表这些组合都已成功运行，也不是新版本的最优值。

## 1. 开始使用

保持原来的 `main.py --config` 接口。依赖使用 `pip install -r requirements.txt` 安装；建议 Python 3.11 或 3.12。

先检查配置是否被正确读取，不加载数据：

```powershell
python main.py --config cfg/config_102580.json --dry-run
```

运行，或在命令行覆盖参数：

```powershell
python main.py --config cfg/config_102580.json --set output_folder=results/102580_seed1453 random_seed=1453 threads=1
python main.py --config cfg/config_94820.json --set output_folder=results/94820_k50 knn_k=50 leiden_resolution=0.5
```

同时运行两份配置：

```powershell
python main.py --config cfg/config_102580.json cfg/config_94820.json
```

不要直接运行 `cfg/*.json`：完整模板指向示例输入，需要先改成自己的 h5ad。旧数据文件没有随此次代码更改重新提供。

未知字段、非法范围、拼写错误会报错；`--dry-run` 现在也执行校验并显示默认值展开后的配置。输出目录非空时默认拒绝运行；建议每次换一个 `output_folder`。明确需要覆盖本程序的输出文件时可设置 `overwrite_output=true`，这不会递归删除整个目录，目录中其他文件会保留。

## 2. 这次哪些行为发生了变化

1. kNN/半径图在主流程中统一提供相似度，graphmix 不再把相似度当作距离处理，Leiden/Louvain 明确接收相似度，并使用图副本，保护精修使用的原图。
2. 零距离边会先转换为相似度 1，再删除零相似度边；不再把完全相同的细胞对当成缺失边。
3. Gini/Palma detrending 正确使用 `score` 为因变量、`log2max` 为自变量。LOWESS 使用关键字传参。
4. 全流程从 `random_seed` 获取同一个整数，默认 1453；B1 不再忽略传入种子。稳定性抽样每轮推进同一 RNG 状态，不重复初始化成相同子样本；各轮 Leiden 使用相同配置种子。
5. B2 的 `npca_b2` 和 `knn_b2` 分离。两份仓库 cfg 明确保留旧有效邻居数：102580 为 500，94820 为 20。新建配置缺省 `knn_b2=20`；旧外部 cfg 若过去依赖 `k_knn=npca_b2`，需要显式写入那个邻居数。
6. 二值矩阵的稀疏乘法使用足够宽的整数计数，防止 int8 在超过 127 个共享基因时溢出。该问题会影响大 band 基因数的图。
7. 修复 graphmix 的 `row_l1` 分支；剪枝在最终对称化之前进行。半径图的块对角索引、Euclidean 小样本/self-neighbor 查询也得到修正。
8. 增加小父簇的降维维数上限并记录实际维数；兼容新版 pandas 的只读数组和位置索引。局部 cosine 图只保留非负亲和度。

这些修复和统一种子可能改变聚类结果。现有 cfg 是迁移后的参数起点，不是“已重新验证能达到论文相同 F1”的声明。原论文结果应保留当时的代码、配置、数据及输出；本次未重跑七个正式基准数据集。

## 3. 一个种子与线程控制

```json
{"random_seed": 1453, "threads": 1}
```

`random_seed` 控制 Python、NumPy、igraph、主 Leiden、B2/B1 的 TruncatedSVD 和稳定性检验。主图的精确 Jaccard kNN 本身没有随机抽样。`seed_top_frac_b1`、`seed_mad_k_b1` 指种子细胞筛选，不是随机数种子。

`threads` 同时控制可由 threadpoolctl 管理的数值库线程和最近邻计算的 n_jobs。1 是便于重复实验的默认值；可调大，实际提速取决于步骤。固定 seed 不保证不同操作系统、依赖版本、硬件及线性代数库之间逐位一致。

每次运行保存：

- `resolved_config.json`：包含所有默认值、实际 band 定义和图权重的配置快照。
- `run_metadata.json`：种子、线程、依赖版本、输入和源码 SHA256、可用时的 Git commit。
- `band_summary.json`：每路请求/实际选中的基因数、零激活细胞数、实际图权重。
- `refine_b2_embeddings.csv`、`refine_b1_embeddings.csv`：每个父簇的请求/实际降维维数和邻居数。
- `cluster_output.csv` 与 `refined_cluster_output.csv`：初始及最终细胞标签；原评测表继续输出。

## 4. Palma 与 detrending

| cfg 字段 | 含义 |
|---|---|
| `palma_upper` | 最高表达尾部所占细胞比例 |
| `palma_lower` | 最低表达尾部所占细胞比例 |
| `palma_alpha` | 分子/分母表达占比的平滑常数 |
| `palma_winsor` | 对称 winsorization 分位数；0 表示关闭 |
| `detrend_gini` / `detrend_palma` | 分别是否进行去趋势；关闭时仍将原分数转为秩 |
| `gini_lowess_span` / `palma_lowess_span` | 两轮 LOWESS 的局部拟合比例 |
| `gini_lowess_outlier` / `palma_lowess_outlier` | 第一轮正残差用于剔除高离群点的分位数 |
| `lowess_iterations` | 每一轮 LOWESS 内部的稳健迭代次数；原算法为0 |
| `gini_unbiased` / `log2_eps` | Gini 无偏校正及基因统计中 log2(max+eps) 的 eps |

```powershell
python main.py --config cfg/config_102580.json --set output_folder=results/palma_test palma_upper=0.05 palma_lower=0.8 palma_alpha=1e-6 palma_lowess_span=0.9
```

`filter_log2_eps` 是 QC 阶段的表达强度过滤偏移量，原值为0.1；`log2_eps` 是随后计算基因统计时的偏移量，原值为0。两者不是同一个参数。

## 5. Band 基因数、分数权重、IDF 与图权重

### 五路的顺序固定为 B5、B4、B3、B2、B1

| Band | 默认选择分数 | 默认 IDF 门限 | 单路基因数入口 |
|---|---|---:|---|
| B5：50–30 | Fano | 0.0 | `fano_nfeatures` |
| B4：30–10 | Gini | 0.0 | `gini_nfeatures` |
| B3：10–3 | Palma | 3.5 | `palma_nfeatures` |
| B2：3–1 | `b2_gini`、`b2_palma` | 1.0 | `b2_nfeatures` |
| B1：1–0.1 | `b1_gini`、`b1_palma` | 3.5 | `b1_nfeatures` |

band 名称是标签；程序没有把名称直接当成精确细胞丰度区间。实际门控是 raw `idf > idf_min`，之后按加权分数选择基因。

快捷设置 `ngeneral` 表示 B5/B4/B3 **各自**选多少基因；`nrefine` 表示 B2/B1 **各自**选多少基因，不是所有通道合计数。

```powershell
python main.py --config cfg/config_102580.json --set output_folder=results/general600_refine1000 ngeneral=600 nrefine=1000
```

CLI 的快捷设置会覆盖基础配置相应的五路基因数。直接在 JSON 中使用快捷字段时，不要同时写入与其冲突的单路基因数。

### 完整自定义 band

设置 `bands` 时，必须有五项，且顺序保持 B5→B1；每项包含 name、score_weights、idf_min、n_genes。`idf_min=null` 表示关闭该门控。

```json
"bands": [
  {"name":"50-30", "score_weights":{"fano":1}, "idf_min":0, "n_genes":300},
  {"name":"30-10", "score_weights":{"gini":1}, "idf_min":0, "n_genes":50},
  {"name":"10-3", "score_weights":{"palma":1}, "idf_min":3.5, "n_genes":1000},
  {"name":"3-1", "score_weights":{"gini":0.45,"palma":0.55}, "idf_min":1, "n_genes":950},
  {"name":"1-0.1", "score_weights":{"gini":0.6,"palma":0.4}, "idf_min":3.5, "n_genes":350}
],
"band_weights": [0.8,0.2,0.8,0,0]
```

这是此前对话使用过的一个配置例子，不是新版本已验证的最优配置。该片段应放入完整 JSON 对象内。

**优先级：**非 null 的 `bands` 完整覆盖五路的简写字段；非 null 的 `band_weights` 覆盖三个 balance 字段。要继续使用 `*_nfeatures`、`b2_gini` 等简写，保持 `bands=null`。CLI 的 `ngeneral`/`nrefine` 也可以更新显式 bands；普通单路简写不会覆盖显式 bands。

分清三种权重：

1. `score_weights`：一个 band 内用哪些基因评分选基因。
2. `band_weights`：融合五张细胞图的权重。默认不归一化；B2/B1 图权重即使为0，其基因仍用于精修。
3. `mix_alpha_b2`：B2 局部图与全局图的混合，`alpha*local+(1-alpha)*global`。

当前主流程仅生成 Fano/Gini/Palma 的选择分数。不要把旧探索脚本中的 Theil、coverage 名字直接放入新 bands；未知或缺失指标会报错。

## 6. 全局 kNN、Leiden 与 graphmix

| 配置 | 作用 |
|---|---|
| `knn_k` | 每个细胞请求的邻居数 |
| `distance_metric` | Jaccard 或 Euclidean（l2 为别名）；此版本不支持全局 cosine |
| `knn_mode` / `knn_sym_weight` | union/mutual 邻接以及 max/mean/min 对称边权 |
| `knn_block_size` | Jaccard 的分块细胞数，主要影响内存 |
| `knn_ensure_binary` | 是否先把 Jaccard 输入变为0/1；关闭时输入必须已经为二值 |
| `euclidean_similarity` / `euclidean_sigma` | reciprocal 或 gaussian 相似度；gaussian 的 sigma=null 时自动估计 |
| `leiden_resolution` / `leiden_n_iterations` | 全局 Leiden 分辨率及迭代次数，-1表示收敛 |
| `graphmix_normalize` | none、row_l1 或 max 的单路图归一化 |
| `graphmix_symmetrize` | none、max、mean、min、sum |
| `graphmix_clip_range` | null 不裁剪，或 `[下限,上限]`；任一端可为null |
| `graphmix_prune_topk` | 融合后、最终对称化前，每行保留的最大边数；对称化后度数可能超过该值 |

```powershell
python main.py --config cfg/config_102580.json --set output_folder=results/k50_r03 knn_k=50 leiden_resolution=0.3
```

row_l1 或 top-k 剪枝可能造成不对称，应同时指定 `graphmix_symmetrize=max` 等对称化策略。默认 none 适用于原本对称的输入；程序只自动消除舍入级不对称，真正不对称会报错。

`graph_method=radius` 时，使用 `radius_eps`、`radius_block_size`；radius_eps=null 兼容旧设置，取 dbscan_eps。该半径构图只支持二值激活和 Jaccard。

可选聚类 `clustering=louvain` 使用 `louvain_resolution_like`、`louvain_loops_strategy`。resolution_like 是既有函数的自环启发式，不等同于 Leiden 的 resolution。

`clustering=dbscan` 使用 `dbscan_eps`、`dbscan_minpts`。输入为融合相似度在现有边上的 `d=1-w/max(w)`，保留显式零距离和自身；缺失边保持缺失。该量是相对融合亲和度距离，不宣称是原始 Jaccard/L2 距离。旧代码将相似度直接交给 DBSCAN 的行为不再保留。

## 7. 局部降维与 B2 精修

当前主图不先做全局 PCA。B2/B1 的所谓 PCA 实际是局部 TruncatedSVD，然后做 L2 行归一化。

```powershell
python main.py --config cfg/config_102580.json --set output_folder=results/b2_test npca_b2=30 knn_b2=20 resolution_b2=1.5 mix_alpha_b2=0.7
```

这条命令明确把 B2 邻居数改成20；不等同于当前102580 cfg中保留的500。

| 字段 | 含义 |
|---|---|
| `npca_b2` / `knn_b2` | 独立的降维维数和局部 cosine 邻居数 |
| `resolution_b2` | B2 局部 Leiden 分辨率 |
| `mix_alpha_b2` | 局部图占比 |
| `size_min_abs_b2` | 子簇绝对最小规模；null 时按下面的规则计算 |
| `size_min_floor_b2` / `size_min_fraction_total_b2` | 默认绝对门限 `max(floor,ceil(fraction*N))`，原值10和0.003 |
| `size_min_b2` | 子簇占父簇最小比例；与绝对门限取更严格者 |
| `conn_b2` | 子簇内部连接比例门限 |
| `auc_min_b2` / `n_markers_min_b2` | marker AUC 门限及最少 marker 数 |
| `stab_bootstrap_b2` / `stab_frac_b2` / `stab_b2` | 稳定性重复次数、子采样比例、接受门限 |
| `use_arctan_b2` | 局部特征是否先进行 arctan 变换 |
| `gene_weights_b2` | 可选 gene→weight JSON 对象，权重0–1；null为均等权重 |
| `knn_mode_b2` / `knn_row_normalize_b2` | 局部 union/mutual 及行归一化 |
| `leiden_n_iterations_b2` | B2 提议分裂和稳定性检验的 Leiden 迭代次数 |
| `refine_b2_enabled` | 是否执行 B2 |

B2/B1 各自有 `svd_algorithm_*`、`svd_n_iter_*`、`svd_n_oversamples_*`、`svd_power_iteration_normalizer_*`、`svd_tol_*`。保持默认值即可复用现有求解器类型；这些属于新增暴露的高级参数，并不是声称过去全部扫描过。父簇太小时请求维数会被安全截断，并写入 embeddings 表。

## 8. B1 精修

| 字段 | 含义 |
|---|---|
| `npca_b1` / `knn_b1` | B1 局部降维维数和邻居数，默认15和20 |
| `seed_top_frac_b1` | 用于候选种子细胞的高分尾部比例 |
| `seed_mad_k_b1` | 种子分数超过中位数的 MAD 倍数 |
| `grow_q_b1` | 生长节点的分数分位数门限 |
| `min_comp_size_b1` | 候选连通分量最小细胞数 |
| `s_mad_accept_b1` | 候选分量分数的接受门限（MAD倍数） |
| `parent_min_size_b1` / `parent_size_margin_b1` | 父簇门限 `max(parent_min_size,min_comp_size+margin)` |
| `conn_b1` / `auc_min_b1` / `n_markers_min_b1` | 连接度及 marker 接受条件 |
| `stab_bootstrap_b1` / `stab_frac_b1` / `stab_b1` | 稳定性重复、子采样比例和门限 |
| `stability_resolution_b1` / `leiden_n_iterations_b1` | 稳定性检验中 Leiden 的分辨率和迭代次数 |
| `propagate_border_b1` / `prop_steps_b1` / `prop_pmin_b1` | 是否进行边界标签扩展、步数、概率门限；扩展要求局部图行归一化 |
| `use_arctan_b1` / `gene_weights_b1` | 局部特征变换与基因权重 |
| `knn_mode_b1` / `knn_row_normalize_b1` | 局部图的合并方式与归一化 |
| `refine_b1_enabled` | 是否执行 B1 |

```powershell
python main.py --config cfg/config_102580.json --set output_folder=results/no_refine refine_b2_enabled=false refine_b1_enabled=false
python main.py --config cfg/config_102580.json --set output_folder=results/b2_only refine_b2_enabled=true refine_b1_enabled=false
```

B1 通过种子/生长和连通分量产生候选，不存在一个与全局 Leiden 完全对应的“B1 候选分群 resolution”；其 resolution 用于稳定性检验。

## 9. 过去的调试实验究竟调过什么

以下从历史 `SparsePalmaRatio-benchmark-ready.zip` 及扫描补丁中的实际代码追溯。区分“扫描脚本设定”“一次反馈结果”和“本次新增可配置项”。

| 实验 | 脚本中设置的范围 | 当前对应字段 / 注意事项 |
|---|---|---|
| Palma 上下尾比例 | upper=[0.1,0.05,0.02,0.01,0.008,0.006,0.005,0.004,0.003,0.002,0.001]；lower=[0.4,0.5,0.6,0.7,0.75,0.80…0.99] | palma_upper/lower；后半段lower步长0.01；palmaparameter_tuning_final.py及PBMC版本 |
| B2 PCA×图混合（早期） | PCA20…180，步长20；alpha0…1，步长0.05 | refineb2_pca_tuning.py 同时令 k_knn=n_pcs，属于联合变化，不能当作独立 PCA 效应 |
| B2 PCA×图混合（后续） | PCA10…100，步长10；alpha0…1，步长0.1 | refinement_pca_mix_test.py；配套旧 wrapper 使用局部k=20；对应 npca_b2/mix_alpha_b2，并固定knn_b2 |
| 全局kNN及度量 | k10…100，步长10；Jaccard/Euclidean/Cosine | knn_test.py；当前仓库全局builder没有Cosine，不应声称配置已支持 |
| kNN×Leiden | k10…200，步长10；resolution0.1…2.0，步长0.1；400组合 | knn_leiden_scan.py；knn_k/leiden_resolution |
| 图混合（102580） | Fano=f、Gini=1-f，f0…1步长0.1；Palma=p，p0…2步长0.2 | graphmix_tuning.py；权重不是固定和为1 |
| 图混合（PBMC） | Fano及Palma候选均0…1，步长0.1 | mix_tuning_pbmc.py；具体有效组合以该脚本约束为准 |
| Gini/Palma基因数 | 每路50…1000，步长50 | graphmix_bandnfeatures_tuning.py；gini_nfeatures/palma_nfeatures |
| Fano基因数 | 50…1000，步长50 | graphmix_fanonfeatures_tuning.py；该脚本另固定Gini300、Palma200 |
| B2/B1基因数与分数配比 | 基因数50…1000步长50；Gini0…1步长0.05，Palma=1-Gini | refineb2_nfeatures_tuning.py / refineb1_nfeatures_tuning.py |
| general×refine基因数 | 200…2000，步长200；100组合 | band_genes_scan.py 当前main硬编码；argparse中的100步长被main绕过，不能按帮助文本推断实际范围 |
| B2/B1连接度×稳定性门限 | 两者各0…1，步长0.05 | refineb2_tuning.py / refineb1_tuning.py；conn_b*/stab_b* |
| 激活方式与gamma | binarize/arctan/none；gamma0.1…0.9步长0.1，0.91…0.99步长0.01，另含1.0 | activation_test.py；activation/jaccard_gamma |
| 聚类方法及参数 | DBSCAN eps0.2…2.0步长0.2；Leiden resolution0.1…2.0步长0.1；另有Louvain比较 | clustering_param_test.py；此次修复距离语义后不沿用旧得分 |
| 预处理比较 | raw counts、每细胞总量归一化、log2(count+pseudocount) | 历史 src/normalize_comparison.py；当前主流程仍使用过滤后的原始表达，没有新增归一化算法开关 |
| 精修流程对照 | 原始/B2/B1或替代精修流程对照 | ablation2_b1b2.py、refinement_comparison.py；当前只暴露已有B2/B1的启停，不引入旧实验分支 |
| Theil/coverage探索 | Theil权重0…2步长0.1、基因数50…1000步长50 | ablation3_theilcoverage.py；这是历史探索，不在当前Fano/Gini/Palma实现中恢复 |

历史对话还报告过 `ngeneral=600,nrefine=1000` 的一组102580结果。这只说明当时那次运行的参数和输出，不能推断更换修复代码和统一种子后仍会得到相同数值。

Palma alpha/winsor、LOWESS span/outlier、SVD求解器高级参数、B1生长参数等现在已可调，但未找到足以确认它们全部经历过系统扫描的证据。

## 10. 兼容与复核

- JSON 别名：`n_pcs`、`n_pcs_b2` → `npca_b2`；`n_pcs_b1` → `npca_b1`；`mix_alpha` → `mix_alpha_b2`。同一 JSON 中冲突定义会报错。CLI 别名会正确覆盖基础配置。
- `method`、`pval_threshold` 以前没有参与主流程，现在接受旧配置但发出弃用提示，不再伪装成有效参数。
- 旧脚本若在运行中直接赋值 `params.n_pcs=...`，请改成 `params.npca_b2=...`；JSON别名迁移不等于任意 Python 属性写入都会自动迁移。
- 修改 `gene_name_column` 时，若该列存在则使用它作为基因名并唯一化；不存在时使用 h5ad 的 var_names。其他 QC 参数为 min_cells、min_genes、expression_cutoff、log2_cutoffl/h、mir_regex、filter_log2_eps。
- 实际测试覆盖配置校验、参数到函数的传递、图语义、零距离边、int8计数溢出、三种聚类后端、B1/B2种子、稳定性抽样，以及小型h5ad的两次完整运行一致性。测试命令：`python -m pytest -q`。
- 原精修 marker logFC 在标准化后的负值上计算 log2，仍可能给出 `invalid value encountered in log2` 警告。本次保留其 marker 判定公式，未把改变生物学接受条件混入配置重构；相应限制在PR中列明。
