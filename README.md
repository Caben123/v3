# SpaRWalk R 算法包使用指南

**SpaRWalk**（*predicting target-induced spatial cell–cell communication changes using random walk with restart*）从**治疗前**的单细胞参考与空间转录组数据出发，预测靶点抑制后的空间细胞间通讯变化，并直接产出四类核心结果：

1. **空转切片映射**：优势细胞类型空间分布 + spot 级发送/接收通讯变化热图（支持叠加 Visium H&E 底图）。
2. **LR 通讯轴排序**：相对变化（`relative_score`）与绝对变化（`score`）双排序表及 Top-N 排序图。
3. **细胞类型间有向通讯排序**：明确 `sender -> receiver` 方向汇总表、有向矩阵及有向弦图（`circlize`）。
4. **气泡热图**：Top-N LR 轴 × 有向细胞类型对（`Base` vs `Pert`），统一等大气泡、7 色 Spectral 色带。

---

## 一、安装方法

### 1. 安装 R 包依赖

```r
install.packages(c(
  "Matrix", "dplyr", "rlang", "RANN",
  "ggplot2", "scales", "patchwork", "circlize"
))
```

> 说明：`circlize` 用于绘制有向弦图；若未安装，`plot_celltype_communication()` 会自动回退为有向热图。

### 2. 安装 `SpaRWalk`

```r
# 方式 A：从 GitHub 直接安装（私有仓库需配置 GITHUB_PAT）
# install.packages("remotes")
remotes::install_github("Caben123/v3", subdir = "SpaRWalk")

# 方式 B：在克隆仓库的根目录本地源码安装
install.packages("SpaRWalk", repos = NULL, type = "source")
```

---

## 二、示例数据快速上手（3 分钟跑出全部结果）

`SpaRWalk` 内置了一套自包含的合成六边形空转示例数据集（120 个 spot、4 类细胞：`Tumor` / `CAF` / `Macrophage` / `T_cell`、12 条含复合物的 LR 轴、靶点 `NTN1` 配体中和），**无需任何外部先验文件**即可直接跑通完整流程并产出全部四类表格与图件。

### 第 1 步：加载示例数据并查看结构

```r
library(SpaRWalk)

# 生成内置示例数据（可指定 seed 保证完全复现）
ex <- make_sparwalk_example_data(seed = 20261213L)

# 查看示例数据包含的对象
names(ex)
# [1] "st_spatial"        "st_expression"     "sc_avg_log"
# [4] "sc_st_decon"       "grn_list"          "lr_database"
# [7] "bridge_nodes"      "bridge_edges"      "drug_target"
# [10] "perturbation_mode"

dim(ex$st_spatial)     # 120 x 2  (spot 坐标)
dim(ex$st_expression)  # 120 x 28 (spot 线性观测表达)
dim(ex$sc_avg_log)     # 28 x 4   (细胞类型 log1p 平均表达)
dim(ex$sc_st_decon)    # 120 x 4  (细胞类型反卷积比例，每行和为 1)
names(ex$grn_list)     # "Tumor" "CAF" "Macrophage" "T_cell"
```

### 第 2 步：运行 SpaRWalk

```r
res <- run_sparwalk(
  st_spatial        = ex$st_spatial,
  st_expression     = ex$st_expression,
  sc_avg_log        = ex$sc_avg_log,
  sc_st_decon       = ex$sc_st_decon,
  grn_list          = ex$grn_list,
  drug_target       = ex$drug_target,        # "NTN1"
  perturbation_mode = ex$perturbation_mode,  # "ligand_neutralization"
  lr_database       = ex$lr_database,
  bridge_nodes      = ex$bridge_nodes,
  bridge_edges      = ex$bridge_edges,
  sample_id         = "ExampleSlice"
)

# 打印摘要（自动展示 Top LR 轴和 Top 有向细胞对）
summary(res)
```

预期终端输出示例：

```text
Top LR Communication Axes (relative_score):
 rank          axis_label      score relative_score base_signal is_target_direct
    1        NTN1 - UNC5B 1.92538041     0.80000000    2.406726             TRUE
    2      NTN1 - ADORA2B 1.49611386     0.80000000    1.870142             TRUE
    3       COL1A1 - CD44 0.44135551     0.02483538   17.771238            FALSE
    4       COL1A2 - SDC1 0.14591455     0.02459818    5.931925            FALSE
    5 FN1 - (ITGA5+ITGB1) 0.08825538     0.02447281    3.606263            FALSE

Top Directed Cell-Type Pairs (sender -> receiver):
 rank          pair_label total_score score_share relative_score n_axes
    1        Tumor -> CAF   1.3767293  0.32178980     0.63146076     11
    2 Tumor -> Macrophage   0.7365534  0.17215831     0.51454908     11
    3      Tumor -> Tumor   0.4807307  0.11236359     0.36435292     11
    4        CAF -> Tumor   0.3503141  0.08188067     0.03135835     11
    5       CAF -> T_cell   0.2628269  0.06143184     0.01729098     11
```

### 第 3 步：一键导出全部表格与四类高清图

```r
exported <- export_sparwalk_outputs(
  result       = res,
  out_dir      = "sparwalk_demo_out",
  top_n_axes   = 12L,
  top_n_pairs  = 12L,
  rank_by      = "relative",    # 或 "absolute"
  bubble_mode  = "base_pert",   # 或 "change"
  dpi          = 300
)
```

运行完成后，输出目录 `sparwalk_demo_out/` 结构如下：

```text
sparwalk_demo_out/
├── ExampleSlice_NTN1_sparwalk_result.rds                     # 完整结果对象
├── tables/
│   ├── ExampleSlice_NTN1_spatial_spot_mapping.csv            # 1. 逐 spot 坐标、优势细胞类型与发送/接收得分
│   ├── ExampleSlice_NTN1_lr_axis_ranking.csv                 # 2. LR 通讯轴排序（相对变化 & 绝对变化）
│   ├── ExampleSlice_NTN1_celltype_pair_ranking.csv           # 3. 细胞类型间有向排序（sender -> receiver）
│   ├── ExampleSlice_NTN1_celltype_pair_matrix_sender_by_receiver.csv # 有向矩阵（行=Sender，列=Receiver）
│   ├── ExampleSlice_NTN1_pair_axis_scores.csv                # 每条轴 × 每对细胞类型的明细表
│   └── ExampleSlice_NTN1_grn_status_by_celltype.csv          # 各细胞类型 GRN 与种子状态
└── figures/
    ├── ExampleSlice_NTN1_01_spatial_slice_mapping.{png,pdf}          # 1. 空转切片映射（细胞类型 + Spot send score）
    ├── ExampleSlice_NTN1_02_lr_axis_ranking.{png,pdf}                # 2. Top LR 通讯轴排序图
    ├── ExampleSlice_NTN1_03_celltype_communication_ranking.{png,pdf} # 3. 有向细胞类型通讯弦图
    └── ExampleSlice_NTN1_04_communication_bubble_heatmap.{png,pdf}   # 4. 通讯气泡热图
```

### 第 4 步：分步提取结果与自定义绘图（可选）

```r
# 1. 空转切片映射（metric 支持 "both" / "all" / "send" / "recv" / "celltype"）
sp_df  <- get_spatial_mapping_data(res)
p_sp   <- plot_spatial_mapping(res, metric = "both")
# 若有 Visium spatial/ 目录（含 tissue_hires_image.png 和 scalefactors_json.json），可叠加 H&E：
# p_sp <- plot_spatial_mapping(res, metric = "both", spatial_dir = "outs/spatial")

# 2. LR 通讯轴排序（exclude_target = TRUE 可只看非靶点传播轴）
lr_rel <- rank_lr_axes(res, by = "relative", top_n = 20)
lr_abs <- rank_lr_axes(res, by = "absolute", top_n = 20, exclude_target = TRUE)
p_lr   <- plot_lr_ranking(res, by = "relative", top_n = 10)

# 3. 细胞类型间有向通讯排序（明确 sender -> receiver）
ct_tbl <- rank_celltype_pairs(res, by = "score")
ct_mat <- rank_celltype_pairs(res, by = "score", return_matrix = TRUE)
attr(ct_mat, "direction")  # "rows = sender_cell_type, cols = receiver_cell_type"

# 默认绘制有向弦图（也支持 type = "heatmap" 或 "bar"）
plot_celltype_communication(res, metric = "score_share", type = "chord")

# 4. 通讯气泡热图（默认等大气泡 + 7 色 Spectral 色带）
p_bub <- plot_communication_bubble(
  res,
  top_n_axes  = 20L,
  top_n_pairs = 15L,
  rank_by     = "relative",
  mode        = "base_pert",   # Base(蓝) vs Pert(朱红)；也可设 "change"
  size_by     = "fixed"        # 等大气泡；如需按相对变化缩放可设 "relative"
)
```

---

## 三、真实数据完整流程（含 GRNBoost2）

在真实单细胞 + 空转数据上，按以下四步运行（Step 1b 需要 Python ≥ 3.10 及 `inst/python/requirements.txt` 中的 `arboreto`、`joblib`、`numpy`、`pandas`、`scipy`）：

```r
library(SpaRWalk)

# Step 1a：按细胞类型导出单细胞表达（SCENIC 规则筛选基因）
export_celltype_expression(
  counts     = sc_seurat,                    # Seurat 对象或稀疏 counts 矩阵
  cell_types = "cell_type",                  # metadata 列名（或细胞类型向量）
  prior_grn  = "prior_db/grn_union_v3.tsv",
  out_dir    = "work/step1a_expr",
  min_cells  = 10L
)

# Step 1b：调用内置 Python 脚本跑 20 次 GRNBoost2 取平均
run_grnboost2(
  in_dir  = "work/step1a_expr",
  out_dir = "work/step1b_importance",
  python  = "/path/to/python",
  runs    = 20L,
  n_jobs  = 16L
)

# Step 1c：先验剪枝与靶基因行入度阻尼归一化（保留无 GRN 细胞类型不传播规则）
grn_list <- build_celltype_grns(
  importance_dir = "work/step1b_importance",
  cell_types     = colnames(sc_st_decon),
  prior_grn      = "prior_db/grn_union_v3.tsv"
)

# Step 2–6：运行 SpaRWalk 并一键导出四类结果
res <- run_sparwalk(
  st_spatial          = st_spatial,
  st_expression       = st_exp,
  st_expression_scale = "log1p",             # 若 st_exp 已是线性尺度则设 "linear"
  sc_avg_log          = sc_avg_log,
  sc_st_decon         = sc_st_decon,
  grn_list            = grn_list,
  drug_target         = "NTN1",
  perturbation_mode   = "ligand_neutralization",
  lr_database         = "prior_db/lr_union_v3.tsv",
  bridge_nodes        = "prior_db/bridge_union_v3_nodes.tsv",
  bridge_edges        = "prior_db/bridge_union_v3_edges.tsv",
  sample_id           = "P034"
)

export_sparwalk_outputs(res, out_dir = "work/sparwalk_P034_out")
```

---

## 四、先验构建脚本、四队列复现配置与电子补充表 / Prior Construction, Reproduction & Supplementary Tables

为满足论文完整可复现性要求，本仓库同步公开以下三部分资源：

1. **先验数据库构建脚本（[`prior_construction/`](prior_construction/)）**：
   - `build_curated_lr_union_v3.R`：构建 Curated LR Union（**4,785** 条配体–受体轴，含单基因与 `+` 连接的多亚基复合物）。
   - `prepare_bridge_sources_v3.R`、`build_curated_bridge_union_v3.R`、`validate_bridge_schema_v3.R`：构建并校验 Global Signaling Bridge（**148,258** 条有向边 / **19,211** 个节点）。
   - `build_curated_grn_union_v3.R`：构建 Full-GRN Union（**161,579** 条有向 TF–靶基因调控边）。
2. **四大队列复现配置与运行入口（[`reproducibility/`](reproducibility/)）**：
   - `default_params_v4.env`：Figure 2 纯前向基准锁定的统一默认参数（`alpha = 0.3, beta = 0.6, tau = 0.3, k = 6, bridge_top_k_tfs = 3, receptor_expr_min = 0.1, block_efficiency = 0.8`）。
   - `cohorts/`：`NP137_endometrial.env`（GSE225691）、`MTAB_melanoma.env`（E-MTAB-15430）、`NSCLC_EGFR_osimertinib.env`（GSE288758）、`Murine_CT26_KRAS_G12C.env`（GSE295967/GSE295965）与汇总清单 `cohorts_manifest.tsv`。
   - `run_cohort_sparwalk.R`：基于本仓库 `SpaRWalk` R 包的通用复现运行入口。
3. **电子补充表格 Supplementary Tables S3–S8（[GitHub Releases](https://github.com/Caben123/v3/releases)）**：
   - 机器可读完整数据文件打包发布于本仓库 Releases（`SpaRWalk_Supplementary_Tables_S3_S8.zip`），涵盖 Curated LR Union 与 Global Signaling Bridge 完整边表（Table S3）、NP137 / MTAB / KRAS / NSCLC 四大队列逐轴源数据（Tables S4–S7）以及 NSCLC 完整运行配置与无 GRN / 播种细胞类型清单（Table S8）。
