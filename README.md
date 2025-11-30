# GRN Persistent Homology Analysis

遺伝子制御ネットワーク（GRN）に対するPersistent Homology（PH）解析のR実装

## 概要

このプロジェクトは、`specification.md`に基づいて、GRNに対するPH解析を実装しています。
以下の3つの主要な評価指標を計算します:

1. **Betti曲線** - フィルトレーション値に対するホモロジー群のランクの変化

   ・前提：PH backend から persistence diagram PD が得られている。

   ・パラメータ：

   - 次元 k（k = 0,1,2）
   - ε のグリッド：{ε_1, ..., ε_m}
     - 例：ε_min = 0, ε_max = max_edge_length, m = 100 など

   ・Betti 曲線 β_k(ε) の定義：

   - PD から dim = k の点 (birth_i, death_i) を抽出
   - 各 ε_j について
      β_k(ε_j) = #{ i | birth_i ≤ ε_j < death_i }
2. **Bottleneck距離** - 2つのPersistence Diagram間の距離（sup norm）
3. **Wasserstein距離** - 2つのPersistence Diagram間の距離（p-Wasserstein）

## ファイル構成

```
.
├── specification.md                  # 実装仕様書
├── grn_ph_analysis.R                # メイン解析関数ライブラリ
├── compare_networks.R               # ネットワーク比較関数
├── vignette_network_comparison.md   # 使い方ガイド（Vignette）
├── demo_network_comparison.R        # デモスクリプト
├── test_grn_ph_quick.R             # クイックテストスクリプト
├── test_grn_ph.R                   # 詳細テストスクリプト
├── test_simple.R                   # TDAパッケージ動作確認
├── plot_grn_network.R              # ネットワーク可視化
├── plot_barcode.R                  # バーコード図生成
├── plot_barcode_complex.R          # 複雑ネットワークのバーコード図
├── plot_betti_large_network.R      # 大規模ネットワークBetti曲線
└── README.md                       # このファイル
```

## 必要なRパッケージ

```r
install.packages(c("igraph", "TDA", "ggplot2", "dplyr", "tidyr"))
```

- **igraph**: ネットワーク生成・操作
- **TDA**: Persistent Homology計算（GUDHI/Dionysusバックエンド）
- **ggplot2**: 可視化
- **dplyr, tidyr**: データ処理

## 主要機能

### 1. 距離行列計算

```r
source("grn_ph_analysis.R")

# igraphオブジェクトから距離行列を計算
dist_mat <- compute_distance_matrix(g, method = "shortest_path")
# または重み付き最短経路
dist_mat <- compute_distance_matrix(g, method = "weighted_shortest_path")
```

### 2. Persistence Diagram計算

```r
# Rips複体からPersistence Diagramを計算
pd <- compute_persistence_diagram(dist_mat, max_dimension = 1)
```

### 3. Betti曲線計算

```r
# 全次元のBetti曲線を計算
betti_curves <- compute_all_betti_curves(pd, max_dimension = 1)

# 可視化
plot_betti_curves(betti_curves)
```

### 3.5. バーコード図（推奨）

Persistence Diagramよりも直感的な時系列バーコード表示:

```r
# バーコード図を作成
plot_barcode_diagram(pd, max_features = 50, title = "Persistence Barcode")

# 例:
# H0 (連結成分):
#   |---------------| birth=0.0, death=0.5
#   |---------------------------| birth=0.0, death=0.8
# H1 (サイクル/ループ):
#        |--------| birth=0.3, death=0.6
```

### 4. 距離指標計算

```r
# Bottleneck距離
bottleneck_dist <- compute_bottleneck_distance(pd1, pd2, dimension = 1)

# Wasserstein距離
wasserstein_dist <- compute_wasserstein_distance(pd1, pd2, dimension = 1, p = 2)
```

### 5. 統合解析パイプライン

```r
# GRNの完全な解析を実行
result <- analyze_grn(g, max_dimension = 1, distance_method = "shortest_path")

# 結果には以下が含まれます:
# - result$distance_matrix
# - result$persistence_diagram
# - result$betti_curves
```

### 6. ランダムネットワークとの比較

```r
# ランダムネットワークとの比較
comparison <- compare_with_random(
  g_real,
  n_random = 10,
  random_model = "erdos_renyi",
  dimension = 1
)
```

### 7. 複数ネットワークの比較（新機能！）

```r
source("compare_networks.R")

# ネットワークリストの準備
networks <- list(
  "Control" = g_control,
  "Treatment1" = g_treatment1,
  "Treatment2" = g_treatment2
)

# 一括比較
comparison <- compare_multiple_networks(
  network_list = networks,
  max_dimension = 1,
  dimensions = c(0, 1)
)

# 距離行列を表示
print(comparison)

# 類似度スコアに変換
similarity <- get_similarity_matrix(
  comparison,
  dimension = 1,
  metric = "bottleneck",
  method = "exponential",
  scale = 0.5
)

# 可視化
plot_distance_heatmap(comparison, dimension = 1, metric = "bottleneck")
plot_betti_comparison(comparison, dimension = 1)
plot_ph_dendrogram(comparison, dimension = 1, metric = "wasserstein")
```

**詳細は `vignette_network_comparison.md` を参照してください。**

## 使用例

### クイックテスト（推奨）

1200ノードのGRNを生成し、100ノードサブセットで解析を実行:

```bash
Rscript test_grn_ph_quick.R
```

出力:
- `quick_persistence_diagram.png` - Persistence Diagram
- `quick_betti_curves.png` - Betti曲線

### 詳細テスト

200ノードサブセットでより詳細な解析を実行（時間がかかります）:

```bash
Rscript test_grn_ph.R
```

## テスト結果

クイックテストの実行結果:

```
========================================
Generating test GRN (>1000 nodes)...
========================================
Generated network with 1200 nodes and 3594 edges

Network Statistics:
  Number of nodes: 1200
  Number of edges: 3594
  Average degree: 5.99
  Network density: 0.004996
  Is connected: TRUE

========================================
Testing Distance Matrix (Full 1200 nodes)
========================================
Distance matrix computed in 0.16 seconds
Distance matrix dimensions: 1200 x 1200
Distance matrix size: 10.99 MB

========================================
QUICK TEST COMPLETED SUCCESSFULLY
========================================

Tested features:
  [✓] 1200-node GRN generation
  [✓] Distance matrix computation (1200 nodes)
  [✓] Persistent Homology calculation
  [✓] Betti curve computation
  [✓] Bottleneck distance
  [✓] Wasserstein distance
  [✓] Comparison with random networks
  [✓] Visualization functions
```

## 実装の詳細

### 距離行列の計算方法

- **最短経路距離**: igraphの`distances()`関数を使用
- **重み付き最短経路**: エッジ重みを距離に変換（1/w）して計算
- 無限大の距離（非連結ノード）は最大距離の2倍で置換

### PH計算

- TDAパッケージの`ripsDiag()`を使用
- バックエンド: GUDHI（次元1まで）またはDionysus（次元2以上）
- 距離行列は`dist = "arbitrary"`で指定

### 制限事項

1. **GUDHI制限**: 任意距離行列（precomputed）を使用する場合、max_dimension=1に制限される
2. **計算時間**: ノード数が増えると計算時間が指数関数的に増加
   - 100ノード: 数秒
   - 200ノード: 数分
   - 500ノード以上: 非常に時間がかかる可能性
3. **メモリ使用量**: N×N距離行列が必要（1200ノードで約11MB）

## カスタマイズ例

### 独自のGRNデータを使用

```r
# 既存のigraphオブジェクトを使用
library(igraph)
source("grn_ph_analysis.R")

# あなたのGRNデータ
g_my_grn <- read_graph("my_grn.graphml", format = "graphml")

# 解析実行
result <- analyze_grn(g_my_grn, max_dimension = 1)

# 結果の可視化
plot_persistence_diagram(result$persistence_diagram)
plot_betti_curves(result$betti_curves)
```

### 複数の条件間比較

```r
# 条件1のGRN
result1 <- analyze_grn(grn_condition1)

# 条件2のGRN
result2 <- analyze_grn(grn_condition2)

# Bottleneck距離で比較
dist <- compute_bottleneck_distance(
  result1$persistence_diagram,
  result2$persistence_diagram,
  dimension = 1
)

cat("Bottleneck distance between conditions:", dist, "\n")
```

## 参考文献

本実装は以下の仕様に基づいています:

- `specification.md` - GRN PH解析の実装計画書
- Masoomy et al. (2021) - Betti曲線によるネットワーク比較手法

## ライセンス

このプロジェクトは研究目的で開発されました。

## 開発者向けメモ

### 今後の拡張予定

仕様書（`specification.md`）によると、将来的には以下の実装が想定されています:

1. **C言語バックエンド**: 大規模ネットワーク（数千〜数十万ノード）対応
2. **並列化**: OpenMPによる高速化
3. **疎Rips複体**: kNN Ripsによる計算量削減
4. **離散Morse理論**: 複体縮約による効率化

現在のR実装は、プロトタイプおよび中規模ネットワーク（〜数百ノード）向けです。
