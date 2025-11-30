## 「**GRN に対する PH 解析の実装計画書（仕様案）**」

###  Persistent Homology を用いた GRN 構造解析 実装計画書（ドラフト）
 ────────────────────────

### 【目的】
 遺伝子制御ネットワーク（GRN）に対して Persistent Homology（PH）を適用し、

- (1) Betti 曲線の形状と閾値依存性（Masoomy 2021 に類似）

- (2) Bottleneck 距離

- (3) Wasserstein 距離

  の 3 種類の評価指標を計算する。

### 【実装環境】

- 大規模ネットワーク（ノード数数千〜数十万レベル）にも対応できるよう、 PH の主計算処理は C 言語等で実装し、高速化とメモリ効率を重視する。

- 図示（Betti 曲線、persistence diagram 等）は R で行い、 C 実装は「計算 backend」としてライブラリ化して呼び出す。

- サブネットワークが数千個あるデータでも解析したいので、C 側で OpenMP、R 側で並列ループの両方が利用できるように。とにかくバイナリにしたり、メモリーを溢れさせないようにする。

---

## 全体アーキテクチャ

#### 1-1. コンポーネント構成

(1) 前処理（R または Python）
 ・入力：GRN（ノード集合、エッジ集合、エッジ重みなど）
 ・タスク：
 \- クラスター別サブネットワーク抽出（任意）
 \- 距離行列の生成（ネットワーク距離：最短経路長、重み付きなど）
 \- 生成した距離行列を C backend 用のバイナリ形式 or テキスト形式に出力

(2) PH backend（C 言語で実装）
 ・入力：距離行列（N×N、必要なら上三角のみ）
 ・タスク：
 \- Rips 複体（または clique complex）の構築（max_dimension ≤ 2 or 3）
 \- フィルトレーション（ε による閾値変化）の処理
 \- PH（各次元での birth / death）の計算
 \- 結果として persistence diagram（dim, birth, death のリスト）を出力

(3) 評価・可視化（R）
 ・入力：C backend から出力された persistence diagram
 ・タスク：
 \- Betti 曲線の計算と図示（Masoomy 型）
 \- Bottleneck 距離の計算・可視化
 \- Wasserstein 距離の計算・可視化
 \- 実ネット vs ランダムネットの比較、条件間比較など

#### 1-2. データフロー概要

GRN（graph）
 → 距離行列 D（前処理）
 → C backend：D から PH を計算 → PD（persistence diagram）
 → R：PD から Betti 曲線、bottleneck / Wasserstein 距離計算 → 図示・統計解析



### 入力データ仕様

## 2-1. グラフ形式（GRN）

・Rのigraphで扱うような二項関係のデータ

- 無向 or 有向（PH 側では一旦無向グラフとして扱うことを基本とする）
- エッジ重み：
  - 例：相関係数、推定された制御強度など
  - 0〜1 のスケールに正規化しておくと扱いやすい

・形式：

- R 内部では igraph / tidygraph 等、
- C backend に渡す際には edgelist（i, j, weight）形式 or 隣接行列形式。

## 2-2. 距離行列 D の仕様

・サイズ：N × N（N = クラスタ内ノード数、または全ネットワークノード数）
 ・要素：D[i][j] = ノード i, j 間の距離（非負、D[i][i] = 0）
 ・距離の定義例：

- 最短経路長（無重みグラフ）：d_sp(i,j)
- 重み付きグラフ：エッジ重み w_ij を 1/w_ij などに変換して d_sp(i,j) を計算
- diffusion distance など別距離も将来的には選択可能にする

・保存形式（C 側への入力）：

- テキスト：N, 次元数 + N×N の数値（CSV or space-separated）
- またはバイナリ：ヘッダ（N）、続いて double の連続配列（上三角分など）
- 大規模ネット用に、上三角＋対角のみを保存するオプションも持つ。



### 3. C backend：PH の実装仕様

#### 3-1. 複体の種類とフィルトレーション

・基本方針：距離行列 D に対する Vietoris–Rips 複体を構築する。

・パラメータ：

- max_dimension：最大ホモロジー次元（通常 2、必要なら 3）
- max_edge_length：Rips 複体に含める最大距離（D の max またはユーザー指定）
- filtration_step：ε の刻み幅（Betti 曲線用）、ただし PH 計算は連続値で扱い、
   Betti 曲線計算時にサンプリングする（後述）。

・手順：

1. すべての 1-simplex（エッジ）について、
    フィルトレーション値 = 距離 D[i][j] を割り当てる。
2. 2-simplex（三角形）以上：
   - 例えば Rips 複体なら、simplex {i,j,k} のフィルトレーション値を
      max{ D[i][j], D[i][k], D[j][k] } とする。
   - 一般の k-simplex も同様にエッジの max を使う。
3. 0-simplex（点）はフィルトレーション値 0 とする。

・実装注意：

- N が大きいと simplex 数が爆発するため、
  - max_dimension を 1 or 2 に制限
  - フィルトレーション値が一定閾値を超える simplex は早期に切る
  - 近傍のみに限定した sparse Rips 近似（kNNグラフ + Rips）も選択肢とする

## 3-2. PH 計算アルゴリズム

・標準的なアルゴリズム：

- simplex をフィルトレーション値順（昇順）にソート
- 境界行列（boundary matrix）の列を順に処理し、reduction（列演算）によって
   birth / death ペアを求める（Z/2Z 係数）。

・計算量削減の工夫：

- simplex の生成と同時に boundary matrix を疎な形式で保持
- 列操作の並列化（OpenMP など）
- 離散 Morse 理論による複体縮約（必要に応じて拡張）

・出力形式：

- persistence diagram の生データ
  - 行形式：
     dim  birth  death
     0    0.00   0.35
     0    0.00   0.80
     1    0.45   1.10
     ...
- birth = death の点（対角線上）はノイズとして削除するか、閾値以下を無視する。

## 3-3. C API のインターフェース仕様

関数例（C ライブラリとして）：

int compute_persistence_diagram(
 const double *dist_mat,  // N×N（行優先）、もしくは上三角のみ
 int N,
 int max_dimension,
 double max_edge_length,
 const char *output_pd_path
 );

・戻り値：

- 0：正常終了
- 非0：エラーコード

・処理：

- dist_mat から Rips 複体を構築
- PH を計算
- output_pd_path（テキストファイル）に dim, birth, death を出力

・オプション：

- 並列化のためのスレッド数指定などを別 API で設定可能にする。

### 4. 評価指標の計算仕様

#### 4-1. Betti 曲線（Masoomy 型）の計算

・前提：PH backend から persistence diagram PD が得られている。

・パラメータ：

- 次元 k（k = 0,1,2）
- ε のグリッド：{ε_1, ..., ε_m}
  - 例：ε_min = 0, ε_max = max_edge_length, m = 100 など

・Betti 曲線 β_k(ε) の定義：

- PD から dim = k の点 (birth_i, death_i) を抽出
- 各 ε_j について
   β_k(ε_j) = #{ i | birth_i ≤ ε_j < death_i }

・実装：

- R で行う（PD をデータフレームとして読み込む）。
- ベクトル化して計算可能（ループでも十分）。

・評価：

- 実ネットワークの β_k(ε) と、ランダムネットワークの β_k(ε) のカーブを比較
- 距離指標（L2ノルム、コサイン類似度、area under curve 差など）を定義し、
   類似度・差異を数値化する。

#### 4-2. Bottleneck 距離

・入力：2つの persistence diagram PD_A, PD_B （同次元 k のみ抽出）

・定義（概要）：

- PD_A, PD_B 上の点を 1:1 対応させるマッチングを考え、
   各ペア間の sup ノルム距離
   d_∞((b1,d1),(b2,d2)) = max(|b1 - b2|, |d1 - d2|)
   の最大値を最小化した値が bottleneck 距離。

・実装方針：

- 距離行列を作り、最適マッチング（最小最大距離）を求める。
- 大きな PD では計算コストが高いため、
  - 対角線へのマッチングを含めたヒューリスティックを使うか、
  - 既存のアルゴリズム（例えば Hungarian algorithm の変形）を C で実装。

・C backend として計算してもよいが、最初は

- PD サイズが小さければ R or Python で実装してもよい。
- 大規模用途を想定するなら、C 実装を用意しておく。

・出力：

- bottleneck_distance(PD_A, PD_B) → double 1 つ。

#### 4-3. Wasserstein 距離（p-Wasserstein）

・入力：2つの persistence diagram PD_A, PD_B

・定義（概要）：

- PD_A, PD_B を確率測度とみなし、
   全マッチングの p 乗距離の総和を最小化する Wasserstein 距離。
- 2-Wasserstein（p=2）などを使う。

・実装方針：

- bottleneck よりも計算量が大きいが、
  - Earth Mover's Distance (EMD) アルゴリズム
  - 最適輸送ライブラリ (e.g., network simplex) を C で実装（将来拡張）
- 当面は PD サイズが制御できる範囲なら、R/Python の既存実装を利用可能。

・出力：

- wasserstein_distance_p(PD_A, PD_B) → double 1 つ。

#### 4-4. 実ネット vs ランダムネットの評価プロトコル

・対象：

- 実 GRN から得た PD_real
- 同じノード数・次数分布などを保ったランダムネットワークから得た PD_rand^(1..R)

・評価手順例：

(1) Betti 曲線ベース
 \- β_real(ε_j), β_rand^r(ε_j) から距離 d_r（例：L2）を計算
 \- 乱数どうしの距離分布も計算して null 分布を作成
 \- p 値 ≒ (乱数どうしの距離 ≥ 実 vs 乱数距離 の割合) で評価

(2) Bottleneck / Wasserstein 距離ベース
 \- d_r = bottleneck(PD_real, PD_rand^r)
 \- 乱数どうしで d_r^null = bottleneck(PD_rand^i, PD_rand^j) を計算
 \- 実 vs 乱数の距離が null 分布からどれだけ外れているかを見る（z スコアなど）

### 5. R による可視化仕様

#### 5-1. Betti 曲線の図示

・入力：ε_grid, β_k_real(ε), β_k_rand^(平均または複数)

・プロット仕様:

- x 軸：ε
- y 軸：β_k(ε)
- 実ネット：実線（色 A）
- ランダムの平均：破線（色 B）
- ランダムの信頼区間（例えば 5〜95%）：薄色帯で表示

・複数次元（k=0,1,2）を別パネルまたは色分けで表示する。

### 5-2. persistence diagram の図示

・入力：PD（dim, birth, death）

・プロット仕様：

- x 軸：birth
- y 軸：death
- 対角線（y=x）を灰色線
- dim によって点の色・形を変える（dim0=○, dim1=△, dim2=□ 等）

・実 vs ランダムの PD を並べて表示し、視覚的な差異を確認。

#### 5-3. 距離のヒストグラム・箱ひげ図

・対象：

- 実 vs ランダム距離列 {d_r}
- 乱数どうし距離列 {d_r^null}

・図示：

- ヒストグラム／密度プロットで2つの分布を重ねる
- 箱ひげ図で比較する
- p 値・z スコアを図中に annotate する。

### 6. 実装ステップ（ロードマップ）

#### Step 0：最小実験環境の準備

・小さな GRN（ノード数 N〜100 程度）を用意
 ・Python/R の既存ライブラリ（gudhi, ripser など）で一度 PH を試す
 → 想定する距離行列・PD の挙動を感覚的に掴む

#### Step 1：C backend のプロトタイプ

1-1. 距離行列入力 → Rips 複体構築 → PH 計算 → PD 出力
 までを C 言語で一通り実装（max_dimension=1 など低次元から開始）。

1-2. 小規模 GRN に対して、Python/R ライブラリの結果と PD を比較し、
 正しく同じ結果（あるいはほぼ同じ結果）が出ているか検証。

#### Step 2：max_dimension=2 まで拡張

・2-simplex（三角形）まで含めた Rips 複体と PH を C 実装で対応。
 ・計算量・メモリ量を測定し、大規模ネット対応のボトルネックを把握。

#### Step 3：Betti 曲線計算と可視化（R）

・C backend から出力された PD を R で読み込み、
 Betti 曲線 β_k(ε) の計算関数を作成。
 ・Masoomy 2021 型の図を再現できるようにする。
 ・実 vs ランダムのベースライン比較を実装。

#### Step 4：Bottleneck / Wasserstein 距離の実装

・当面は R/Python のライブラリで実装し、
 PD を渡して距離を計算するパイプラインを整える。
 ・PD サイズが問題になってきたら、
 C での距離計算実装を検討（特に bottleneck は独自実装しやすい）。

#### Step 5：大規模ネットワークへのスケールアップ

・ノード数 N〜数千規模の GRN を実際に入力し、
 計算時間・メモリ使用量をログ。
 ・必要に応じて：

- kNN Rips（疎 Rips）への変更
- max_edge_length や simplex 数の閾値設定
- 離散 Morse 理論による縮約
   などを導入してチューニング。

#### Step 6：統合パイプライン化

・「GRN → 距離行列 → C backend（PH）→ PD → R で評価・可視化」
 を一つのスクリプト／ワークフローで再現可能にする。
 ・R から C を呼び出す wrapper（Rcpp 等）を用意し、
 ユーザー視点では R 関数を叩けば全部走る形にする。

────────────────────────
 以上
 ────────────────────────