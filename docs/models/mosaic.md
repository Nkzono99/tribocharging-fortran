# 一般化した mosaic モデル（Grosjean & Waitukaitis 2023）

**状態: 実装済み。** 表面を donor と acceptor のサイトのモザイクとみなし、donor と acceptor の割合の大域的な違いまで含めたモデルです（Grosjean & Waitukaitis 2023）。1 回の接触の電荷の分布（式 1–7）、薄い試料が新しい面の上を滑るときの枯渇と符号の反転（式 10–12）、測った平均と標準偏差からのパラメータの逆算（式 8–9）があります。接触を繰り返して表面の状態を持ち越すのは [donor–acceptor モデル](donor_acceptor.md) の役目です。

## API

| 手続き・型 | 役割 |
|---|---|
| `mosaic_model` | 係数一式（`site_length`、`patch_length`、`transfer_probability`、`carrier_charge`、`repelling_field`） |
| `mosaic_surface` | 表面の donor の割合 `donors`（p）と acceptor の割合 `acceptors`（s）。2 状態の表面では `s = 1 - p` |
| `mosaic_moments(model, i, j, area, field)` | 接触面積 `A` の 1 回の接触の `dq_i` の平均、標準偏差、上下限（`charge_statistics`） |
| `mosaic_exchange(model, i, j, area, field, dq, uniforms)` | 同じ接触の厳密な抽選。一様乱数を `mosaic_uniform_count = 4` 個使う |
| `mosaic_mean_magnitude(stats)` | 電荷の大きさの平均 `<|Q|>`（折り返し正規分布、式 6） |
| `mosaic_slide(model, slider, track, slider_area, distance, field, dq)` | 薄い試料が新しい面の上を `distance` だけ滑るときの枯渇と電荷（式 10–11） |
| `mosaic_reversal_distance(model, slider, track)` | 平均の帯電の向きが反転する滑り距離（式 12）。なければ -1 |
| `mosaic_donor_difference(model, area, mean)` | 測った平均から `p_i - p_j` を求める（式 9） |
| `mosaic_patch_length(model, area, sigma, i, j)` | 測った標準偏差からパッチの大きさ `l` を求める（式 8） |
| `mosaic_grid`、`mosaic_grid_init`、`mosaic_grid_patches` | サイトを分解した表面（滑りの数値実験用）。パッチは `k × k` サイトの区画（`k = round(l/l0)`） |
| `mosaic_grid_contact(model, slider, track, offset, field, uniforms, dq)` | ずれ `offset` サイトでの 1 回の接触。向かい合うサイトの対ごとに一様乱数を 1 個使う |
| `mosaic_grid_fractions(grid)` | 分解した表面の今の donor と acceptor の割合 |
| `mosaic_regime_ratio` | 式 7 の閾値 `|mu|/sigma ≈ 0.8769`。これより大きいと平均が支配的 |
| `mosaic_statistics`、`mosaic_exact`、`sample_mosaic` | `l = l0`、`s = 1 - p` の低水準の核（下の「低水準の核」） |

## モデル

### 1 回の接触

一辺 `l0` のサイトは担体を 1 個渡せる donor か、1 個受け取れる acceptor です。サイトは長さ `l` にわたって相関し、一辺 `l` のパッチ（`n = (l/l0)²` 個のサイト）の中ではそろっています。面積 `A` の接触には `N = A/l²` 個の向かい合うパッチの対があり、それぞれ

```
i の donor パッチが j の acceptor パッチに向き合う   確率 P+ = p_i s_j
j の donor パッチが i の acceptor パッチに向き合う   確率 P- = p_j s_i
```

で、向き合った donor パッチからは `Binomial(n, alpha)` 個の担体が移ります。`dq_i = -q_c (n_ij - n_ji)` の平均と分散は

```
E[dq_i]   = -q_c N n (alpha_ij P+ - alpha_ji P-)
Var[dq_i] = q_c² N { P+ [n alpha_ij (1-alpha_ij) + (n alpha_ij)²] + P- [n alpha_ji (1-alpha_ji) + (n alpha_ji)²]
                     - n² (alpha_ij P+ - alpha_ji P-)² }
```

です（`mosaic_moments`）。2 状態の表面（`s = 1 - p`）で `alpha_ij = alpha_ji = alpha` なら、平均は論文の式 1、4 と同じ `-q_c alpha (A/l0²)(p_i - p_j)` になります。論文の標準偏差の式 2、3、5 は `alpha²` の項を落とし、`p_A ≈ p_B` を仮定した近似で、ここではその近似をしていません。

- `mosaic_exchange` は、パッチ対の数 `round(A/l²)` について多項分布と二項分布から厳密に引きます。新しい（使っていない）表面どうしの 1 回の接触で、表面の状態は変えません。
- `|mu|/sigma` が `mosaic_regime_ratio`（式 7）より小さいと揺らぎが支配する「同じ材料」の領域、大きいと平均が支配する「異なる材料」の領域です。平均は `A` に、標準偏差は `sqrt(A) l` に比例するので、同じ材料の組でも接触が大きいと平均が支配的になります。
- 電場: `repelling_field > 0` なら、接点の電場で移動確率を [donor–acceptor](donor_acceptor.md) の式 12 と同じように増減します。論文にはない追加機能で、既定では無効です。

### 滑り（3 節）

一辺 `l0` の幅の薄い試料 A（slider）が、常に新しい面が現れる大きな試料 B（track）の上を距離 d だけ滑ると、A の割合は

```
p_A(d) = p_A(0) exp(-alpha s_B d / l0)       (式 10)
s_A(d) = s_A(0) exp(-alpha p_B d / l0)       (式 11)
```

で減り、B の割合は変わりません。`mosaic_slide` はこれを任意の区間について適用し（区間を分けても結果は同じ）、A の電荷の増分 `dq = -q_c (S_A / l0²) [(p 減少分) - (s 減少分)]` を返します（B は `-dq`）。donor と acceptor の割合が等しくなる距離

```
d* = l0 ln(p_A / s_A) / (alpha (s_B - p_B))      (式 12、s_B = 1 - p_B なら論文の形)
```

を過ぎると、平均の帯電の向きが反転します（`mosaic_reversal_distance`）。

### 表面を分解した滑り（3 節の数値実験）

幅の広い slider では、track の使われたサイトが残り、slider の中の場所によって割合が変わるので、式 10–11 は成り立ちません（論文の Fig. 5）。`mosaic_grid` は論文の数値実験と同じく、表面をサイトごとに分解します。slider のサイト `(x, y)` はずれ `offset` で track のサイト `(x + offset, y)` に向き合い（x が滑りの向き）、donor が acceptor に向き合うと確率 `alpha` で担体が移って、両方のサイトが使用済み（`patch_inert`）になります。ずれを 1 サイトずつ進めて `mosaic_grid_contact` を呼ぶと、滑り距離 `d = offset l0` の電荷の履歴が得られます。

論文は粗い乱数の格子を補間して閾値で切り、相関長 `l` の特徴を作っていますが、ここでは `k × k` サイトの区画を 1 つのパッチにしています（mesoscopic モデルと同じ）。幅 1 サイトの slider では、式 10–11 の割合（離散の形 `p (1 - alpha s_B)^n`）と統計的に一致することをテストで確かめています。

### パラメータの逆算（式 8–9）

同じ組の接触を繰り返して測った `dq_i` の平均と標準偏差から、`mosaic_donor_difference` は `p_i - p_j` を、`mosaic_patch_length` はパッチの大きさ `l` を求めます。分散は `l²` について線形なので、論文の近似式ではなく上の厳密な分散を解いています。

### 低水準の核

`l = l0`、`s = 1 - p` の場合の核も残しています。`mosaic_statistics(n_sites, donor_i, donor_j, probability)` は平均・標準偏差・上下限を、`mosaic_exact(uniforms, ...)` はサイト対ごとに一様乱数を 1 個使う厳密な抽選を、`sample_mosaic(stats, standard_normal)` は範囲で切った正規近似を返します。`normal_from_uniforms(u1, u2)` は Box–Muller 法です。

## 仮定と適用範囲

- パッチの対は互いに独立とします。接触面の中のパッチの空間的な並び（相関関数の形）は扱いません。パッチの位置まで追うのは [donor–acceptor の mesoscopic モデル](donor_acceptor.md) です。
- `mosaic_slide` の式は、幅が 1 サイトの slider の極限です。幅の広い slider には `mosaic_grid` を使います。計算量はサイト数に比例します。
- `l0`、`l`、`alpha`、`p` は直接は測れない量です。論文は溶融シリカの実験に `alpha = 0.1`、`p = 0.5`、`l0 = 1 nm` を仮定して `l/l0 ≈ 73`、`|p_A - p_B| ≈ 0.003` を得ています。月面の物質の値ではありません。

記法、符号の約束、参考文献は [models.md](../models.md) にあります。
