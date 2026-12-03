# 巨視的 donor–acceptor モデル（Zhang, Ozel & Hartzell 2024）

**状態: 実装済み。** 論文の 2 つのモデル、巨視的モデル（2.2 節、3.4 節）と mesoscopic モデル（2.1 節）を実装しています。電荷移動、サイトの更新、電場依存、放電、有効面積の係数は論文の式のとおりです。論文の 2 粒子の計算条件では確認済みですが、振動層の実験の再現はまだ行っていません。

## API

まとめて使う手続きと、それを組み立てる低水準の手続きがあります。通常は `da_model` に係数を入れ、`da_exchange` と `da_discharge` を呼びます。

| 手続き・型 | 役割 |
|---|---|
| `da_model` | 係数一式（`site_length`、`patch_length`、`transfer_probability`、`carrier_charge`、`repelling_field`、`breakdown_field`、`breakdown`、`stochastic`）。既定値は論文 Table 2 の標準値 |
| `da_exchange(model, i, j, area, field, dq, used_area, uniforms)` | 新しく触れた面積 1 回分の交換（式 11–13）。確率的な場合は整数個のパッチだけ使い、`used_area` で使った面積を返す |
| `da_discharge(model, q_i, radius_i, q_j, radius_j, field, uniform)` | 放電の電荷（式 14–16）。`field` は交換後の接点の電場 |
| `meso_init`、`meso_exchange` ほか | mesoscopic モデル（下の表） |

低水準の手続き:

| 手続き | 役割 |
|---|---|
| `init_da_surface(area, site_length, donor_fraction, acceptor_fraction, active_fraction)` | 物体のサイトの台帳（`da_surface`）を作る。`active_fraction` は他の物体と触れうる表面の割合（式 13 の `f_A`、省略時 1） |
| `da_sites_per_patch(model)` | 1 パッチのサイト数 `round((l/l0)²)` |
| `da_patch_count(area_new, patch_length)` | 新しく触れた面積に入るパッチ対の数（整数個） |
| `da_expected(i, j, n_patches, sites_per_patch, alpha_ij, alpha_ji)` | 決定論的な移動（式 5/11） |
| `da_sample(..., uniforms)` | 同じ平均を持つ確率的な移動。一様乱数を `da_uniform_count` 個使う |
| `da_moments(...)` | 上限で切る前の確率的な移動の平均と標準偏差 |
| `da_apply(i, j, transfer, carrier_charge, dq)` | 両方の台帳を更新し（式 6/13）、`dq_i` を返す |
| `pair_contact_field(q_i, radius_i, q_j, radius_j)` | 2 物体の電荷による接点の電場 |
| `point_charge_field(q, separation)` | 点電荷の電場ベクトル（式 9）。近傍の物体について足すと局所電場になる |
| `repelled_probabilities(alpha, carrier_charge, field, repelling_field, alpha_ij, alpha_ji)` | 電場に応じた移動確率（式 2/12） |
| `breakdown_adjustment(q_i, radius_i, q_j, radius_j, breakdown_field, mode, uniform, field)` | 放電（式 3/14–16）。`mode` は `breakdown_upper`、`breakdown_lower`、`breakdown_stochastic`。`field` を省くと 2 物体の電場を使う |
| `hertz_impact_area(radius_i, radius_j, density, speed, youngs_modulus, poisson)` | 衝突の最大 Hertz 接触面積（式 1） |
| `binomial_draw(trials, p, uniform)`、`inverse_normal_cdf(probability)` | `da_sample` の補助 |

## モデル

DEM で使うことを想定したモデルです。1 回の接触の統計は mosaic の描像（[mosaic.md](mosaic.md)、Grosjean & Waitukaitis の式 1–5）と同じで、それに物体ごとの「残っているサイトの台帳」を加えています。接触を繰り返すと表面のサイトが減っていきます。

Zhang, Ozel & Hartzell (2024) の巨視的モデルは、表面のパッチを個別に追う代わりに、粒子ごとの donor・acceptor の密度と新しく触れた面積で電荷移動を表します。対応は次のとおりです。

| 手続き | 論文の式 |
|---|---|
| `da_expected` | 式 5/11 |
| `da_apply` | 式 6/13 |
| `repelled_probabilities` | 式 2/12 |
| `breakdown_adjustment` | 式 3/14–16 |

`da_sample` は、平均が式 11 に一致する確率的な版で、ここで追加したものです。

### 状態

物体 i の状態（`da_surface`）は、サイトの数 `sites = S_i/l0²`、残っている donor の数 `D_i` と acceptor の数 `A_i` です。割合を `p_i = D_i/sites`、`s_i = A_i/sites` と書き、`p_i + s_i <= 1` です。donor は符号つき電荷 `q_c`（電子なら `-e`）の担体を 1 個渡すことができ、acceptor は 1 個受け取ることができます。同じ種類のサイトは一辺 `l` のパッチ、つまり `n = (l/l0)²` 個のサイトにわたってそろっているとします。

### 電荷移動

新しく触れた面積 `dA` に対し、ホストはパッチ対の数 `N = floor(dA/l²)` を数え（`da_patch_count`）、端数は次に持ち越します。パッチ対はそれぞれ独立に、次のどれかになります。

```
i の donor が j の acceptor に向き合う   確率 P+ = p_i s_j
j の donor が i の acceptor に向き合う   確率 P- = p_j s_i
移動なし                                 それ以外
```

移動が起きるパッチでは、n 個の担体がそれぞれ確率 `alpha_ij`（i から j）または `alpha_ji` で移ります。2 種類のパッチ対の数（多項分布）を K+、K- とすると、

```
n_ij ~ Binomial(n K+, alpha_ij),   n_ji ~ Binomial(n K-, alpha_ji)
D_i -= n_ij,  A_j -= n_ij,  D_j -= n_ji,  A_i -= n_ji
dq_i = -q_c (n_ij - n_ji),  dq_j = -dq_i
E[n_ij - n_ji]   = N n (alpha_ij P+ - alpha_ji P-)
Var[n_ij - n_ji] = N { P+ [n alpha_ij (1-alpha_ij) + (n alpha_ij)²] + P- [n alpha_ji (1-alpha_ji) + (n alpha_ji)²]
                       - n² (alpha_ij P+ - alpha_ji P-)² }
```

- `n = 1` かつ `s = 1 - p` のとき、[mosaic.md](mosaic.md) の核と完全に一致します。n が大きいと標準偏差は `sqrt(N) n alpha sqrt(P+ + P-)` に近づきます（Grosjean & Waitukaitis のパッチ支配の極限）。
- `da_moments` はこのモーメントを返します。`da_sample` は呼び出し側が渡す 4 個の一様乱数から `(n_ij, n_ji)` を引きます。`da_expected` は平均場の増分を返します。`da_apply` は両方の台帳を更新して `dq_i` を返します。
- 移動する数は、残っている donor と acceptor の数で上限を切ります。数が負になることはなく、物体の電荷は常に `-q_c ×（失った donor − 失った acceptor）` に等しくなります。

### 仮定とその帰結

- **よく混ざった表面。** 接触は各表面の平均の割合でサイトを引きます。物体のどこで触れたかは追いません。同じ場所でもう一度触れても、新しい表面として扱います。
- **使ったサイトは不活性になる。** Grosjean & Waitukaitis の滑りのモデル（式 10–11）と同じで、回復はありません。
- **同じ材料・同じ状態なら平均は 0。** その場合の電荷のやり取りは純粋に確率的です。
- **粒径による極性には、割合の非対称が必要。** 小さい物体は 1 回の接触で表面のより大きな割合を使います。donor が減る相対的な速さは相手の acceptor の割合に、acceptor が減る速さは相手の donor の割合に比例します。
  - `s > p`: 小さい物体の donor が先に尽き、受け取る側になる（担体が電子なら負）。
  - `s = p`: 両方が同じように減り、極性は生じない。
  - `s < p`: 符号が逆になる。

  表面準位型のリザーバー（[reservoir.md](reservoir.md)）は、acceptor が豊富で減らない極限に当たります。この傾向は、繰り返し衝突する 1 対の粒子（テストと `example/donor_acceptor.f90`）でだけ確かめており、多数の粒子の衝突網では確かめていません。
- **イベントではなく面積の増分で適用する。** 平均もパッチの数も `dA` について加法的なので、ホストは接触面積が過去の最大を超えるたびに核を適用できます。1 回の接触の合計は最大面積で決まり、時間刻みによりません。滑りや転がりで新しい表面が触れる効果は含みません。
- **飽和は電場から生じる。** 次の 2 つの仕組みがなければ、電荷はサイトが尽きるまで増え続けます。

### 電場依存と放電（論文の式 12、14–16）

`E_ij` を接点の電場の j から i への法線成分、`E_r` を反発電場、`E_bd` を絶縁破壊の電場とします。

```
E_ij      = (Q_j/R_j² - Q_i/R_i²) / (4 pi eps0)             pair_contact_field（R_j <= 0 は電荷のない平面）
alpha_ij  = alpha [1 - sgn(q_c) E_ij/E_r]                   repelled_probabilities（[0, 1] に切る）
alpha_ji  = alpha [1 + sgn(q_c) E_ij/E_r]
|E_ij| > E_bd のとき:                                       breakdown_adjustment が dq_i を返す
  upper       dq_i = 4 pi eps0 R_i² R_j² (E_ij -/+ E_bd) / (R_i² + R_j²)     電場を E_bd に戻す
  lower       dq_i = (Q_j - Q_i)/2                                           電荷を等分する
  stochastic  upper + X (lower - upper),  X は [0, 1) の一様乱数
```

放電では donor と acceptor の数は変わりません。相手が平面のとき、`upper` では球に `4 pi eps0 R_i² E_bd` が残り、`lower` では 0 になります。

### mesoscopic モデル（2.1 節）

球面を一辺 `l` のパッチに分け、パッチごとに donor か acceptor か（あるいは不活性）を決めて追跡するモデルです。論文はこのモデルの平均が巨視的モデルと一致することを示し（Fig. 3）、DEM には巨視的モデルを使っています。ここでも 2 粒子の検証用として実装しています。

| 手続き・型 | 役割 |
|---|---|
| `meso_surface` | パッチの地図。種類 `kind`（`patch_donor`、`patch_acceptor`、`patch_inert`）と残りの要素数 `remaining` |
| `meso_patch_total(radius, patch_length)` | 球面のパッチ数（`meso_init` に渡す一様乱数の数） |
| `meso_init(surface, model, radius, donor_probability, uniforms, acceptor_probability)` | パッチの種類を乱数で決める。各パッチは `N_ele = (l/l0)²` 個の要素で始まる。`acceptor_probability` の既定は `1 − donor_probability` |
| `meso_uniform_count(model, area)` | 1 回の接触に必要な一様乱数の数（位置に 4 個 + パッチ対ごとに 1 個） |
| `meso_exchange(model, i, j, area, field, uniforms, dq)` | 1 回の接触の電荷移動（論文の手順 1–3）。放電（手順 4）は呼び出し側が `da_discharge` で行う |

論文の手順との対応は次のとおりです。

1. **接触面の選択:** 各球の表面上に一様な乱数で位置を選び、そのまわりの `k × k` 個のパッチを接触面とします。`k = round(sqrt(A)/l)` で、論文の `N_patch = (L/l)²`（`L = sqrt(A)`）に当たります。
2. **移動確率の調整:** 接点の電場から式 2 で `α_i→j`、`α_j→i` を求めます。
3. **電荷移動:** 向かい合うパッチの組ごとに、i の donor パッチが j の acceptor パッチに向き合っていれば `ΔN = Σ_{k=1}^{N_ele} [X_k < α_i→j N_d N_a / N_ele²]` 個の担体が移り、両方のパッチの要素がその数だけ減ります（逆向きも同様）。この和は二項分布 `Binomial(N_ele, α N_d N_a/N_ele²)` なので、一様乱数 1 個から引きます。
4. **放電:** 式 3 は `breakdown_upper` の放電に当たります。

球面は、`z = cos θ` について等しい高さの帯 `n_z = round(2R/l)` 本と、経度方向 `n_φ = round(2πR/l)` 個に分けます。どのパッチも面積は `4πR²/(n_z n_φ) ≈ l²` で等しくなります。極の近くのパッチは細長くなり、接触面がそこにかかると形はゆがみますが、面積とパッチ数は保たれます。接触面の行が極を越える場合は、球面の内側にずらします。

### 論文との違い

- **確率的な巨視的移動は追加機能。** 論文の巨視的モデルは決定論的（`stochastic = .false.`、`da_expected`）で、ばらつきは放電と mesoscopic モデルから生じます。`da_sample` は表面の平均の割合からパッチ対を引き、パッチの位置は追いません。パッチの位置まで追うのが mesoscopic モデル（`meso_exchange`）です。
- **電場の合計はホストが行う。** 論文の DEM は接点での全電場（式 9 の近傍粒子の和）を使います。核は接点の電場の法線成分を引数で受け取るので、ホストが `point_charge_field` を近傍の物体について足して渡します。`pair_contact_field` は論文の 2 粒子の式（2.1 節）です。
- **クーロン力はホストが計算する。** 論文の DEM は、半径の 5 倍の打ち切り距離までクーロン力を運動方程式に入れています（式 8–9）。力の計算は粒子の運動を扱うホストの役目で、このライブラリは `point_charge_field` を提供するだけです。GRAIN では `[tribocharging]` の `field = "local"` と `coulomb_force = true` で使えます。
- **確率を切る。** 式 12 は電場が強いと [0, 1] を外れるので、結果を切っています。
- **面積の数え方はホストが決める。** 論文は、2 粒子が近づく間に Hertz 面積が増えた分すべてに式 11 を適用し、DEM の剛性 `E'` を下げているときは面積に `(E'/E)^(2/5)` を掛けます。核は、ホストが渡した新しい面積をそのまま使います。

### 論文のパラメータ

論文 Table 2 の標準値です。

| パラメータ | 値 |
|---|---|
| `l0` | 4 nm |
| `p_d0` / `p_a0` | 0.3 / 0.7 |
| `alpha` | 0.2 |
| `E_r` | 10 MV/m |
| `E_bd` | 1.5 MV/m（真空の実験への当てはめでは 0.56 MV/m） |
| mesoscopic のパッチの大きさ `l` | 450 nm |

これらは、真空中で振動させた 150 µm と 250 µm のジルコニア–シリカのビーズに対して選ばれた値で、その実験では小さいビーズが正に帯電しました。論文は、このモデルが強く撹拌される系を対象とし、静止に近い層では分極と表面上の電荷の偏りが必要になると述べています。

### 数値法と適用範囲

- `da_moments` と `da_expected` は、上限で切る前の過程を表します。残っている donor や acceptor が 1 パッチ分より少ないと、抽選側の上限のために `da_sample` の平均は `da_expected` より小さくなります。そこではパッチの描像そのものが成り立たないので、枯渇の近くではどちらのモードも信頼できません。
- サイトの数は大きいことを前提にしています。サイトが数個しかない表面はモデルの対象外です。
- `binomial_draw` は、小さい側の期待値が 30 未満なら累積分布の逆変換を使い、それ以上なら正規乱数（`inverse_normal_cdf`、Acklam の近似）を丸めます。一様乱数を 1 個使い、計算量には上限があります。

記法、符号の約束、参考文献は [models.md](../models.md) にあります。
