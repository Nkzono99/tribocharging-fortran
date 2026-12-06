# 確率的スケーリングモデル（SSM, Grosshans et al. 2026）

**状態: 実装済み。** 制御した基準の衝突実験で測った衝突電荷の平均、標準偏差、歪度、最小値を、衝突ごとの条件にスケールして電荷を引くモデルです（Grosshans et al. 2026, PRX 16, 011023。式は arXiv:2505.23775v3 で確認）。粒子と接地した導体壁の接触（異なる材料）と、粒子どうしの接触（同じ材料）を同じ枠組みで扱います。モーメントのスケーリング（式 11）、切断した歪正規分布からの抽選（式 12、13）、電場による活性の低下（式 20–25）、サイトの枯渇と回復（式 26–28）、接触面積の比（式 16、19）を実装しています。

## API

| 手続き・型 | 役割 |
|---|---|
| `ssm_model` | 基準の統計 `reference`（`ssm_reference`）、`saturation_field`（`|E_sat|`）、`regeneration_time`（`tau_r`） |
| `ssm_reference` | 基準の衝突電荷の平均 `impact_mean`（µ0）、標準偏差 `impact_sigma`（σ0）、歪度 `impact_skewness`（γ0）、最小値 `impact_min`（ΔQ0,min） |
| `ssm_surface` | 粒子の充電サイトの密度比 `density_ratio`（c/c0、新しい粒子は 1） |
| `ssm_wall_exchange(model, particle, area_ratio, area_fraction, field, uniform, dq)` | 粒子と接地した壁の接触（式 3a）。粒子の電荷の増分を返し、粒子のサイトを減らす |
| `ssm_pair_exchange(model, i, j, area_ratio, area_fraction_i, area_fraction_j, field, uniforms, dq)` | 粒子どうしの接触（式 3b）。一様乱数を `ssm_pair_uniform_count = 2` 個使う |
| `ssm_regenerate(model, surface, elapsed)` | 時間 `elapsed` のあいだのサイトの回復（式 27 の第 2 項） |
| `ssm_wall_activity(model, field)`、`ssm_particle_activity(model, field)` | 活性の比 `alpha_w/alpha0`、`alpha_i/alpha0`（式 25a、25b） |
| `ssm_particle_moments(ref, site_ratio)` | 粒子から出る電荷の平均、標準偏差、歪度（式 11b–d） |
| `ssm_wall_transfer(ref, site_ratio)` | 壁から粒子への決定論的な電荷（式 11a） |
| `ssm_upper_limit(moments)` | 出る電荷の上限 `Q_i,max`（式 13、A5） |
| `ssm_sample(moments, uniform)` | 切断した歪正規分布から `Q_i` を逆変換で引く（式 12） |
| `ssm_wall_area_ratio(radius, speed, reference_radius, reference_speed, roughness, contact_factor)` | 壁の接触の面積比 `A/A0`（式 16） |
| `ssm_pair_area_ratio(radius_i, radius_j, speed, reference_radius, reference_speed, roughness)` | 粒子どうしの面積比 `A/A0`（式 19） |
| `ssm_wall_area_fraction(density, speed, compliance, contact_factor)`、`ssm_pair_area_fraction(radius_i, radius_j, density, speed, compliance)` | 枯渇に使う接触面積の割合 `A_m/A_p`（式 29a、29b） |
| `ssm_contact_factor(radius, area, rolling_factor)` | 転がりと滑りの係数 `beta_c = 4 beta_a r (pi/A_w)^(1/2)`（II D 節） |
| `ssm_reference_skewness(mean, sigma, minimum, maximum)` | 基準の歪度 γ0 を平均・標準偏差・最小値・最大値から求める（式 A4、III A 節） |
| `skew_normal_cdf(z, a)`、`owen_t(h, a)` | 標準歪正規分布の累積分布と Owen の T 関数 |

## モデル

### 電荷の分解とスケーリング

壁から粒子 i へ移る電荷を `Q_w`、i から相手へ移る電荷を `Q_i` とすると、衝突電荷は壁との接触で `ΔQ_iw = Q_w - Q_i`（式 3a）、粒子どうしで `ΔQ_ij = Q_j - Q_i`（式 3b）です。導体の壁からの移動は決定論的、絶縁体の粒子からの移動は二項分布（活性なサイト `N_i` 個がそれぞれ確率 p で移る）とし、その平均・標準偏差・歪度を基準の衝突からスケールします。

```
mu_w    = ΔQ0,min  N_w/N_w0                    (11a)
mu_i    = (ΔQ0,min - mu0) N_i/N0               (11b)
sigma_i = sigma0 sqrt(N_i/N0)                  (11c)
gamma_i = -gamma0 sqrt(N0/N_i)                 (11d)
N_w/N_w0 = (A/A0)(alpha_w/alpha0),   N_i/N0 = (A/A0)(alpha_i/alpha0)(c/c0)     (14)
```

`ssm_wall_transfer` と `ssm_particle_moments` の `site_ratio` がこの `N/N0` です。高水準の呼び出しはこれを `area_ratio`、活性の比、`density_ratio` から組み立てます。

### 抽選（式 12、13）

`Q_i` は、平均 `mu_i`、標準偏差 `sigma_i`、歪度 `gamma_i` の歪正規分布を、0 と `Q_i,max` のあいだに切って規格化した分布から引きます。上限は二項分布のすべてのサイトが移る場合で、

```
Q_i,max = mu_i (gamma_i mu_i - 2 sigma_i) / (gamma_i mu_i - sigma_i)     (13)
```

です。`gamma_i mu_i >= sigma_i`（二項分布では起こらない組み合わせ）のときは有限の上限がないので、上限を置きません（`ssm_upper_limit` は `±huge(1.0_dp)` を返す）。`ssm_sample` は、歪正規分布のパラメータ（位置 ξ、尺度 ω、形 a）をモーメントから求め、累積分布 `Phi(z) - 2 T(z, a)` を Newton 法と二分法で逆変換します。歪正規分布の歪度は 0.9953 までしか表せないので、`|gamma|` を 0.99 で切ります。

### 電場による活性（式 20–25）

接点の電場 `E` が担体の移動を妨げると、活性なサイトの割合が減ります。

```
alpha_w/alpha0 = 1 + sgn(ΔQ0,min)      E.n / |E_sat|     (25a)
alpha_i/alpha0 = 1 - sgn(ΔQ0,min - mu0) E.n / |E_sat|     (25b)
```

どちらも [0, 1] に切ります。`n` は相手（壁）から粒子に向かう法線で、ほかのモデルの `field`（j から i への法線成分）と同じ向きです。粒子どうしの接触では、j の活性に `-field` を使います。接地した壁の上の帯電した球の接点の電場は、鏡像電荷を含めて `grounded_wall_field(q, radius) = -q/(2 pi eps0 R²)` です。論文は `|E_sat| = C_sat/(2 pi eps)`、`C_sat = 500 µC/m²`（大気圧の空気）で約 9.0 MV/m を使っています。`saturation_field = 0`（既定）で無効になります。

### サイトの枯渇と回復（式 26–28）

接触のたびに、粒子の密度比は

```
c_m/c0 = c_{m-1}/c0 * [1 - (A_m/A_p)(alpha_i,m/alpha0)(Q_i,m/Q_i,max)]      (26)
```

で減ります。`A_m/A_p` は接触面積と粒子の表面積 `4 pi r²` の比で、ホストが `area_fraction` として渡します。論文の式 29（反発係数 1、`chi_p >> chi_w`）は `ssm_wall_area_fraction` と `ssm_pair_area_fraction` にあり、`compliance` は `chi_p = (1 - nu²)/E` です。壁は接地した導体なので減りません。`ssm_regenerate` は式 27 の第 2 項を連続時間の形 `d(c/c0)/dt = (1 - c/c0)/tau_r` で積分します。

### 接触面積の比（式 16、19）

`ssm_wall_area_ratio` は `beta_c (r/r0)^(2 beta_r) (v/v0)^(4/5)`、`ssm_pair_area_ratio` は `[r_i⁵ r_j⁵ / (r0⁵ (r_i+r_j)² (r_i³+r_j³)) (v/v0)²]^(2 beta_r/5)` です。`beta_r` は粗さの補正（論文は 2.4）、`beta_c` は転がりと滑りによる面積の増加（論文の壁の接触では `4 beta_a r (pi/A_w)^(1/2)`、`beta_a = 1`。`ssm_contact_factor`）です。式 16 では速度の指数が `beta_r` によらず 4/5 で、論文のとおりに実装しています。面積比はホストが別の方法で求めて渡してもかまいません。

## 仮定と適用範囲

- 基準の衝突（新しく帯電していない粒子が、外部電場なしで導体の標的に衝突する）の 4 つの統計量が必要です。論文の PMMA と PS の値は大気圧・室温の実験のもので、月面の真空や月面の物質には使えません。このライブラリは基準の値を同梱していません。
- `ΔQ0,min` を壁からの移動の平均 `mu_w0` とみなす近似（式 10）が、論文の挙げる最大の不確かさです。
- 粒子どうしの接触の分布を、壁との接触の測定から推定しています（論文の III B 節で検証）。異なる材料の絶縁体どうしの接触は、論文で検証された使い方ではありません。
- 放電は入れていません。電場による飽和は活性の低下で表します。大気中の放電の上限が要るなら [discharge.md](discharge.md) の手続きを別に使います。

記法、符号の約束、参考文献は [models.md](../models.md) にあります。
