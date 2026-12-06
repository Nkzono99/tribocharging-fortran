# 捕獲された高エネルギー電子のリザーバー（Kok & Lacks 2009）

**状態: 実装済み。** 同じ材料の絶縁体粒子の帯電を、表面の欠陥準位に捕獲された高エネルギー電子が衝突のときに相手の空いた低エネルギー準位へトンネルすることで説明するモデル（Lowell & Truscott; Lacks et al. 2008; Kok & Lacks 2009）です。トンネル距離 δ の幾何による 1 回の衝突の非対称（Kok & Lacks の式 6–10）と、粒子の電荷による障壁の変化（式 2、4、5）を入れています。

## API

| 手続き・型 | 役割 |
|---|---|
| `reservoir_model` | 係数一式（下の表） |
| `surface_reservoir`、`init_reservoir(area, donor_density)` | 物体の状態。表面積 `area` と、残っている捕獲電子の数 `donors`（式 1 の `4 pi R² rho_H,0`） |
| `reservoir_exchange(model, i, j, radius_i, radius_j, field, dq, uniforms)` | 1 回の衝突。両方の状態を更新し、i の電荷の増分を返す。`radius_j <= 0` は平面 |
| `reservoir_tunneling_distance(model, field)` | i から出る担体のトンネル距離（式 2、4、5）。j から出る担体には `-field` を渡す |
| `tunneling_area(radius_i, radius_j, distance)` | 相手の表面から距離 δ 以内にある i の表面積（式 6–9） |
| `reservoir_transfer(i, j, area, probability_i, probability_j, dq)` | 接触面積に比例させる低水準の核（下の「面積で閉じる版」） |

`reservoir_model` の成分:

| 成分 | 既定値 | 意味 |
|---|---|---|
| `tunneling_distance` | 1 nm | `barrier_energy <= 0` のときに使う一定のトンネル距離 δ0 |
| `barrier_energy` | 0（無効） | 障壁の高さ `E_b0`（J）。正なら δ0 を式 2 から求め、電荷による帰還（式 4、5）も入れる |
| `collision_time` | 1 ns | 衝突の時間 `t_coll` |
| `trap_radius` | 0.1 nm | 捕獲準位の井戸の半径 `a` |
| `distance_factor` | 1 | 半経験的な係数 `C_E`（`delta_eff = C_E delta_0`、IV C 節） |
| `carrier_charge` | `-e` | 担体 1 個の符号つき電荷 |
| `stochastic` | `.false.` | `.true.` なら移る数を二項分布から引く（一様乱数を `reservoir_uniform_count = 2` 個使う） |

## モデル

### 1 回の衝突

粒子 i の表面の捕獲電子は一様に分布しているとし（密度 `D_i / S_i`）、衝突の瞬間に相手の表面から距離 δ 以内にある表面積 `A_i` 上の電子がすべて相手へ移ると考えます。球と球では（式 8–9）

```
A_i = pi R_i delta (2 R_j + delta) / (R_i + R_j)
n_i = D_i * min(1, A_i / S_i),   n_j = D_j * min(1, A_j / S_j)
D_i <- D_i - n_i,   D_j <- D_j - n_j
dq_i = -q_c (n_i - n_j)
```

です。受け取る側（低エネルギーの空き準位）の容量は無限とします。新しい粒子どうしでは、これは式 10

```
dq_i = pi e rho_H,0 delta² (R_i - R_j) / (R_i + R_j)
```

になり、大きいほうの粒子が正、小さいほうが負に帯電します。相手が平面のときは `A_i = 2 pi R_i delta`、平面の側は `A = pi delta (2 R_i + delta)` です（`tunneling_area`）。

論文の式 12 は `C_ij = delta/(4 pi R_i) (2 R_j + delta)/(R_i + R_j)` と印刷されていますが、式 9 を `4 pi R_i² rho` で割ると `delta (2 R_j + delta) / (4 R_i (R_i + R_j))` になり、π の因子が合いません。ここでは式 9 と式 10 に合う後者を使っています。

### トンネル距離と電荷の帰還

捕獲準位の井戸から相手の準位へ、衝突の時間のうちにトンネルできる最大の距離は（式 2）

```
delta = hbar / sqrt(8 m E_b) * ln( hbar t_coll / (eta m a²) ),   eta = (1.12 / pi²)(2 + pi)
```

です。`E_b0 = 4.5 eV`、`t_coll / a² = 1 ns/Å²` で約 0.77 nm になります。粒子が帯電していると、障壁は `E_b = E_b0 + e ΔV`（式 4）、`ΔV = delta/(4 pi eps0) (q_i/R_i² - q_j/R_j²)`（式 5）に変わります。接点の電場の j から i への法線成分 `E`（`pair_contact_field` と同じ向き）を使うと、i から出る担体については `E_b = E_b0 + q_c E delta` です。式 2 と式 5 は δ を介してつながっているので、核は `delta sqrt(E_b0 + q_c E delta) = c` を二分法で解きます。

- i が負に帯電していると（`E > 0`、電子なら `q_c E < 0`）障壁が下がり、i から電子が出やすくなります。帯電を抑える向きの帰還です。
- 電場が強く障壁が消える（解がない）と、`reservoir_tunneling_distance` は `huge(1.0_dp)` を返し、その側の捕獲電子はすべて移ります。論文の述べる「急な遷移」です。
- 近傍の粒子の電場まで含めたいときは、`point_charge_field` の和の法線成分を `field` に渡します。

### 面積で閉じる版（`reservoir_transfer`）

`reservoir_transfer` は、トンネル距離の代わりにホストが渡す接触面積 `a = min(A, S_i, S_j)` と、向きごとの確率 `p_i`、`p_j` で閉じる版です。

```
n_i = D_i a / S_i p_i,   n_j = D_j a / S_j p_j,   dq_i = e (n_i - n_j)
```

1 回の衝突では両方の粒子が同じ数の電子を失いますが、小さい粒子は自分の電子をより大きな割合で失うので、繰り返すと小さい粒子が負になります（Lacks et al. 2008 の「多重衝突」の機構）。`reservoir_exchange` はこの機構と式 10 の幾何の機構の両方を含みます。

## 仮定と適用範囲

- 低エネルギー電子の移動、受け取る側の準位の枯渇、捕獲準位の回復はありません。
- 放電は入れていません。必要なら `breakdown_adjustment` を別に呼びます。論文は Paschen の法則による放電の目安（式 17、18）を議論していますが、ここには含めていません。
- 理想的な球の 1 点接触です。不規則な形、複数の接点、こすれの効果は `distance_factor`（`C_E`）でまとめて表します。`C_E` は帯電の時定数を変えますが、電場で決まる最終的な電荷は変えません。
- `rho_H,0` と `E_b0` は不確かで、論文は 10^14–10^20 m^-2 と ≤ 4.5 eV の範囲で結果を示しています。月面の物質の値は校正されていません。
- 論文の集団の速度式（式 11–16）は、衝突ごとに核を呼ぶホストの計算で置き換わるので、ここには含めていません。

`example/bipolar.f90` は `reservoir_transfer` を、`example/models.f90` は `reservoir_exchange` を使う、人工的なパラメータでの繰り返し接触の計算です。

記法、符号の約束、参考文献は [models.md](../models.md) にあります。
