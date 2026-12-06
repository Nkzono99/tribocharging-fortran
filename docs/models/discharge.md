# 気体放電による電荷の上限（Paschen）

**状態: 実装済み（補助）。** 粒子の周りや接触の隙間の気体が絶縁破壊すると、粒子の電荷が抑えられます。ここには、Townsend–Paschen 形の絶縁破壊の電場と、それを使う 2 つの上限があります。

- Kok & Lacks (2009) の IV B 節: 孤立した帯電粒子の周りで放電が起きる最小の電荷
- Matsuyama & Yamamoto (1994) の放電緩和: 導体の標的から離れるときに放電で失われて残る電荷

月面の真空（`pressure <= 0`）では、気体の放電は起きず、どの上限も `huge(1.0_dp)` を返します。真空中の接点の放電を扱うなら、電場の上限で切る `breakdown_adjustment`（[donor–acceptor](donor_acceptor.md) の式 14–16）を使います。

## API

| 手続き・型 | 役割 |
|---|---|
| `discharge_gas` | 気体の圧力 `pressure`、温度 `temperature`、電離係数 `ionization_a`（A）と `ionization_b`（B）、二次電子放出係数 `secondary_emission`（γ）。既定値は 1 気圧・293 K の空気（Kok & Lacks の値） |
| `paschen_field(gas, distance)` | 幅 `L` の隙間の絶縁破壊の電場 |
| `paschen_charge_limit(gas, radius)` | 孤立した球の周りで放電が起きる最小の電荷（Kok & Lacks の式 18） |
| `relaxation_charge_limit(gas, radius, gap, image_factor)` | 標的から離れるときの放電緩和の後に残る電荷（Matsuyama & Yamamoto の式 11） |
| `discharge_to_limit(q, limit)` | `|q|` を `limit` まで下げる電荷の増分（`|q| <= limit` なら 0） |

## モデル

### 絶縁破壊の電場

```
E_br(L) = B p' / (C + ln(p' L)),   p' = P T0 / T,   C = ln[A / ln(1/γ + 1)],   T0 = 293 K
```

（Kok & Lacks の式 17）。破壊電圧 `E_br L` は `p' L = e ln(1 + 1/γ) / A` で最小値 `(B/A) e ln(1 + 1/γ)` をとります。空気の既定値では約 305 V です。`C + ln(p' L) <= 0`（Paschen 曲線の左の漸近線より左）では放電が起きないので `huge(1.0_dp)` を返します。Matsuyama & Yamamoto の式 9 も同じ形で、空気の式 10 `E_s = 44.2×10⁶ / ln(0.364 d[µm])` V/m とは、隙間 10–80 µm で 15 % 以内で一致します。

### 孤立した粒子の放電（Kok & Lacks）

表面電荷密度 σ の球が表面から距離 L に作る電場 `E_p = σ R² / (eps0 (R + L)²)`（式 18）が、どこかの L で `E_br(L)` を超えると放電が起きるとします。その最小の電荷は

```
Q_br = 4 pi eps0 min_L [ E_br(L) (R + L)² ]
```

で、`paschen_charge_limit` が L について黄金分割法で求めます。大きい粒子ほど小さい表面電荷密度で放電します。

論文の本文は、地球の大気について σ_br = 0.3、0.09 mC/m²（直径 10、100 µm）、火星について 2.4、0.04 mC/m² という値を挙げています。しかし、式 17、18 と本文の係数からは 2.3、0.34 mC/m²（地球）、73、0.84 mC/m²（火星）になり、論文の値を再現できませんでした（対数の底、単位、直径と半径の取り違えも試しました）。ここでは印刷された式のとおりに実装しています。

### 放電緩和（Matsuyama & Yamamoto）

大気中の衝突帯電では、接触で移った電荷のうち、粒子が標的から離れていく途中の放電で戻る分があり、測られる電荷はその緩和の後の値です。半径 a の粒子が隙間 d で放電を終えるとき、残る電荷は

```
Q = 4 pi eps0 a² E_s(d) / ξ(ε, d)          (式 11)
```

です。ξ は粒子の比誘電率 ε と隙間 d で決まる鏡像補正係数で、論文の Fig. 5 に数値が示されています（d/a ≈ 10⁻³ 以下で一定、d/a ≈ 1 で 1 に近づく）。ξ の計算法は別の論文にあり、ここでは入手できていないので、ホストが ξ と放電の終わる隙間 d を渡します。

### 使い方

- [condenser](condenser.md) と組み合わせると、接触で移った電荷の後に `discharge_to_limit(q_i, relaxation_charge_limit(...))` を `apply_pair` で標的へ戻すことで、Matsuyama & Yamamoto の描像になります。
- 粒子が単独で周りの気体に放電する場合（Kok & Lacks）は、電荷は気体に失われるので、`q_i = q_i + discharge_to_limit(q_i, paschen_charge_limit(...))` のように粒子だけを更新します。

記法、符号の約束、参考文献は [models.md](../models.md) にあります。
