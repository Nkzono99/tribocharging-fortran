# condenser モデル

**状態: 実装済み。** 接触面をコンデンサとみなし、接触電位差で充電する古典的な接触帯電モデル（Harper; Matsusaka & Masuda。総説は Zhao et al. 2023 の 3.1 節と 3.3 節）です。既にある電荷による電位差の帰還を、移す電荷について陰的に解きます。異なる材料の組（有効な仕事関数が違う組）に使うモデルで、同じ材料・同じ状態の粒子対には駆動力がありません。

## API

| 手続き・型 | 役割 |
|---|---|
| `condenser_model` | 係数一式（`gap`、`efficiency`、`contact_potential`、`breakdown_field`、`breakdown`） |
| `condenser_exchange(model, area, potential, response, dq)` | 接触面積 `A` の 1 回の接触で、物体 i の電荷の増分を返す |
| `condenser_discharge(model, q_i, radius_i, q_j, radius_j, field, uniform)` | 交換後の放電（`da_discharge` と同じ扱い） |
| `sphere_pair_potential(q_i, radius_i, q_j, radius_j)` | 孤立球 2 つの電位差 `V_i - V_j`。`radius_j <= 0` は接地した導体 |
| `sphere_pair_response(radius_i, radius_j)` | `d(V_i - V_j)/d(dq_i) = 1/C_i + 1/C_j` |
| `condenser_capacitance(model, area)` | 接触の容量 `C_c = k eps0 A / z0` |
| `condenser_saturation(model, response)` | 交換が止まる電荷 `V_c / g` |
| `condenser_repeated(model, area, response, q0, contacts)` | 同じ接触を n 回繰り返した後の電荷（閉じた形） |
| `condenser_relaxation_number(model, area, response)` | 飽和に e 分の 1 まで近づく接触の回数 `n0` |
| `condenser_transfer(area, coefficient, v_intrinsic, v_electrostatic, response)` | 低水準の核（係数を直接渡す） |

`condenser_model` の成分:

| 成分 | 既定値 | 意味 |
|---|---|---|
| `gap` | 0.4 nm | 接触面の実効的な間隔 `z0` |
| `efficiency` | 1 | 接触の容量のうち充電に寄与する割合 `k` |
| `contact_potential` | 0 V | 接触電位差 `V_c = (W_j - W_i)/e`（i から j の向き） |
| `breakdown_field` | 0（無効） | 放電の電場 `E_bd` |
| `breakdown` | `breakdown_upper` | 放電の扱い（[donor–acceptor](donor_acceptor.md) と同じ） |

## モデル

接触面積 `A`、実効的な間隔 `z0` の平行平板コンデンサの容量を `C_c = k eps0 A / z0` とします（Zhao et al. 2023 の式 9 は `k = 1`）。`V_el = V_i - V_j` を接触の前に電荷が作っている電位差、`g = d(V_i - V_j)/d(dq_i)` を応答とすると、

```
dq_i = C_c (V_c - V_el - g dq_i)
     = C_c / (1 + C_c g) * (V_c - V_el)
```

です。電荷を移すと電位差も変わるので、それを陰的に入れています（`g = 0` にすると陽的な式 `C_c (V_c - V_el)` に戻ります）。

- `W_i < W_j`（i の仕事関数が小さい）なら電子は i から j へ移り、i は正に帯電します。eV で表した仕事関数の差は、そのままボルトとして `contact_potential` に入れられます。絶縁体の仕事関数はよく定義できないことがあり、材料の組ごとに校正が必要です。
- 孤立球の近似では `V_el = q_i/C_i - q_j/C_j`、`g = 1/C_i + 1/C_j` です（`sphere_pair_potential`、`sphere_pair_response`）。接地した壁との接触では `radius_j <= 0` とし、`V_el = q_i/C_i`、`g = 1/C_i` になります。BEM などの電場の計算から得た `V_el` と `g` を渡してもかまいません。その場合は接点の局所的な容量と、離れるときの形状を考える必要があります。
- 中性の粒子対（または接地した壁）では `V_el = g q_i` なので、`n` 回の同じ接触の後の電荷は

  ```
  q_n = q_sat + (q_0 - q_sat) exp(-n / n0),   q_sat = V_c / g,   n0 = 1 / ln(1 + C_c g)
  ```

  です。これは Matsusaka の繰り返し衝突の式（Zhao et al. 2023 の式 17）と同じ形で、`condenser_repeated` と `condenser_relaxation_number` が返します。飽和を行き過ぎることはありません。
- 放電: 交換の後に接点の電場が `E_bd` を超えたら、`condenser_discharge` で電荷を戻します（式は [donor–acceptor](donor_acceptor.md) の式 14–16 と同じ）。

## 仮定と適用範囲

- 決定論的なモデルです。同じ条件の衝突での電荷のばらつき、同じ材料どうしの帯電、粒径による極性、繰り返し接触での符号の反転は出せません（Grosshans et al. 2026 の Fig. 1）。それらには [mosaic](mosaic.md)、[donor–acceptor](donor_acceptor.md)、[SSM](ssm.md) を使います。
- `z0` と `k` は実効的な値で、表面の粗さ、真実接触面積、接触時間の影響をまとめて含みます。文献の値は大気中の実験から決めたもので、月面の真空にそのまま使えるとは限りません。
- 大気中では、離れるときの気体の放電で電荷の一部が戻ります（Matsuyama & Yamamoto の放電緩和）。`condenser_exchange` の後に `discharge_to_limit(q_i, relaxation_charge_limit(gas, radius, gap, image_factor))` を `apply_pair` で適用します（[discharge.md](discharge.md)）。Matsuyama & Yamamoto (1994) は、大気中の平衡電荷が標的の仕事関数によらないことから、平衡電荷を決めるのは接触電位差ではなくこの緩和だと論じています。

記法、符号の約束、参考文献は [models.md](../models.md) にあります。
