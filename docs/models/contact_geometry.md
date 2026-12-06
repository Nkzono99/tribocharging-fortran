# 接触面積と電荷の加算

**状態: 実装済み。** 各モデルが共通で使う補助です。

## API

| 手続き | 役割 |
|---|---|
| `sphere_area(radius)` | 球の表面積 |
| `hertz_area(radius_i, radius_j, overlap)` | 重なり量から求める Hertz 接触面積 |
| `hertz_area_force(radius_i, radius_j, force, reduced_modulus)` | 法線力から求める Hertz 接触面積 |
| `hertz_impact_area(radius_i, radius_j, density, speed, youngs_modulus, poisson)` | 衝突速度から求める最大の Hertz 接触面積（Zhang et al. 2024 の式 1） |
| `apply_pair(q_i, q_j, dq)` | i に `dq` を足し、j から引く。1 イベントにつき 1 回呼ぶ |
| `pair_contact_field(q_i, radius_i, q_j, radius_j)` | 一様に帯電した 2 球の接点の電場の、j から i への法線成分 |
| `grounded_wall_field(q, radius)` | 接地した導体平面に触れた球の接点の電場（鏡像電荷を含む）。`-q/(2 pi eps0 R²)` |
| `point_charge_field(q, separation)` | 点電荷の電場ベクトル。近傍の物体について足すと局所電場になる |

## モデル

電場を受け取るモデル（donor–acceptor、reservoir、mosaic、SSM）の引数 `field` は、どれも接点の電場の j から i への法線成分 `E.n_ij` です。i が負に帯電していると正になります。

付着のない球では、`R* = R_i R_j/(R_i + R_j)`、`a² = R* delta`、`A = π a²` です。圧縮の法線 Hertz 力 `F` に対しては `a³ = 3 F R*/(4 E*)` です。

- 計算のために接触を人工的に柔らかくしている場合は、物理的な剛性または力で面積を評価するか、補正を検証してください。動的な計算では、柔らかくすると力の履歴そのものが変わるので、力からの換算が厳密とは限りません。
- JKR の付着や剛体クランプでは、物理的な有効接触面積をホストが与える必要があります。
- 表面の粗さがあると、真実接触面積は見かけの Hertz/JKR の面積と大きく異なることがあります。

記法、符号の約束、参考文献は [models.md](../models.md) にあります。
