# 物理モデルと仮定

モデルごとのページに、API、式、仮定をまとめています。

| モデル | 状態 |
|---|---|
| [巨視的 donor–acceptor（Zhang, Ozel & Hartzell 2024）](models/donor_acceptor.md) | 実装済み |
| [condenser モデル（Harper; Matsusaka & Masuda）](models/condenser.md) | 実装済み |
| [捕獲された高エネルギー電子のリザーバー（Kok & Lacks 2009）](models/reservoir.md) | 実装済み |
| [一般化した mosaic モデル（Grosjean & Waitukaitis 2023）](models/mosaic.md) | 実装済み |
| [確率的スケーリングモデル（SSM, Grosshans et al. 2026）](models/ssm.md) | 実装済み |
| [接触面積、接点の電場、電荷の加算](models/contact_geometry.md) | 実装済み（補助） |
| [気体放電による電荷の上限（Paschen）](models/discharge.md) | 実装済み（補助） |

「実装済み」は論文の式どおりに実装し、テストで式と保存則を確かめたという意味です。どのモデルも月面の物質と真空の条件では校正していないので、定量的な予測には校正が要ります。モデルは互いに代替であり、増分を足し合わせて使うものではありません。

## 共通の呼び方

どのモデルにも、係数をまとめた `*_model` 型と、1 回の接触を処理する `*_exchange` があります。`*_exchange` は物体 i の電荷の増分 `dq` を返すので、ホストは `apply_pair(q_i, q_j, dq)` で両方に加えます。

| モデル | 係数 | 物体の状態 | 1 回の接触 | 接触の入力 | 一様乱数 |
|---|---|---|---|---|---|
| donor–acceptor | `da_model` | `da_surface` | `da_exchange(model, i, j, area, field, dq, used_area, uniforms)` | 新しく触れた面積 | 確率的なら `da_uniform_count` |
| mesoscopic | `da_model` | `meso_surface` | `meso_exchange(model, i, j, area, field, uniforms, dq)` | 接触面積 | `meso_uniform_count(model, area)` |
| condenser | `condenser_model` | なし（電荷だけ） | `condenser_exchange(model, area, potential, response, dq)` | 接触面積、電位差、応答 | なし |
| reservoir | `reservoir_model` | `surface_reservoir` | `reservoir_exchange(model, i, j, radius_i, radius_j, field, dq, uniforms)` | 半径 | 確率的なら `reservoir_uniform_count` |
| mosaic | `mosaic_model` | `mosaic_surface`（割合） | `mosaic_exchange(model, i, j, area, field, dq, uniforms)` | 接触面積 | `mosaic_uniform_count` |
| SSM | `ssm_model` | `ssm_surface` | `ssm_pair_exchange(...)`、`ssm_wall_exchange(...)` | 面積比 `A/A0` と `A/(4 pi r²)` | `ssm_pair_uniform_count`（壁は 1） |

- `field` は接点の電場の j から i への法線成分（V/m）です。2 物体だけなら `pair_contact_field`、接地した壁なら `grounded_wall_field`、近傍まで含めるなら `point_charge_field` の和を使います。
- 放電は `da_discharge`、`condenser_discharge`、または `breakdown_adjustment` で、交換の後に別に呼びます。気体の放電の上限は `paschen_charge_limit` と `relaxation_charge_limit`（[discharge.md](models/discharge.md)）です。
- 乱数はホストが [0, 1) の一様乱数として渡します。核は乱数の状態を持ちません。
- 型の成分の既定値は、型名だけで宣言した変数に入ります。成分を一部だけ指定する構造体構成子（`da_model(site_length=...)`）は、nvfortran 23.9 ではコンパイルできないので、成分ごとに代入してください。

## 記法

- 入力はすべて SI 単位、電荷は符号つきです。`e = 1.602176634e-19 C`。
- 各モデルは粒子 i の電荷の増分 `dq` を返し、粒子 j は `-dq` を受け取ります。閉じた粒子対では丸め誤差の範囲で電荷が保存します。すでに持っている電荷の管理はホスト（呼び出し側のコード）の役目です。
- 平均場のモデルで電子の数が端数になるのは期待値を表すためで、離散的な移動の数ではありません。
- 入力は有限で物理的に許される値であることを前提にしています。

## 参考文献

- Forward, Lacks & Sankaran (2009), *Triboelectric charging of lunar regolith simulant*, JGR Space Physics. https://doi.org/10.1029/2009JA014559. 極性の定性的な比較対象（JSC-1、低圧の窒素中。月面の真空ではない）。
- Sternovsky et al. (2002), *Contact charging of lunar and Martian dust simulants*. https://doi.org/10.1029/2002JE001897
- Duff & Lacks (2008), *Particle dynamics simulation of triboelectric charging in granular insulator systems*. https://doi.org/10.1016/j.elstat.2007.08.005
- Lacks, Duff & Kumar (2008), *Nonequilibrium Accumulation of Surface Species and Triboelectric Charging in Single Component Particulate Systems*. https://doi.org/10.1103/PhysRevLett.100.188305
- Grosshans & Jantač (2023), *Recent progress in CFD modeling of powder flow charging during pneumatic conveying*. https://doi.org/10.1016/j.cej.2022.140918
- Grosjean & Waitukaitis (2023), *Asymmetries in triboelectric charging: Generalizing mosaic models to different-material samples and sliding contacts*. https://doi.org/10.1103/PhysRevMaterials.7.065601
- Zhang, Y., Ozel, A. & Hartzell, C. M. (2024), *A macroscopic donor–acceptor-based discrete element model for contact electrification of insulating granular materials*. https://doi.org/10.1016/j.powtec.2023.119029
- Grosshans et al. (2026), *Unifying Same- and Different-Material Particle Charging through Stochastic Scaling*. https://doi.org/10.1103/k45s-g74h 。式は次の版で確認: https://arxiv.org/abs/2505.23775v3
- Kok, J. F. & Lacks, D. J. (2009), *Electrification of granular systems of identical insulators*, Phys. Rev. E 79, 051304. https://doi.org/10.1103/PhysRevE.79.051304 （arXiv:0902.3411 で確認）
- Zhao et al. (2023), *Electrostatics of granules and granular flows: A review*, Advanced Powder Technology 34, 103895. condenser モデル（3.1 節）と繰り返し衝突のモデル（3.3 節）の総説。
- Matsuyama, T. & Yamamoto, H. (1994), *Characterizing the Electrostatic Charging of Polymer Particles by Impact Charging Experiments*, 粉体工学会誌 31, 157–162. https://doi.org/10.4164/sptj.31.157 。condenser モデル（式 1）と放電緩和（式 9–11）。
- Matsusaka, S. & Masuda, H. (2003), *Electrostatics of particles*, Advanced Powder Technology 14, 143–166. （本文は未確認。Zhao et al. 2023 の引用による）
