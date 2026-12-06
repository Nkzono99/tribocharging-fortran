# tribocharging-fortran

DEM・BEM・粒子追跡コードから独立して利用できる接触帯電（triboelectric/contact charging）の Fortran 2008 ライブラリ。レゴリスなどの絶縁性粒子群で、材料・粒径・接触履歴に依存する電荷移動を調べるための初期実装です。外部依存なし、SI 単位、倍精度、グローバルな乱数状態なし。

**Status:** v0.3.0 / research prototype. 月面レゴリスについて定量的な検証を完了した予測モデルではありません。

## モデル

| モデル | 内容 | 状態 |
|---|---|---|
| [donor–acceptor](docs/models/donor_acceptor.md) | Zhang, Ozel & Hartzell (2024) の巨視的モデルと mesoscopic モデル。粒子ごとの donor・acceptor の残数と新しく触れた面積に応じた電荷移動、接点の電場による移動確率の増減、絶縁破壊による放電 | 実装済み |
| [condenser](docs/models/condenser.md) | 接触電位差で接触面のコンデンサを充電する古典的なモデル。既にある電荷の帰還を陰的に解き、繰り返し接触の飽和と放電を扱う | 実装済み |
| [reservoir](docs/models/reservoir.md) | Kok & Lacks (2009) の捕獲された高エネルギー電子のトンネル移動。トンネル距離の幾何による粒径の極性、電荷による障壁の変化、混合物の解析解 | 実装済み |
| [mosaic](docs/models/mosaic.md) | Grosjean & Waitukaitis (2023) の一般化 mosaic。donor/acceptor の割合が違う表面の 1 回の接触の分布と抽選、滑りによる枯渇と符号の反転（解析式と表面を分解した格子）、測定からのパラメータの逆算 | 実装済み |
| [SSM](docs/models/ssm.md) | Grosshans et al. (2026) の確率的スケーリング。基準衝突の統計のスケール、切断した歪正規分布からの抽選、電場による活性の低下、サイトの枯渇と回復 | 実装済み |
| [接触面積と電場](docs/models/contact_geometry.md) | Hertz 接触面積、接点の電場、粒子対への等量反符号の電荷増分 | 実装済み（補助） |
| [気体放電](docs/models/discharge.md) | Paschen の絶縁破壊電場、孤立粒子の放電の上限（Kok & Lacks）、離れるときの放電緩和（Matsuyama & Yamamoto） | 実装済み（補助） |

どのモデルも論文の式どおりに実装し、テストで式と保存則を確かめています。月面の物質と真空の条件では校正していないので、定量的な予測には校正が要ります。各ページに API、式、仮定、論文との違いがあります。モデルの共通の呼び方は [docs/models.md](docs/models.md#共通の呼び方) にあります。

記法と出典は [docs/models.md](docs/models.md)、GRAIN / BEACH への導入案は [docs/integration.md](docs/integration.md)。

## Build & test

```sh
make test       # gfortran + bounds/FP checks
make example    # 同種・異粒径の反復衝突の CSV を出力（reservoir、donor–acceptor、全モデルの比較）
make            # build/libtribocharging.a と .mod
```

Fortran Package Manager でもビルドとテストを実行できます。

```sh
fpm test
fpm run --example bipolar
fpm run --example donor_acceptor
fpm run --example models
```

## Usage

```fortran
use tribocharging
type(reservoir_model) :: model
type(surface_reservoir) :: si, sj
real(dp) :: ri, rj, qi, qj, dq
ri = 10e-6_dp; rj = 40e-6_dp
qi = 0.0_dp; qj = 0.0_dp
! Example parameters only (not measured regolith properties).
model%barrier_energy = 4.5_dp*elementary_charge
si = init_reservoir(sphere_area(ri), 1e16_dp)
sj = init_reservoir(sphere_area(rj), 1e16_dp)
! field is E.n_ij at the contact (j -> i). Positive dq adds positive charge to i.
call reservoir_exchange(model, si, sj, ri, rj, pair_contact_field(qi, ri, qj, rj), dq)
call apply_pair(qi, qj, dq)
```

ほかのモデルも同じ形（`*_model` に係数を入れ、`*_exchange` を呼び、`apply_pair` で加える）で使います。

## Design principles

- 電荷移動則は接触検出・粒子運動・電場計算・入出力と分離。ホストが接触面積・電位差・乱数・イベント時刻を提供する。
- 各カーネルの計算量には上限がある（`mosaic_exact` は O(M)、`meso_exchange` と `mosaic_grid_contact` は接触面のパッチ・サイト数に比例、`ssm_sample`、`reservoir_tunneling_distance`、`paschen_charge_limit` は回数に上限のある反復）。動的メモリ確保は `meso_init` と `mosaic_grid_init` だけ。pure 手続き。独立粒子対は並列化できるが、同一粒子を同時更新する処理はホストで競合回避する。
- 電荷は符号付き C。`dq > 0` は i の正電荷増加。必ず j から同量を引く。床との電荷交換は床の勘定をホストに持たせる。
- 入力パラメータの検証をホットループで重複実行しない。正の半径・物理弾性率・表面積、非負の面積・サイト数・係数・静電応答、[0,1] の割合/確率は事前検証する。無効入力の挙動は未定義。
- 粒子対の接触帯電は異なる仮説を比較するための代替モデル。無根拠に足し合わせない。
- ライセンスは MPL-2.0（[LICENSE](LICENSE)）。

## Next steps

1. GRAIN には `[tribocharging] model = "donor_acceptor"` として接続済み。近傍粒子を含めた接点の電場（`field = "local"`）とクーロン力（`coulomb_force = true`）は GRAIN 側で計算する。BEACH 側の初期電荷の読み込みは未実装。
2. Zhang et al. (2024) の振動実験の条件（約 1 万粒子、3 分）を GRAIN で再現し、粒径による極性と電荷分布を比較する。
3. condenser、reservoir、mosaic、SSM を GRAIN の `[tribocharging] model` から選べるようにし、同じ衝突列でモデルを比べる。
4. 月面鉱物ペア・真空条件の校正データを整理し、プラズマ帯電と接触帯電を結合する。
