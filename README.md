# tribocharging-fortran

DEM・BEM・粒子追跡コードから独立して利用できる接触帯電（triboelectric/contact charging）の Fortran 2008 ライブラリ。レゴリスなどの絶縁性粒子群で、材料・粒径・接触履歴に依存する電荷移動を調べるための初期実装です。外部依存なし、SI 単位、倍精度、グローバルな乱数状態なし。

**Status:** v0.2.0 / research prototype. 月面レゴリスについて定量的な検証を完了した予測モデルではありません。

## モデル

| モデル | 内容 | 状態 |
|---|---|---|
| [donor–acceptor](docs/models/donor_acceptor.md) | Zhang, Ozel & Hartzell (2024) の巨視的モデルと mesoscopic モデル。粒子ごとの donor・acceptor の残数と新しく触れた面積に応じた電荷移動、接点の電場による移動確率の増減、絶縁破壊による放電 | 実装済み |
| [condenser](docs/models/condenser.md) | 有効接触電位差と静電的な逆向きフィードバックによる電荷移動 | 開発中 |
| [donor リザーバー](docs/models/reservoir.md) | 有限の高エネルギー電子リザーバーと接触面積による双極性帯電 | 開発中 |
| [mosaic](docs/models/mosaic.md) | 独立した donor/acceptor サイト対の平均・分散と抽選（1 回の接触のみ） | 開発中 |
| [SSM](docs/models/ssm.md) | Grosshans et al. (2026) の参照衝突統計のスケーリング | 開発中 |
| [接触面積と電荷の加算](docs/models/contact_geometry.md) | Hertz 接触面積、粒子対への等量反符号の電荷増分 | 実装済み（補助） |

「開発中」は簡略版または部分実装で、仮説を比べるための核です。定量的な予測には使えません。各ページに API、式、仮定があります。

記法と出典は [docs/models.md](docs/models.md)、GRAIN / BEACH への導入案は [docs/integration.md](docs/integration.md)。

## Build & test

```sh
make test       # gfortran + bounds/FP checks
make example    # 同種・異粒径の反復衝突の CSV を出力（reservoir と donor–acceptor）
make            # build/libtribocharging.a と .mod
```

Fortran Package Manager を使う場合（manifest を同梱、今回の環境では fpm 未実行）:

```sh
fpm test
fpm run --example bipolar
fpm run --example donor_acceptor
```

## Usage

```fortran
use tribocharging, only: dp, hertz_area, sphere_inverse_capacitance, &
                         condenser_transfer, apply_pair
real(dp) :: ri, rj, qi, qj, a, gi, gj, dq, v_intrinsic
ri = 10e-6_dp; rj = 40e-6_dp
qi = 0.0_dp; qj = 0.0_dp
! Example parameters only (not measured regolith properties).
a = hertz_area(ri, rj, 1e-8_dp)
gi = sphere_inverse_capacitance(ri)
gj = sphere_inverse_capacitance(rj)
v_intrinsic = 2.0_dp
! Orient both voltage differences i minus j. Positive dq adds positive charge to i.
dq = condenser_transfer(a, 1e-3_dp, v_intrinsic, qi*gi-qj*gj, gi+gj)
call apply_pair(qi, qj, dq)
```

## Design principles

- 電荷移動則は接触検出・粒子運動・電場計算・入出力と分離。ホストが接触面積・電位差・乱数・イベント時刻を提供する。
- 各カーネルは定数時間（`mosaic_exact` のみ O(M)）。動的メモリ確保なし。pure 手続き。独立粒子対は並列化できるが、同一粒子を同時更新する処理はホストで競合回避する。
- 電荷は符号付き C。`dq > 0` は i の正電荷増加。必ず j から同量を引く。床との電荷交換は床の勘定をホストに持たせる。
- 入力パラメータの検証をホットループで重複実行しない。正の半径・物理弾性率・表面積、非負の面積・サイト数・係数・静電応答、[0,1] の割合/確率は事前検証する。無効入力の挙動は未定義。
- 粒子対の接触帯電は異なる仮説を比較するための代替モデル。無根拠に足し合わせない。
- ライセンスは MPL-2.0（[LICENSE](LICENSE)）。

## Next steps

1. GRAIN には `[tribocharging] model = "donor_acceptor"` として接続済み。近傍粒子を含めた接点の電場（`field = "local"`）とクーロン力（`coulomb_force = true`）は GRAIN 側で計算する。BEACH 側の初期電荷の読み込みは未実装。
2. Zhang et al. (2024) の振動実験の条件（約 1 万粒子、3 分）を GRAIN で再現し、粒径による極性と電荷分布を比較する。
3. PRX 2026 SSM の切断歪正規分布サンプリング、局所電場・サイト密度の更新を実装・検証する。
4. 月面鉱物ペア・真空条件の校正データを整理し、プラズマ帯電と接触帯電を結合する。
