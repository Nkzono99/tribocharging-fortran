# tribocharging-fortran

DEM・BEM・粒子追跡コードから独立して利用できる接触帯電（triboelectric/contact charging）の Fortran 2008 ライブラリ。レゴリスなどの絶縁性粒子群で、材料・粒径・接触履歴に依存する電荷移動を調べるための初期実装です。外部依存なし、SI 単位、倍精度、グローバルな乱数状態なし。

**Status:** v0.1.0 / research prototype. 文献に着想を得たモデルの比較用カーネルであり、月面レゴリスについて定量的な検証を完了した予測モデルではありません。

## 実装済み

| API | 内容 | 状態 |
|---|---|---|
| `condenser_transfer` | 有効接触電位差と静電的な逆向きフィードバックによる電荷移動 | 線形応答の現象論モデル |
| `reservoir_transfer` | 有限の高エネルギー電子リザーバー・接触面積による双極性帯電 | 平均場・表面準位モデルの簡略版 |
| `mosaic_statistics`, `mosaic_exact`, `sample_mosaic` | 独立 donor/acceptor サイト対の平均・分散、離散サンプリング、O(1) 正規近似 | 簡略版、表面履歴は呼び出し側 |
| `init_da_surface`, `da_patch_count`, `da_moments`, `da_sample`, `da_expected`, `da_apply` | 巨視的 donor–acceptor モデル: 粒子ごとの donor/acceptor 残数、接触面積の増分、パッチ単位の確率的移動 | Zhang et al. (2024) の式 11・13。確率的な移動は追加 |
| `pair_contact_field`, `repelled_probabilities`, `breakdown_adjustment` | 接点の電場、電場による移動確率の増減、絶縁破壊による放電 | Zhang et al. (2024) の式 12、14–16。電場は 2 粒子の電荷のみ |
| `binomial_draw`, `inverse_normal_cdf` | 一様乱数 1 個からの二項乱数、正規分位点 | 補助 |
| `ssm_particle_moments`, `ssm_wall_transfer` | Grosshans et al. (2026) の SSM における参照衝突統計のスケーリング | **部分実装**。分布サンプラー、サイト更新、電場依存は未実装 |
| `hertz_area`, `hertz_area_force` | Hertz 接触面積（重なり量/物理的な法線力） | 非付着・球接触用 |
| `apply_pair` | 粒子対への等量反符号の電荷増分 | ホストが1イベントにつき1回呼ぶ |

モデルの式・仮定・出典は [docs/models.md](docs/models.md)、GRAIN / BEACH への導入案は [docs/integration.md](docs/integration.md)。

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

1. GRAIN には `[tribocharging] model = "donor_acceptor"` として接続済み（電荷輸送のみ）。BEACH 側の初期電荷の読み込みは未実装。
2. Zhang et al. (2024) の振動実験の条件（約 1 万粒子、3 分）を DEM で再現し、粒径による極性と電荷分布を比較する。近傍粒子を含めた電場とクーロン力は未実装。
3. PRX 2026 SSM の切断歪正規分布サンプリング、局所電場・サイト密度の更新を実装・検証する。
4. 月面鉱物ペア・真空条件の校正データを整理し、プラズマ帯電と接触帯電を結合する。
