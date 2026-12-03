# 物理モデルと仮定

モデルごとのページに、API、式、仮定をまとめています。

| モデル | 状態 |
|---|---|
| [巨視的 donor–acceptor（Zhang, Ozel & Hartzell 2024）](models/donor_acceptor.md) | 実装済み |
| [condenser 型の接触則](models/condenser.md) | 開発中 |
| [表面準位型の donor リザーバー](models/reservoir.md) | 開発中 |
| [独立な donor–acceptor パッチ対（mosaic）](models/mosaic.md) | 開発中 |
| [確率的スケーリングモデル（SSM）のモーメント](models/ssm.md) | 開発中 |
| [接触面積と電荷の加算](models/contact_geometry.md) | 実装済み（補助） |

「開発中」は簡略版または部分実装で、仮説を比べるための核です。モデルは互いに代替であり、増分を足し合わせて使うものではありません。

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
- Grosshans et al. (2026), *Unifying Same- and Different-Material Particle Charging through Stochastic Scaling*. https://doi.org/10.1103/k45s-g74h 。式は次の版で確認: https://arxiv.org/html/2505.23775v2
