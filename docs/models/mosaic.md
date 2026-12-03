# 独立な donor–acceptor パッチ対（mosaic）

**状態: 開発中。** Grosjean & Waitukaitis (2023) にならった、1 回の接触だけを扱う最小限の核です。表面の状態を持ち越さず、電場依存もありません。 定量的な予測には使えません。

## API

| 手続き | 役割 |
|---|---|
| `mosaic_statistics(n_sites, donor_i, donor_j, probability)` | 平均、標準偏差、上下限（`charge_statistics`） |
| `mosaic_exact(uniforms, donor_i, donor_j, probability)` | 厳密な抽選。サイト対ごとに一様乱数を 1 個使う |
| `sample_mosaic(stats, standard_normal)` | 範囲で切った正規近似 |
| `normal_from_uniforms(u1, u2)` | Box–Muller 法の補助 |

## モデル

有効な接触面積に入る、統計的に独立な微視的サイト対の数（整数）を `M`、donor の割合を `f_i`、`f_j`（0〜1）、条件つきの移動確率を `p` とします。1 つのサイト対で電子が i から出る確率と j から出る確率は、それぞれ次のとおりです。

```
p_plus  = p f_i (1-f_j)
p_minus = p f_j (1-f_i)
```

サイト対ごとに結果 `X`（-1、0、+1 のどれか）を引き、`dq = e sum(X)` とします。

```
E[dq]   = e M (p_plus-p_minus)
Var[dq] = e² M [p_plus+p_minus-(p_plus-p_minus)²]
```

- 独立な二項分布を 2 つ引くのとは違い、1 つのサイト対で + と − の事象は同時に起きません。
- donor の割合が等しいと平均は 0 ですが、分散は 0 になりません。
- `mosaic_exact` は、呼び出し側が渡す `M` 個の一様乱数から、この独立対の仮定のもとで各結果を厳密に引きます。
- `sample_mosaic` は、呼び出し側が渡す標準正規乱数を使い、範囲で切った正規近似で引きます。定数時間ですが、期待される数が大きく、上下限から離れている場合に限って妥当です。切ることで分布のモーメントが変わります。donor の割合が非対称だと本来の分布は歪みますが、正規近似は歪度を保ちません。
- どちらの関数も、パッチの状態を持ち越さず、電場による飽和も入れません。繰り返しの接触に空間的な相関を持たせたい場合、材料とパッチの割合を与え、donor と acceptor の状態を更新するのはホストの役目です。

これは mosaic に着想を得た最小限の核で、Grosjean & Waitukaitis の滑りを含むモデル全体では**ありません**。サイトの状態を持ち越すには [donor–acceptor モデル](donor_acceptor.md) を使ってください。

記法、符号の約束、参考文献は [models.md](../models.md) にあります。
