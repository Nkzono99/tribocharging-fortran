# Independent donor–acceptor patch pairs (mosaic)

**Status: in development.** A minimal single-contact kernel after Grosjean & Waitukaitis (2023): no persistent surface state, no field dependence. Do not use it for quantitative prediction.

## API

| Procedure | Purpose |
|---|---|
| `mosaic_statistics(n_sites, donor_i, donor_j, probability)` | Mean, standard deviation and bounds (`charge_statistics`) |
| `mosaic_exact(uniforms, donor_i, donor_j, probability)` | Exact draw, one uniform per site pair |
| `sample_mosaic(stats, standard_normal)` | Clipped normal approximation |
| `normal_from_uniforms(u1, u2)` | Box–Muller helper |

## Model

Let M be the integer number of statistically independent microscopic site pairs in an effective contact area, f_i and f_j donor fractions (0–1), and p the conditional transfer probability. For a single pair, the probabilities of an electron leaving i or j are respectively

```
p_plus  = p f_i (1-f_j)
p_minus = p f_j (1-f_i)
```

A categorical outcome X in {-1,0,+1} is drawn for each pair. Then `dq = e sum(X)`, with

```
E[dq]   = e M (p_plus-p_minus)
Var[dq] = e² M [p_plus+p_minus-(p_plus-p_minus)²].
```

Unlike two independent binomial draws, the +/- events at one site pair are mutually exclusive. Equal donor fractions give zero mean but can yield nonzero variance. `mosaic_exact` takes M caller-supplied uniforms and draws each outcome exactly under this independent-pair assumption. `sample_mosaic` takes a standard normal variate from the caller and uses a clipped normal approximation. It is constant time but valid mainly for large expected counts away from the support boundaries; clipping changes the distribution moments. The exact distribution is discrete and has the declared charge bounds. For asymmetric donor fractions the true distribution may be skewed; the normal approximation does not preserve skewness. Neither function updates persistent patches or imposes field-driven saturation. The host must provide material/patch fractions and update actual donor and acceptor states if repeated contacts are to be spatially correlated. This is a minimal mosaic-inspired kernel, **not** the full Grosjean & Waitukaitis sliding model. For persistent site states use the [donor–acceptor model](donor_acceptor.md).

Notation, sign convention and references: [models.md](../models.md).
