# Macroscopic donor–acceptor model (Zhang, Ozel & Hartzell 2024)

**Status: implemented.** Transfer, site update, field dependence and discharge follow the published equations; the differences from the paper's DEM are listed below. Verified against the paper's two-particle case, not against its vibrated-bed experiment.

## API

| Procedure | Purpose |
|---|---|
| `init_da_surface(area, site_length, donor_fraction, acceptor_fraction)` | Site ledger of a body (`da_surface`) |
| `da_patch_count(area_new, patch_length)` | Whole patch pairs in newly formed contact area |
| `da_expected(i, j, n_patches, sites_per_patch, alpha_ij, alpha_ji)` | Deterministic transfer, Eqs. 5/11 |
| `da_sample(..., uniforms)` | Stochastic transfer with the same mean; needs `da_uniform_count` uniforms |
| `da_moments(...)` | Mean and standard deviation of the uncapped stochastic transfer |
| `da_apply(i, j, transfer, carrier_charge, dq)` | Update both ledgers (Eqs. 6/13) and return `dq_i` |
| `pair_contact_field(q_i, radius_i, q_j, radius_j)` | Field at the contact from the two charges |
| `repelled_probabilities(alpha, carrier_charge, field, repelling_field, alpha_ij, alpha_ji)` | Field-dependent probabilities, Eqs. 2/12 |
| `breakdown_adjustment(q_i, radius_i, q_j, radius_j, breakdown_field, mode, uniform)` | Discharge, Eqs. 3/14–16 (`breakdown_upper`, `breakdown_lower`, `breakdown_stochastic`) |
| `binomial_draw(trials, p, uniform)`, `inverse_normal_cdf(probability)` | Helpers of `da_sample` |

## Model

This is the model intended for DEM use. It keeps the single-contact statistics of the mosaic picture ([mosaic.md](mosaic.md); Grosjean & Waitukaitis, Eqs. 1–5) and adds a per-body ledger of the sites that remain, so that repeated contacts deplete a surface. It implements the macroscopic model of Zhang, Ozel & Hartzell (2024), which replaces resolved surface patches by per-particle donor and acceptor densities and newly formed contact area: `da_expected` is their Eqs. 5/11, `da_apply` their Eqs. 6/13, `repelled_probabilities` their Eqs. 2/12 and `breakdown_adjustment` their Eqs. 3/14–16. `da_sample` adds a stochastic variant whose mean is Eq. 11. The differences from the paper are listed at the end of this section.

State of body i (`da_surface`): number of sites `sites = S_i/l0²`, remaining donors `D_i` and acceptors `A_i`, with fractions `p_i = D_i/sites`, `s_i = A_i/sites` and `p_i + s_i <= 1`. A donor holds one transferable carrier of signed charge `q_c` (electron: `-e`); an acceptor can take one. Sites of one kind are correlated over a patch of side `l`, i.e. `n = (l/l0)²` sites.

For a newly formed contact area `dA` the host counts whole patch pairs `N = floor(dA/l²)` (`da_patch_count`) and keeps the remainder pending. Each patch pair is independently

```
i-donor facing j-acceptor   with probability P+ = p_i s_j
j-donor facing i-acceptor   with probability P- = p_j s_i
no transfer                 otherwise
```

and a transferring patch moves each of its n carriers with probability `alpha_ij` (i to j) or `alpha_ji`. With K+ and K- the multinomial counts of the two kinds of pairs,

```
n_ij ~ Binomial(n K+, alpha_ij),   n_ji ~ Binomial(n K-, alpha_ji)
D_i -= n_ij,  A_j -= n_ij,  D_j -= n_ji,  A_i -= n_ji
dq_i = -q_c (n_ij - n_ji),  dq_j = -dq_i
E[n_ij - n_ji]   = N n (alpha_ij P+ - alpha_ji P-)
Var[n_ij - n_ji] = N { P+ [n alpha_ij (1-alpha_ij) + (n alpha_ij)²] + P- [n alpha_ji (1-alpha_ji) + (n alpha_ji)²]
                       - n² (alpha_ij P+ - alpha_ji P-)² }.
```

For `n = 1` and `s = 1 - p` this is exactly the kernel of [mosaic.md](mosaic.md); for large n the standard deviation tends to `sqrt(N) n alpha sqrt(P+ + P-)`, the patch-dominated limit of Grosjean & Waitukaitis. `da_moments` returns these moments, `da_sample` draws `(n_ij, n_ji)` from four caller-supplied uniforms, `da_expected` returns the mean-field increment and `da_apply` updates both ledgers and returns `dq_i`. Transfers are capped by the donors and acceptors that remain, so counts never become negative and the charge of a body always equals `-q_c` times (donors lost minus acceptors lost).

Assumptions and consequences:

- **Well mixed.** A contact samples each surface at its average fractions; where on the body the contact occurs is not tracked. Re-contacting the same spot is therefore treated as fresh surface.
- **Used sites become inert**, as in the sliding model of Grosjean & Waitukaitis (their Eqs. 10–11). There is no regeneration.
- **Same material, same state: zero mean.** Charge exchange is then purely stochastic.
- **Size-dependent polarity needs unequal fractions.** A small body uses a larger share of its surface per contact. The relative loss rate of its donors is proportional to the partner's acceptor fraction and that of its acceptors to the partner's donor fraction. With `s > p` the small body runs out of donors first and becomes a net receiver (negative for electron carriers); with `s = p` both deplete alike and no polarity develops; with `s < p` the sign reverses. The surface-state reservoir ([reservoir.md](reservoir.md)) is the limit of abundant, undepleted acceptors. This has been checked only for one repeatedly colliding pair (tests, `example/donor_acceptor.f90`), not for a collision network.
- **Area increment, not event.** Because the mean and the patch count are additive in `dA`, the host may apply the kernel whenever the contact area exceeds its previous maximum; the total over one contact depends on the maximum area and not on the time step. Sliding or rolling that brings new surface into contact is not included.
- **Saturation comes from the field.** Without the two closures below, charge grows until the sites run out.

Field dependence and discharge (paper Eqs. 12, 14–16). With `E_ij` the field at the contact along the normal from j to i, a repelling field `E_r` and a breakdown field `E_bd`:

```
E_ij      = (Q_j/R_j² - Q_i/R_i²) / (4 pi eps0)             pair_contact_field (R_j <= 0: plane without charge)
alpha_ij  = alpha [1 - sgn(q_c) E_ij/E_r]                   repelled_probabilities, clamped to [0, 1]
alpha_ji  = alpha [1 + sgn(q_c) E_ij/E_r]
if |E_ij| > E_bd:                                           breakdown_adjustment returns dq_i
  upper       dq_i = 4 pi eps0 R_i² R_j² (E_ij -/+ E_bd) / (R_i² + R_j²)     field back to E_bd
  lower       dq_i = (Q_j - Q_i)/2                                           equal charges
  stochastic  upper + X (lower - upper),  X uniform in [0, 1)
```

Discharge does not change the donor and acceptor counts. For a plane, `upper` leaves the sphere with `4 pi eps0 R_i² E_bd` and `lower` with zero.

Differences from the paper:

- **Stochastic transfer is an addition.** The paper's macroscopic model is deterministic (`da_expected`); its randomness comes from discharge and from the mesoscopic model, which tracks individual patches on the sphere. `da_sample` draws from the surface-average fractions instead and does not track where a patch is.
- **Pair field only.** `pair_contact_field` is the two-particle expression of the paper (Section 2.1). Its DEM uses the full local field at the contact, summed over neighbours; a host that has that field can pass it to `repelled_probabilities` directly.
- **No active-area factor.** The paper divides the site consumption of wall particles by `f_A = 0.1`; here every body uses its whole surface (`f_A = 1`). A host can emulate it by initializing the wall with a tenth of the area.
- **Clamped probabilities.** Eq. 12 leaves [0, 1] for strong fields; the result is clamped.
- **Area bookkeeping is the host's.** The paper applies Eq. 11 to every increase of the Hertz area while two particles approach, with the area scaled by `(E'/E)^(2/5)` when the DEM stiffness `E'` is reduced. The kernel takes whatever new area the host supplies.
- **Charge does not act on the motion here.** The paper's DEM includes Coulomb forces within a cutoff of five radii.

Paper parameters (their Table 2, nominal): `l0 = 4 nm`, `p_d0 = 0.3`, `p_a0 = 0.7`, `alpha = 0.2`, `E_r = 10 MV/m`, `E_bd = 1.5 MV/m` (0.56 MV/m fitted to the vacuum experiment), mesoscopic patch size `l = 450 nm`. They were chosen for zirconia–silica beads of 150 and 250 µm vibrated in vacuum, where the small beads charged positively. The paper states that the model targets strongly agitated systems; quasi-static beds would need polarization and non-uniform surface charge.

`da_moments` and `da_expected` describe the uncapped process. When fewer donors or acceptors remain than one patch holds, the sampler's cap makes its mean smaller than `da_expected`; the patch picture itself has broken down there, and neither mode should be trusted near exhaustion. Likewise the site counts are meant to be large: a surface of a few sites is outside the model.

`binomial_draw` inverts the exact CDF when the smaller-tail mean is below 30 and otherwise rounds a normal variate (`inverse_normal_cdf`, Acklam's approximation); it consumes one uniform and has bounded cost.

Notation, sign convention and references: [models.md](../models.md).
