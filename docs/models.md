# Physics models and assumptions

## 1. Notation

All inputs use SI units; conventional charge is signed. The event kernel returns `dq`, the increment of particle i. Particle j receives `-dq`. This ensures conservation to floating-point roundoff in a closed pair; pre-existing charges must be managed by the host. `e = 1.602176634e-19 C`. Fractional electron counts in mean-field models represent an expectation, not discrete transfers. The kernels assume finite, physically admissible inputs.

## 2. Condenser-inspired contact law

Let `C_c = k_c A` (F), `V*` be the intrinsic contact driving voltage, `V_el = V_i - V_j` the existing electrostatic voltage difference, and `g = d(V_i - V_j)/d(dq)` (V/C). The implicit linear-response closure is

```
dq = C_c (V* - V_el - g dq)
   = C_c / (1 + C_c g) * (V* - V_el).
```

`g >= 0` yields a monotone approach toward equilibrium under repeated identical contacts if the host updates `V_el` consistently. For two isolated spheres neglecting mutual capacitance, `g = 1/C_i + 1/C_j`. This is a numerically convenient closure devised here, not a verbatim reproduction of a particular paper. `k_c` is an effective per-event coefficient in F/m². When interpreted as transfer of electrons driven by effective work function, `V* = (W_j - W_i)/e` for W in joules (or numerical difference in eV expressed in volts). Absolute work functions of insulators need not be well-defined; material-specific calibration is required. A neutral identical-material pair with identical effective work function has no deterministic drive. BEM-derived `V_el` and `g` should account for local capacitance and the separation/contact geometry. A literal difference of potential at coincident contact points is not sufficient. Setting `g=0` leaves an explicit increment; do not do so when feedback is needed to avoid overshoot.

## 3. Surface-state-inspired donor reservoir

Particle i has total surface area S_i and a transferable population H_i. On a new contact of effective area A, use `a = min(A, S_i, S_j)` and direction-specific transfer probabilities p_i and p_j:

```
n_i = H_i * a / S_i * p_i
n_j = H_j * a / S_j * p_j
H_i <- H_i - n_i
H_j <- H_j - n_j
dq_i = e * (n_i - n_j).
```

The same-material initial donor density may be identical; after contacts, surface-to-volume/contact-history differences can deplete reservoirs at different rates. For repeated contacts of a single small-large pair with equal contact area, the small sphere depletes more quickly per unit surface area and receives net electrons after the initial contact. This size trend is not guaranteed for arbitrary collision networks. This simplified mean-field version assumes well mixed donor sites, one-use donors, no finite acceptor capacity and no regeneration. It does not calculate electrostatic energy barriers; the host may provide field-dependent transfer probabilities in [0,1]. Unbounded repeated transfer without field suppression is not physically predictive. A rate model for persistent contacts, UV activation or charge injection into donor states would require separate assumptions.

`example/bipolar.f90` is a controlled sequence of repeated contacts with synthetic parameters, not a DEM or a reproduction of JSC-1 experimental charge magnitudes. It verifies only the qualitative sign trend. Independent initial values of `donor_density` can represent material differences.

## 4. Independent donor–acceptor patch pairs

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

Unlike two independent binomial draws, the +/- events at one site pair are mutually exclusive. Equal donor fractions give zero mean but can yield nonzero variance. `mosaic_exact` takes M caller-supplied uniforms and draws each outcome exactly under this independent-pair assumption. `sample_mosaic` takes a standard normal variate from the caller and uses a clipped normal approximation. It is constant time but valid mainly for large expected counts away from the support boundaries; clipping changes the distribution moments. The exact distribution is discrete and has the declared charge bounds. For asymmetric donor fractions the true distribution may be skewed; the normal approximation does not preserve skewness. Neither function updates persistent patches or imposes field-driven saturation. The host must provide material/patch fractions and update actual donor and acceptor states if repeated contacts are to be spatially correlated. This is a minimal mosaic-inspired kernel, **not** an implementation of the Zhang et al. macroscopic model or full Grosjean & Waitukaitis sliding model.

## 5. Macroscopic donor–acceptor model (Zhang, Ozel & Hartzell 2024)

This is the model intended for DEM use. It keeps the single-contact statistics of the mosaic picture (Section 4; Grosjean & Waitukaitis, Eqs. 1–5) and adds a per-body ledger of the sites that remain, so that repeated contacts deplete a surface. It implements the macroscopic model of Zhang, Ozel & Hartzell (2024), which replaces resolved surface patches by per-particle donor and acceptor densities and newly formed contact area: `da_expected` is their Eqs. 5/11, `da_apply` their Eqs. 6/13, `repelled_probabilities` their Eqs. 2/12 and `breakdown_adjustment` their Eqs. 3/14–16. `da_sample` adds a stochastic variant whose mean is Eq. 11. The differences from the paper are listed at the end of this section.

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

For `n = 1` and `s = 1 - p` this is exactly the kernel of Section 4; for large n the standard deviation tends to `sqrt(N) n alpha sqrt(P+ + P-)`, the patch-dominated limit of Grosjean & Waitukaitis. `da_moments` returns these moments, `da_sample` draws `(n_ij, n_ji)` from four caller-supplied uniforms, `da_expected` returns the mean-field increment and `da_apply` updates both ledgers and returns `dq_i`. Transfers are capped by the donors and acceptors that remain, so counts never become negative and the charge of a body always equals `-q_c` times (donors lost minus acceptors lost).

Assumptions and consequences:

- **Well mixed.** A contact samples each surface at its average fractions; where on the body the contact occurs is not tracked. Re-contacting the same spot is therefore treated as fresh surface.
- **Used sites become inert**, as in the sliding model of Grosjean & Waitukaitis (their Eqs. 10–11). There is no regeneration.
- **Same material, same state: zero mean.** Charge exchange is then purely stochastic.
- **Size-dependent polarity needs unequal fractions.** A small body uses a larger share of its surface per contact. The relative loss rate of its donors is proportional to the partner's acceptor fraction and that of its acceptors to the partner's donor fraction. With `s > p` the small body runs out of donors first and becomes a net receiver (negative for electron carriers); with `s = p` both deplete alike and no polarity develops; with `s < p` the sign reverses. The surface-state reservoir of Section 3 is the limit of abundant, undepleted acceptors. This has been checked only for one repeatedly colliding pair (tests, `example/donor_acceptor.f90`), not for a collision network.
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

## 6. PRX 2026 stochastic scaling model (SSM): moment kernel only

Grosshans et al., PRX 16, 011023, uses reference single-impact statistics to scale signed outgoing charge from particles and conductive walls. `ssm_reference` stores the mean, standard deviation, skewness and observed minimum of net particle impact charge under reference conditions. Following Eqs. 11a–d in the arXiv v2 text (see reference), `ssm_particle_moments` provides outgoing-charge mean, standard deviation and skewness as functions of the relative active site count, and `ssm_wall_transfer` gives the deterministic wall contribution. The caller supplies the site ratio (contact area ratio × activity ratio × remaining density ratio; omit depletion for a regenerating wall). For the signed outgoing particle charge Q_i and outgoing partner charge Q_j, net increment on i is `Q_j-Q_i`; for a grounded wall use `Q_wall-Q_i`. A zero particle-site ratio gives degenerate zero transfer; skewness is mathematically undefined and returned as zero by convention.

This is deliberately an incomplete SSM port. The reference-minimum interpretation, admissible skewness, truncated skew-normal sampling with correct normalization, field-dependent activity, site depletion/regeneration, impact mechanics and the paper's reference calibration all need verification before it can predict collision-by-collision charge. No atmospheric-pressure experimental parameters have been silently adopted for lunar vacuum. Different-material insulating pairs are not an established validated use case of that paper.

## 7. Contact geometry

For nonadhesive spheres, R*=Ri Rj/(Ri+Rj), a²=R* delta, A=π a². For compressive normal Hertz force F, a³=3 F R*/(4 E*). If artificial contact softening is used, evaluate with physical stiffness/force or validate a correction; dynamic softening can change the force history itself, so force-based conversion is not necessarily exact. JKR adhesion and rigid clumps require host-provided physical effective contact area. Roughness can make true area substantially different from apparent Hertz/JKR area.

## References

- Forward, Lacks & Sankaran (2009), *Triboelectric charging of lunar regolith simulant*, JGR Space Physics. https://doi.org/10.1029/2009JA014559. Qualitative polarity benchmark (JSC-1, low-pressure nitrogen, not lunar vacuum).
- Sternovsky et al. (2002), *Contact charging of lunar and Martian dust simulants*. https://doi.org/10.1029/2002JE001897
- Duff & Lacks (2008), *Particle dynamics simulation of triboelectric charging in granular insulator systems*. https://doi.org/10.1016/j.elstat.2007.08.005
- Lacks, Duff & Kumar (2008), *Nonequilibrium Accumulation of Surface Species and Triboelectric Charging in Single Component Particulate Systems*. https://doi.org/10.1103/PhysRevLett.100.188305
- Grosshans & Jantač (2023), *Recent progress in CFD modeling of powder flow charging during pneumatic conveying*. https://doi.org/10.1016/j.cej.2022.140918
- Grosjean & Waitukaitis (2023), *Asymmetries in triboelectric charging: Generalizing mosaic models to different-material samples and sliding contacts*. https://doi.org/10.1103/PhysRevMaterials.7.065601
- Zhang, Y., Ozel, A. & Hartzell, C. M. (2024), *A macroscopic donor–acceptor-based discrete element model for contact electrification of insulating granular materials*. https://doi.org/10.1016/j.powtec.2023.119029
- Grosshans et al. (2026), *Unifying Same- and Different-Material Particle Charging through Stochastic Scaling*. https://doi.org/10.1103/k45s-g74h ; equations consulted in https://arxiv.org/html/2505.23775v2
