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

## 5. PRX 2026 stochastic scaling model (SSM): moment kernel only

Grosshans et al., PRX 16, 011023, uses reference single-impact statistics to scale signed outgoing charge from particles and conductive walls. `ssm_reference` stores the mean, standard deviation, skewness and observed minimum of net particle impact charge under reference conditions. Following Eqs. 11a–d in the arXiv v2 text (see reference), `ssm_particle_moments` provides outgoing-charge mean, standard deviation and skewness as functions of the relative active site count, and `ssm_wall_transfer` gives the deterministic wall contribution. The caller supplies the site ratio (contact area ratio × activity ratio × remaining density ratio; omit depletion for a regenerating wall). For the signed outgoing particle charge Q_i and outgoing partner charge Q_j, net increment on i is `Q_j-Q_i`; for a grounded wall use `Q_wall-Q_i`. A zero particle-site ratio gives degenerate zero transfer; skewness is mathematically undefined and returned as zero by convention.

This is deliberately an incomplete SSM port. The reference-minimum interpretation, admissible skewness, truncated skew-normal sampling with correct normalization, field-dependent activity, site depletion/regeneration, impact mechanics and the paper's reference calibration all need verification before it can predict collision-by-collision charge. No atmospheric-pressure experimental parameters have been silently adopted for lunar vacuum. Different-material insulating pairs are not an established validated use case of that paper.

## 6. Contact geometry

For nonadhesive spheres, R*=Ri Rj/(Ri+Rj), a²=R* delta, A=π a². For compressive normal Hertz force F, a³=3 F R*/(4 E*). If artificial contact softening is used, evaluate with physical stiffness/force or validate a correction; dynamic softening can change the force history itself, so force-based conversion is not necessarily exact. JKR adhesion and rigid clumps require host-provided physical effective contact area. Roughness can make true area substantially different from apparent Hertz/JKR area.

## References

- Forward, Lacks & Sankaran (2009), *Triboelectric charging of lunar regolith simulant*, JGR Space Physics. https://doi.org/10.1029/2009JA014559. Qualitative polarity benchmark (JSC-1, low-pressure nitrogen, not lunar vacuum).
- Sternovsky et al. (2002), *Contact charging of lunar and Martian dust simulants*. https://doi.org/10.1029/2002JE001897
- Duff & Lacks (2008), *Particle dynamics simulation of triboelectric charging in granular insulator systems*. https://doi.org/10.1016/j.elstat.2007.08.005
- Lacks, Duff & Kumar (2008), *Nonequilibrium Accumulation of Surface Species and Triboelectric Charging in Single Component Particulate Systems*. https://doi.org/10.1103/PhysRevLett.100.188305
- Grosshans & Jantač (2023), *Recent progress in CFD modeling of powder flow charging during pneumatic conveying*. https://doi.org/10.1016/j.cej.2022.140918
- Grosjean & Waitukaitis (2023), *Asymmetries in triboelectric charging: Generalizing mosaic models to different-material samples and sliding contacts*. https://doi.org/10.1103/PhysRevMaterials.7.065601
- Zhang, Ozel & Hartzell (2024), *A macroscopic donor–acceptor-based discrete element model for contact electrification of insulating granular materials*. https://doi.org/10.1016/j.powtec.2023.119029
- Grosshans et al. (2026), *Unifying Same- and Different-Material Particle Charging through Stochastic Scaling*. https://doi.org/10.1103/k45s-g74h ; equations consulted in https://arxiv.org/html/2505.23775v2
