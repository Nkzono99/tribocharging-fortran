# Physics models and assumptions

Each model has its own page with its API, equations and assumptions.

| Model | Status |
|---|---|
| [Macroscopic donor–acceptor (Zhang, Ozel & Hartzell 2024)](models/donor_acceptor.md) | implemented |
| [Condenser-inspired contact law](models/condenser.md) | in development |
| [Surface-state-inspired donor reservoir](models/reservoir.md) | in development |
| [Independent donor–acceptor patch pairs (mosaic)](models/mosaic.md) | in development |
| [Stochastic scaling model (SSM), moment kernel](models/ssm.md) | in development |
| [Contact geometry and charge bookkeeping](models/contact_geometry.md) | implemented (helpers) |

"In development" marks simplified or partial kernels kept for comparing hypotheses. The models are alternatives; do not add their increments.

## Notation

All inputs use SI units; conventional charge is signed. The event kernel returns `dq`, the increment of particle i. Particle j receives `-dq`. This ensures conservation to floating-point roundoff in a closed pair; pre-existing charges must be managed by the host. `e = 1.602176634e-19 C`. Fractional electron counts in mean-field models represent an expectation, not discrete transfers. The kernels assume finite, physically admissible inputs.

## References

- Forward, Lacks & Sankaran (2009), *Triboelectric charging of lunar regolith simulant*, JGR Space Physics. https://doi.org/10.1029/2009JA014559. Qualitative polarity benchmark (JSC-1, low-pressure nitrogen, not lunar vacuum).
- Sternovsky et al. (2002), *Contact charging of lunar and Martian dust simulants*. https://doi.org/10.1029/2002JE001897
- Duff & Lacks (2008), *Particle dynamics simulation of triboelectric charging in granular insulator systems*. https://doi.org/10.1016/j.elstat.2007.08.005
- Lacks, Duff & Kumar (2008), *Nonequilibrium Accumulation of Surface Species and Triboelectric Charging in Single Component Particulate Systems*. https://doi.org/10.1103/PhysRevLett.100.188305
- Grosshans & Jantač (2023), *Recent progress in CFD modeling of powder flow charging during pneumatic conveying*. https://doi.org/10.1016/j.cej.2022.140918
- Grosjean & Waitukaitis (2023), *Asymmetries in triboelectric charging: Generalizing mosaic models to different-material samples and sliding contacts*. https://doi.org/10.1103/PhysRevMaterials.7.065601
- Zhang, Y., Ozel, A. & Hartzell, C. M. (2024), *A macroscopic donor–acceptor-based discrete element model for contact electrification of insulating granular materials*. https://doi.org/10.1016/j.powtec.2023.119029
- Grosshans et al. (2026), *Unifying Same- and Different-Material Particle Charging through Stochastic Scaling*. https://doi.org/10.1103/k45s-g74h ; equations consulted in https://arxiv.org/html/2505.23775v2
