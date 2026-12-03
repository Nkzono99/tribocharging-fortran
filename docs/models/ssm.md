# Stochastic scaling model (SSM), moment kernel

**Status: in development.** A partial port of Grosshans et al. (2026): moment scaling only; no distribution sampler, site update or field dependence. Do not use it for quantitative prediction.

## API

| Procedure | Purpose |
|---|---|
| `ssm_particle_moments(ref, site_ratio)` | Mean, standard deviation and skewness of the outgoing charge (`transfer_moments`) |
| `ssm_wall_transfer(ref, site_ratio)` | Deterministic wall contribution |

## Model

Grosshans et al., PRX 16, 011023, uses reference single-impact statistics to scale signed outgoing charge from particles and conductive walls. `ssm_reference` stores the mean, standard deviation, skewness and observed minimum of net particle impact charge under reference conditions. Following Eqs. 11a–d in the arXiv v2 text (see reference), `ssm_particle_moments` provides outgoing-charge mean, standard deviation and skewness as functions of the relative active site count, and `ssm_wall_transfer` gives the deterministic wall contribution. The caller supplies the site ratio (contact area ratio × activity ratio × remaining density ratio; omit depletion for a regenerating wall). For the signed outgoing particle charge Q_i and outgoing partner charge Q_j, net increment on i is `Q_j-Q_i`; for a grounded wall use `Q_wall-Q_i`. A zero particle-site ratio gives degenerate zero transfer; skewness is mathematically undefined and returned as zero by convention.

This is deliberately an incomplete SSM port. The reference-minimum interpretation, admissible skewness, truncated skew-normal sampling with correct normalization, field-dependent activity, site depletion/regeneration, impact mechanics and the paper's reference calibration all need verification before it can predict collision-by-collision charge. No atmospheric-pressure experimental parameters have been silently adopted for lunar vacuum. Different-material insulating pairs are not an established validated use case of that paper.

Notation, sign convention and references: [models.md](../models.md).
