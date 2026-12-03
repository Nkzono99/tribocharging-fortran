# Condenser-inspired contact law

**Status: in development.** A phenomenological linear-response closure devised here, not the implementation of a published model. Do not use it for quantitative prediction.

## API

| Procedure | Purpose |
|---|---|
| `condenser_transfer(area, coefficient, v_intrinsic, v_electrostatic, response)` | Charge increment of body i |
| `sphere_inverse_capacitance(radius)` | `1/C` of an isolated sphere, for `response` |

## Model

Let `C_c = k_c A` (F), `V*` be the intrinsic contact driving voltage, `V_el = V_i - V_j` the existing electrostatic voltage difference, and `g = d(V_i - V_j)/d(dq)` (V/C). The implicit linear-response closure is

```
dq = C_c (V* - V_el - g dq)
   = C_c / (1 + C_c g) * (V* - V_el).
```

`g >= 0` yields a monotone approach toward equilibrium under repeated identical contacts if the host updates `V_el` consistently. For two isolated spheres neglecting mutual capacitance, `g = 1/C_i + 1/C_j`. This is a numerically convenient closure devised here, not a verbatim reproduction of a particular paper. `k_c` is an effective per-event coefficient in F/m². When interpreted as transfer of electrons driven by effective work function, `V* = (W_j - W_i)/e` for W in joules (or numerical difference in eV expressed in volts). Absolute work functions of insulators need not be well-defined; material-specific calibration is required. A neutral identical-material pair with identical effective work function has no deterministic drive. BEM-derived `V_el` and `g` should account for local capacitance and the separation/contact geometry. A literal difference of potential at coincident contact points is not sufficient. Setting `g=0` leaves an explicit increment; do not do so when feedback is needed to avoid overshoot.

Notation, sign convention and references: [models.md](../models.md).
