# Surface-state-inspired donor reservoir

**Status: in development.** A simplified mean-field version of the surface-state picture (Lacks, Duff & Kumar 2008): no acceptor capacity, no field dependence. Do not use it for quantitative prediction.

## API

| Procedure | Purpose |
|---|---|
| `init_reservoir(area, donor_density)` | Reservoir of a body (`surface_reservoir`) |
| `reservoir_transfer(i, j, area, probability_i, probability_j, dq)` | Exchange over a contact area; updates both reservoirs |

## Model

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

Notation, sign convention and references: [models.md](../models.md).
