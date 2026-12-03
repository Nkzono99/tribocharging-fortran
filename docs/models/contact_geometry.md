# Contact geometry and charge bookkeeping

**Status: implemented.** Helpers shared by the models.

## API

| Procedure | Purpose |
|---|---|
| `sphere_area(radius)` | Surface area of a sphere |
| `hertz_area(radius_i, radius_j, overlap)` | Hertz contact area from the overlap |
| `hertz_area_force(radius_i, radius_j, force, reduced_modulus)` | Hertz contact area from the normal force |
| `apply_pair(q_i, q_j, dq)` | Add `dq` to i and subtract it from j; call once per event |

## Model

For nonadhesive spheres, R*=Ri Rj/(Ri+Rj), a²=R* delta, A=π a². For compressive normal Hertz force F, a³=3 F R*/(4 E*). If artificial contact softening is used, evaluate with physical stiffness/force or validate a correction; dynamic softening can change the force history itself, so force-based conversion is not necessarily exact. JKR adhesion and rigid clumps require host-provided physical effective contact area. Roughness can make true area substantially different from apparent Hertz/JKR area.

Notation, sign convention and references: [models.md](../models.md).
