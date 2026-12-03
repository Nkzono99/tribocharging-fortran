# Integration notes

## Interface boundary

This library must not depend on GRAIN, BEACH, a DEM contact table, BEM mesh objects, an MPI runtime or a specific RNG. The host supplies an event, calls a model and applies the increment. A model must be selected explicitly, not summed by default. Inputs should be validated once at configuration/init and physical units documented. Host particle IDs and orientation are not part of the numerical kernels.

## GRAIN (DEM)

Related issue: https://github.com/Nkzono99/GRAIN/issues/8

Status: GRAIN carries a copy of `src/tribocharging.f90` and drives the donor–acceptor kernels from `src/grain_tribocharging.f90` (spheres only, charge transport without force feedback). It applies the kernel once per step to newly formed contact area (beyond the contact's previous maximum by default, or every increase as in Zhang et al.), evaluates the repelling field and breakdown from the charges of the two bodies in contact, draws uniforms from a stateless hash of (seed, particle IDs, periodic image, step, batch), treats the floor as an undepleted reservoir with a separate charge ledger, and stores charge, site counts and used contact area in checkpoints. The notes below remain the design guidance for further models.

- Introduce particle charge and material properties (optional, defaults disabled); add surface reservoir state only when required. Preserve in restart and output; include caller RNG state and unfinished contact events in checkpoints.
- Use an existing contact identity, max physical contact area over the lifetime, contact velocity and optional contact location in each body coordinate system. For an impact-closure, evaluate once on separation. Do not invoke an event model once per integration step. Static contacts and sliding require separately calibrated area-increment or current laws; a terminal event-only approach misses contacts that never separate.
- For each event call the selected kernel, update both bodies by `apply_pair`, and record equal/opposite increments and the location. For wall contacts account for wall charge or grounded reservoir separately. For rigid clumps use true or effective nonoverlapping contact regions rather than blindly summing coincident proxy sphere areas.
- Initially omit electrostatic forces from dynamics to isolate charge evolution. An optional linear capacitance response is meaningful only at the assumed geometry and field boundary conditions. To include force feedback, validate self-force exclusion, pair symmetry and near-field/adhesion effects.
- For parallel processing use a deterministic event ownership/order or thread-local accumulation for independent pair increments; history-dependent models must not simultaneously mutate the same surface reservoir. The host supplies random variates (stable event-key RNG or documented stream/restart policy).

## BEACH (BEM + plasma charging)

Related issue: https://github.com/Nkzono99/BEACH/issues/133

Initial integration: import an already charged, fixed geometry. Map particle IDs to the mesh; preserve each body's integrated charge to roundoff. Area weighting is a coarse approximation for uniformly distributed charge; a localized deposition model should use contact patches transformed from body to world coordinates. Do not add both the total charge and its patch representation to the same mesh (double counting). Maintain separate diagnostics for contact and plasma sources.

Future coupling: return a local electrostatic potential difference or capacitance response to the DEM. Point-charge and isolated-sphere approximations can be inaccurate for dense, touching dielectrics. Define a finite gap/subgrid treatment and assess mesh convergence; distinguish polarization, charge transport, and the imposed field. Force/torque and moving surfaces are outside this kernel.

Candidate interchange fields (not yet implemented): event_id, time_s, particle_i, particle_j, contact position and normal, patch area_m2, dq_i_C. Record particle-level total charge separately as a cross-check. Version any actual schema once the current export/import APIs have been reviewed. Store stable IDs and SI units.

## Validation plan

1. Isolated events: conservation, sign convention, no-area/zero-drive conditions, numerical saturation, Hertz consistency, orientation swapping, and reservoir exhaustion.
2. Synthetic contact sequences: identical materials and unequal sizes, controlled heterogeneous contact networks, donor/acceptor exact vs approximate moments, seed reproducibility.
3. DEM coupling: time-step convergence, corrected stiffness/area, impact velocity, persistent/rolling/sliding contacts, serial vs parallel and restart, baseline regression when disabled.
4. Experiment: reproduce literature data with documented reference conditions before asserting quantitative prediction. JSC-1 data at ~70 Torr nitrogen are qualitative benchmarks for lunar vacuum; source parameters are not universal. No lunar material database is bundled.
5. Coupled study: compare particle charge distributions, surface fields, force/adhesion ratio, dust release, and relaxation with and without contact charging. Distinguish mean drift from stochastic variance growth and do not infer dust release from total charge alone.

## Build integration

Copy `src/tribocharging.f90` into a host's Fortran dependency source tree, or build as a static library with `make` and link `build/libtribocharging.a` while adding `-Ibuild` for the module file. Module files are compiler/version dependent; build with the same compiler as the host. The included fpm manifest supports a path or git dependency. The exact host build-system changes are intentionally left outside the library.
