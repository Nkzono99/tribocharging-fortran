! Independent, SI-unit contact charge-transfer kernels.
! A positive return value increases conventional charge on body i.
module tribocharging
  use, intrinsic :: iso_fortran_env, only: real64, int8
  implicit none
  private
  integer, parameter, public :: dp = real64
  real(dp), parameter, public :: elementary_charge = 1.602176634e-19_dp
  real(dp), parameter, public :: eps0 = 8.8541878128e-12_dp
  real(dp), parameter :: pi = acos(-1.0_dp)

  type, public :: surface_reservoir
    real(dp) :: area = 0.0_dp    ! m^2, fixed physical surface area
    real(dp) :: donors = 0.0_dp  ! number of transferable electrons (mean-field)
  end type

  type, public :: charge_statistics
    real(dp) :: mean = 0.0_dp   ! C
    real(dp) :: sigma = 0.0_dp  ! C
    real(dp) :: lower = 0.0_dp  ! C
    real(dp) :: upper = 0.0_dp  ! C
  end type

  ! Reference-impact statistics for the PRX 2026 SSM moment-scaling kernel.
  type, public :: ssm_reference
    real(dp) :: impact_mean = 0.0_dp      ! C, net conventional charge on particle
    real(dp) :: impact_sigma = 0.0_dp     ! C
    real(dp) :: impact_skewness = 0.0_dp  ! dimensionless
    real(dp) :: impact_min = 0.0_dp       ! C, observed minimum
  end type

  type, public :: transfer_moments
    real(dp) :: mean = 0.0_dp
    real(dp) :: sigma = 0.0_dp
    real(dp) :: skewness = 0.0_dp
  end type

  ! Macroscopic donor-acceptor surface state of one body (well-mixed mosaic).
  ! Counts are real numbers holding integer values; fractions are count/sites.
  type, public :: da_surface
    real(dp) :: sites = 0.0_dp      ! number of surface sites, S/l0^2
    real(dp) :: donors = 0.0_dp     ! remaining sites holding one transferable carrier
    real(dp) :: acceptors = 0.0_dp  ! remaining sites able to receive one carrier
  end type

  ! Carriers moved in each direction during one contact-area increment.
  type, public :: da_transfer
    real(dp) :: n_ij = 0.0_dp  ! carriers leaving i for j
    real(dp) :: n_ji = 0.0_dp  ! carriers leaving j for i
  end type

  ! Uncapped moments of the carrier counts of one contact-area increment.
  type, public :: da_statistics
    real(dp) :: mean_ij = 0.0_dp
    real(dp) :: mean_ji = 0.0_dp
    real(dp) :: sigma_net = 0.0_dp  ! standard deviation of n_ij - n_ji
  end type

  integer, parameter, public :: da_uniform_count = 4
  integer, parameter, public :: breakdown_upper = 1, breakdown_lower = 2, breakdown_stochastic = 3

  ! Parameters of the donor-acceptor model (Zhang et al. 2024, Table 2 for the
  ! nominal values). patch_length <= site_length means one site per patch.
  type, public :: da_model
    real(dp) :: site_length = 4.0e-9_dp           ! l0 [m]
    real(dp) :: patch_length = 4.5e-7_dp          ! l [m], stochastic and mesoscopic only
    real(dp) :: transfer_probability = 0.2_dp     ! alpha
    real(dp) :: carrier_charge = elementary_charge ! signed charge of one carrier [C]
    real(dp) :: repelling_field = 0.0_dp          ! E_r [V/m]; 0 disables Eq. 12
    real(dp) :: breakdown_field = 0.0_dp          ! E_bd [V/m]; 0 disables discharge
    integer :: breakdown = breakdown_stochastic   ! treatment of Eqs. 14-16
    logical :: stochastic = .false.               ! .false.: Eq. 11 (deterministic)
  end type

  ! Patch map of the mesoscopic model (Section 2.1).
  integer(int8), parameter, public :: patch_inert = 0_int8, patch_donor = 1_int8, patch_acceptor = 2_int8
  type, public :: meso_surface
    real(dp) :: radius = 0.0_dp
    integer :: n_z = 0, n_phi = 0
    integer(int8), allocatable :: kind(:)     ! patch_donor, patch_acceptor or patch_inert
    real(dp), allocatable :: remaining(:)     ! unused elements of each patch
  end type

  ! Condenser model (Harper; Matsusaka & Masuda): contact capacitor charged by
  ! the contact potential difference. contact_potential = (W_j - W_i)/e.
  type, public :: condenser_model
    real(dp) :: gap = 4.0e-10_dp            ! z0 [m], effective separation of the contact capacitor
    real(dp) :: efficiency = 1.0_dp         ! k, share of the contact capacitance that charges
    real(dp) :: contact_potential = 0.0_dp  ! V_c [V], oriented i minus j
    real(dp) :: breakdown_field = 0.0_dp    ! E_bd [V/m]; 0 disables discharge
    integer :: breakdown = breakdown_upper  ! treatment of the discharge (as in da_model)
  end type

  ! Trapped high-energy electron model (Lowell & Truscott; Lacks et al. 2008;
  ! Kok & Lacks 2009). The state of a body is a surface_reservoir.
  type, public :: reservoir_model
    real(dp) :: tunneling_distance = 1.0e-9_dp ! delta_0 [m], used when barrier_energy <= 0
    real(dp) :: barrier_energy = 0.0_dp        ! E_b0 [J]; > 0 computes delta_0 (Eqs. 2, 4, 5)
    real(dp) :: collision_time = 1.0e-9_dp     ! t_coll [s]
    real(dp) :: trap_radius = 1.0e-10_dp       ! a [m], radius of the trap well
    real(dp) :: distance_factor = 1.0_dp       ! C_E, delta_eff = C_E delta_0 (Section IV C)
    real(dp) :: carrier_charge = -elementary_charge ! signed charge of one carrier [C]
    logical :: stochastic = .false.            ! .true.: binomial draw of the carriers moved
  end type
  integer, parameter, public :: reservoir_uniform_count = 2

  ! Generalized mosaic model (Grosjean & Waitukaitis 2023). Fractions of the
  ! surface that are donor and acceptor sites; s = 1 - p for a two-state surface.
  type, public :: mosaic_surface
    real(dp) :: donors = 0.5_dp     ! p
    real(dp) :: acceptors = 0.5_dp  ! s
  end type

  type, public :: mosaic_model
    real(dp) :: site_length = 1.0e-9_dp             ! l0 [m]
    real(dp) :: patch_length = 1.0e-9_dp            ! l [m], correlation length (>= l0)
    real(dp) :: transfer_probability = 0.1_dp       ! alpha
    real(dp) :: carrier_charge = -elementary_charge ! signed charge of one carrier [C]
    real(dp) :: repelling_field = 0.0_dp            ! E_r [V/m]; 0 disables the field effect
  end type
  integer, parameter, public :: mosaic_uniform_count = 4
  ! |mean|/sigma at which the two terms of Eq. 6 are equal (Eq. 7).
  real(dp), parameter, public :: mosaic_regime_ratio = 0.8769_dp

  ! Stochastic scaling model (Grosshans et al. 2026).
  type, public :: ssm_model
    type(ssm_reference) :: reference
    real(dp) :: saturation_field = 0.0_dp  ! |E_sat| [V/m] of Eq. 25; 0 disables it
    real(dp) :: regeneration_time = 0.0_dp ! tau_r [s] of Eq. 27; 0 disables regeneration
  end type

  ! Charging-site density of an insulating particle relative to the reference.
  type, public :: ssm_surface
    real(dp) :: density_ratio = 1.0_dp  ! c/c0
  end type
  integer, parameter, public :: ssm_pair_uniform_count = 2

  ! Surface-resolved mosaic for sliding (Grosjean & Waitukaitis 2023, Sec. III):
  ! one site per element, kind(x, y) with x along the sliding direction.
  ! Used sites become patch_inert.
  type, public :: mosaic_grid
    integer :: n_x = 0, n_y = 0
    integer(int8), allocatable :: kind(:,:)
  end type

  ! Gas filling the contact gap, for discharge limits in the Townsend-Paschen
  ! form E = B p'/(C + ln(p' L)), p' = P T0/T, C = ln[A/ln(1/gamma + 1)]
  ! (Kok & Lacks 2009, Eq. 17). Defaults: air at 1 atm. pressure <= 0 is vacuum.
  type, public :: discharge_gas
    real(dp) :: pressure = 101325.0_dp       ! P [Pa]
    real(dp) :: temperature = 293.0_dp       ! T [K]
    real(dp) :: ionization_a = 15.0_dp       ! A [1/(m Pa)]
    real(dp) :: ionization_b = 365.0_dp      ! B [V/(m Pa)]
    real(dp) :: secondary_emission = 0.01_dp ! gamma
  end type

  ! Common geometry, fields and discharge
  public :: sphere_area, hertz_area, hertz_area_force, hertz_impact_area, sphere_inverse_capacitance
  public :: apply_pair, pair_contact_field, grounded_wall_field, point_charge_field
  public :: repelled_probabilities, breakdown_adjustment
  ! Gas discharge (Paschen) limits
  public :: paschen_field, paschen_charge_limit, relaxation_charge_limit, discharge_to_limit
  ! Random variates
  public :: binomial_draw, inverse_normal_cdf, normal_from_uniforms, owen_t, skew_normal_cdf
  ! Donor-acceptor (Zhang, Ozel & Hartzell 2024)
  public :: da_exchange, da_discharge, da_sites_per_patch
  public :: init_da_surface, da_patch_count, da_moments, da_expected, da_sample, da_apply
  public :: meso_init, meso_patch_total, meso_uniform_count, meso_exchange
  ! Condenser
  public :: condenser_exchange, condenser_discharge, condenser_capacitance, condenser_transfer
  public :: sphere_pair_potential, sphere_pair_response, condenser_saturation, condenser_repeated
  public :: condenser_relaxation_number
  ! Trapped high-energy electron reservoir (Kok & Lacks 2009)
  public :: reservoir_exchange, reservoir_tunneling_distance, tunneling_area
  public :: init_reservoir, reservoir_transfer, reservoir_mixture_charge
  public :: cube_tunneling_areas, reservoir_cube_exchange, cube_mean_transfer
  ! Mosaic (Grosjean & Waitukaitis 2023)
  public :: mosaic_exchange, mosaic_moments, mosaic_mean_magnitude, mosaic_slide
  public :: mosaic_reversal_distance, mosaic_donor_difference, mosaic_patch_length
  public :: mosaic_grid_init, mosaic_grid_patches, mosaic_grid_contact, mosaic_grid_fractions
  public :: mosaic_statistics, sample_mosaic, mosaic_exact
  ! Stochastic scaling model (Grosshans et al. 2026)
  public :: ssm_wall_exchange, ssm_pair_exchange, ssm_regenerate
  public :: ssm_wall_activity, ssm_particle_activity, ssm_upper_limit, ssm_sample
  public :: ssm_wall_area_ratio, ssm_pair_area_ratio, ssm_reference_skewness
  public :: ssm_wall_area_fraction, ssm_pair_area_fraction, ssm_contact_factor
  public :: ssm_particle_moments, ssm_wall_transfer

contains

  pure function sphere_area(radius) result(area)
    real(dp), intent(in) :: radius
    real(dp) :: area
    area = 4.0_dp*pi*radius**2
  end function

  pure function hertz_area(radius_i, radius_j, overlap) result(area)
    real(dp), intent(in) :: radius_i, radius_j, overlap
    real(dp) :: area, effective_radius
    effective_radius = radius_i*radius_j/(radius_i+radius_j)
    area = pi*effective_radius*max(0.0_dp, overlap)
  end function

  ! Hertz nonadhesive contact area based on physical compressive normal force.
  ! E* is the physical reduced modulus, not an artificially softened DEM modulus.
  pure function hertz_area_force(radius_i, radius_j, force, reduced_modulus) result(area)
    real(dp), intent(in) :: radius_i, radius_j, force, reduced_modulus
    real(dp) :: area, effective_radius
    effective_radius = radius_i*radius_j/(radius_i+radius_j)
    area = pi*(0.75_dp*effective_radius*max(0.0_dp, force)/reduced_modulus)**(2.0_dp/3.0_dp)
  end function

  pure function sphere_inverse_capacitance(radius) result(inv_c)
    real(dp), intent(in) :: radius
    real(dp) :: inv_c
    inv_c = 1.0_dp/(4.0_dp*pi*eps0*radius)
  end function

  ! Linear-response, implicit condenser closure. v_intrinsic and v_electrostatic
  ! are oriented i minus j; response = d(V_i - V_j)/d(dq_i), in V/C.
  ! The host can supply a BEM-derived response or an isolated-sphere approximation.
  pure function condenser_transfer(area, coefficient, v_intrinsic, v_electrostatic, response) result(dq)
    real(dp), intent(in) :: area, coefficient, v_intrinsic, v_electrostatic, response
    real(dp) :: dq, c
    c = area*coefficient
    dq = c/(1.0_dp+c*response)*(v_intrinsic-v_electrostatic)
  end function

  pure subroutine apply_pair(q_i, q_j, dq)
    real(dp), intent(inout) :: q_i, q_j
    real(dp), intent(in) :: dq
    q_i = q_i + dq
    q_j = q_j - dq
  end subroutine

  pure function init_reservoir(area, donor_density) result(state)
    real(dp), intent(in) :: area, donor_density
    type(surface_reservoir) :: state
    state%area = area
    state%donors = area*donor_density
  end function

  ! Mean-field surface-state-inspired closure, NOT a microscopic theory.
  ! Accessible donors on each side are sampled from a spatially mixed reservoir.
  ! Separate probabilities can encode different materials or caller-supplied
  ! electrostatic suppression. Receiver capacity is assumed unlimited.
  pure subroutine reservoir_transfer(i, j, area, probability_i, probability_j, dq)
    type(surface_reservoir), intent(inout) :: i, j
    real(dp), intent(in) :: area, probability_i, probability_j
    real(dp), intent(out) :: dq
    real(dp) :: n_i, n_j, a
    a = min(area, i%area, j%area)
    n_i = i%donors*(a/i%area)*probability_i
    n_j = j%donors*(a/j%area)*probability_j
    i%donors = i%donors - n_i
    j%donors = j%donors - n_j
    dq = elementary_charge*(n_i-n_j)
  end subroutine

  ! Independent donor/acceptor patch-pair model. Each of M trials transfers
  ! at most one electron, with mutually exclusive +1/-1/0 outcomes for i.
  ! The host chooses M and fractions for the particular contact patch.
  pure function mosaic_statistics(n_sites, donor_i, donor_j, probability) result(stats)
    integer, intent(in) :: n_sites
    real(dp), intent(in) :: donor_i, donor_j, probability
    type(charge_statistics) :: stats
    real(dp) :: p_plus, p_minus, mu, n
    p_plus = probability*donor_i*(1.0_dp-donor_j)
    p_minus = probability*donor_j*(1.0_dp-donor_i)
    mu = p_plus-p_minus
    n = real(n_sites,dp)
    stats%mean = elementary_charge*n*mu
    stats%sigma = elementary_charge*sqrt(max(0.0_dp, n*(p_plus+p_minus-mu**2)))
    if (p_minus > 0.0_dp) stats%lower = -elementary_charge*n
    if (p_plus > 0.0_dp) stats%upper = elementary_charge*n
  end function

  ! O(1) continuous Gaussian approximation; valid for sufficiently large counts.
  ! The caller supplies a standard normal variate. Clipping changes moments near
  ! the support limits; use mosaic_exact for small/rare transfer counts instead.
  pure function sample_mosaic(stats, standard_normal) result(dq)
    type(charge_statistics), intent(in) :: stats
    real(dp), intent(in) :: standard_normal
    real(dp) :: dq
    dq = min(stats%upper, max(stats%lower, stats%mean+stats%sigma*standard_normal))
  end function

  ! Exact categorical draw for a small explicit site count. The caller owns RNG.
  ! Uniforms must be in [0,1); size(uniforms) is the number of site pairs.
  pure function mosaic_exact(uniforms, donor_i, donor_j, probability) result(dq)
    real(dp), intent(in) :: uniforms(:), donor_i, donor_j, probability
    real(dp) :: dq, p_plus, p_minus
    integer :: k, net
    p_plus = probability*donor_i*(1.0_dp-donor_j)
    p_minus = probability*donor_j*(1.0_dp-donor_i)
    net = 0
    do k=1,size(uniforms)
      if (uniforms(k) < p_plus) then
        net = net+1
      else if (uniforms(k) < p_plus+p_minus) then
        net = net-1
      end if
    end do
    dq = elementary_charge*real(net,dp)
  end function

  ! Stateless Box-Muller transform. Caller supplies 0 < u1 <= 1, 0 <= u2 < 1.
  pure function normal_from_uniforms(u1, u2) result(z)
    real(dp), intent(in) :: u1, u2
    real(dp) :: z
    z = sqrt(-2.0_dp*log(u1))*cos(2.0_dp*pi*u2)
  end function
  ! Grosshans et al., PRX 16, 011023 (2026), doi:10.1103/k45s-g74h.
  ! Equations 11b-d of arXiv:2505.23775v2: signed outgoing charge.
  ! site_ratio = (A/A0)*(alpha/alpha0)*(c/c0) >= 0, supplied by host.
  ! At zero sites the distribution is degenerate; skewness is set to zero.
  ! This is ONLY the moment scaling, not the full SSM sampler or state update.
  pure function ssm_particle_moments(ref, site_ratio) result(moments)
    type(ssm_reference), intent(in) :: ref
    real(dp), intent(in) :: site_ratio
    type(transfer_moments) :: moments
    if (site_ratio <= 0.0_dp) return
    moments%mean = (ref%impact_min-ref%impact_mean)*site_ratio
    moments%sigma = ref%impact_sigma*sqrt(site_ratio)
    moments%skewness = -ref%impact_skewness/sqrt(site_ratio)
  end function

  ! Equation 11a: signed outgoing conventional charge from grounded wall.
  pure function ssm_wall_transfer(ref, site_ratio) result(q_wall)
    type(ssm_reference), intent(in) :: ref
    real(dp), intent(in) :: site_ratio
    real(dp) :: q_wall
    q_wall = ref%impact_min*site_ratio
  end function

  ! ---------------------------------------------------------------------------
  ! Donor-acceptor model of Zhang, Ozel & Hartzell (2024, Powder Technol. 431,
  ! 119029). See docs/models/donor_acceptor.md.
  !
  ! Macroscopic model (Section 2.2, Section 3.4): every surface site of length
  ! l0 is a donor (holds one transferable carrier), an acceptor (can receive
  ! one) or inert; a body keeps only the counts. da_expected is the paper's
  ! transfer (Eqs. 5 and 11) and da_apply its density update (Eqs. 6 and 13).
  ! da_sample replaces the mean by a draw with patches of n = (l/l0)^2 sites.
  ! da_exchange and da_discharge bundle these steps for one da_model.
  !
  ! Mesoscopic model (Section 2.1): meso_surface tiles the sphere with patches
  ! of side l, each a donor or acceptor patch of N_ele = (l/l0)^2 elements, and
  ! meso_exchange transfers carriers between two randomly placed contact regions.
  ! ---------------------------------------------------------------------------

  ! Site ledger of a body. active_fraction is the share of the surface that can
  ! touch other bodies (f_A of Eq. 13; 0.1 for the paper's wall particles).
  pure function init_da_surface(area, site_length, donor_fraction, acceptor_fraction, active_fraction) result(state)
    real(dp), intent(in) :: area, site_length, donor_fraction, acceptor_fraction
    real(dp), intent(in), optional :: active_fraction
    type(da_surface) :: state
    state%sites = area/site_length**2
    if (present(active_fraction)) state%sites = active_fraction*state%sites
    state%donors = anint(state%sites*donor_fraction)
    state%acceptors = anint(state%sites*acceptor_fraction)
    ! Rounding must not create more donors and acceptors than there are sites.
    state%donors = min(state%donors, state%sites)
    state%acceptors = max(0.0_dp, min(state%acceptors, state%sites-state%donors))
  end function

  ! Whole patch pairs contained in a newly formed contact area. The host keeps
  ! the remainder (area_new - count*patch_length**2) pending for later steps,
  ! which makes the patch count independent of the DEM time step.
  pure function da_patch_count(area_new, patch_length) result(count)
    real(dp), intent(in) :: area_new, patch_length
    real(dp) :: count
    count = aint(max(0.0_dp, area_new)/patch_length**2)
  end function

  ! Sites per patch, n = (l/l0)^2 rounded to an integer (at least one).
  pure function da_sites_per_patch(model) result(n)
    type(da_model), intent(in) :: model
    real(dp) :: n
    n = 1.0_dp
    if (model%patch_length > model%site_length) n = anint((model%patch_length/model%site_length)**2)
  end function

  pure subroutine da_pair_probabilities(i, j, p_plus, p_minus)
    type(da_surface), intent(in) :: i, j
    real(dp), intent(out) :: p_plus, p_minus
    p_plus = 0.0_dp
    p_minus = 0.0_dp
    if (i%sites <= 0.0_dp .or. j%sites <= 0.0_dp) return
    p_plus = (i%donors/i%sites)*(j%acceptors/j%sites)   ! i donates to j
    p_minus = (j%donors/j%sites)*(i%acceptors/i%sites)  ! j donates to i
  end subroutine

  ! Moments for n_patches patch pairs of sites_per_patch sites each. alpha_ij
  ! and alpha_ji are the per-carrier transfer probabilities in each direction.
  pure function da_moments(i, j, n_patches, sites_per_patch, alpha_ij, alpha_ji) result(stats)
    type(da_surface), intent(in) :: i, j
    real(dp), intent(in) :: n_patches, sites_per_patch, alpha_ij, alpha_ji
    type(da_statistics) :: stats
    real(dp) :: p_plus, p_minus, n, second, first
    call da_pair_probabilities(i, j, p_plus, p_minus)
    n = sites_per_patch
    stats%mean_ij = n_patches*n*alpha_ij*p_plus
    stats%mean_ji = n_patches*n*alpha_ji*p_minus
    first = n*(alpha_ij*p_plus-alpha_ji*p_minus)
    second = p_plus*(n*alpha_ij*(1.0_dp-alpha_ij)+(n*alpha_ij)**2) &
           + p_minus*(n*alpha_ji*(1.0_dp-alpha_ji)+(n*alpha_ji)**2)
    stats%sigma_net = sqrt(max(0.0_dp, n_patches*(second-first**2)))
  end function

  pure subroutine da_cap(i, j, transfer)
    type(da_surface), intent(in) :: i, j
    type(da_transfer), intent(inout) :: transfer
    transfer%n_ij = max(0.0_dp, min(transfer%n_ij, i%donors, j%acceptors))
    transfer%n_ji = max(0.0_dp, min(transfer%n_ji, j%donors, i%acceptors))
  end subroutine

  ! Deterministic mean-field increment (fractional carriers allowed).
  pure function da_expected(i, j, n_patches, sites_per_patch, alpha_ij, alpha_ji) result(transfer)
    type(da_surface), intent(in) :: i, j
    real(dp), intent(in) :: n_patches, sites_per_patch, alpha_ij, alpha_ji
    type(da_transfer) :: transfer
    real(dp) :: p_plus, p_minus
    call da_pair_probabilities(i, j, p_plus, p_minus)
    transfer%n_ij = n_patches*sites_per_patch*alpha_ij*p_plus
    transfer%n_ji = n_patches*sites_per_patch*alpha_ji*p_minus
    call da_cap(i, j, transfer)
  end function

  ! Stochastic increment. The caller owns the RNG and supplies da_uniform_count
  ! uniforms in [0,1). n_patches and sites_per_patch must hold integer values.
  pure function da_sample(i, j, n_patches, sites_per_patch, alpha_ij, alpha_ji, uniforms) result(transfer)
    type(da_surface), intent(in) :: i, j
    real(dp), intent(in) :: n_patches, sites_per_patch, alpha_ij, alpha_ji
    real(dp), intent(in) :: uniforms(da_uniform_count)
    type(da_transfer) :: transfer
    real(dp) :: p_plus, p_minus
    call da_pair_probabilities(i, j, p_plus, p_minus)
    transfer = patch_draw(n_patches, sites_per_patch, p_plus, p_minus, alpha_ij, alpha_ji, uniforms)
    call da_cap(i, j, transfer)
  end function

  ! Multinomial patch-pair counts K+ (i donor facing j acceptor) and K-
  ! (the reverse) out of n_patches, then binomial carrier counts with
  ! sites_per_patch carriers per patch. Uses four uniforms.
  pure function patch_draw(n_patches, sites_per_patch, p_plus, p_minus, alpha_ij, alpha_ji, uniforms) result(transfer)
    real(dp), intent(in) :: n_patches, sites_per_patch, p_plus, p_minus, alpha_ij, alpha_ji, uniforms(4)
    type(da_transfer) :: transfer
    real(dp) :: k_plus, k_minus, conditional
    k_plus = binomial_draw(n_patches, p_plus, uniforms(1))
    conditional = 0.0_dp
    if (p_plus < 1.0_dp) conditional = min(1.0_dp, p_minus/(1.0_dp-p_plus))
    k_minus = binomial_draw(n_patches-k_plus, conditional, uniforms(2))
    transfer%n_ij = binomial_draw(sites_per_patch*k_plus, alpha_ij, uniforms(3))
    transfer%n_ji = binomial_draw(sites_per_patch*k_minus, alpha_ji, uniforms(4))
  end function

  ! Consume the used sites and return the conventional charge increment of i.
  ! carrier_charge is the signed charge of one carrier (electron: -e).
  pure subroutine da_apply(i, j, transfer, carrier_charge, dq)
    type(da_surface), intent(inout) :: i, j
    type(da_transfer), intent(in) :: transfer
    real(dp), intent(in) :: carrier_charge
    real(dp), intent(out) :: dq
    i%donors = i%donors-transfer%n_ij
    j%acceptors = j%acceptors-transfer%n_ij
    j%donors = j%donors-transfer%n_ji
    i%acceptors = i%acceptors-transfer%n_ji
    dq = -carrier_charge*(transfer%n_ij-transfer%n_ji)
  end subroutine

  ! One exchange of the macroscopic model over newly formed contact area.
  ! field is E.n_ij at the contact (j -> i, before the exchange; Eq. 12), e.g.
  ! pair_contact_field or a sum of point_charge_field over neighbours.
  ! Deterministic (Eq. 11): all of area is used. Stochastic: whole patches are
  ! used and used_area < area keeps the remainder for the host to carry over;
  ! uniforms (da_uniform_count values) are then required.
  pure subroutine da_exchange(model, i, j, area, field, dq, used_area, uniforms)
    type(da_model), intent(in) :: model
    type(da_surface), intent(inout) :: i, j
    real(dp), intent(in) :: area, field
    real(dp), intent(out) :: dq, used_area
    real(dp), intent(in), optional :: uniforms(da_uniform_count)
    type(da_transfer) :: transfer
    real(dp) :: alpha_ij, alpha_ji, patches
    dq = 0.0_dp
    used_area = 0.0_dp
    if (area <= 0.0_dp) return
    call repelled_probabilities(model%transfer_probability, model%carrier_charge, field, &
      model%repelling_field, alpha_ij, alpha_ji)
    if (model%stochastic) then
      patches = da_patch_count(area, model%patch_length)
      if (patches < 1.0_dp) return
      used_area = patches*model%patch_length**2
      transfer = da_sample(i, j, patches, da_sites_per_patch(model), alpha_ij, alpha_ji, uniforms)
    else
      used_area = area
      transfer = da_expected(i, j, area/model%site_length**2, 1.0_dp, alpha_ij, alpha_ji)
    end if
    call da_apply(i, j, transfer, model%carrier_charge, dq)
  end subroutine

  ! Discharge of the model's breakdown treatment (Eqs. 14-16), with the field
  ! E.n_ij after the exchange. Returns the extra charge of i (j receives -dq).
  pure function da_discharge(model, q_i, radius_i, q_j, radius_j, field, uniform) result(dq)
    type(da_model), intent(in) :: model
    real(dp), intent(in) :: q_i, radius_i, q_j, radius_j, field, uniform
    real(dp) :: dq
    dq = breakdown_adjustment(q_i, radius_i, q_j, radius_j, model%breakdown_field, model%breakdown, uniform, field)
  end function

  ! Electric field at the contact point of two uniformly charged spheres,
  ! along the unit vector from j to i (Zhang et al. 2024, text below Eq. 2):
  ! E_ij = (Q_j/R_j^2 - Q_i/R_i^2)/(4 pi eps0). radius_j <= 0 denotes a partner
  ! without a localized charge (a plane): only the field of i remains.
  pure function pair_contact_field(q_i, radius_i, q_j, radius_j) result(field)
    real(dp), intent(in) :: q_i, radius_i, q_j, radius_j
    real(dp) :: field
    field = -q_i/radius_i**2
    if (radius_j > 0.0_dp) field = field + q_j/radius_j**2
    field = field/(4.0_dp*pi*eps0)
  end function

  ! Field E.n_ij at the contact of a sphere i (charge q) touching a grounded
  ! conducting plane j, including the image charge; n_ij points from the plane
  ! into the sphere. |E| = |q|/(2 pi eps0 R^2) (Grosshans et al. 2026, Eq. 21).
  pure function grounded_wall_field(q, radius) result(field)
    real(dp), intent(in) :: q, radius
    real(dp) :: field
    field = -q/(2.0_dp*pi*eps0*radius**2)
  end function

  ! Coulomb field of a point charge (or a uniformly charged sphere, outside
  ! it) at displacement separation from its centre (Eq. 9). Summing this over
  ! the bodies within a cutoff gives the local field of Eq. 12.
  pure function point_charge_field(q, separation) result(field)
    real(dp), intent(in) :: q, separation(3)
    real(dp) :: field(3), r2
    r2 = dot_product(separation, separation)
    field = 0.0_dp
    if (r2 > 0.0_dp) field = q*separation/(4.0_dp*pi*eps0*r2*sqrt(r2))
  end function

  ! Transfer probabilities reduced or enhanced by the field at the contact
  ! (Zhang et al. 2024, Eqs. 2 and 12): alpha_ij = alpha [1 - sgn(e) E/E_r],
  ! alpha_ji = alpha [1 + sgn(e) E/E_r]. The clamp to [0,1] is added here.
  ! repelling_field <= 0 disables the effect.
  pure subroutine repelled_probabilities(alpha, carrier_charge, field, repelling_field, alpha_ij, alpha_ji)
    real(dp), intent(in) :: alpha, carrier_charge, field, repelling_field
    real(dp), intent(out) :: alpha_ij, alpha_ji
    real(dp) :: x
    alpha_ij = alpha
    alpha_ji = alpha
    if (repelling_field <= 0.0_dp) return
    x = sign(1.0_dp, carrier_charge)*field/repelling_field
    alpha_ij = min(1.0_dp, max(0.0_dp, alpha*(1.0_dp-x)))
    alpha_ji = min(1.0_dp, max(0.0_dp, alpha*(1.0_dp+x)))
  end subroutine

  ! Extra charge given to i (and taken from j) when the contact field exceeds
  ! the breakdown strength (Zhang et al. 2024, Eqs. 3 and 14-16). q_i and q_j
  ! are the charges after the contact transfer of this step.
  !   breakdown_upper:      the field is brought back to the breakdown strength
  !   breakdown_lower:      the two bodies share their charge equally
  !   breakdown_stochastic: a uniform draw between those two outcomes
  ! field is E.n_ij at the contact; it defaults to pair_contact_field. For a
  ! plane partner (radius_j <= 0) the lower limit discharges i completely.
  ! Donor and acceptor sites are not affected by a discharge.
  pure function breakdown_adjustment(q_i, radius_i, q_j, radius_j, breakdown_field, mode, uniform, field) result(dq)
    real(dp), intent(in) :: q_i, radius_i, q_j, radius_j, breakdown_field, uniform
    integer, intent(in) :: mode
    real(dp), intent(in), optional :: field
    real(dp) :: dq, e, geometry, upper, lower
    dq = 0.0_dp
    if (breakdown_field <= 0.0_dp) return
    if (present(field)) then
      e = field
    else
      e = pair_contact_field(q_i, radius_i, q_j, radius_j)
    end if
    if (abs(e) <= breakdown_field) return
    if (radius_j > 0.0_dp) then
      geometry = 4.0_dp*pi*eps0*radius_i**2*radius_j**2/(radius_i**2+radius_j**2)
      lower = 0.5_dp*(q_j-q_i)
    else
      geometry = 4.0_dp*pi*eps0*radius_i**2
      lower = -q_i
    end if
    upper = geometry*(e-sign(breakdown_field, e))
    select case (mode)
    case (breakdown_upper)
      dq = upper
    case (breakdown_lower)
      dq = lower
    case default
      dq = upper+uniform*(lower-upper)
    end select
  end function

  ! Maximum Hertz contact area of an impact at speed V between two spheres of
  ! the same material (Eq. 1): A = pi [5 pi Rbar^5 rho V^2 (1-nu^2)/(2E)]^(2/5),
  ! Rbar = Ri Rj/(Ri+Rj); radius_j <= 0 is a plane (Rbar = Ri). For a DEM with a
  ! reduced modulus E', the paper scales the DEM area by (E'/E)^(2/5).
  pure function hertz_impact_area(radius_i, radius_j, density, speed, youngs_modulus, poisson) result(area)
    real(dp), intent(in) :: radius_i, radius_j, density, speed, youngs_modulus, poisson
    real(dp) :: area, rbar
    rbar = radius_i
    if (radius_j > 0.0_dp) rbar = radius_i*radius_j/(radius_i+radius_j)
    area = pi*(5.0_dp*pi*rbar**5*density*speed**2*(1.0_dp-poisson**2)/(2.0_dp*youngs_modulus))**0.4_dp
  end function

  ! --- Mesoscopic model (Section 2.1) ---------------------------------------
  ! The sphere is cut into n_z bands of equal height in z = cos(theta) and
  ! n_phi sectors, so that every patch has the same area 4 pi R^2/(n_z n_phi)
  ! close to l^2. Patch p = (row-1)*n_phi + column.

  pure subroutine meso_grid(radius, patch_length, n_z, n_phi)
    real(dp), intent(in) :: radius, patch_length
    integer, intent(out) :: n_z, n_phi
    n_z = max(1, nint(2.0_dp*radius/patch_length))
    n_phi = max(1, nint(2.0_dp*pi*radius/patch_length))
  end subroutine

  ! Number of patches on a sphere: the number of uniforms meso_init needs.
  pure function meso_patch_total(radius, patch_length) result(n)
    real(dp), intent(in) :: radius, patch_length
    integer :: n, n_z, n_phi
    call meso_grid(radius, patch_length, n_z, n_phi)
    n = n_z*n_phi
  end function

  ! Each patch becomes a donor patch with probability donor_probability, an
  ! acceptor patch with probability acceptor_probability (default
  ! 1 - donor_probability) and is inert otherwise. Every patch starts with
  ! N_ele = (l/l0)^2 elements. uniforms: meso_patch_total(radius, l) values.
  pure subroutine meso_init(surface, model, radius, donor_probability, uniforms, acceptor_probability)
    type(meso_surface), intent(out) :: surface
    type(da_model), intent(in) :: model
    real(dp), intent(in) :: radius, donor_probability, uniforms(:)
    real(dp), intent(in), optional :: acceptor_probability
    real(dp) :: p_a
    integer :: p
    p_a = 1.0_dp-donor_probability
    if (present(acceptor_probability)) p_a = acceptor_probability
    surface%radius = radius
    call meso_grid(radius, model%patch_length, surface%n_z, surface%n_phi)
    allocate(surface%kind(surface%n_z*surface%n_phi), surface%remaining(surface%n_z*surface%n_phi))
    do p = 1, size(surface%kind)
      if (uniforms(p) < donor_probability) then
        surface%kind(p) = patch_donor
      else if (uniforms(p) < donor_probability+p_a) then
        surface%kind(p) = patch_acceptor
      else
        surface%kind(p) = patch_inert
      end if
    end do
    surface%remaining = da_sites_per_patch(model)
    where (surface%kind == patch_inert) surface%remaining = 0.0_dp
  end subroutine

  ! The contact region is a block of k x k patches with k = round(sqrt(A)/l),
  ! i.e. N_patch = k^2 close to (L/l)^2 with L = sqrt(A).
  pure function meso_block(model, area) result(k)
    type(da_model), intent(in) :: model
    real(dp), intent(in) :: area
    integer :: k
    k = max(1, nint(sqrt(max(0.0_dp, area))/model%patch_length))
  end function

  ! Uniforms meso_exchange needs: two per body for the contact location and
  ! one per patch pair.
  pure function meso_uniform_count(model, area) result(n)
    type(da_model), intent(in) :: model
    real(dp), intent(in) :: area
    integer :: n
    n = 4+meso_block(model, area)**2
  end function

  ! First row and column of a k x k block around a uniformly random point of
  ! the sphere. Rows are shifted to stay on the sphere; columns wrap.
  pure subroutine meso_place(surface, k, u_z, u_phi, row, column)
    type(meso_surface), intent(in) :: surface
    integer, intent(in) :: k
    real(dp), intent(in) :: u_z, u_phi
    integer, intent(out) :: row, column
    row = min(surface%n_z, int(u_z*surface%n_z)+1)
    row = min(max(1, row-k/2), surface%n_z-k+1)
    column = min(surface%n_phi, int(u_phi*surface%n_phi)+1)-k/2
    column = modulo(column-1, surface%n_phi)+1
  end subroutine

  ! One contact of the mesoscopic procedure (Section 2.1, steps 1 and 3):
  ! random contact regions of area A on both bodies, patch pairs facing each
  ! other in order, and for a donor patch of i facing an acceptor patch of j
  ! dN_{i->j} = sum over N_ele elements of [X < alpha_ij N_d N_a / N_ele^2]
  ! (drawn as one binomial), and vice versa. field is the contact field before
  ! the transfer (step 2, Eq. 2). Discharge (step 4) is left to the caller
  ! (da_discharge or breakdown_adjustment). uniforms: meso_uniform_count values.
  pure subroutine meso_exchange(model, i, j, area, field, uniforms, dq)
    type(da_model), intent(in) :: model
    type(meso_surface), intent(inout) :: i, j
    real(dp), intent(in) :: area, field, uniforms(:)
    real(dp), intent(out) :: dq
    real(dp) :: alpha_ij, alpha_ji, n_ele, n_ij, n_ji, x
    integer :: k, row_i, col_i, row_j, col_j, a, b, pi_, pj, m
    integer :: start_i, start_j, end_i, end_j
    dq = 0.0_dp
    if (area <= 0.0_dp) return
    call repelled_probabilities(model%transfer_probability, model%carrier_charge, field, &
      model%repelling_field, alpha_ij, alpha_ji)
    n_ele = da_sites_per_patch(model)
    k = min(meso_block(model, area), i%n_z, i%n_phi, j%n_z, j%n_phi)
    call meso_place(i, k, uniforms(1), uniforms(2), row_i, col_i)
    call meso_place(j, k, uniforms(3), uniforms(4), row_j, col_j)
    n_ij = 0.0_dp
    n_ji = 0.0_dp
    m = 4
    do a = 0, k-1
      start_i = (row_i+a-1)*i%n_phi
      start_j = (row_j+a-1)*j%n_phi
      end_i = start_i+i%n_phi
      end_j = start_j+j%n_phi
      pi_ = start_i+col_i-1
      pj = start_j+col_j-1
      do b = 1, k
        m = m+1
        ! Walk each row in contact order, wrapping at the azimuthal seam.
        if (pi_ == end_i) pi_ = start_i
        if (pj == end_j) pj = start_j
        pi_ = pi_+1
        pj = pj+1
        if (i%kind(pi_) == patch_donor .and. j%kind(pj) == patch_acceptor) then
          x = transfer_patch(n_ele, alpha_ij, i%remaining(pi_), j%remaining(pj), uniforms(m))
          n_ij = n_ij+x
        else if (j%kind(pj) == patch_donor .and. i%kind(pi_) == patch_acceptor) then
          x = transfer_patch(n_ele, alpha_ji, j%remaining(pj), i%remaining(pi_), uniforms(m))
          n_ji = n_ji+x
        else
          cycle
        end if
        i%remaining(pi_) = i%remaining(pi_)-x
        j%remaining(pj) = j%remaining(pj)-x
      end do
    end do
    dq = -model%carrier_charge*(n_ij-n_ji)
  end subroutine meso_exchange

  pure function transfer_patch(elements, alpha, donors, acceptors, uniform) result(moved)
    real(dp), intent(in) :: elements, alpha, donors, acceptors, uniform
    real(dp) :: moved
    moved = binomial_draw(elements, alpha*donors*acceptors/elements**2, uniform)
    moved = min(moved, donors, acceptors)
  end function transfer_patch

  ! ---------------------------------------------------------------------------
  ! Condenser model (Harper 1967; Matsusaka et al. 2000; review: Zhao et al.
  ! 2023, Eq. 9). See docs/models/condenser.md. The contact forms a capacitor
  ! C_c = k eps0 A/z0 that is charged by the contact potential difference V_c
  ! against the potential difference V_el the existing charges already make.
  ! The closure is implicit in the transferred charge (condenser_transfer).
  ! ---------------------------------------------------------------------------

  pure function condenser_capacitance(model, area) result(c)
    type(condenser_model), intent(in) :: model
    real(dp), intent(in) :: area
    real(dp) :: c
    c = model%efficiency*eps0*max(0.0_dp, area)/model%gap
  end function

  ! One contact of area A. potential = V_i - V_j before the contact and
  ! response = d(V_i - V_j)/d(dq_i), e.g. sphere_pair_potential and
  ! sphere_pair_response, or values from a field solver.
  pure subroutine condenser_exchange(model, area, potential, response, dq)
    type(condenser_model), intent(in) :: model
    real(dp), intent(in) :: area, potential, response
    real(dp), intent(out) :: dq
    dq = condenser_transfer(max(0.0_dp, area), model%efficiency*eps0/model%gap, &
      model%contact_potential, potential, response)
  end subroutine

  ! Discharge after the exchange (same treatment as da_discharge).
  pure function condenser_discharge(model, q_i, radius_i, q_j, radius_j, field, uniform) result(dq)
    type(condenser_model), intent(in) :: model
    real(dp), intent(in) :: q_i, radius_i, q_j, radius_j, field, uniform
    real(dp) :: dq
    dq = breakdown_adjustment(q_i, radius_i, q_j, radius_j, model%breakdown_field, model%breakdown, uniform, field)
  end function

  ! V_i - V_j of two isolated spheres, neglecting their mutual capacitance.
  ! radius_j <= 0 is a grounded conductor (V_j = 0).
  pure function sphere_pair_potential(q_i, radius_i, q_j, radius_j) result(v)
    real(dp), intent(in) :: q_i, radius_i, q_j, radius_j
    real(dp) :: v
    v = q_i*sphere_inverse_capacitance(radius_i)
    if (radius_j > 0.0_dp) v = v-q_j*sphere_inverse_capacitance(radius_j)
  end function

  ! d(V_i - V_j)/d(dq_i) for sphere_pair_potential: 1/C_i + 1/C_j.
  pure function sphere_pair_response(radius_i, radius_j) result(g)
    real(dp), intent(in) :: radius_i, radius_j
    real(dp) :: g
    g = sphere_inverse_capacitance(radius_i)
    if (radius_j > 0.0_dp) g = g+sphere_inverse_capacitance(radius_j)
  end function

  ! Charge of i at which the exchange stops, when V_el = response q_i
  ! (an isolated, initially neutral pair or a sphere on a grounded wall).
  pure function condenser_saturation(model, response) result(q)
    type(condenser_model), intent(in) :: model
    real(dp), intent(in) :: response
    real(dp) :: q
    q = 0.0_dp
    if (response > 0.0_dp) q = model%contact_potential/response
  end function

  ! Charge of i after n identical contacts starting from q0 with V_el =
  ! response q_i: q_n = q_sat + (q0 - q_sat) exp(-n/n0) (Matsusaka's
  ! repeated-impact law; Zhao et al. 2023, Eq. 17), n0 = condenser_relaxation_number.
  pure function condenser_repeated(model, area, response, q0, contacts) result(q)
    type(condenser_model), intent(in) :: model
    real(dp), intent(in) :: area, response, q0, contacts
    real(dp) :: q, c
    c = condenser_capacitance(model, area)
    if (response <= 0.0_dp) then
      q = q0+contacts*c*model%contact_potential
      return
    end if
    q = condenser_saturation(model, response)
    q = q+(q0-q)*exp(-contacts*log(1.0_dp+c*response))
  end function

  ! n0 = 1/ln(1 + C_c g): contacts per e-fold of the approach to saturation.
  pure function condenser_relaxation_number(model, area, response) result(n0)
    type(condenser_model), intent(in) :: model
    real(dp), intent(in) :: area, response
    real(dp) :: n0, x
    x = condenser_capacitance(model, area)*max(0.0_dp, response)
    n0 = huge(1.0_dp)
    if (x > 0.0_dp) n0 = 1.0_dp/log(1.0_dp+x)
  end function

  ! ---------------------------------------------------------------------------
  ! Trapped high-energy electron reservoir (Kok & Lacks 2009, PRE 79, 051304).
  ! See docs/models/reservoir.md. Every trapped carrier within the tunneling
  ! distance delta of the partner's surface moves to an empty low-energy state
  ! there; receivers are unlimited. Donor density is uniform over the surface.
  ! ---------------------------------------------------------------------------

  ! Tunneling distance for carriers leaving body i (Eq. 2), with the barrier
  ! raised or lowered by the contact field (Eqs. 4-5): E_b = E_b0 + q_c E delta,
  ! field = E.n_ij (j -> i). Carriers leaving j see -field. Returns
  ! huge(1.0_dp) when the field removes the barrier (no solution of Eqs. 2-5).
  pure function reservoir_tunneling_distance(model, field) result(distance)
    type(reservoir_model), intent(in) :: model
    real(dp), intent(in) :: field
    real(dp) :: distance, c, s, lo, hi, mid, eta
    real(dp), parameter :: hbar = 1.054571817e-34_dp, electron_mass = 9.1093837015e-31_dp
    integer :: k
    distance = model%tunneling_distance
    if (model%barrier_energy <= 0.0_dp) return
    eta = 1.12_dp/pi**2*(2.0_dp+pi)
    ! delta sqrt(E_b) = c, with c from Eq. 2.
    c = hbar/sqrt(8.0_dp*electron_mass) &
      *log(hbar*model%collision_time/(eta*electron_mass*model%trap_radius**2))
    distance = 0.0_dp
    if (c <= 0.0_dp) return
    s = model%carrier_charge*field
    lo = 0.0_dp
    if (s >= 0.0_dp) then
      hi = c/sqrt(model%barrier_energy)
    else
      ! delta sqrt(E_b0 + s delta) peaks at 2 E_b0/(3|s|); below c no barrier remains.
      hi = 2.0_dp*model%barrier_energy/(3.0_dp*abs(s))
      if (hi*sqrt(model%barrier_energy+s*hi) < c) then
        distance = huge(1.0_dp)
        return
      end if
    end if
    do k = 1, 200
      mid = 0.5_dp*(lo+hi)
      if (mid*sqrt(max(0.0_dp, model%barrier_energy+s*mid)) < c) then
        lo = mid
      else
        hi = mid
      end if
      if (hi-lo <= 4.0_dp*spacing(hi)) exit
    end do
    distance = 0.5_dp*(lo+hi)
  end function

  ! Surface area of sphere i within distance of the surface of j at the
  ! contact point (Kok & Lacks 2009, Eqs. 6-9): pi R_i d (2 R_j + d)/(R_i + R_j).
  ! radius_j <= 0: j is a plane (2 pi R_i d); radius_i <= 0: i is a plane
  ! (pi d (2 R_j + d)). Limited to the whole sphere.
  pure function tunneling_area(radius_i, radius_j, distance) result(area)
    real(dp), intent(in) :: radius_i, radius_j, distance
    real(dp) :: area
    area = 0.0_dp
    if (distance <= 0.0_dp .or. (radius_i <= 0.0_dp .and. radius_j <= 0.0_dp)) return
    if (radius_i <= 0.0_dp) then
      area = sphere_area(radius_j)
      if (distance < 2.0_dp*radius_j) area = min(area, pi*distance*(2.0_dp*radius_j+distance))
      return
    end if
    area = sphere_area(radius_i)
    if (distance >= 2.0_dp*radius_i) return
    if (radius_j > 0.0_dp) then
      area = min(area, pi*radius_i*distance*(2.0_dp*radius_j+distance)/(radius_i+radius_j))
    else
      area = min(area, 2.0_dp*pi*radius_i*distance)
    end if
  end function

  ! Share of the trapped carriers of a body that reach the partner.
  pure function reservoir_fraction(model, state, radius, radius_partner, distance) result(f)
    type(reservoir_model), intent(in) :: model
    type(surface_reservoir), intent(in) :: state
    real(dp), intent(in) :: radius, radius_partner, distance
    real(dp) :: f, d
    f = 0.0_dp
    if (state%area <= 0.0_dp) return
    d = huge(1.0_dp)
    if (distance < huge(1.0_dp)/max(1.0_dp, model%distance_factor)) d = model%distance_factor*distance
    f = min(1.0_dp, tunneling_area(radius, radius_partner, d)/state%area)
  end function

  ! One collision of the Kok & Lacks model. field = E.n_ij at the contact before
  ! the transfer (pair_contact_field, grounded_wall_field or a neighbour sum).
  ! radius_j <= 0 makes j a plane. With model%stochastic, the moved carriers are
  ! binomial draws (reservoir_uniform_count uniforms); otherwise the mean.
  pure subroutine reservoir_exchange(model, i, j, radius_i, radius_j, field, dq, uniforms)
    type(reservoir_model), intent(in) :: model
    type(surface_reservoir), intent(inout) :: i, j
    real(dp), intent(in) :: radius_i, radius_j, field
    real(dp), intent(out) :: dq
    real(dp), intent(in), optional :: uniforms(reservoir_uniform_count)
    real(dp) :: f_i, f_j, n_i, n_j
    f_i = reservoir_fraction(model, i, radius_i, radius_j, reservoir_tunneling_distance(model, field))
    f_j = reservoir_fraction(model, j, radius_j, radius_i, reservoir_tunneling_distance(model, -field))
    if (model%stochastic) then
      n_i = binomial_draw(aint(i%donors), f_i, uniforms(1))
      n_j = binomial_draw(aint(j%donors), f_j, uniforms(2))
    else
      n_i = i%donors*f_i
      n_j = j%donors*f_j
    end if
    i%donors = max(0.0_dp, i%donors-n_i)
    j%donors = max(0.0_dp, j%donors-n_j)
    dq = -model%carrier_charge*(n_i-n_j)
  end subroutine

  ! ---------------------------------------------------------------------------
  ! Generalized mosaic model (Grosjean & Waitukaitis 2023, PRMaterials 7,
  ! 065601). See docs/models/mosaic.md. A contact of area A holds N = A/l^2
  ! patch pairs of n = (l/l0)^2 sites; a donor patch facing an acceptor patch
  ! passes Binomial(n, alpha) carriers. Surfaces of a single contact are fresh.
  ! ---------------------------------------------------------------------------

  pure subroutine mosaic_setup(model, i, j, field, n, alpha_ij, alpha_ji, p_plus, p_minus)
    type(mosaic_model), intent(in) :: model
    type(mosaic_surface), intent(in) :: i, j
    real(dp), intent(in) :: field
    real(dp), intent(out) :: n, alpha_ij, alpha_ji, p_plus, p_minus
    n = 1.0_dp
    if (model%patch_length > model%site_length) n = anint((model%patch_length/model%site_length)**2)
    call repelled_probabilities(model%transfer_probability, model%carrier_charge, field, &
      model%repelling_field, alpha_ij, alpha_ji)
    p_plus = i%donors*j%acceptors
    p_minus = j%donors*i%acceptors
  end subroutine

  pure function mosaic_patch_side(model) result(l)
    type(mosaic_model), intent(in) :: model
    real(dp) :: l
    l = max(model%patch_length, model%site_length)
  end function

  ! Mean, standard deviation and support of dq_i for one contact of area A
  ! (Eqs. 1-5 without the alpha^2 and p_A ~ p_B approximations).
  pure function mosaic_moments(model, i, j, area, field) result(stats)
    type(mosaic_model), intent(in) :: model
    type(mosaic_surface), intent(in) :: i, j
    real(dp), intent(in) :: area, field
    type(charge_statistics) :: stats
    type(da_statistics) :: counts
    real(dp) :: n, a_ij, a_ji, p_plus, p_minus, patches, extreme
    call mosaic_setup(model, i, j, field, n, a_ij, a_ji, p_plus, p_minus)
    patches = max(0.0_dp, area)/mosaic_patch_side(model)**2
    counts = da_moments(da_surface(1.0_dp, i%donors, i%acceptors), da_surface(1.0_dp, j%donors, j%acceptors), &
      patches, n, a_ij, a_ji)
    stats%mean = -model%carrier_charge*(counts%mean_ij-counts%mean_ji)
    stats%sigma = abs(model%carrier_charge)*counts%sigma_net
    ! Support: every carrier of every patch pair moving one way.
    extreme = abs(model%carrier_charge)*patches*n
    if (p_plus*a_ij > 0.0_dp) then
      stats%lower = min(stats%lower, -sign(extreme, model%carrier_charge))
      stats%upper = max(stats%upper, -sign(extreme, model%carrier_charge))
    end if
    if (p_minus*a_ji > 0.0_dp) then
      stats%lower = min(stats%lower, sign(extreme, model%carrier_charge))
      stats%upper = max(stats%upper, sign(extreme, model%carrier_charge))
    end if
  end function

  ! Exact draw of dq_i for one contact of fresh surfaces with round(A/l^2)
  ! patch pairs. uniforms: mosaic_uniform_count values in [0,1).
  pure subroutine mosaic_exchange(model, i, j, area, field, dq, uniforms)
    type(mosaic_model), intent(in) :: model
    type(mosaic_surface), intent(in) :: i, j
    real(dp), intent(in) :: area, field, uniforms(mosaic_uniform_count)
    real(dp), intent(out) :: dq
    type(da_transfer) :: transfer
    real(dp) :: n, a_ij, a_ji, p_plus, p_minus, patches
    dq = 0.0_dp
    if (area <= 0.0_dp) return
    call mosaic_setup(model, i, j, field, n, a_ij, a_ji, p_plus, p_minus)
    patches = anint(area/mosaic_patch_side(model)**2)
    transfer = patch_draw(patches, n, p_plus, p_minus, a_ij, a_ji, uniforms)
    dq = -model%carrier_charge*(transfer%n_ij-transfer%n_ji)
  end subroutine

  ! Mean |dq| of a normal distribution of charge (folded normal, Eq. 6).
  pure function mosaic_mean_magnitude(stats) result(m)
    type(charge_statistics), intent(in) :: stats
    real(dp) :: m
    if (stats%sigma <= 0.0_dp) then
      m = abs(stats%mean)
      return
    end if
    m = stats%sigma*sqrt(2.0_dp/pi)*exp(-0.5_dp*(stats%mean/stats%sigma)**2) &
      + stats%mean*erf(stats%mean/(sqrt(2.0_dp)*stats%sigma))
  end function

  ! A thin slider (one site wide along the motion) slides a distance over a
  ! track that stays fresh (Section III): p <- p exp(-alpha_ij s_B d/l0),
  ! s <- s exp(-alpha_ji p_B d/l0) (Eqs. 10-11). slider_area is the slider's
  ! contact area; dq is the charge gained by the slider (the track gets -dq).
  ! field = E.n at the contact, n from the track to the slider.
  pure subroutine mosaic_slide(model, slider, track, slider_area, distance, field, dq)
    type(mosaic_model), intent(in) :: model
    type(mosaic_surface), intent(inout) :: slider
    type(mosaic_surface), intent(in) :: track
    real(dp), intent(in) :: slider_area, distance, field
    real(dp), intent(out) :: dq
    real(dp) :: a_ij, a_ji, x, donors, acceptors
    call repelled_probabilities(model%transfer_probability, model%carrier_charge, field, &
      model%repelling_field, a_ij, a_ji)
    x = max(0.0_dp, distance)/model%site_length
    donors = slider%donors*exp(-a_ij*track%acceptors*x)
    acceptors = slider%acceptors*exp(-a_ji*track%donors*x)
    dq = -model%carrier_charge*(slider_area/model%site_length**2) &
      *((slider%donors-donors)-(slider%acceptors-acceptors))
    slider%donors = donors
    slider%acceptors = acceptors
  end subroutine

  ! Sliding distance at which the slider's donor and acceptor fractions become
  ! equal and the mean charging direction reverses (Eq. 12, without a field):
  ! d* = l0 ln(p/s)/(alpha (s_B - p_B)). Returns -1 if there is none.
  pure function mosaic_reversal_distance(model, slider, track) result(d)
    type(mosaic_model), intent(in) :: model
    type(mosaic_surface), intent(in) :: slider, track
    real(dp) :: d, rate
    d = -1.0_dp
    rate = model%transfer_probability*(track%acceptors-track%donors)
    if (abs(rate) <= 0.0_dp .or. slider%donors <= 0.0_dp .or. slider%acceptors <= 0.0_dp) return
    d = model%site_length*log(slider%donors/slider%acceptors)/rate
    if (d <= 0.0_dp) d = -1.0_dp
  end function

  ! p_i - p_j of two-state surfaces (s = 1 - p) from a measured mean dq_i of
  ! contacts of area A (Eq. 9): mean = -q_c alpha (A/l0^2) (p_i - p_j).
  pure function mosaic_donor_difference(model, area, mean) result(delta)
    type(mosaic_model), intent(in) :: model
    real(dp), intent(in) :: area, mean
    real(dp) :: delta
    delta = -mean*model%site_length**2/(model%carrier_charge*model%transfer_probability*area)
  end function

  ! Patch length l that gives a measured standard deviation of dq_i for
  ! contacts of area A between surfaces i and j (Eq. 8, inverted from the exact
  ! variance, which is linear in l^2). Returns site_length if sigma needs no patches.
  pure function mosaic_patch_length(model, area, sigma, i, j) result(l)
    type(mosaic_model), intent(in) :: model
    real(dp), intent(in) :: area, sigma
    type(mosaic_surface), intent(in) :: i, j
    real(dp) :: l, alpha, p_plus, p_minus, sites, site_term, patch_term
    alpha = model%transfer_probability
    p_plus = i%donors*j%acceptors
    p_minus = j%donors*i%acceptors
    sites = area/model%site_length**2
    site_term = sites*alpha*(1.0_dp-alpha)*(p_plus+p_minus)
    patch_term = sites*alpha**2*(p_plus+p_minus-(p_plus-p_minus)**2)/model%site_length**2
    l = model%site_length
    if (patch_term <= 0.0_dp) return
    l = max(l, sqrt(max(0.0_dp, ((sigma/model%carrier_charge)**2-site_term)/patch_term)))
  end function

  ! ---------------------------------------------------------------------------
  ! Stochastic scaling model (Grosshans et al. 2026, PRX 16, 011023; equations
  ! of arXiv:2505.23775v3). See docs/models/ssm.md. Per contact, the wall gives
  ! the particle the deterministic Q_w and each insulating particle gives away
  ! the random Q_i, drawn from a skew normal truncated to [0, Q_i,max]. Moments
  ! scale with N_i/N_0 = (A/A0)(alpha_i/alpha0)(c/c0) (Eqs. 11, 14).
  ! ---------------------------------------------------------------------------

  ! alpha_w/alpha0 (Eq. 25a). field = E.n with n the wall normal into the
  ! particle (E.n_ij with j the wall).
  pure function ssm_wall_activity(model, field) result(ratio)
    type(ssm_model), intent(in) :: model
    real(dp), intent(in) :: field
    real(dp) :: ratio
    ratio = 1.0_dp
    if (model%saturation_field <= 0.0_dp) return
    ratio = 1.0_dp+sign(1.0_dp, model%reference%impact_min)*field/model%saturation_field
    ratio = min(1.0_dp, max(0.0_dp, ratio))
  end function

  ! alpha_i/alpha0 of a particle (Eq. 25b). field = E.n with n from the partner
  ! into this particle.
  pure function ssm_particle_activity(model, field) result(ratio)
    type(ssm_model), intent(in) :: model
    real(dp), intent(in) :: field
    real(dp) :: ratio
    ratio = 1.0_dp
    if (model%saturation_field <= 0.0_dp) return
    ratio = 1.0_dp-sign(1.0_dp, model%reference%impact_min-model%reference%impact_mean) &
      *field/model%saturation_field
    ratio = min(1.0_dp, max(0.0_dp, ratio))
  end function

  ! Largest outgoing charge, all active sites transferring (Eq. 13 / A5). It has
  ! the sign of the mean; +-huge(1.0_dp) if the moments imply no finite bound.
  pure function ssm_upper_limit(moments) result(q_max)
    type(transfer_moments), intent(in) :: moments
    real(dp) :: q_max, s, r
    q_max = moments%mean
    if (abs(moments%mean) <= 0.0_dp .or. moments%sigma <= 0.0_dp) return
    s = sign(1.0_dp, moments%mean)
    r = s*moments%skewness*abs(moments%mean)/moments%sigma
    if (r >= 1.0_dp) then
      q_max = s*huge(1.0_dp)
    else
      q_max = moments%mean*(2.0_dp-r)/(1.0_dp-r)
    end if
  end function

  ! Outgoing charge Q_i drawn by inversion from the skew normal with the given
  ! mean, standard deviation and skewness (Eq. 12), truncated to the interval
  ! between 0 and ssm_upper_limit and renormalized. |skewness| is limited to
  ! 0.99 (the skew normal reaches at most 0.9953).
  pure function ssm_sample(moments, uniform) result(q)
    type(transfer_moments), intent(in) :: moments
    real(dp), intent(in) :: uniform
    real(dp) :: q, s, m, gamma, t, mt, delta, shape, omega, xi, upper
    real(dp) :: lo, hi, f_lo, f_hi, target, z, z_new, f, d, a, b, u
    integer :: k
    q = moments%mean
    if (abs(moments%mean) <= 0.0_dp .or. moments%sigma <= 0.0_dp) return
    s = sign(1.0_dp, moments%mean)
    m = abs(moments%mean)
    upper = min(abs(ssm_upper_limit(moments)), m+40.0_dp*moments%sigma)
    gamma = min(0.99_dp, max(-0.99_dp, s*moments%skewness))
    t = sign((2.0_dp*abs(gamma)/(4.0_dp-pi))**(1.0_dp/3.0_dp), gamma)
    mt = t/sqrt(1.0_dp+t**2)
    delta = mt/sqrt(2.0_dp/pi)
    shape = delta/sqrt(1.0_dp-delta**2)
    omega = moments%sigma/sqrt(1.0_dp-mt**2)
    xi = m-omega*mt
    lo = -xi/omega
    hi = (upper-xi)/omega
    f_lo = skew_normal_cdf(lo, shape)
    f_hi = skew_normal_cdf(hi, shape)
    z = min(hi, max(lo, (m-xi)/omega))
    if (f_hi-f_lo > 1.0e-300_dp) then
      u = min(max(uniform, 0.0_dp), 1.0_dp)
      target = f_lo+u*(f_hi-f_lo)
      a = lo
      b = hi
      ! Newton iteration kept inside a shrinking bracket.
      do k = 1, 100
        f = skew_normal_cdf(z, shape)-target
        if (f > 0.0_dp) then
          b = z
        else
          a = z
        end if
        d = 2.0_dp*exp(-0.5_dp*z**2)/sqrt(2.0_dp*pi)*0.5_dp*erfc(-shape*z/sqrt(2.0_dp))
        z_new = 0.5_dp*(a+b)
        if (d > 0.0_dp) then
          if (z-f/d > a .and. z-f/d < b) z_new = z-f/d
        end if
        if (abs(z_new-z) <= 1.0e-12_dp*(1.0_dp+abs(z)) .or. b-a <= 1.0e-14_dp*(1.0_dp+abs(z))) then
          z = z_new
          exit
        end if
        z = z_new
      end do
    end if
    q = s*min(upper, max(0.0_dp, xi+omega*z))
  end function

  ! Draw Q_i of one particle and deplete its sites (Eqs. 11b-d, 14, 26).
  pure subroutine ssm_particle_draw(model, surface, area_ratio, area_fraction, activity, uniform, q)
    type(ssm_model), intent(in) :: model
    type(ssm_surface), intent(inout) :: surface
    real(dp), intent(in) :: area_ratio, area_fraction, activity, uniform
    real(dp), intent(out) :: q
    type(transfer_moments) :: moments
    real(dp) :: q_max, used
    moments = ssm_particle_moments(model%reference, max(0.0_dp, area_ratio)*activity*surface%density_ratio)
    q = ssm_sample(moments, uniform)
    q_max = ssm_upper_limit(moments)
    used = 0.0_dp
    if (abs(q_max) > 0.0_dp .and. abs(q_max) < huge(1.0_dp)) used = min(1.0_dp, max(0.0_dp, q/q_max))
    surface%density_ratio = min(1.0_dp, max(0.0_dp, &
      surface%density_ratio*(1.0_dp-max(0.0_dp, area_fraction)*activity*used)))
  end subroutine

  ! Particle-wall contact (Eq. 3a): dq = Q_w - Q_i on the particle; a grounded
  ! wall does not deplete. area_ratio = A/A0 (e.g. ssm_wall_area_ratio),
  ! area_fraction = A/(4 pi r^2) for the depletion, field = E.n from the wall
  ! into the particle (e.g. grounded_wall_field).
  pure subroutine ssm_wall_exchange(model, particle, area_ratio, area_fraction, field, uniform, dq)
    type(ssm_model), intent(in) :: model
    type(ssm_surface), intent(inout) :: particle
    real(dp), intent(in) :: area_ratio, area_fraction, field, uniform
    real(dp), intent(out) :: dq
    real(dp) :: q_i
    call ssm_particle_draw(model, particle, area_ratio, area_fraction, ssm_particle_activity(model, field), &
      uniform, q_i)
    dq = ssm_wall_transfer(model%reference, max(0.0_dp, area_ratio)*ssm_wall_activity(model, field))-q_i
  end subroutine

  ! Particle-particle contact (Eq. 3b): dq_i = Q_j - Q_i, j receives -dq.
  ! area_fraction_i = A/(4 pi r_i^2). field = E.n_ij (j -> i).
  pure subroutine ssm_pair_exchange(model, i, j, area_ratio, area_fraction_i, area_fraction_j, field, uniforms, dq)
    type(ssm_model), intent(in) :: model
    type(ssm_surface), intent(inout) :: i, j
    real(dp), intent(in) :: area_ratio, area_fraction_i, area_fraction_j, field
    real(dp), intent(in) :: uniforms(ssm_pair_uniform_count)
    real(dp), intent(out) :: dq
    real(dp) :: q_i, q_j
    call ssm_particle_draw(model, i, area_ratio, area_fraction_i, ssm_particle_activity(model, field), &
      uniforms(1), q_i)
    call ssm_particle_draw(model, j, area_ratio, area_fraction_j, ssm_particle_activity(model, -field), &
      uniforms(2), q_j)
    dq = q_j-q_i
  end subroutine

  ! Regeneration of charging sites over a time interval: the continuous form
  ! d(c/c0)/dt = (1 - c/c0)/tau_r of the second sum of Eq. 27.
  pure subroutine ssm_regenerate(model, surface, elapsed)
    type(ssm_model), intent(in) :: model
    type(ssm_surface), intent(inout) :: surface
    real(dp), intent(in) :: elapsed
    if (model%regeneration_time <= 0.0_dp .or. elapsed <= 0.0_dp) return
    surface%density_ratio = 1.0_dp-(1.0_dp-surface%density_ratio)*exp(-elapsed/model%regeneration_time)
  end subroutine

  ! A/A0 of a particle-wall contact (Eq. 16): beta_c (r/r0)^(2 beta_r) (v/v0)^(4/5).
  ! contact_factor = beta_c (1 for a normal impact), roughness = beta_r.
  pure function ssm_wall_area_ratio(radius, speed, reference_radius, reference_speed, roughness, contact_factor) &
      result(ratio)
    real(dp), intent(in) :: radius, speed, reference_radius, reference_speed, roughness, contact_factor
    real(dp) :: ratio
    ratio = contact_factor*(radius/reference_radius)**(2.0_dp*roughness) &
      *(abs(speed)/reference_speed)**0.8_dp
  end function

  ! A/A0 of a particle-particle contact against a particle-wall reference
  ! (Eq. 19, chi_p >> chi_w).
  pure function ssm_pair_area_ratio(radius_i, radius_j, speed, reference_radius, reference_speed, roughness) &
      result(ratio)
    real(dp), intent(in) :: radius_i, radius_j, speed, reference_radius, reference_speed, roughness
    real(dp) :: ratio, x
    x = (radius_i/reference_radius)**5*radius_j**5/((radius_i+radius_j)**2*(radius_i**3+radius_j**3)) &
      *(speed/reference_speed)**2
    ratio = x**(0.4_dp*roughness)
  end function

  ! Reference skewness gamma_0 from the mean, standard deviation, minimum and
  ! maximum impact charge (Eq. A4 with p = (mu0 - min)/(max - min), Section III A).
  pure function ssm_reference_skewness(mean, sigma, minimum, maximum) result(gamma)
    real(dp), intent(in) :: mean, sigma, minimum, maximum
    real(dp) :: gamma, p
    gamma = 0.0_dp
    if (maximum <= minimum .or. mean <= minimum) return
    p = (mean-minimum)/(maximum-minimum)
    if (p >= 1.0_dp) return
    gamma = sigma*(1.0_dp-2.0_dp*p)/((mean-minimum)*(1.0_dp-p))
  end function

  ! CDF of the standard skew normal with shape a: Phi(z) - 2 T(z, a).
  pure function skew_normal_cdf(z, a) result(f)
    real(dp), intent(in) :: z, a
    real(dp) :: f
    f = 0.5_dp*erfc(-z/sqrt(2.0_dp))-2.0_dp*owen_t(z, a)
    f = min(1.0_dp, max(0.0_dp, f))
  end function

  ! Owen's T function T(h, a) = (1/2pi) int_0^a exp(-h^2 (1+x^2)/2)/(1+x^2) dx.
  ! Gauss-Legendre quadrature for |a| <= 1 and the reflection
  ! T(h,a) = Q(h)/2 + Q(ah)/2 - Q(h) Q(ah) - T(ah, 1/a), Q = 1 - Phi, otherwise.
  pure function owen_t(h, a) result(t)
    real(dp), intent(in) :: h, a
    real(dp) :: t, x, y, qx, qy
    x = abs(h)
    y = abs(a)
    if (y <= 1.0_dp) then
      t = owen_t_quadrature(x, y)
    else
      qx = 0.5_dp*erfc(x/sqrt(2.0_dp))
      qy = 0.5_dp*erfc(x*y/sqrt(2.0_dp))
      t = 0.5_dp*qx+0.5_dp*qy-qx*qy-owen_t_quadrature(x*y, 1.0_dp/y)
    end if
    if (a < 0.0_dp) t = -t
  end function

  pure function owen_t_quadrature(h, a) result(t)
    real(dp), intent(in) :: h, a
    real(dp) :: t, c, w, x
    integer :: panel, k
    integer, parameter :: panels = 4
    real(dp), parameter :: node(5) = [0.1488743389816312_dp, 0.4333953941292472_dp, &
      0.6794095682990244_dp, 0.8650633666889845_dp, 0.9739065285171717_dp]
    real(dp), parameter :: weight(5) = [0.2955242247147529_dp, 0.2692667193099963_dp, &
      0.2190863625159820_dp, 0.1494513491505806_dp, 0.0666713443086881_dp]
    t = 0.0_dp
    if (a <= 0.0_dp) return
    w = 0.5_dp*a/panels
    do panel = 1, panels
      c = (real(panel, dp)-0.5_dp)*a/panels
      do k = 1, 5
        x = c-w*node(k)
        t = t+weight(k)*exp(-0.5_dp*h**2*(1.0_dp+x**2))/(1.0_dp+x**2)
        x = c+w*node(k)
        t = t+weight(k)*exp(-0.5_dp*h**2*(1.0_dp+x**2))/(1.0_dp+x**2)
      end do
    end do
    t = t*w/(2.0_dp*pi)
  end function

  ! ---------------------------------------------------------------------------
  ! Gas discharge limits. See docs/models/discharge.md. paschen_field is the
  ! breakdown field of a gap of width L (Kok & Lacks 2009, Eq. 17; the same
  ! Townsend form as Matsuyama & Yamamoto 1994, Eqs. 9-10).
  ! ---------------------------------------------------------------------------

  ! Breakdown field [V/m] of a gas gap of width distance. huge(1.0_dp) in vacuum
  ! or below the left asymptote of the Paschen curve (no breakdown possible).
  pure function paschen_field(gas, distance) result(field)
    type(discharge_gas), intent(in) :: gas
    real(dp), intent(in) :: distance
    real(dp) :: field, p, x
    real(dp), parameter :: reference_temperature = 293.0_dp
    field = huge(1.0_dp)
    if (gas%pressure <= 0.0_dp .or. distance <= 0.0_dp) return
    p = gas%pressure*reference_temperature/gas%temperature
    x = log(gas%ionization_a/log(1.0_dp/gas%secondary_emission+1.0_dp))+log(p*distance)
    if (x <= 0.0_dp) return
    field = gas%ionization_b*p/x
  end function

  ! Smallest charge of an isolated sphere at which its field E = Q/(4 pi eps0
  ! (R+L)^2) exceeds the breakdown field over some distance L from its surface
  ! (Kok & Lacks 2009, Eq. 18 and Section IV B): Q = 4 pi eps0 min_L E_br(L) (R+L)^2.
  ! huge(1.0_dp) in vacuum.
  pure function paschen_charge_limit(gas, radius) result(q)
    type(discharge_gas), intent(in) :: gas
    real(dp), intent(in) :: radius
    real(dp) :: q, p, lo, hi, a, b, fa, fb
    real(dp), parameter :: golden = 0.6180339887498949_dp, reference_temperature = 293.0_dp
    integer :: k
    q = huge(1.0_dp)
    if (gas%pressure <= 0.0_dp) return
    p = gas%pressure*reference_temperature/gas%temperature
    ! ln L just above the asymptote C + ln(p L) = 0, up to far from the sphere.
    lo = -log(gas%ionization_a/log(1.0_dp/gas%secondary_emission+1.0_dp))-log(p)+1.0e-9_dp
    hi = max(lo+1.0_dp, log(1.0e4_dp*radius))
    a = hi-golden*(hi-lo)
    b = lo+golden*(hi-lo)
    fa = gap_charge(a)
    fb = gap_charge(b)
    do k = 1, 200
      if (fa < fb) then
        hi = b; b = a; fb = fa
        a = hi-golden*(hi-lo)
        fa = gap_charge(a)
      else
        lo = a; a = b; fa = fb
        b = lo+golden*(hi-lo)
        fb = gap_charge(b)
      end if
      if (hi-lo <= 1.0e-12_dp*max(1.0_dp, abs(hi))) exit
    end do
    q = min(fa, fb)
  contains
    pure function gap_charge(log_distance) result(f)
      real(dp), intent(in) :: log_distance
      real(dp) :: f, e
      e = paschen_field(gas, exp(log_distance))
      f = huge(1.0_dp)
      if (e < huge(1.0_dp)) f = 4.0_dp*pi*eps0*e*(radius+exp(log_distance))**2
    end function
  end function

  ! Charge left on a particle of radius a separating from a conducting target
  ! after charge relaxation through the gas (Matsuyama & Yamamoto 1994, Eq. 11):
  ! Q = 4 pi eps0 a^2 E_s(d)/xi, with E_s the breakdown field of the gap d at
  ! which relaxation ends and xi = xi(eps_r, d) the image-correction factor
  ! there (their Fig. 5; host supplied). huge(1.0_dp) in vacuum.
  pure function relaxation_charge_limit(gas, radius, gap, image_factor) result(q)
    type(discharge_gas), intent(in) :: gas
    real(dp), intent(in) :: radius, gap, image_factor
    real(dp) :: q, e
    q = huge(1.0_dp)
    e = paschen_field(gas, gap)
    if (e >= huge(1.0_dp) .or. image_factor <= 0.0_dp) return
    q = 4.0_dp*pi*eps0*radius**2*e/image_factor
  end function

  ! Charge increment that brings |q| down to limit (zero if |q| <= limit).
  ! Apply it with apply_pair when the charge flows back to the partner.
  pure function discharge_to_limit(q, limit) result(dq)
    real(dp), intent(in) :: q, limit
    real(dp) :: dq
    dq = 0.0_dp
    if (abs(q) > limit) dq = sign(limit, q)-q
  end function

  ! ---------------------------------------------------------------------------
  ! Kok & Lacks (2009) analytic charge of a mixture of particle species,
  ! Eqs. 13-16, valid while the field does not change the barrier (e dV << E_b0).
  ! number_density(j) [1/m^3], relative_speed(i,j) [m/s] (symmetric),
  ! donor_density = rho_H,0 [1/m^2]. Returns the charge of one particle of each
  ! species at the given time.
  ! ---------------------------------------------------------------------------
  pure function reservoir_mixture_charge(model, radius, number_density, relative_speed, donor_density, time) &
      result(q)
    type(reservoir_model), intent(in) :: model
    real(dp), intent(in) :: radius(:), number_density(:), relative_speed(:,:), donor_density, time
    real(dp) :: q(size(radius))
    real(dp) :: delta, rate(size(radius)), tau(size(radius)), lost, gained
    integer :: i, j, n
    n = size(radius)
    delta = model%distance_factor*reservoir_tunneling_distance(model, 0.0_dp)
    do i = 1, n
      rate(i) = 0.0_dp
      do j = 1, n
        rate(i) = rate(i)+number_density(j)*relative_speed(i,j)*(radius(i)+radius(j))*(2.0_dp*radius(j)+delta)
      end do
      rate(i) = pi*delta*rate(i)/(4.0_dp*radius(i))  ! 1/tau_i (Eq. 14)
      tau(i) = huge(1.0_dp)
      if (rate(i) > 0.0_dp) tau(i) = 1.0_dp/rate(i)
    end do
    do i = 1, n
      lost = 0.0_dp
      if (rate(i) > 0.0_dp) lost = 4.0_dp*pi*radius(i)**2*donor_density*one_minus_exp(time*rate(i))
      gained = 0.0_dp
      do j = 1, n
        if (rate(j) <= 0.0_dp) cycle
        gained = gained+number_density(j)*relative_speed(i,j)*radius(j)*delta*(radius(i)+radius(j)) &
          *(2.0_dp*radius(i)+delta)*tau(j)*one_minus_exp(time*rate(j))
      end do
      gained = pi**2*donor_density*gained
      q(i) = -model%carrier_charge*(lost-gained)
    end do
  end function

  ! Cube of half side D tilted by angle gamma against a much larger body (a
  ! plane), Kok & Lacks (2009), Appendix: areas within delta of the partner on
  ! the small cube (Eq. A1 / rho) and on the large body (Eq. A2 / rho). Zero
  ! where sin(gamma) or cos(gamma) < delta/D (neglected in the paper).
  pure subroutine cube_tunneling_areas(half_side, distance, angle, area_small, area_large)
    real(dp), intent(in) :: half_side, distance, angle
    real(dp), intent(out) :: area_small, area_large
    real(dp) :: s, c
    s = abs(sin(angle))
    c = abs(cos(angle))
    area_small = 0.0_dp
    area_large = 0.0_dp
    if (distance <= 0.0_dp .or. min(s, c) < distance/half_side) return
    area_small = distance*(half_side/s+half_side/c+distance/(s*c))
    area_large = distance*(half_side/s+half_side/c+0.5_dp*pi*distance*(1.0_dp/s+1.0_dp/c))
  end subroutine

  ! One collision of a small cube (body i, half side D) with a large body j
  ! at angle gamma (Eqs. A1-A2), in the manner of reservoir_exchange.
  pure subroutine reservoir_cube_exchange(model, small, large, half_side, angle, field, dq)
    type(reservoir_model), intent(in) :: model
    type(surface_reservoir), intent(inout) :: small, large
    real(dp), intent(in) :: half_side, angle, field
    real(dp), intent(out) :: dq
    real(dp) :: a_s, a_l, b, d_s, d_l, n_s, n_l
    d_s = reservoir_tunneling_distance(model, field)
    d_l = reservoir_tunneling_distance(model, -field)
    ! Without a barrier (huge distance) every trapped carrier moves.
    a_s = huge(1.0_dp)
    a_l = huge(1.0_dp)
    if (d_s < half_side) call cube_tunneling_areas(half_side, d_s*model%distance_factor, angle, a_s, b)
    if (d_l < half_side) call cube_tunneling_areas(half_side, d_l*model%distance_factor, angle, b, a_l)
    n_s = 0.0_dp
    n_l = 0.0_dp
    if (small%area > 0.0_dp) n_s = small%donors*min(1.0_dp, a_s/small%area)
    if (large%area > 0.0_dp) n_l = large%donors*min(1.0_dp, a_l/large%area)
    small%donors = max(0.0_dp, small%donors-n_s)
    large%donors = max(0.0_dp, large%donors-n_l)
    dq = -model%carrier_charge*(n_s-n_l)
  end subroutine

  ! Charge of the large body averaged over the angle for fresh surfaces
  ! (Eq. A4, D >> delta): 2 rho delta^2 [(1 - 2/pi) ln(D/delta) + ln 2] carriers.
  pure function cube_mean_transfer(model, half_side, donor_density) result(dq)
    type(reservoir_model), intent(in) :: model
    real(dp), intent(in) :: half_side, donor_density
    real(dp) :: dq, delta
    delta = model%distance_factor*reservoir_tunneling_distance(model, 0.0_dp)
    dq = -model%carrier_charge*2.0_dp*donor_density*delta**2 &
      *((1.0_dp-2.0_dp/pi)*log(half_side/delta)+log(2.0_dp))
  end function

  ! 1 - exp(-x) without cancellation for small x.
  pure function one_minus_exp(x) result(y)
    real(dp), intent(in) :: x
    real(dp) :: y
    if (abs(x) < 1.0e-4_dp) then
      y = x*(1.0_dp-x*(0.5_dp-x*(1.0_dp/6.0_dp-x/24.0_dp)))
    else
      y = 1.0_dp-exp(-x)
    end if
  end function

  ! ---------------------------------------------------------------------------
  ! Surface-resolved sliding of the generalized mosaic model (Grosjean &
  ! Waitukaitis 2023, Section III): every site holds one carrier, patches are
  ! k x k blocks of sites with k = round(l/l0), and used sites become inert.
  ! ---------------------------------------------------------------------------

  ! Number of patches of an n_x x n_y grid: the uniforms mosaic_grid_init needs.
  pure function mosaic_grid_patches(model, n_x, n_y) result(n)
    type(mosaic_model), intent(in) :: model
    integer, intent(in) :: n_x, n_y
    integer :: n, k
    k = max(1, nint(model%patch_length/model%site_length))
    n = ((n_x+k-1)/k)*((n_y+k-1)/k)
  end function

  ! Each patch is a donor patch with probability surface%donors, an acceptor
  ! patch with probability surface%acceptors and inert otherwise.
  ! uniforms: mosaic_grid_patches(model, n_x, n_y) values, patch by patch
  ! along x first.
  pure subroutine mosaic_grid_init(grid, model, n_x, n_y, surface, uniforms)
    type(mosaic_grid), intent(out) :: grid
    type(mosaic_model), intent(in) :: model
    integer, intent(in) :: n_x, n_y
    type(mosaic_surface), intent(in) :: surface
    real(dp), intent(in) :: uniforms(:)
    integer :: k, px, py, m, n_px
    integer(int8) :: kind
    k = max(1, nint(model%patch_length/model%site_length))
    grid%n_x = n_x
    grid%n_y = n_y
    allocate(grid%kind(n_x, n_y))
    n_px = (n_x+k-1)/k
    do py = 1, (n_y+k-1)/k
      do px = 1, n_px
        m = (py-1)*n_px+px
        if (uniforms(m) < surface%donors) then
          kind = patch_donor
        else if (uniforms(m) < surface%donors+surface%acceptors) then
          kind = patch_acceptor
        else
          kind = patch_inert
        end if
        grid%kind((px-1)*k+1:min(px*k, n_x), (py-1)*k+1:min(py*k, n_y)) = kind
      end do
    end do
  end subroutine

  ! One contact at sliding offset: slider site (x, y) faces track site
  ! (x + offset, y). A donor facing an acceptor passes its carrier with
  ! probability alpha_ij (slider to track) or alpha_ji, and both sites become
  ! inert. dq is the charge gained by the slider (the track gets -dq).
  ! uniforms: slider%n_x*slider%n_y values, one per slider site (x fastest).
  ! Advance offset by one site per contact (d = offset l0).
  pure subroutine mosaic_grid_contact(model, slider, track, offset, field, uniforms, dq)
    type(mosaic_model), intent(in) :: model
    type(mosaic_grid), intent(inout) :: slider, track
    integer, intent(in) :: offset
    real(dp), intent(in) :: field, uniforms(:)
    real(dp), intent(out) :: dq
    real(dp) :: a_ij, a_ji, n_ij, n_ji
    integer :: x, y, xt
    call repelled_probabilities(model%transfer_probability, model%carrier_charge, field, &
      model%repelling_field, a_ij, a_ji)
    n_ij = 0.0_dp
    n_ji = 0.0_dp
    do y = 1, min(slider%n_y, track%n_y)
      do x = max(1, 1-offset), min(slider%n_x, track%n_x-offset)
        xt = x+offset
        if (slider%kind(x, y) == patch_donor .and. track%kind(xt, y) == patch_acceptor) then
          if (uniforms((y-1)*slider%n_x+x) < a_ij) then
            n_ij = n_ij+1.0_dp
            slider%kind(x, y) = patch_inert
            track%kind(xt, y) = patch_inert
          end if
        else if (track%kind(xt, y) == patch_donor .and. slider%kind(x, y) == patch_acceptor) then
          if (uniforms((y-1)*slider%n_x+x) < a_ji) then
            n_ji = n_ji+1.0_dp
            slider%kind(x, y) = patch_inert
            track%kind(xt, y) = patch_inert
          end if
        end if
      end do
    end do
    dq = -model%carrier_charge*(n_ij-n_ji)
  end subroutine

  ! Current donor and acceptor fractions of a grid.
  pure function mosaic_grid_fractions(grid) result(surface)
    type(mosaic_grid), intent(in) :: grid
    type(mosaic_surface) :: surface
    real(dp) :: n
    surface%donors = 0.0_dp
    surface%acceptors = 0.0_dp
    if (grid%n_x <= 0 .or. grid%n_y <= 0) return
    n = real(grid%n_x, dp)*real(grid%n_y, dp)
    surface%donors = real(count(grid%kind == patch_donor), dp)/n
    surface%acceptors = real(count(grid%kind == patch_acceptor), dp)/n
  end function

  ! ---------------------------------------------------------------------------
  ! SSM contact-area fractions for the depletion (Grosshans et al. 2026,
  ! Eq. 29, k_e = 1, chi_p >> chi_w) and the rolling/sliding factor of Eq. 16.
  ! compliance = chi_p = (1 - nu^2)/E of the particle [1/Pa].
  ! ---------------------------------------------------------------------------

  ! A_w/A_p of a particle-wall contact (Eq. 29a).
  pure function ssm_wall_area_fraction(density, speed, compliance, contact_factor) result(f)
    real(dp), intent(in) :: density, speed, compliance, contact_factor
    real(dp) :: f
    f = contact_factor*(5.0_dp/128.0_dp*pi*density*speed**2*compliance)**0.4_dp
  end function

  ! A_ij/A_p of particle i in a particle-particle contact (Eq. 29b).
  pure function ssm_pair_area_fraction(radius_i, radius_j, density, speed, compliance) result(f)
    real(dp), intent(in) :: radius_i, radius_j, density, speed, compliance
    real(dp) :: f
    f = (5.0_dp/128.0_dp*pi*density*speed**2*radius_j**5 &
      /((radius_i+radius_j)**2*(radius_i**3+radius_j**3))*compliance)**0.4_dp
  end function

  ! beta_c = 4 beta_a r (pi/A_w)^(1/2) for a particle rolling once over its
  ! circumference during a wall contact of Hertz area A_w (Section II D).
  pure function ssm_contact_factor(radius, area, rolling_factor) result(beta)
    real(dp), intent(in) :: radius, area, rolling_factor
    real(dp) :: beta
    beta = 1.0_dp
    if (area > 0.0_dp) beta = 4.0_dp*rolling_factor*radius*sqrt(pi/area)
  end function

  ! Binomial(trials, p) variate from one uniform. trials holds an integer value.
  ! Exact CDF inversion while the smaller-tail mean is below 30, otherwise a
  ! rounded normal approximation clipped to [0, trials]. Cost is bounded.
  pure function binomial_draw(trials, p, uniform) result(x)
    real(dp), intent(in) :: trials, p, uniform
    real(dp) :: x, q, u, r, sd, mean, boundary_distance
    real(dp), parameter :: cdf_tolerance = 1.0e-10_dp
    integer, parameter :: power_limit = 32
    if (trials < 1.0_dp .or. p <= 0.0_dp) then
      x = 0.0_dp
      return
    end if
    if (p >= 1.0_dp) then
      x = trials
      return
    end if
    q = min(p, 1.0_dp-p)
    u = min(max(uniform, 0.0_dp), 1.0_dp-epsilon(1.0_dp))
    mean = trials*q
    if (mean < 30.0_dp) then
      if (q < 1.0e-3_dp) then
        r = exp(trials*(-q*(1.0_dp+q*(0.5_dp+q*(1.0_dp/3.0_dp+0.25_dp*q)))))
      else if (trials <= real(power_limit, dp) .and. trials <= aint(trials)) then
        r = (1.0_dp-q)**int(trials)
        call invert_binomial(trials, q, u, r, x, boundary_distance)
        ! Check the neighboring CDF boundaries with a margin well above
        ! roundoff over 32 terms. Use the exp/log result near a boundary to
        ! keep the same draw even when the powers round differently.
        if (boundary_distance > cdf_tolerance) then
          if (p > 0.5_dp) x = trials-x
          return
        end if
        r = exp(trials*log(1.0_dp-q))
      else
        r = exp(trials*log(1.0_dp-q))
      end if
      call invert_binomial(trials, q, u, r, x)
    else
      sd = sqrt(mean*(1.0_dp-q))
      x = anint(mean+sd*inverse_normal_cdf(u))
      x = min(trials, max(0.0_dp, x))
    end if
    if (p > 0.5_dp) x = trials-x
  end function

  pure subroutine invert_binomial(trials, q, uniform, zero_mass, x, boundary_distance)
    real(dp), intent(in) :: trials, q, uniform, zero_mass
    real(dp), intent(out) :: x
    real(dp), intent(out), optional :: boundary_distance
    real(dp) :: u, r, s, a, mean, limit
    integer :: k

    u = uniform
    r = zero_mass
    x = 0.0_dp
    if (u > r) then
      s = q/(1.0_dp-q)
      a = (trials+1.0_dp)*s
      mean = trials*q
      ! Roundoff can leave the summed probabilities slightly below one; stop
      ! twelve standard deviations out instead of running into the far tail.
      limit = min(trials, anint(mean+12.0_dp*sqrt(mean)+12.0_dp))
      do k = 1, 400
        if (u <= r .or. x >= limit) exit
        u = u-r
        x = x+1.0_dp
        r = r*(a/x-s)
      end do
    end if
    if (present(boundary_distance)) boundary_distance = min(u, abs(u-r))
  end subroutine invert_binomial

  ! Standard normal quantile (Acklam's rational approximation, |rel. error| < 1.2e-9).
  pure function inverse_normal_cdf(probability) result(z)
    real(dp), intent(in) :: probability
    real(dp) :: z, p, q, r
    real(dp), parameter :: a(6) = [-3.969683028665376e+01_dp, 2.209460984245205e+02_dp, &
      -2.759285104469687e+02_dp, 1.383577518672690e+02_dp, -3.066479806614716e+01_dp, 2.506628277459239e+00_dp]
    real(dp), parameter :: b(5) = [-5.447609879822406e+01_dp, 1.615858368580409e+02_dp, &
      -1.556989798598866e+02_dp, 6.680131188771972e+01_dp, -1.328068155288572e+01_dp]
    real(dp), parameter :: c(6) = [-7.784894002430293e-03_dp, -3.223964580411365e-01_dp, &
      -2.400758277161838e+00_dp, -2.549732539343734e+00_dp, 4.374664141464968e+00_dp, 2.938163982698783e+00_dp]
    real(dp), parameter :: d(4) = [7.784695709041462e-03_dp, 3.224671290700398e-01_dp, &
      2.445134137142996e+00_dp, 3.754408661907416e+00_dp]
    real(dp), parameter :: low = 0.02425_dp
    p = min(max(probability, 1.0e-300_dp), 1.0_dp-epsilon(1.0_dp))
    if (p < low) then
      q = sqrt(-2.0_dp*log(p))
      z = (((((c(1)*q+c(2))*q+c(3))*q+c(4))*q+c(5))*q+c(6))/((((d(1)*q+d(2))*q+d(3))*q+d(4))*q+1.0_dp)
    else if (p <= 1.0_dp-low) then
      q = p-0.5_dp
      r = q*q
      z = (((((a(1)*r+a(2))*r+a(3))*r+a(4))*r+a(5))*r+a(6))*q/ &
          (((((b(1)*r+b(2))*r+b(3))*r+b(4))*r+b(5))*r+1.0_dp)
    else
      q = sqrt(-2.0_dp*log(1.0_dp-p))
      z = -(((((c(1)*q+c(2))*q+c(3))*q+c(4))*q+c(5))*q+c(6))/((((d(1)*q+d(2))*q+d(3))*q+d(4))*q+1.0_dp)
    end if
  end function
end module tribocharging
