! Independent, SI-unit contact charge-transfer kernels.
! A positive return value increases conventional charge on body i.
module tribocharging
  use, intrinsic :: iso_fortran_env, only: real64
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

  public :: ssm_particle_moments, ssm_wall_transfer
  public :: sphere_area, hertz_area, hertz_area_force, sphere_inverse_capacitance
  public :: condenser_transfer, apply_pair, init_reservoir, reservoir_transfer
  public :: mosaic_statistics, sample_mosaic, mosaic_exact, normal_from_uniforms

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
end module tribocharging
