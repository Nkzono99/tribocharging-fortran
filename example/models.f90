! Repeated contacts of one small and one large grain with each model's
! high-level call. Synthetic parameters: the output shows how each model is
! driven and what its charge history looks like, not a calibrated prediction.
program models
  use tribocharging
  implicit none
  real(dp), parameter :: rs = 10e-6_dp, rl = 40e-6_dp, area = 1e-12_dp
  type(condenser_model) :: condenser
  type(reservoir_model) :: reservoir
  type(mosaic_model) :: mosaic
  type(ssm_model) :: ssm
  type(surface_reservoir) :: rs_small, rs_large
  type(mosaic_surface) :: ms_small, ms_large
  type(ssm_surface) :: ss_small, ss_large
  real(dp) :: q_cond(2), q_res(2), q_mos(2), q_ssm(2), dq, u(4), ratio
  integer(8) :: rng
  integer :: k, m

  ! Condenser: two materials 1 V apart in effective work function.
  condenser%contact_potential = 1.0_dp
  ! Kok & Lacks: trapped electrons, barrier 4.5 eV, field feedback on.
  reservoir%barrier_energy = 4.5_dp*elementary_charge
  rs_small = init_reservoir(sphere_area(rs), 1e16_dp)
  rs_large = init_reservoir(sphere_area(rl), 1e16_dp)
  ! Mosaic: fresh surfaces at every contact, slightly more donors on the small grain.
  mosaic%patch_length = 20e-9_dp
  ms_small = mosaic_surface(0.502_dp, 0.498_dp)
  ms_large = mosaic_surface(0.5_dp, 0.5_dp)
  ! SSM: reference impact statistics (C) of a particle on a grounded wall.
  ssm%reference = ssm_reference(-2e-15_dp, 3e-16_dp, -0.2_dp, -5e-15_dp)
  ratio = ssm_pair_area_ratio(rs, rl, 1.0_dp, rl, 1.0_dp, 1.0_dp)
  ss_small%density_ratio = 1.0_dp
  ss_large%density_ratio = 1.0_dp

  q_cond = 0.0_dp; q_res = 0.0_dp; q_mos = 0.0_dp; q_ssm = 0.0_dp; rng = 42_8
  print '(a)', 'contact,q_small_condenser_C,q_small_reservoir_C,q_small_mosaic_C,q_small_ssm_C'
  do k = 1, 2000
    do m = 1, 4
      rng = modulo(16807_8*rng, 2147483647_8)
      u(m) = real(rng, dp)/2147483647.0_dp
    end do
    call condenser_exchange(condenser, area, sphere_pair_potential(q_cond(1), rs, q_cond(2), rl), &
      sphere_pair_response(rs, rl), dq)
    call apply_pair(q_cond(1), q_cond(2), dq)
    call reservoir_exchange(reservoir, rs_small, rs_large, rs, rl, pair_contact_field(q_res(1), rs, q_res(2), rl), dq)
    call apply_pair(q_res(1), q_res(2), dq)
    call mosaic_exchange(mosaic, ms_small, ms_large, area, 0.0_dp, dq, u)
    call apply_pair(q_mos(1), q_mos(2), dq)
    call ssm_pair_exchange(ssm, ss_small, ss_large, ratio, area/sphere_area(rs), area/sphere_area(rl), &
      pair_contact_field(q_ssm(1), rs, q_ssm(2), rl), u(1:2), dq)
    call apply_pair(q_ssm(1), q_ssm(2), dq)
    if (mod(k, 100) == 0 .or. k == 1) print '(i0,4(",",es23.15))', k, q_cond(1), q_res(1), q_mos(1), q_ssm(1)
  end do
end program models
