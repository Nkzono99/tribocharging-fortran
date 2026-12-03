! Repeated contacts between one small and one large grain of the same material
! with the macroscopic donor-acceptor model. Synthetic parameters: this shows
! the sign trend and the stochastic spread, not a calibrated lunar prediction.
program donor_acceptor
  use tribocharging
  implicit none
  real(dp), parameter :: site = 1e-9_dp, patch = 70e-9_dp, alpha = 0.1_dp
  type(da_surface) :: small, large, mean_small, mean_large
  type(da_transfer) :: transfer
  real(dp) :: q_small, q_large, q_mean, dq, sites_per_patch, patches, u(da_uniform_count)
  integer(8) :: rng
  integer :: k, m
  sites_per_patch = anint((patch/site)**2)
  small = init_da_surface(sphere_area(10e-6_dp), site, 0.2_dp, 0.6_dp)
  large = init_da_surface(sphere_area(40e-6_dp), site, 0.2_dp, 0.6_dp)
  mean_small = small; mean_large = large
  ! Each contact exposes 1e-13 m^2 of fresh area.
  patches = da_patch_count(1e-13_dp, patch)
  q_small = 0.0_dp; q_large = 0.0_dp; q_mean = 0.0_dp; rng = 42_8
  print '(a)', 'contact,q_small_C,q_large_C,q_small_mean_field_C,small_donor_fraction,small_acceptor_fraction'
  do k = 1, 200000
    do m = 1, da_uniform_count
      rng = modulo(16807_8*rng, 2147483647_8)
      u(m) = real(rng,dp)/2147483647.0_dp
    end do
    transfer = da_sample(small, large, patches, sites_per_patch, alpha, alpha, u)
    call da_apply(small, large, transfer, -elementary_charge, dq)
    call apply_pair(q_small, q_large, dq)
    transfer = da_expected(mean_small, mean_large, patches, sites_per_patch, alpha, alpha)
    call da_apply(mean_small, mean_large, transfer, -elementary_charge, dq)
    q_mean = q_mean+dq
    if (mod(k,10000) == 0 .or. k == 1) print '(i0,5(",",es23.15))', k, q_small, q_large, q_mean, &
      small%donors/small%sites, small%acceptors/small%sites
  end do
end program donor_acceptor
