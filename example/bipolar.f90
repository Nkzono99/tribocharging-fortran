program bipolar
  use tribocharging
  implicit none
  type(surface_reservoir) :: small, large
  real(dp) :: qs, ql, dq
  integer :: k
  small=init_reservoir(sphere_area(10e-6_dp),1e15_dp)
  large=init_reservoir(sphere_area(40e-6_dp),1e15_dp)
  qs=0.0_dp; ql=0.0_dp
  print '(a)', 'contact,q_small_C,q_large_C,small_donors,large_donors'
  do k=1,2000
    call reservoir_transfer(small,large,1e-12_dp,0.5_dp,0.5_dp,dq)
    call apply_pair(qs,ql,dq)
    if (mod(k,100)==0 .or. k==1) print '(i0,4(",",es23.15))',k,qs,ql,small%donors,large%donors
  end do
end program bipolar
