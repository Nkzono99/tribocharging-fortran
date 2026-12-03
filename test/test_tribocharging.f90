program test_tribocharging
  use tribocharging
  implicit none
  real(dp) :: r1, r2, a, q1, q2, dq, response, v, previous, force, e_star
  real(dp) :: initial, d1, d2, dq_swap, u(4), expected_sigma
  type(surface_reservoir) :: s1, s2, t1, t2
  type(charge_statistics) :: stats, swapped
  type(ssm_reference) :: ref
  type(transfer_moments) :: moments
  integer :: k
  r1=10e-6_dp; r2=40e-6_dp; a=1e-12_dp
  response=sphere_inverse_capacitance(r1)+sphere_inverse_capacitance(r2)
  q1=0.0_dp; q2=0.0_dp
  previous=0.0_dp
  do k=1,100
    v=q1*sphere_inverse_capacitance(r1)-q2*sphere_inverse_capacitance(r2)
    dq=condenser_transfer(a,1e-3_dp,2.0_dp,v,response)
    call apply_pair(q1,q2,dq)
    call require(abs(q1+q2)<1e-28_dp,'pair conservation')
    call require(q1>=previous-1e-28_dp,'monotone saturation')
    call require(q1*response<=2.0_dp+1e-12_dp,'no overshoot')
    previous=q1
  end do
  call near(q1*response,2.0_dp,1e-10_dp,'condenser equilibrium')
  call near(condenser_transfer(a,1e-3_dp,0.0_dp,0.0_dp,response),0.0_dp,1e-30_dp,'no drive')
  call near(condenser_transfer(0.0_dp,1e-3_dp,2.0_dp,0.0_dp,response),0.0_dp,1e-30_dp,'no area')
  dq=condenser_transfer(a,1e-3_dp,2.0_dp,0.1_dp,response)
  dq_swap=condenser_transfer(a,1e-3_dp,-2.0_dp,-0.1_dp,response)
  call near(dq+dq_swap,0.0_dp,1e-30_dp,'condenser orientation')
  e_star=1e10_dp
  force=(4.0_dp/3.0_dp)*e_star*sqrt(r1*r2/(r1+r2))*(1e-8_dp)**1.5_dp
  call near(hertz_area(r1,r2,1e-8_dp),hertz_area_force(r1,r2,force,e_star),1e-25_dp,'Hertz consistency')
  call near(hertz_area(r1,r2,-1e-8_dp),0.0_dp,1e-30_dp,'no overlap')

  s1=init_reservoir(sphere_area(r1),1e15_dp)
  s2=init_reservoir(sphere_area(r2),1e15_dp)
  q1=0.0_dp; q2=0.0_dp
  initial=s1%donors+s2%donors
  call reservoir_transfer(s1,s2,a,0.5_dp,0.5_dp,dq)
  call near(dq,0.0_dp,1e-28_dp,'same initial donor density')
  do k=1,500
    t1=s1; t2=s2
    d1=s1%donors; d2=s2%donors
    call reservoir_transfer(s1,s2,a,0.5_dp,0.5_dp,dq)
    call reservoir_transfer(t2,t1,a,0.5_dp,0.5_dp,dq_swap)
    call near(dq+dq_swap,0.0_dp,1e-28_dp,'reservoir orientation')
    call require(s1%donors>=0.0_dp .and. s2%donors>=0.0_dp,'nonnegative donors')
    call require(s1%donors<=d1 .and. s2%donors<=d2,'donor depletion')
    call apply_pair(q1,q2,dq)
  end do
  call require(q1<0.0_dp .and. q2>0.0_dp,'bipolar tendency for repeated unequal-size pair')
  call near(q1+q2,0.0_dp,1e-28_dp,'reservoir charge conservation')
  call require(s1%donors+s2%donors<initial,'total donor depletion')
  s1=init_reservoir(a,1e15_dp); s2=s1
  call reservoir_transfer(s1,s2,10*a,1.0_dp,1.0_dp,dq)
  call near(s1%donors+s2%donors,0.0_dp,1e-12_dp,'complete exhaustion bounded')

  stats=mosaic_statistics(1000,0.5_dp,0.5_dp,1.0_dp)
  call near(stats%mean,0.0_dp,1e-30_dp,'same-material zero mean')
  expected_sigma=elementary_charge*sqrt(500.0_dp)
  call near(stats%sigma,expected_sigma,1e-30_dp,'categorical variance')
  call near(sample_mosaic(stats,1.0_dp),expected_sigma,1e-30_dp,'nonzero stochastic transfer')
  call near(sample_mosaic(stats,1e5_dp),stats%upper,1e-30_dp,'upper support')
  call near(sample_mosaic(stats,-1e5_dp),stats%lower,1e-30_dp,'lower support')
  stats=mosaic_statistics(100,0.8_dp,0.2_dp,0.5_dp)
  swapped=mosaic_statistics(100,0.2_dp,0.8_dp,0.5_dp)
  call near(stats%mean,-swapped%mean,1e-30_dp,'mosaic orientation mean')
  call near(stats%sigma,swapped%sigma,1e-30_dp,'mosaic orientation variance')
  stats=mosaic_statistics(10,1.0_dp,0.0_dp,1.0_dp)
  call near(stats%mean,10*elementary_charge,1e-30_dp,'deterministic all donors')
  call near(stats%sigma,0.0_dp,1e-30_dp,'deterministic variance')
  call near(stats%lower,0.0_dp,1e-30_dp,'one-sided support')
  stats=mosaic_statistics(0,0.8_dp,0.2_dp,1.0_dp)
  call near(stats%mean+stats%sigma,0.0_dp,1e-30_dp,'zero sites')
  u=[0.01_dp,0.1_dp,0.3_dp,0.9_dp] ! p+ = p- = .25; net +1
  call near(mosaic_exact(u,0.5_dp,0.5_dp,1.0_dp),elementary_charge,1e-30_dp,'exact categorical')
  call near(mosaic_exact(u,0.5_dp,0.5_dp,0.0_dp),0.0_dp,1e-30_dp,'zero probability')
  call near(normal_from_uniforms(1.0_dp,0.0_dp),0.0_dp,1e-30_dp,'Box-Muller')
  ref=ssm_reference(-2e-15_dp,3e-16_dp,-0.2_dp,-5e-15_dp)
  moments=ssm_particle_moments(ref,1.0_dp)
  call near(ssm_wall_transfer(ref,1.0_dp)-moments%mean,ref%impact_mean,1e-29_dp,'SSM reference mean')
  call near(moments%sigma,ref%impact_sigma,1e-29_dp,'SSM reference sigma')
  call near(-moments%skewness,ref%impact_skewness,1e-12_dp,'SSM reference skew')
  moments=ssm_particle_moments(ref,4.0_dp)
  call near(moments%mean,-12e-15_dp,1e-28_dp,'SSM scaled mean')
  call near(moments%sigma,6e-16_dp,1e-29_dp,'SSM scaled sigma')
  call near(moments%skewness,0.1_dp,1e-12_dp,'SSM scaled skew')
  moments=ssm_particle_moments(ref,0.0_dp)
  call near(moments%mean+moments%sigma,0.0_dp,1e-30_dp,'SSM zero sites')
  print *, 'PASS: charge conservation, saturation, Hertz geometry, reservoir depletion, size trend, mosaic statistics, SSM moments'
contains
  subroutine require(condition,message)
    logical,intent(in)::condition
    character(*),intent(in)::message
    if (.not.condition) then
      print *, 'FAIL: ',message
      error stop 1
    end if
  end subroutine
  subroutine near(x,y,tol,message)
    real(dp),intent(in)::x,y,tol
    character(*),intent(in)::message
    call require(abs(x-y)<=tol,message)
  end subroutine
end program
