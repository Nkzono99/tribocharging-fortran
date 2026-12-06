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
  call test_donor_acceptor()
  call zhang_two_particles()
  call model_interface()
  call mesoscopic()
  call mesoscopic_seam()
  call binomial_boundaries()
  call condenser_model_tests()
  call reservoir_model_tests()
  call mosaic_model_tests()
  call special_functions()
  call ssm_model_tests()
  call discharge_tests()
  call reservoir_mixture_tests()
  call mosaic_grid_tests()
  call ssm_area_tests()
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
  print *, 'PASS: charge conservation, saturation, Hertz geometry, reservoir depletion, size trend, ', &
    'mosaic statistics, SSM moments, donor-acceptor (macroscopic and mesoscopic), ', &
    'condenser, Kok-Lacks reservoir and mixture, generalized mosaic, sliding and grid, ', &
    'SSM sampling, depletion and areas, Paschen discharge limits'
contains
  ! Park-Miller generator with 64-bit products (no signed overflow).
  function uniform(state) result(x)
    integer(8), intent(inout) :: state
    real(dp) :: x
    state = modulo(16807_8*state, 2147483647_8)
    x = real(state,dp)/2147483647.0_dp
  end function

  subroutine binomial_boundaries()
    integer :: n, side
    real(dp) :: p, trials, q, zero_mass, one_mass, boundary, margin

    do side = 1, 2
      p = 0.1_dp
      if (side == 2) p = 1.0_dp-p
      q = min(p, 1.0_dp-p)
      do n = 2, 32
        trials = real(n, dp)
        zero_mass = exp(trials*log(1.0_dp-q))
        one_mass = zero_mass*((trials+1.0_dp)*(q/(1.0_dp-q))-q/(1.0_dp-q))
        ! Stay inside the sampler's fallback region while allowing for rounding
        ! of exp/log and the recurrence on different compilers and libraries.
        margin = 8*spacing(zero_mass)
        call check_draw(p, trials, zero_mass-margin, 0.0_dp)
        call check_draw(p, trials, zero_mass+margin, 1.0_dp)
        boundary = zero_mass+one_mass
        margin = 8*spacing(boundary)
        call check_draw(p, trials, boundary-margin, 1.0_dp)
        call check_draw(p, trials, boundary+margin, 2.0_dp)
      end do
    end do
  end subroutine binomial_boundaries

  subroutine check_draw(p, trials, u, smaller_tail)
    real(dp), intent(in) :: p, trials, u, smaller_tail
    real(dp) :: expected, actual
    expected = merge(trials-smaller_tail, smaller_tail, p > 0.5_dp)
    actual = binomial_draw(trials, p, u)
    if (abs(actual-expected) > 0.0_dp) then
      print '(a,f5.2,a,f4.0,a,es24.16,a,f4.0,a,f4.0)', &
        'p=', p, ', trials=', trials, ', u=', u, ', draw=', actual, ', expected=', expected
    end if
    call near(actual, expected, 0.0_dp, 'draw agrees with exp/log near CDF boundary')
  end subroutine check_draw

  subroutine binomial_moments(trials, p, tolerance, label)
    real(dp), intent(in) :: trials, p, tolerance
    character(*), intent(in) :: label
    integer, parameter :: m = 200000
    real(dp) :: x, total, square
    integer :: n
    total = 0.0_dp; square = 0.0_dp
    do n = 1, m
      x = binomial_draw(trials, p, (real(n,dp)-0.5_dp)/m)
      call require(x >= 0.0_dp .and. x <= trials .and. abs(x-anint(x)) <= 0.0_dp, label//' support')
      total = total+x; square = square+x*x
    end do
    total = total/m
    call near(total, trials*p, tolerance*trials*p, label//' mean')
    call near(square/m-total**2, trials*p*(1-p), tolerance*trials*p*(1-p)+1e-3_dp, label//' variance')
  end subroutine

  subroutine field_and_breakdown()
    real(dp), parameter :: ri = 75e-6_dp, rj = 125e-6_dp, k = 4*acos(-1.0_dp)*eps0
    real(dp) :: aij, aji, field, dq, limit, upper, lower

    ! Field along j -> i: the charge on j pushes a positive test charge toward i.
    call near(pair_contact_field(0.0_dp, ri, 1e-14_dp, rj), 1e-14_dp/(k*rj**2), 1e-6_dp, 'field of j')
    call near(pair_contact_field(1e-14_dp, ri, 0.0_dp, rj), -1e-14_dp/(k*ri**2), 1e-6_dp, 'field of i')
    call near(pair_contact_field(1e-14_dp, ri, 5e-14_dp, 0.0_dp), -1e-14_dp/(k*ri**2), 1e-6_dp, 'plane partner')
    ! Eq. 12 for positive and negative carriers, and the clamp.
    call repelled_probabilities(0.2_dp, elementary_charge, 2.5e6_dp, 1e7_dp, aij, aji)
    call near(aij, 0.15_dp, 1e-15_dp, 'positive carrier against the field')
    call near(aji, 0.25_dp, 1e-15_dp, 'positive carrier along the field')
    call repelled_probabilities(0.2_dp, -elementary_charge, 2.5e6_dp, 1e7_dp, aij, aji)
    call near(aij, 0.25_dp, 1e-15_dp, 'negative carrier reverses the effect')
    call near(aji, 0.15_dp, 1e-15_dp, 'negative carrier reverses the effect')
    call repelled_probabilities(0.2_dp, elementary_charge, 5e7_dp, 1e7_dp, aij, aji)
    call near(aij, 0.0_dp, 0.0_dp, 'blocked direction')
    call near(aji, 1.0_dp, 0.0_dp, 'probability capped at one')
    call repelled_probabilities(0.2_dp, elementary_charge, 5e7_dp, 0.0_dp, aij, aji)
    call near(aij+aji, 0.4_dp, 0.0_dp, 'repelling effect disabled')

    ! Saturation charge of Section 2.1: 4 pi eps0 E_bd Ri^2 Rj^2/(Ri^2+Rj^2).
    limit = k*1e6_dp*ri**2*rj**2/(ri**2+rj**2)
    call near(breakdown_adjustment(0.5_dp*limit, ri, -0.5_dp*limit, rj, 1e6_dp, breakdown_upper, 0.3_dp), &
      0.0_dp, 0.0_dp, 'no discharge below the breakdown strength')
    upper = breakdown_adjustment(3*limit, ri, -3*limit, rj, 1e6_dp, breakdown_upper, 0.3_dp)
    call near(upper, -2*limit, 1e-9_dp*limit, 'upper limit returns to the saturation charge')
    field = pair_contact_field(3*limit+upper, ri, -3*limit-upper, rj)
    call near(field, -1e6_dp, 1e-3_dp, 'field equals the breakdown strength afterwards')
    upper = breakdown_adjustment(-3*limit, ri, 3*limit, rj, 1e6_dp, breakdown_upper, 0.3_dp)
    call near(upper, 2*limit, 1e-9_dp*limit, 'upper limit for the other polarity')
    lower = breakdown_adjustment(3*limit, ri, -limit, rj, 1e6_dp, breakdown_lower, 0.3_dp)
    call near(lower, -2*limit, 1e-12_dp*limit, 'lower limit shares the charge equally')
    upper = breakdown_adjustment(3*limit, ri, -limit, rj, 1e6_dp, breakdown_upper, 0.3_dp)
    dq = breakdown_adjustment(3*limit, ri, -limit, rj, 1e6_dp, breakdown_stochastic, 0.25_dp)
    call near(dq, upper+0.25_dp*(lower-upper), 1e-12_dp*limit, 'stochastic treatment interpolates')
    call near(breakdown_adjustment(3*limit, ri, -limit, rj, 0.0_dp, breakdown_upper, 0.3_dp), 0.0_dp, 0.0_dp, &
      'breakdown disabled')
    ! Plane partner: only the sphere's own field counts; the lower limit grounds it.
    limit = k*1e6_dp*ri**2
    call near(breakdown_adjustment(2*limit, ri, 0.0_dp, 0.0_dp, 1e6_dp, breakdown_upper, 0.3_dp), -limit, &
      1e-9_dp*limit, 'plane upper limit')
    call near(breakdown_adjustment(2*limit, ri, 0.0_dp, 0.0_dp, 1e6_dp, breakdown_lower, 0.3_dp), -2*limit, &
      0.0_dp, 'plane lower limit')
  end subroutine

  ! Two-particle macroscopic model of Section 2.2 with the parameters of Fig. 3
  ! (E_r = 5 MV/m, E_bd = 1 MV/m, l0 = 4 nm, p_d0 = 0.3, alpha = 0.2, R_i = 75 um).
  subroutine zhang_two_particles()
    real(dp), parameter :: ri = 75e-6_dp, rj = 125e-6_dp, k = 4*acos(-1.0_dp)*eps0
    type(da_surface) :: si, sj
    type(da_transfer) :: t
    real(dp) :: area, qi, qj, dq, aij, aji, limit, sites, previous
    integer :: n
    ! Eq. 1 with E = 10 GPa, nu = 0.22, rho = 3800 kg/m3, V = 1 m/s.
    area = acos(-1.0_dp)*(5*acos(-1.0_dp)*(ri*rj/(ri+rj))**5*3800*(1-0.22_dp**2)/(2*1e10_dp))**0.4_dp
    call near(sqrt(area), 6.5e-6_dp, 0.5e-6_dp, 'Table 1 contact scale L of about 6.5 um')
    si = init_da_surface(sphere_area(ri), 4e-9_dp, 0.3_dp, 0.7_dp)
    sj = init_da_surface(sphere_area(rj), 4e-9_dp, 0.3_dp, 0.7_dp)
    sites = area/4e-9_dp**2
    limit = k*1e6_dp*ri**2*rj**2/(ri**2+rj**2)
    qi = 0.0_dp; qj = 0.0_dp; previous = 0.0_dp
    do n = 1, 20000
      call repelled_probabilities(0.2_dp, elementary_charge, pair_contact_field(qi, ri, qj, rj), 5e6_dp, aij, aji)
      t = da_expected(si, sj, sites, 1.0_dp, aij, aji)
      call da_apply(si, sj, t, elementary_charge, dq)
      call apply_pair(qi, qj, dq)
      dq = breakdown_adjustment(qi, ri, qj, rj, 1e6_dp, breakdown_upper, 0.0_dp)
      call apply_pair(qi, qj, dq)
      call require(abs(qi) <= limit*(1+1e-9_dp), 'charge bounded by the breakdown limit')
      if (n == 200) previous = qi
    end do
    ! p_d0 < 0.5 with positive carriers: the small particle gains carriers.
    call require(previous > 0.0_dp, 'small particle charges positively for p_d0 = 0.3')
    call near(qi, limit, 1e-6_dp*limit, 'final charge is the breakdown saturation charge')
    call near(qi+qj, 0.0_dp, 1e-25_dp, 'two-particle conservation')
  end subroutine

  ! da_model, da_exchange and da_discharge against the low-level kernels.
  subroutine model_interface()
    real(dp), parameter :: ri = 75e-6_dp, rj = 125e-6_dp, k = 4*acos(-1.0_dp)*eps0
    type(da_model) :: m
    type(da_surface) :: a, b, c, d, wall
    type(da_transfer) :: t
    real(dp) :: dq, used, aij, aji, uu(da_uniform_count), e(3), field, q
    m%repelling_field = 1e7_dp
    m%carrier_charge = -elementary_charge
    a = init_da_surface(sphere_area(ri), m%site_length, 0.3_dp, 0.7_dp)
    b = init_da_surface(sphere_area(rj), m%site_length, 0.2_dp, 0.6_dp)
    c = a; d = b
    ! Deterministic: Eq. 11 over all of the area, no remainder.
    call da_exchange(m, a, b, 2.5e-11_dp, 3e6_dp, dq, used)
    call repelled_probabilities(0.2_dp, -elementary_charge, 3e6_dp, 1e7_dp, aij, aji)
    t = da_expected(c, d, 2.5e-11_dp/m%site_length**2, 1.0_dp, aij, aji)
    call near(used, 2.5e-11_dp, 0.0_dp, 'deterministic exchange uses all area')
    call near(dq, elementary_charge*(t%n_ij-t%n_ji), 1e-12_dp*abs(dq), 'da_exchange equals Eq. 11')
    call near(a%donors, c%donors-t%n_ij, 1e-6_dp, 'da_exchange updates the ledger')
    ! Stochastic: whole patches, remainder returned.
    m%stochastic = .true.
    uu = [0.3_dp, 0.6_dp, 0.2_dp, 0.8_dp]
    call da_exchange(m, a, b, 2.5e-12_dp, 0.0_dp, dq, used, uu)
    call near(used, aint(2.5e-12_dp/m%patch_length**2)*m%patch_length**2, 1e-24_dp, 'stochastic uses whole patches')
    call near(da_sites_per_patch(m), anint((450.0_dp/4.0_dp)**2), 0.0_dp, 'sites per patch')
    call da_exchange(m, a, b, 1e-14_dp, 0.0_dp, dq, used, uu)
    call near(used+abs(dq), 0.0_dp, 0.0_dp, 'less than a patch waits')
    call da_exchange(m, a, b, -1.0_dp, 0.0_dp, dq, used, uu)
    call near(used+abs(dq), 0.0_dp, 0.0_dp, 'no area, no exchange')
    ! Active fraction (Eq. 13): a wall particle uses a tenth of its surface.
    wall = init_da_surface(sphere_area(ri), 4e-9_dp, 0.3_dp, 0.7_dp, 0.1_dp)
    call near(wall%sites, 0.1_dp*sphere_area(ri)/16e-18_dp, 1e-6_dp*wall%sites, 'active fraction scales the sites')
    call near(wall%donors, anint(0.3_dp*wall%sites), 0.0_dp, 'active fraction donors')
    ! The local field: contact of i (origin) and j (on +x); n_ij = -x. Summing
    ! the point fields of both centres at the contact point gives the pair field.
    q = 1e-13_dp
    e = point_charge_field(q, [ri, 0.0_dp, 0.0_dp]) + point_charge_field(-2*q, [-rj, 0.0_dp, 0.0_dp])
    field = dot_product(e, [-1.0_dp, 0.0_dp, 0.0_dp])
    call near(field, pair_contact_field(q, ri, -2*q, rj), 1e-12_dp*abs(field), 'point fields sum to the pair field')
    call near(sum(abs(point_charge_field(q, [0.0_dp, 0.0_dp, 0.0_dp]))), 0.0_dp, 0.0_dp, 'no self field')
    ! Breakdown with an explicit field: a neighbour can push the contact over E_bd.
    m%breakdown_field = 1e6_dp
    m%breakdown = breakdown_upper
    call near(da_discharge(m, 0.0_dp, ri, 0.0_dp, rj, 0.5e6_dp, 0.0_dp), 0.0_dp, 0.0_dp, 'below breakdown')
    call near(da_discharge(m, 0.0_dp, ri, 0.0_dp, rj, 3e6_dp, 0.0_dp), &
      k*ri**2*rj**2/(ri**2+rj**2)*2e6_dp, 1e-9_dp*k*ri**2*2e6_dp, 'upper limit with the local field')
    call near(da_discharge(m, 0.0_dp, ri, 0.0_dp, rj, -3e6_dp, 0.0_dp), &
      -k*ri**2*rj**2/(ri**2+rj**2)*2e6_dp, 1e-9_dp*k*ri**2*2e6_dp, 'upper limit, other sign')
    ! Eq. 1 against the closed form.
    call near(hertz_impact_area(ri, rj, 3800.0_dp, 1.0_dp, 1e10_dp, 0.22_dp), &
      acos(-1.0_dp)*(5*acos(-1.0_dp)*(ri*rj/(ri+rj))**5*3800*(1-0.22_dp**2)/(2*1e10_dp))**0.4_dp, 1e-25_dp, 'Eq. 1')
    call near(hertz_impact_area(ri, 0.0_dp, 3800.0_dp, 1.0_dp, 1e10_dp, 0.22_dp), &
      hertz_impact_area(ri, 1e30_dp, 3800.0_dp, 1.0_dp, 1e10_dp, 0.22_dp), 1e-22_dp, 'Eq. 1 against a plane')
  end subroutine

  ! Mesoscopic model (Section 2.1): patch map, conservation and ledger.
  subroutine mesoscopic()
    real(dp), parameter :: ri = 20e-6_dp, rj = 40e-6_dp
    type(da_model) :: m
    type(meso_surface) :: a, b
    real(dp), allocatable :: u(:)
    real(dp) :: area, qi, qj, dq, lost_a, gained_a, n_ele, donors, total_patches
    integer(8) :: rng
    integer :: n, k
    m%patch_length = 450e-9_dp
    m%carrier_charge = elementary_charge
    m%repelling_field = 5e6_dp
    n_ele = da_sites_per_patch(m)
    rng = 31_8
    n = meso_patch_total(ri, m%patch_length)
    allocate(u(n))
    do k = 1, n
      u(k) = uniform(rng)
    end do
    call meso_init(a, m, ri, 0.3_dp, u)
    total_patches = 4*acos(-1.0_dp)*ri**2/m%patch_length**2
    call near(real(size(a%kind), dp), total_patches, 0.02_dp*total_patches, 'patches of about l^2')
    donors = count(a%kind == patch_donor)
    call near(donors/size(a%kind), 0.3_dp, 0.01_dp, 'donor patch fraction')
    call require(count(a%kind == patch_inert) == 0, 'acceptor probability defaults to 1 - p_d')
    call require(all(abs(a%remaining-n_ele) <= 0), 'patches start full')
    deallocate(u)
    n = meso_patch_total(rj, m%patch_length)
    allocate(u(n))
    do k = 1, n
      u(k) = uniform(rng)
    end do
    call meso_init(b, m, rj, 0.3_dp, u, 0.5_dp)
    call require(count(b%kind == patch_inert) > 0, 'explicit acceptor probability leaves inert patches')
    deallocate(u)
    area = 25e-12_dp
    call require(meso_uniform_count(m, area) == 4+nint(5e-6_dp/m%patch_length)**2, 'uniforms per contact')
    allocate(u(meso_uniform_count(m, area)))
    qi = 0; qj = 0
    do n = 1, 300
      do k = 1, size(u)
        u(k) = uniform(rng)
      end do
      call meso_exchange(m, a, b, area, pair_contact_field(qi, ri, qj, rj), u, dq)
      call apply_pair(qi, qj, dq)
      call require(all(a%remaining >= 0) .and. all(b%remaining >= 0), 'patch counts stay nonnegative')
    end do
    call require(abs(qi) > 0, 'mesoscopic contacts exchange charge')
    call near(qi+qj, 0.0_dp, 1e-25_dp, 'mesoscopic conservation')
    ! Carriers that left a's donor patches minus those that filled its acceptor patches.
    lost_a = sum(n_ele-a%remaining, mask=a%kind == patch_donor)
    gained_a = sum(n_ele-a%remaining, mask=a%kind == patch_acceptor)
    call near(qi, -elementary_charge*(lost_a-gained_a), 1e-25_dp, 'mesoscopic charge equals the patch ledger')
  end subroutine

  subroutine mesoscopic_seam()
    type(da_model) :: model
    type(meso_surface) :: a, b
    real(dp) :: dq

    model%site_length = 1.0_dp
    model%patch_length = 1.0_dp
    model%transfer_probability = 0.5_dp
    a%n_z = 3
    a%n_phi = 4
    b%n_z = 3
    b%n_phi = 5
    allocate(a%kind(12), b%kind(15), source=patch_inert)
    a%kind([4, 1, 8, 5]) = patch_donor
    b%kind([4, 5, 9, 10]) = patch_acceptor
    allocate(a%remaining(12), b%remaining(15), source=0.0_dp)
    where (a%kind == patch_donor) a%remaining = 1.0_dp
    where (b%kind == patch_acceptor) b%remaining = 1.0_dp
    ! The rows of a wrap from column 4 to 1; those of b visit columns 4 and 5.
    call meso_exchange(model, a, b, 4.0_dp, 0.0_dp, &
      [0.0_dp, 0.05_dp, 0.0_dp, 0.9_dp, 0.1_dp, 0.8_dp, 0.8_dp, 0.1_dp], dq)
    call near(dq, -2.0_dp*elementary_charge, 0.0_dp, 'seam contact transfers two carriers')
    call require(all(abs(a%remaining([4, 1, 8, 5])-[1.0_dp, 0.0_dp, 0.0_dp, 1.0_dp]) <= 0), &
      'seam contact keeps the donor draw order')
    call require(all(abs(b%remaining([4, 5, 9, 10])-[1.0_dp, 0.0_dp, 0.0_dp, 1.0_dp]) <= 0), &
      'seam contact keeps the acceptor draw order')
  end subroutine mesoscopic_seam

  subroutine test_donor_acceptor()
    type(da_surface) :: small, large, a, b, wall
    type(da_transfer) :: t, swapped
    type(da_statistics) :: st
    type(charge_statistics) :: mosaic
    real(dp) :: uu(da_uniform_count), dq, qs, ql, total, square, net, l0, patch, n, alpha
    real(dp) :: donors0, acceptors0
    integer(8) :: rng
    integer :: k, m

    call near(inverse_normal_cdf(0.5_dp), 0.0_dp, 1e-12_dp, 'normal median')
    call near(inverse_normal_cdf(0.975_dp), 1.959963984540054_dp, 1e-8_dp, 'normal 97.5%')
    call near(inverse_normal_cdf(0.001_dp), -3.090232306167813_dp, 1e-8_dp, 'normal tail')
    call binomial_moments(20.0_dp, 0.3_dp, 1e-3_dp, 'binomial inversion')
    call binomial_moments(20.0_dp, 0.8_dp, 1e-3_dp, 'binomial mirrored')
    call binomial_moments(1.0e12_dp, 1.0e-11_dp, 1e-3_dp, 'binomial rare events')
    call binomial_moments(1.0e6_dp, 0.4_dp, 2e-3_dp, 'binomial normal branch')
    call near(binomial_draw(0.0_dp, 0.5_dp, 0.3_dp), 0.0_dp, 0.0_dp, 'no trials')
    call near(binomial_draw(7.0_dp, 1.0_dp, 0.3_dp), 7.0_dp, 0.0_dp, 'certain success')
    call near(binomial_draw(7.0_dp, 0.0_dp, 0.3_dp), 0.0_dp, 0.0_dp, 'certain failure')

    call near(da_patch_count(10.5e-14_dp, 1e-7_dp), 10.0_dp, 0.0_dp, 'whole patches only')
    call near(da_patch_count(-1.0_dp, 1e-7_dp), 0.0_dp, 0.0_dp, 'no negative area')
    call field_and_breakdown()

    l0 = 1e-9_dp; patch = 10e-9_dp; n = 100.0_dp; alpha = 0.1_dp
    ! n = 1 with acceptor = 1 - donor reduces to the stateless mosaic kernel.
    a = da_surface(1e8_dp, 3e7_dp, 7e7_dp)
    b = da_surface(4e8_dp, 2e8_dp, 2e8_dp)
    st = da_moments(a, b, 1000.0_dp, 1.0_dp, alpha, alpha)
    mosaic = mosaic_statistics(1000, 0.3_dp, 0.5_dp, alpha)
    call near(elementary_charge*(st%mean_ij-st%mean_ji), mosaic%mean, 1e-12_dp*abs(mosaic%mean), 'mosaic mean limit')
    call near(elementary_charge*st%sigma_net, mosaic%sigma, 1e-12_dp*mosaic%sigma, 'mosaic sigma limit')

    ! Sample moments against the analytic ones, patches of 100 sites.
    st = da_moments(a, b, 400.0_dp, n, alpha, 0.5_dp*alpha)
    rng = 12345_8; total = 0.0_dp; square = 0.0_dp; m = 40000
    do k = 1, m
      uu = [uniform(rng), uniform(rng), uniform(rng), uniform(rng)]
      t = da_sample(a, b, 400.0_dp, n, alpha, 0.5_dp*alpha, uu)
      call require(abs(t%n_ij-anint(t%n_ij))+abs(t%n_ji-anint(t%n_ji)) <= 0.0_dp, 'integer carriers')
      net = t%n_ij-t%n_ji
      total = total+net; square = square+net*net
    end do
    total = total/m
    call near(total, st%mean_ij-st%mean_ji, 4*st%sigma_net/sqrt(real(m,dp)), 'sampled mean')
    call near(sqrt(square/m-total**2), st%sigma_net, 0.03_dp*st%sigma_net, 'sampled sigma')

    ! Conservation, orientation symmetry and bounded depletion.
    small = init_da_surface(sphere_area(10e-6_dp), l0, 0.2_dp, 0.6_dp)
    large = init_da_surface(sphere_area(40e-6_dp), l0, 0.2_dp, 0.6_dp)
    t = da_expected(small, large, 50.0_dp, n, alpha, alpha)
    swapped = da_expected(large, small, 50.0_dp, n, alpha, alpha)
    call near(t%n_ij, swapped%n_ji, 1e-9_dp, 'orientation swap')
    ! Fractions differ only by the rounding of the site counts to integers.
    call near(t%n_ij, t%n_ji, 1e-6_dp*t%n_ij, 'same state has no mean drift')
    qs = 0.0_dp; ql = 0.0_dp; rng = 777_8
    donors0 = small%donors+large%donors; acceptors0 = small%acceptors+large%acceptors
    do k = 1, 2000
      uu = [uniform(rng), uniform(rng), uniform(rng), uniform(rng)]
      t = da_sample(small, large, 50.0_dp, n, alpha, alpha, uu)
      call da_apply(small, large, t, -elementary_charge, dq)
      call apply_pair(qs, ql, dq)
      call require(min(small%donors, small%acceptors, large%donors, large%acceptors) >= 0.0_dp, 'nonnegative sites')
    end do
    call near(qs+ql, 0.0_dp, 1e-25_dp, 'donor-acceptor charge conservation')
    call near(donors0-small%donors-large%donors, acceptors0-small%acceptors-large%acceptors, 0.0_dp, 'one acceptor per donor')
    a = init_da_surface(sphere_area(10e-6_dp), l0, 0.2_dp, 0.6_dp)
    call near(qs, elementary_charge*((a%donors-small%donors)-(a%acceptors-small%acceptors)), 1e-25_dp, &
      'charge equals site ledger')

    ! Mean-field size trend. Electron carriers, acceptors more abundant than
    ! donors: the small grain loses its donors faster and charges negatively.
    small = init_da_surface(sphere_area(10e-6_dp), l0, 0.2_dp, 0.6_dp)
    large = init_da_surface(sphere_area(40e-6_dp), l0, 0.2_dp, 0.6_dp)
    qs = 0.0_dp; ql = 0.0_dp
    do k = 1, 20000
      t = da_expected(small, large, 1.0e4_dp, n, alpha, alpha)
      call da_apply(small, large, t, -elementary_charge, dq)
      call apply_pair(qs, ql, dq)
    end do
    call require(qs < 0.0_dp .and. ql > 0.0_dp, 'small grain negative when acceptors outnumber donors')
    ! Equal donor and acceptor fractions deplete symmetrically: no mean drift.
    small = init_da_surface(sphere_area(10e-6_dp), l0, 0.4_dp, 0.4_dp)
    large = init_da_surface(sphere_area(40e-6_dp), l0, 0.4_dp, 0.4_dp)
    qs = 0.0_dp; ql = 0.0_dp
    do k = 1, 20000
      t = da_expected(small, large, 1.0e4_dp, n, alpha, alpha)
      call da_apply(small, large, t, -elementary_charge, dq)
      call apply_pair(qs, ql, dq)
    end do
    call near(qs, 0.0_dp, 1e-22_dp, 'symmetric fractions give no size polarity')

    ! Exhaustion is bounded by the scarcer side.
    a = da_surface(100.0_dp, 100.0_dp, 0.0_dp)
    wall = da_surface(1.0e30_dp, 0.0_dp, 1.0e30_dp)
    t = da_expected(a, wall, 1.0e6_dp, n, 1.0_dp, 1.0_dp)
    call near(t%n_ij, 100.0_dp, 0.0_dp, 'cannot donate more than remains')
    call da_apply(a, wall, t, -elementary_charge, dq)
    call near(dq, 100*elementary_charge, 1e-30_dp, 'losing electrons charges positively')
    call near(a%donors, 0.0_dp, 0.0_dp, 'donors exhausted')
  end subroutine

  ! Condenser model: exchange, closed form of repeated contacts, saturation.
  subroutine condenser_model_tests()
    real(dp), parameter :: ri = 10e-6_dp, rj = 40e-6_dp, area = 1e-12_dp
    type(condenser_model) :: m
    real(dp) :: g, qi, qj, dq, n0, qs, q
    integer :: n
    m%gap = 4e-10_dp; m%efficiency = 0.5_dp; m%contact_potential = 2.0_dp
    call near(condenser_capacitance(m, area), 0.5_dp*eps0*area/4e-10_dp, 1e-30_dp, 'contact capacitance')
    g = sphere_pair_response(ri, rj)
    call near(g, sphere_inverse_capacitance(ri)+sphere_inverse_capacitance(rj), 1e-6_dp*g, 'pair response')
    qi = 0.0_dp; qj = 0.0_dp
    do n = 1, 50
      call condenser_exchange(m, area, sphere_pair_potential(qi, ri, qj, rj), g, dq)
      call apply_pair(qi, qj, dq)
    end do
    q = condenser_repeated(m, area, g, 0.0_dp, 50.0_dp)
    call near(qi, q, 1e-9_dp*abs(q), 'repeated contacts follow the closed form')
    qs = condenser_saturation(m, g)
    call near(qs*g, 2.0_dp, 1e-12_dp, 'saturation where V_el = V_c')
    n0 = condenser_relaxation_number(m, area, g)
    q = condenser_repeated(m, area, g, 0.0_dp, n0)
    call near((q-qs)/(0.0_dp-qs), exp(-1.0_dp), 1e-12_dp, 'relaxation number is one e-fold')
    q = condenser_repeated(m, area, g, 3*qs, 1e6_dp)
    call near(q, qs, 1e-9_dp*abs(qs), 'overcharged particle relaxes to saturation')
    ! Grounded wall: V_j = 0, response 1/C_i.
    call near(sphere_pair_potential(1e-15_dp, ri, 5e-15_dp, 0.0_dp), 1e-15_dp*sphere_inverse_capacitance(ri), &
      1e-9_dp, 'wall potential')
    call near(sphere_pair_response(ri, 0.0_dp), sphere_inverse_capacitance(ri), 1.0_dp, 'wall response')
    call condenser_exchange(m, -1.0_dp, 0.0_dp, g, dq)
    call near(dq, 0.0_dp, 0.0_dp, 'condenser no area')
    call near(condenser_discharge(m, 1e-12_dp, ri, 0.0_dp, rj, 1e9_dp, 0.0_dp), 0.0_dp, 0.0_dp, &
      'condenser discharge disabled by default')
    m%breakdown_field = 1e6_dp
    call near(condenser_discharge(m, 0.0_dp, ri, 0.0_dp, rj, 3e6_dp, 0.0_dp), &
      breakdown_adjustment(0.0_dp, ri, 0.0_dp, rj, 1e6_dp, breakdown_upper, 0.0_dp, 3e6_dp), 1e-30_dp, &
      'condenser discharge equals breakdown_adjustment')
  end subroutine

  ! Kok & Lacks (2009): geometric transfer (Eq. 10), tunneling distance (Eqs. 2, 4, 5).
  subroutine reservoir_model_tests()
    real(dp), parameter :: ri = 10e-6_dp, rj = 40e-6_dp, rho = 1e16_dp, pi_ = acos(-1.0_dp)
    real(dp), parameter :: hbar = 1.054571817e-34_dp, me = 9.1093837015e-31_dp
    type(reservoir_model) :: m, mb
    type(surface_reservoir) :: a, b, c, d
    real(dp) :: dq, dq_swap, delta, d0, c0, eta, expected, total, u(reservoir_uniform_count)
    integer(8) :: rng
    integer :: n
    m%tunneling_distance = 1e-9_dp
    delta = m%tunneling_distance
    a = init_reservoir(sphere_area(ri), rho); b = init_reservoir(sphere_area(rj), rho)
    c = b; d = a
    call reservoir_exchange(m, a, b, ri, rj, 0.0_dp, dq)
    expected = pi_*elementary_charge*rho*delta**2*(ri-rj)/(ri+rj)
    call near(dq, expected, 1e-9_dp*abs(expected), 'Kok-Lacks Eq. 10')
    call require(dq < 0.0_dp, 'smaller particle charges negatively in one collision')
    call near(sphere_area(ri)*rho-a%donors, pi_*rho*ri*delta*(2*rj+delta)/(ri+rj), 1e-6_dp, 'Kok-Lacks Eq. 9')
    call reservoir_exchange(m, c, d, rj, ri, 0.0_dp, dq_swap)
    call near(dq+dq_swap, 0.0_dp, 1e-30_dp, 'reservoir_exchange orientation')
    call near(tunneling_area(ri, 0.0_dp, delta), 2*pi_*ri*delta, 1e-30_dp, 'plane partner area')
    call near(tunneling_area(0.0_dp, ri, delta), pi_*delta*(2*ri+delta), 1e-30_dp, 'plane own area')
    call near(tunneling_area(ri, rj, 1.0_dp), sphere_area(ri), 0.0_dp, 'area limited to the sphere')
    ! Tunneling distance without field (Eq. 2): about 0.8 nm for 4.5 eV.
    mb%barrier_energy = 4.5_dp*elementary_charge
    eta = 1.12_dp/pi_**2*(2+pi_)
    c0 = hbar/sqrt(8*me)*log(hbar*1e-9_dp/(eta*me*1e-20_dp))
    d0 = reservoir_tunneling_distance(mb, 0.0_dp)
    call near(d0, c0/sqrt(mb%barrier_energy), 1e-12_dp*d0, 'Eq. 2 without field')
    call require(d0 > 0.5e-9_dp .and. d0 < 1.0e-9_dp, 'Eq. 2 of the order of a nanometre')
    ! A positive E.n_ij means i is negative: electrons leave i more easily.
    delta = reservoir_tunneling_distance(mb, 1e9_dp)
    call require(delta > d0 .and. reservoir_tunneling_distance(mb, -1e9_dp) < d0, 'field lowers the barrier')
    call near(delta*sqrt(mb%barrier_energy-elementary_charge*1e9_dp*delta), c0, 1e-9_dp*c0, 'Eqs. 2, 4, 5 solved')
    call near(reservoir_tunneling_distance(mb, 1e13_dp), huge(1.0_dp), 0.0_dp, 'barrier removed by the field')
    a = init_reservoir(sphere_area(ri), rho); b = init_reservoir(sphere_area(rj), rho)
    call reservoir_exchange(mb, a, b, ri, rj, 1e13_dp, dq)
    call near(a%donors, 0.0_dp, 0.0_dp, 'all carriers leave without a barrier')
    ! Semi-empirical C_E scales the distance used for the area only.
    mb%distance_factor = 2.0_dp
    a = init_reservoir(sphere_area(ri), rho); b = a
    call reservoir_exchange(mb, a, b, ri, ri, 0.0_dp, dq)
    call near(sphere_area(ri)*rho-a%donors, rho*tunneling_area(ri, ri, 2*d0), 1e-6_dp, 'C_E scales delta')
    ! Stochastic draws: integer carriers with the deterministic mean.
    m%stochastic = .true.
    rng = 7_8; total = 0.0_dp
    do n = 1, 4000
      a = init_reservoir(sphere_area(ri), 1e14_dp); b = init_reservoir(sphere_area(rj), 1e14_dp)
      a%donors = anint(a%donors); b%donors = anint(b%donors)
      u = [uniform(rng), uniform(rng)]
      call reservoir_exchange(m, a, b, ri, rj, 0.0_dp, dq, u)
      call require(abs(dq/elementary_charge-anint(dq/elementary_charge)) < 1e-6_dp, 'integer carriers')
      total = total+dq
    end do
    expected = pi_*elementary_charge*1e14_dp*1e-18_dp*(ri-rj)/(ri+rj)
    call near(total/4000, expected, 0.05_dp*abs(expected)+0.2_dp*elementary_charge, 'stochastic reservoir mean')
  end subroutine

  ! Grosjean & Waitukaitis (2023): patch moments, exact draw, sliding, inversion.
  subroutine mosaic_model_tests()
    real(dp), parameter :: l0 = 1e-9_dp
    type(mosaic_model) :: m
    type(mosaic_surface) :: i, j, slider, track
    type(charge_statistics) :: stats, ref
    real(dp) :: area, dq, total, square, u(mosaic_uniform_count), d, x, p_new, s_new, step
    integer(8) :: rng
    integer :: n
    m%site_length = l0; m%patch_length = l0; m%transfer_probability = 0.3_dp
    i = mosaic_surface(0.6_dp, 0.4_dp); j = mosaic_surface(0.3_dp, 0.7_dp)
    stats = mosaic_moments(m, i, j, 1000*l0**2, 0.0_dp)
    ref = mosaic_statistics(1000, 0.6_dp, 0.3_dp, 0.3_dp)
    call near(stats%mean, ref%mean, 1e-9_dp*abs(ref%mean), 'mosaic_moments reduces to mosaic_statistics')
    call near(stats%sigma, ref%sigma, 1e-9_dp*ref%sigma, 'mosaic_moments sigma for l = l0')
    call near(stats%upper-stats%lower, ref%upper-ref%lower, 1e-9_dp*ref%upper, 'mosaic_moments support')
    ! Patches of n = 25 sites: draws reproduce the moments.
    m%patch_length = 5*l0
    area = 400*(5*l0)**2
    stats = mosaic_moments(m, i, j, area, 0.0_dp)
    rng = 11_8; total = 0.0_dp; square = 0.0_dp
    do n = 1, 40000
      u = [uniform(rng), uniform(rng), uniform(rng), uniform(rng)]
      call mosaic_exchange(m, i, j, area, 0.0_dp, dq, u)
      call require(dq >= stats%lower .and. dq <= stats%upper, 'mosaic draw support')
      total = total+dq; square = square+dq**2
    end do
    total = total/40000
    call near(total, stats%mean, 0.02_dp*abs(stats%mean), 'mosaic draw mean')
    call near(sqrt(square/40000-total**2), stats%sigma, 0.03_dp*stats%sigma, 'mosaic draw sigma')
    ! Inversion of Eqs. 8-9 on two-state surfaces.
    call near(mosaic_donor_difference(m, area, stats%mean), i%donors-j%donors, 1e-9_dp, 'Eq. 9 inverted')
    call near(mosaic_patch_length(m, area, stats%sigma, i, j), 5*l0, 1e-6_dp*l0, 'Eq. 8 inverted')
    ! Folded normal (Eq. 6).
    call near(mosaic_mean_magnitude(charge_statistics(0.0_dp, 2.0_dp, -9.0_dp, 9.0_dp)), 2*sqrt(2/acos(-1.0_dp)), &
      1e-12_dp, 'Eq. 6 same material')
    call near(mosaic_mean_magnitude(charge_statistics(-50.0_dp, 1.0_dp, -99.0_dp, 9.0_dp)), 50.0_dp, 1e-9_dp, &
      'Eq. 6 different material')
    ! Same material and two-state surfaces: zero mean.
    stats = mosaic_moments(m, i, i, area, 0.0_dp)
    call near(stats%mean, 0.0_dp, 1e-30_dp, 'same material zero mean')
    ! Sliding (Eqs. 10-12): steps compose, mean charge follows the fractions.
    m%patch_length = l0
    slider = mosaic_surface(0.45_dp, 0.55_dp); track = mosaic_surface(0.25_dp, 0.75_dp)
    d = 20*l0; step = d/10; total = 0.0_dp
    do n = 1, 10
      call mosaic_slide(m, slider, track, 50*l0**2, step, 0.0_dp, dq)
      total = total+dq
    end do
    x = d/l0
    p_new = 0.45_dp*exp(-0.3_dp*0.75_dp*x); s_new = 0.55_dp*exp(-0.3_dp*0.25_dp*x)
    call near(slider%donors, p_new, 1e-12_dp, 'Eq. 10')
    call near(slider%acceptors, s_new, 1e-12_dp, 'Eq. 11')
    call near(total, elementary_charge*50*((0.45_dp-p_new)-(0.55_dp-s_new)), 1e-9_dp*elementary_charge, &
      'sliding charge')
    slider = mosaic_surface(0.6_dp, 0.4_dp); track = mosaic_surface(0.3_dp, 0.7_dp)
    d = mosaic_reversal_distance(m, slider, track)
    call near(d, l0*log(1.5_dp)/(0.3_dp*0.4_dp), 1e-12_dp*d, 'Eq. 12')
    call mosaic_slide(m, slider, track, l0**2, d, 0.0_dp, dq)
    call near(slider%donors, slider%acceptors, 1e-12_dp, 'fractions meet at the reversal distance')
    call near(mosaic_reversal_distance(m, mosaic_surface(0.4_dp, 0.6_dp), track), -1.0_dp, 0.0_dp, 'no reversal')
  end subroutine

  ! Owen's T and the skew normal CDF.
  subroutine special_functions()
    real(dp), parameter :: pi_ = acos(-1.0_dp)
    real(dp) :: h, phi
    integer :: n
    call near(owen_t(0.0_dp, 0.5_dp), atan(0.5_dp)/(2*pi_), 1e-14_dp, 'T(0, a), a < 1')
    call near(owen_t(0.0_dp, 3.0_dp), atan(3.0_dp)/(2*pi_), 1e-14_dp, 'T(0, a), a > 1')
    do n = 0, 8
      h = 0.6_dp*n
      phi = 0.5_dp*erfc(-h/sqrt(2.0_dp))
      call near(owen_t(h, 1.0_dp), 0.5_dp*phi*(1-phi), 1e-13_dp, 'T(h, 1)')
      call near(owen_t(-h, -2.0_dp), -owen_t(h, 2.0_dp), 0.0_dp, 'T symmetry')
      call near(skew_normal_cdf(h, 0.0_dp), phi, 1e-15_dp, 'skew normal without skew')
      call near(skew_normal_cdf(h, 2.5_dp)+skew_normal_cdf(-h, -2.5_dp), 1.0_dp, 1e-13_dp, 'skew normal reflection')
    end do
    ! Half-normal limit: a -> large gives F(z) = 2 Phi(z) - 1 for z > 0.
    call near(skew_normal_cdf(1.0_dp, 1e4_dp), erf(1.0_dp/sqrt(2.0_dp)), 1e-6_dp, 'half-normal limit')
  end subroutine

  ! Grosshans et al. (2026): upper limit, sampler, activity, depletion.
  subroutine ssm_model_tests()
    real(dp), parameter :: eps = -elementary_charge
    type(ssm_model) :: m
    type(ssm_surface) :: p, q, p2, q2
    type(transfer_moments) :: mo
    real(dp) :: x, total, square, cube, sd, dq, dq_swap, previous, mean_w
    integer :: n
    integer, parameter :: k = 20000
    ! Binomial(N = 50, p = 0.3) carriers of charge eps: Eq. 13 recovers eps N.
    mo = transfer_moments(eps*50*0.3_dp, abs(eps)*sqrt(50*0.3_dp*0.7_dp), sign(1.0_dp, eps)*0.4_dp/sqrt(50*0.21_dp))
    call near(ssm_upper_limit(mo), eps*50, 1e-9_dp*abs(eps)*50, 'Eq. 13 on a binomial')
    previous = 0.0_dp
    do n = 1, 200
      x = ssm_sample(mo, (n-0.5_dp)/200)
      call require(x <= 0.0_dp .and. x >= eps*50*(1+1e-12_dp), 'sample within [Q_max, 0]')
      call require(x <= previous+1e-30_dp, 'inversion is monotone')
      previous = x
    end do
    ! Moments of the sampler far from the truncation.
    ! Skewness for which Eq. 13 gives no upper bound; the lower bound is 7.5 sigma away.
    mo = transfer_moments(-3e-15_dp, 4e-16_dp, -0.3_dp)
    total = 0.0_dp; square = 0.0_dp; cube = 0.0_dp
    do n = 1, k
      x = ssm_sample(mo, (n-0.5_dp)/k)
      total = total+x
    end do
    total = total/k
    do n = 1, k
      x = ssm_sample(mo, (n-0.5_dp)/k)-total
      square = square+x**2; cube = cube+x**3
    end do
    sd = sqrt(square/k)
    call near(total, mo%mean, 2e-3_dp*abs(mo%mean), 'skew normal mean')
    call near(sd, mo%sigma, 1e-2_dp*mo%sigma, 'skew normal sigma')
    call near(cube/k/sd**3, mo%skewness, 0.03_dp, 'skew normal skewness')
    call near(ssm_sample(transfer_moments(0.0_dp, 1e-16_dp, 0.0_dp), 0.3_dp), 0.0_dp, 0.0_dp, 'no sites, no transfer')
    ! Activity (Eq. 25): the reference has electrons from the wall (min < 0).
    m%reference = ssm_reference(-2e-15_dp, 3e-16_dp, -0.2_dp, -5e-15_dp)
    m%saturation_field = 1e6_dp
    call near(ssm_wall_activity(m, 5e5_dp), 0.5_dp, 1e-15_dp, 'Eq. 25a')
    call near(ssm_wall_activity(m, -5e5_dp), 1.0_dp, 0.0_dp, 'Eq. 25a clamp')
    call near(ssm_particle_activity(m, -5e5_dp), 0.5_dp, 1e-15_dp, 'Eq. 25b')
    call require(grounded_wall_field(-1e-15_dp, 1e-5_dp) > 0.0_dp, 'negative particle: field into the particle')
    call near(grounded_wall_field(1e-15_dp, 1e-5_dp), -1e-15_dp/(2*acos(-1.0_dp)*eps0*1e-10_dp), 1.0_dp, &
      'image-charge field')
    m%saturation_field = 0.0_dp
    ! Wall contacts of fresh particles: mean impact charge recovers mu0.
    total = 0.0_dp
    do n = 1, k
      p%density_ratio = 1.0_dp
      call ssm_wall_exchange(m, p, 1.0_dp, 0.0_dp, 0.0_dp, (n-0.5_dp)/k, dq)
      total = total+dq
    end do
    call near(p%density_ratio, 1.0_dp, 0.0_dp, 'no depletion without contact area')
    mean_w = total/k
    call near(mean_w, m%reference%impact_mean, 0.01_dp*abs(m%reference%impact_mean), 'reference mean impact charge')
    ! Depletion (Eq. 26) and regeneration (Eq. 27).
    p%density_ratio = 1.0_dp
    call ssm_wall_exchange(m, p, 1.0_dp, 0.1_dp, 0.0_dp, 0.5_dp, dq)
    call require(p%density_ratio < 1.0_dp .and. p%density_ratio >= 0.9_dp, 'Eq. 26 depletion')
    previous = p%density_ratio
    do n = 1, 200
      call ssm_wall_exchange(m, p, 1.0_dp, 0.1_dp, 0.0_dp, 0.5_dp, dq)
      call require(p%density_ratio <= previous, 'sites never recover without regeneration')
      previous = p%density_ratio
    end do
    call near(dq, ssm_wall_transfer(m%reference, 1.0_dp), 0.05_dp*abs(m%reference%impact_min), &
      'depleted particle receives the wall charge only')
    m%regeneration_time = 1.0_dp
    p%density_ratio = 0.5_dp
    call ssm_regenerate(m, p, log(2.0_dp))
    call near(p%density_ratio, 0.75_dp, 1e-15_dp, 'regeneration')
    ! Particle pairs: orientation and same-material symmetry.
    p%density_ratio = 1.0_dp; q%density_ratio = 0.4_dp; p2 = p; q2 = q
    call ssm_pair_exchange(m, p, q, 1.0_dp, 0.01_dp, 0.02_dp, 0.0_dp, [0.3_dp, 0.8_dp], dq)
    call ssm_pair_exchange(m, q2, p2, 1.0_dp, 0.02_dp, 0.01_dp, 0.0_dp, [0.8_dp, 0.3_dp], dq_swap)
    call near(dq+dq_swap, 0.0_dp, 1e-30_dp, 'SSM pair orientation')
    call near(p%density_ratio, p2%density_ratio, 0.0_dp, 'SSM pair depletion orientation')
    ! Fewer sites on q: q gives less, so p gains less than it loses (electrons, eps < 0).
    total = 0.0_dp
    do n = 1, k
      p%density_ratio = 1.0_dp; q%density_ratio = 0.4_dp
      call ssm_pair_exchange(m, p, q, 1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, [(n-0.5_dp)/k, 1-(n-0.5_dp)/k], dq)
      total = total+dq
    end do
    call near(total/k, (m%reference%impact_min-m%reference%impact_mean)*(0.4_dp-1.0_dp), &
      0.02_dp*abs(m%reference%impact_min-m%reference%impact_mean), 'SSM pair mean from site ratio')
    ! Area ratios (Eqs. 16, 19) and the reference skewness (Eq. A4).
    call near(ssm_wall_area_ratio(1e-4_dp, 3.0_dp, 1e-4_dp, 3.0_dp, 2.4_dp, 1.7_dp), 1.7_dp, 1e-15_dp, 'Eq. 16')
    call near(ssm_wall_area_ratio(2e-4_dp, 6.0_dp, 1e-4_dp, 3.0_dp, 1.0_dp, 1.0_dp), 4*2**0.8_dp, 1e-12_dp, &
      'Eq. 16 scaling')
    call near(ssm_pair_area_ratio(1e-4_dp, 1e-4_dp, 3.0_dp, 1e-4_dp, 3.0_dp, 1.0_dp), 0.125_dp**0.4_dp, 1e-14_dp, &
      'Eq. 19')
    call near(ssm_reference_skewness(0.0_dp, 1.0_dp, -1.0_dp, 1.0_dp), 0.0_dp, 0.0_dp, 'Eq. A4 symmetric')
    call near(ssm_reference_skewness(-2.0_dp, 1.0_dp, -5.0_dp, 5.0_dp), 1.0_dp*(1-0.6_dp)/(3.0_dp*0.7_dp), &
      1e-15_dp, 'Eq. A4')
  end subroutine

  ! Paschen breakdown field and the discharge limits.
  subroutine discharge_tests()
    real(dp), parameter :: pi_ = acos(-1.0_dp)
    type(discharge_gas) :: g, vacuum
    real(dp) :: p, k, pd_min, v_min, q, best, l, e
    integer :: n
    p = g%pressure*293.0_dp/g%temperature
    k = log(1.0_dp/g%secondary_emission+1.0_dp)
    ! Townsend form: minimum breakdown voltage (B/A) e ln(1+1/gamma) at pd = e ln(1+1/gamma)/A.
    pd_min = exp(1.0_dp)*k/g%ionization_a
    v_min = g%ionization_b/g%ionization_a*exp(1.0_dp)*k
    call near(paschen_field(g, pd_min/p)*pd_min/p, v_min, 1e-9_dp*v_min, 'Paschen minimum voltage')
    call require(paschen_field(g, 0.9_dp*pd_min/p)*0.9_dp*pd_min/p > v_min .and. &
      paschen_field(g, 1.1_dp*pd_min/p)*1.1_dp*pd_min/p > v_min, 'Paschen minimum is a minimum')
    call require(paschen_field(g, 0.3_dp*pd_min/p) >= huge(1.0_dp), 'no breakdown left of the asymptote')
    ! Air at 1 atm against Matsuyama & Yamamoto (1994) Eq. 10 within 15 %.
    do n = 1, 4
      l = 10e-6_dp*2**(n-1)
      e = 44.2e6_dp/log(0.364_dp*l*1e6_dp)
      call near(paschen_field(g, l), e, 0.15_dp*e, 'Paschen field of air')
    end do
    vacuum%pressure = 0.0_dp
    call near(paschen_field(vacuum, 1e-5_dp), huge(1.0_dp), 0.0_dp, 'vacuum field')
    call near(paschen_charge_limit(vacuum, 1e-5_dp), huge(1.0_dp), 0.0_dp, 'vacuum limit')
    call near(relaxation_charge_limit(vacuum, 1e-3_dp, 1e-5_dp, 2.0_dp), huge(1.0_dp), 0.0_dp, 'vacuum relaxation')
    ! Kok & Lacks Eq. 18: the limit is the minimum of 4 pi eps0 E_br(L) (R+L)^2.
    q = paschen_charge_limit(g, 5e-6_dp)
    best = huge(1.0_dp)
    do n = 0, 6000
      l = 10.0_dp**(-7.0_dp+n*0.001_dp)
      e = paschen_field(g, l)
      if (e < huge(1.0_dp)) best = min(best, 4*pi_*eps0*e*(5e-6_dp+l)**2)
    end do
    call require(q <= best*(1+1e-9_dp) .and. q >= best*(1-1e-5_dp), 'Paschen charge limit is the minimum')
    call require(paschen_charge_limit(g, 50e-6_dp)/sphere_area(50e-6_dp) < q/sphere_area(5e-6_dp), &
      'larger grains break down at lower surface charge')
    ! Matsuyama & Yamamoto Eq. 11.
    call near(relaxation_charge_limit(g, 1.6e-3_dp, 10e-6_dp, 2.5_dp), &
      4*pi_*eps0*(1.6e-3_dp)**2*paschen_field(g, 10e-6_dp)/2.5_dp, 1e-20_dp, 'Eq. 11')
    call near(discharge_to_limit(5.0_dp, 3.0_dp), -2.0_dp, 0.0_dp, 'discharge positive')
    call near(discharge_to_limit(-5.0_dp, 3.0_dp), 2.0_dp, 0.0_dp, 'discharge negative')
    call near(discharge_to_limit(2.0_dp, 3.0_dp), 0.0_dp, 0.0_dp, 'below the limit')
  end subroutine

  ! Kok & Lacks Eqs. 13-16 for a binary mixture.
  subroutine reservoir_mixture_tests()
    real(dp), parameter :: pi_ = acos(-1.0_dp)
    type(reservoir_model) :: m
    real(dp) :: r(2), nd(2), v(2,2), q(2), q_late(2), delta, rate
    r = [10e-6_dp, 40e-6_dp]
    nd = [1e9_dp, 1e8_dp]
    v = reshape([1.0_dp, 0.8_dp, 0.8_dp, 1.0_dp], [2,2])
    q = reservoir_mixture_charge(m, r, nd, v, 1e16_dp, 10.0_dp)
    call near(nd(1)*q(1)+nd(2)*q(2), 0.0_dp, 1e-9_dp*nd(1)*abs(q(1)), 'mixture conserves charge')
    call require(q(1) < 0.0_dp .and. q(2) > 0.0_dp, 'small grains negative, large positive')
    ! Early times: the rate of charge equals the collision-rate sum of Eq. 10.
    delta = m%tunneling_distance
    q = reservoir_mixture_charge(m, r, nd, v, 1e16_dp, 1e-6_dp)
    rate = nd(2)*v(1,2)*pi_*(r(1)+r(2))**2*pi_*elementary_charge*1e16_dp*delta**2*(r(1)-r(2))/(r(1)+r(2))
    call near(q(1)/1e-6_dp, rate, 1e-3_dp*abs(rate), 'early rate from Eq. 10')
    ! Late times: every trapped electron has moved.
    q_late = reservoir_mixture_charge(m, r, nd, v, 1e16_dp, 1e12_dp)
    call near(nd(1)*q_late(1)+nd(2)*q_late(2), 0.0_dp, 1e-9_dp*nd(1)*abs(q_late(1)), 'late conservation')
    call require(abs(q_late(1)) > abs(q(1)), 'charge grows')
    call cube_tests()
  end subroutine

  ! Kok & Lacks Appendix: cubes against a plane.
  subroutine cube_tests()
    real(dp), parameter :: pi_ = acos(-1.0_dp), d = 1e-9_dp, hs = 1e-5_dp, rho = 1e16_dp
    type(reservoir_model) :: m
    type(surface_reservoir) :: small, large
    real(dp) :: as, al, g, dq, total, h, lo
    integer :: n
    integer, parameter :: k = 20000
    g = 0.3_dp
    call cube_tunneling_areas(hs, d, g, as, al)
    ! Eq. A3: the large body gains e rho delta^2/(sin cos) [pi/2 (sin + cos) - 1].
    call near(rho*(al-as), rho*d**2/(sin(g)*cos(g))*(0.5_dp*pi_*(sin(g)+cos(g))-1), 1e-6_dp*rho*(al-as), 'Eq. A3')
    call cube_tunneling_areas(hs, d, 1e-5_dp, as, al)
    call near(as+al, 0.0_dp, 0.0_dp, 'grazing angle neglected')
    small = init_reservoir(24*hs**2, rho); large = init_reservoir(1.0_dp, rho)
    call reservoir_cube_exchange(m, small, large, hs, g, 0.0_dp, dq)
    call near(dq, -elementary_charge*rho*d**2/(sin(g)*cos(g))*(0.5_dp*pi_*(sin(g)+cos(g))-1), &
      1e-6_dp*abs(dq), 'cube exchange: the small cube charges negatively')
    ! Eq. A4: the midpoint average of Eq. A3 over the angle.
    lo = asin(d/hs); h = (pi_/4-lo)/k; total = 0.0_dp
    do n = 1, k
      g = lo+(n-0.5_dp)*h
      total = total+h*(0.5_dp*pi_*(sin(g)+cos(g))-1)/(sin(g)*cos(g))
    end do
    total = 4/pi_*elementary_charge*rho*d**2*total
    call near(cube_mean_transfer(m, hs, rho), total, 0.01_dp*total, 'Eq. A4')
  end subroutine

  ! Surface-resolved sliding (Grosjean & Waitukaitis Section III).
  subroutine mosaic_grid_tests()
    real(dp), parameter :: l0 = 1e-9_dp
    type(mosaic_model) :: m
    type(mosaic_grid) :: slider, track, a
    type(mosaic_surface) :: f, f0
    real(dp), allocatable :: u(:), w(:)
    real(dp) :: dq, total, expected_p, expected_s
    integer(8) :: rng
    integer :: n, k, steps
    integer, parameter :: ny = 4000
    m%site_length = l0; m%patch_length = 4*l0; m%transfer_probability = 0.1_dp
    rng = 3_8
    allocate(u(mosaic_grid_patches(m, 40, 40)))
    call near(real(size(u), dp), 100.0_dp, 0.0_dp, 'patch count')
    do n = 1, size(u); u(n) = uniform(rng); end do
    call mosaic_grid_init(a, m, 40, 40, mosaic_surface(0.3_dp, 0.5_dp), u)
    call require(all(a%kind(1:4,1:4) == a%kind(1,1)) .and. all(a%kind(37:40,37:40) == a%kind(40,40)), &
      'patches are blocks')
    ! Thin slider (one site along x) on a fresh track: Eqs. 10-11 in expectation.
    m%patch_length = l0
    steps = 20
    deallocate(u); allocate(u(mosaic_grid_patches(m, 1, ny)), w(mosaic_grid_patches(m, steps, ny)))
    do n = 1, size(u); u(n) = uniform(rng); end do
    do n = 1, size(w); w(n) = uniform(rng); end do
    call mosaic_grid_init(slider, m, 1, ny, mosaic_surface(0.45_dp, 0.55_dp), u)
    call mosaic_grid_init(track, m, steps, ny, mosaic_surface(0.25_dp, 0.75_dp), w)
    f0 = mosaic_grid_fractions(slider)
    total = 0.0_dp
    deallocate(u); allocate(u(ny))
    do k = 0, steps-1
      do n = 1, ny; u(n) = uniform(rng); end do
      call mosaic_grid_contact(m, slider, track, k, 0.0_dp, u, dq)
      total = total+dq
    end do
    f = mosaic_grid_fractions(slider)
    expected_p = f0%donors*(1-0.1_dp*0.75_dp)**steps
    expected_s = f0%acceptors*(1-0.1_dp*0.25_dp)**steps
    call near(f%donors, expected_p, 0.02_dp, 'grid slider donors follow Eq. 10')
    call near(f%acceptors, expected_s, 0.03_dp, 'grid slider acceptors follow Eq. 11')
    call near(total, elementary_charge*ny*((f0%donors-f%donors)-(f0%acceptors-f%acceptors)), &
      1e-6_dp*elementary_charge, 'grid charge equals used sites')
    ! Offsets beyond the track face nothing.
    call mosaic_grid_contact(m, slider, track, steps, 0.0_dp, u, dq)
    call near(dq, 0.0_dp, 0.0_dp, 'no facing track')
  end subroutine

  ! SSM contact-area fractions (Eq. 29) and contact factor.
  subroutine ssm_area_tests()
    real(dp), parameter :: pi_ = acos(-1.0_dp), rho = 1190.0_dp, chi = (1-0.35_dp**2)/3e9_dp
    real(dp) :: aw, f
    ! Eq. 29a against Eq. 15 with k_e = 1, chi_w = 0, divided by 4 pi r^2.
    aw = pi_*(1e-4_dp)**2*(5.0_dp/8*pi_*rho*2*3.0_dp**2*chi)**0.4_dp
    call near(ssm_wall_area_fraction(rho, 3.0_dp, chi, 1.0_dp), aw/sphere_area(1e-4_dp), 1e-12_dp, 'Eq. 29a')
    ! A particle against a much larger one sees nearly a wall.
    f = ssm_pair_area_fraction(1e-4_dp, 1e2_dp, rho, 3.0_dp, chi)
    call near(f, ssm_wall_area_fraction(rho, 3.0_dp, chi, 1.0_dp), 1e-5_dp*f, 'Eq. 29b wall limit')
    call near(ssm_contact_factor(1e-4_dp, aw, 1.0_dp), 4e-4_dp*sqrt(pi_/aw), 1e-9_dp, 'beta_c')
  end subroutine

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
