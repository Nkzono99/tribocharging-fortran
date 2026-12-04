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
    'mosaic statistics, SSM moments, donor-acceptor (macroscopic and mesoscopic)'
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
