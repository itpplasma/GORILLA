! Analytic magnetic field for a large-aspect-ratio circular tokamak.
!
! Concentric circular flux surfaces.  Two q-profile modes:
!   (a) analytic   q(r) = q0 + q1*(r/a)^p   (p = 2 or 4), closed-form psi.
!   (b) tabulated  q(r) read from a 2-column file (r[cm], q), cubic-splined,
!                  with psi_pol = B0*int_0^r r'/q dr' integrated numerically
!                  and splined.  Lets GORILLA use KIM's exact q-profile.
! Field is divergence-free by construction (psi = B0 int r/q dr).
!
! Field components in cylindrical (R, phi, Z):
!   B_phi = B0*R0/R
!   B_R   = -B0*Z       / (R*q(r))
!   B_Z   = +B0*(R-R0)  / (R*q(r))
! where r = sqrt((R-R0)^2 + Z^2).
!
module field_analytic_circ_mod

  implicit none

  double precision :: R0_ac   ! major radius [cm]
  double precision :: a_ac    ! minor radius [cm]
  double precision :: B0_ac   ! toroidal field at R=R0 [Gauss]
  double precision :: q0_ac   ! safety factor on axis (analytic mode)
  double precision :: q1_ac   ! safety factor gradient coefficient (analytic mode)
  integer          :: p_ac    ! q-profile exponent: q = q0 + q1*(r/a)^p (2 or 4)

  ! --- tabulated q-profile state (mode b) ---
  logical                       :: tabulated_ac = .false.
  integer                       :: ntab_ac = 0
  double precision, allocatable :: rt_ac(:)    ! minor radius grid [cm]
  double precision, allocatable :: qt_ac(:)    ! q on the grid
  double precision, allocatable :: qy2_ac(:)   ! q spline 2nd derivs
  double precision, allocatable :: pt_ac(:)    ! psi_pol on the grid
  double precision, allocatable :: py2_ac(:)   ! psi spline 2nd derivs

  ! --- prescribed static helical perturbation (see tetra_grid_settings_mod) ---
  logical                       :: helpert_loaded = .false.
  integer                       :: nhp = 0, hp_m = 0, hp_n = 0
  double precision              :: hp_amp = 0.d0
  double precision, allocatable :: hp_r(:), hp_c(:,:), hp_c2(:,:)

  ! --- single-harmonic magnetic island via ipert > 0 (see setup_island_analytic_circ) ---
  ! dA_theta = isl_C cos(m theta + n phi), dA_r = dA_phi = 0, theta = atan2(Z, R-R0).
  logical          :: island_on = .false.
  integer          :: isl_m = 0, isl_n = 0
  double precision :: isl_C = 0.d0        ! amplitude of covariant dA_theta [G cm^2]
  double precision :: isl_rs = 0.d0       ! resonant radius [cm]
  double precision :: isl_halfwidth = 0.d0
  ! Optional radial envelope (both > 0 to activate): f = 1 for |r - r_s| <= isl_env_in,
  ! cos^2 ramp to 0 at |r - r_s| = isl_env_out; dA_r = C f'/m sin(alpha) keeps dB_phi = 0.
  double precision :: isl_env_in = 0.d0, isl_env_out = 0.d0
contains

  subroutine set_field_analytic_circ(R0, a, B0, q0, q1, q_exp, q_file)
    use field_eq_mod, only: rtf, btf
    double precision, intent(in) :: R0, a, B0, q0, q1
    integer,          intent(in), optional :: q_exp
    character(len=*), intent(in), optional :: q_file
    R0_ac = R0
    a_ac  = a
    B0_ac = B0
    q0_ac = q0
    q1_ac = q1
    ! F = rtf*btf = R0*B0, so B_phi = F/R
    rtf = R0_ac
    btf = B0_ac
    p_ac  = 2
    if (present(q_exp)) p_ac = q_exp
    tabulated_ac = .false.
    if (present(q_file)) then
      if (len_trim(q_file) > 0) call load_q_table(q_file)
    end if
  end subroutine set_field_analytic_circ


  subroutine load_helical_pert_circ(fname, amp, m, n)
    ! Read rho, Re/Im psihat, Re/Im Phihat and spline each column in rho.
    character(len=*), intent(in) :: fname
    double precision, intent(in) :: amp
    integer,          intent(in) :: m, n
    integer :: iu, ios, i, k
    character(len=512) :: line
    double precision :: row(5)
    open(newunit=iu, file=fname, status='old', action='read', iostat=ios)
    if (ios /= 0) then
      print *, 'ERROR field_analytic_circ: cannot open helical_pert_file: ', &
               trim(fname)
      stop
    end if
    nhp = 0
    do
      read(iu,'(A)',iostat=ios) line
      if (ios /= 0) exit
      line = adjustl(line)
      if (len_trim(line) == 0 .or. line(1:1) == '#') cycle
      nhp = nhp + 1
    end do
    rewind(iu)
    allocate(hp_r(nhp), hp_c(nhp,4), hp_c2(nhp,4))
    i = 0
    do
      read(iu,'(A)',iostat=ios) line
      if (ios /= 0) exit
      line = adjustl(line)
      if (len_trim(line) == 0 .or. line(1:1) == '#') cycle
      i = i + 1
      read(line,*) row
      hp_r(i) = row(1)
      hp_c(i,:) = row(2:5)
    end do
    close(iu)
    do k = 1, 4
      call spline_setup(hp_r, hp_c(:,k), nhp, hp_c2(:,k))
    end do
    hp_amp = amp
    hp_m = m
    hp_n = n
    helpert_loaded = .true.
    print *, '[field_analytic_circ] helical perturbation loaded: ', trim(fname), &
             '  npts=', nhp, ' amp=', amp, ' m=', m, ' n=', n
  end subroutine load_helical_pert_circ

  subroutine eval_helical_pert_circ(R, phi, Z, dA_phi, dPhi)
    ! dA_phi = amp Re[psihat(rho) e^{i alpha}], dPhi = amp Re[Phihat(rho) e^{i alpha}],
    ! alpha = m theta* + n phi with the exact straight-field-line angle of
    ! B_phi = B0 R0/R.
    ! Zero outside the tabulated rho range.
    double precision, intent(in)  :: R, phi, Z
    double precision, intent(out) :: dA_phi, dPhi
    double precision :: rho, th, eps, ths, al, c(4)
    integer :: k
    dA_phi = 0.d0
    dPhi = 0.d0
    if (.not. helpert_loaded) return
    rho = sqrt((R - R0_ac)**2 + Z**2)
    if (rho < hp_r(1) .or. rho > hp_r(nhp)) return
    th  = atan2(Z, R - R0_ac)
    eps = rho / R0_ac
    ths = 2.d0*atan2(sqrt(1.d0-eps)*sin(0.5d0*th), sqrt(1.d0+eps)*cos(0.5d0*th))
    al  = dble(hp_m)*ths + dble(hp_n)*phi
    do k = 1, 4
      c(k) = splint_val(hp_r, hp_c(:,k), hp_c2(:,k), nhp, rho)
    end do
    dA_phi = hp_amp*(c(1)*cos(al) - c(2)*sin(al))
    dPhi   = hp_amp*(c(3)*cos(al) - c(4)*sin(al))
  end subroutine eval_helical_pert_circ

  double precision function iota_fl_analytic_circ(rho) result(iota)
    ! Field-line rotational transform d(theta)/d(phi) averaged over theta:
    ! d(phi)/d(theta) = q R0/R and <R0/R> = 1/sqrt(1-(rho/R0)^2).
    double precision, intent(in) :: rho
    iota = sqrt(1.d0 - (rho/R0_ac)**2) / q_analytic_circ(rho)
  end function iota_fl_analytic_circ


  subroutine setup_island_analytic_circ(halfwidth, m, n, n_field_periods, rho_min, rho_max, env_in, env_out)
    ! Constant-amplitude island (derivations_island.pdf, Eq. 12, evaluated at r_s):
    !   isl_C = halfwidth^2 r_s |m iota'(r_s)| |B0| / (4 |n|),
    ! resonance m iota(r_s) + n = 0. With constant isl_C, curl dA has dB_phi = 0.
    double precision, intent(in) :: halfwidth, rho_min, rho_max
    double precision, intent(in), optional :: env_in, env_out
    double precision :: s_lo, s_hi
    integer,          intent(in) :: m, n, n_field_periods
    integer, parameter :: nscan = 4000
    integer :: i, nroot, k
    double precision :: r1, r2, f1, f2, ra, rb, fa, rm, fm, h, diota

    if (m .eq. 0 .or. n .eq. 0) then
      print *, 'ERROR island: m and n must be nonzero, got m=', m, ' n=', n; stop
    end if
    if (mod(n, n_field_periods) .ne. 0) then
      print *, 'ERROR island: n=', n, ' is not a multiple of n_field_periods=', n_field_periods; stop
    end if
    isl_env_in = 0.d0; isl_env_out = 0.d0
    if (present(env_in) .and. present(env_out)) then
      if (env_out > 0.d0) then
        if (env_in <= 0.d0 .or. env_in >= env_out) then
          print *, 'ERROR island: need 0 < envelope inner < outer, got', env_in, env_out; stop
        end if
        isl_env_in = env_in; isl_env_out = env_out
      end if
    end if
    ! With an envelope, only the resonance within env_out of the mesh centre counts
    ! (forced-periodicity backgrounds repeat the resonance near the period boundaries).
    s_lo = rho_min; s_hi = rho_max
    if (isl_env_out > 0.d0) then
      s_lo = max(rho_min, 0.5d0*(rho_min + rho_max) - isl_env_out)
      s_hi = min(rho_max, 0.5d0*(rho_min + rho_max) + isl_env_out)
    end if
    nroot = 0
    ra = 0.d0; rb = 0.d0
    r1 = s_lo
    f1 = dble(m)*iota_fl_analytic_circ(r1) + dble(n)
    do i = 1, nscan
      r2 = s_lo + (s_hi - s_lo)*dble(i)/dble(nscan)
      f2 = dble(m)*iota_fl_analytic_circ(r2) + dble(n)
      if (f1 .eq. 0.d0 .or. f1*f2 .lt. 0.d0) then
        nroot = nroot + 1
        ra = r1; rb = r2
      end if
      r1 = r2; f1 = f2
    end do
    if (nroot .ne. 1) then
      print *, 'ERROR island: need exactly one resonant surface m iota + n = 0 in the mesh, found', &
               nroot, ' (m=', m, ' n=', n, ')'; stop
    end if
    fa = dble(m)*iota_fl_analytic_circ(ra) + dble(n)
    do k = 1, 200
      rm = 0.5d0*(ra + rb)
      fm = dble(m)*iota_fl_analytic_circ(rm) + dble(n)
      if (fa*fm .le. 0.d0) then
        rb = rm
      else
        ra = rm; fa = fm
      end if
    end do
    isl_rs = 0.5d0*(ra + rb)
    h = 1.d-4*isl_rs
    diota = (iota_fl_analytic_circ(isl_rs + h) - iota_fl_analytic_circ(isl_rs - h))/(2.d0*h)
    if (diota .eq. 0.d0) then
      print *, 'ERROR island: zero shear at the resonant surface r_s=', isl_rs; stop
    end if
    if (isl_rs - halfwidth .le. rho_min .or. isl_rs + halfwidth .ge. rho_max) then
      print *, 'ERROR island: island r_s +- halfwidth =', isl_rs - halfwidth, isl_rs + halfwidth, &
               ' leaves the mesh annulus', rho_min, rho_max; stop
    end if
    isl_m = m
    isl_n = n
    isl_halfwidth = halfwidth
    isl_C = halfwidth**2 * isl_rs * abs(dble(m)*diota) * abs(B0_ac) / (4.d0*abs(dble(n)))
    if (isl_env_out > 0.d0) then
      if (isl_rs - isl_env_out .le. rho_min .or. isl_rs + isl_env_out .ge. rho_max) then
        print *, 'ERROR island: envelope r_s +- env_out leaves the mesh annulus'; stop
      end if
      print *, '[field_analytic_circ] island envelope: flat |r-r_s| <=', isl_env_in, ' cm, zero beyond', &
               isl_env_out, ' cm'
    end if
    island_on = .true.
    print *, '[field_analytic_circ] island: m=', m, ' n=', n, ' r_s=', isl_rs, ' cm, halfwidth=', &
             halfwidth, ' cm, iota''=', diota, ' 1/cm, dA_theta=', isl_C, ' G cm^2', &
             ' (active only for ipert > 0)'
  end subroutine setup_island_analytic_circ


  subroutine eval_island_analytic_circ(R, phi, Z, dA_R, dA_Z, dBR, dBp, dBZ, dB)
    ! dA = isl_C cos(alpha) grad(theta), alpha = m theta + n phi. Exact curl in (R,phi,Z):
    !   dB_R = -K sin(alpha) x/(R r^2), dB_Z = -K sin(alpha) Z/(R r^2), dB_phi = 0,
    ! with K = isl_C n, x = R-R0, r^2 = x^2+Z^2. dB(1:9) = d(dB_R,dB_phi,dB_Z)/d(R,phi,Z)
    ! in field() argument order dBrdR,dBrdp,dBrdZ,dBpdR,dBpdp,dBpdZ,dBzdR,dBzdp,dBzdZ.
    double precision, intent(in)  :: R, phi, Z
    double precision, intent(out) :: dA_R, dA_Z, dBR, dBp, dBZ, dB(9)
    double precision :: x, r2, al, sa, ca, K, g, dgdR, dgdZ, daldR, daldZ

    dA_R = 0.d0; dA_Z = 0.d0; dBR = 0.d0; dBp = 0.d0; dBZ = 0.d0; dB = 0.d0
    if (.not. island_on) return
    if (isl_env_out > 0.d0) then
      call eval_island_envelope(R, phi, Z, dA_R, dA_Z, dBR, dBZ)
      call island_envelope_derivatives(R, phi, Z, dB)
      return
    end if
    x  = R - R0_ac
    r2 = x**2 + Z**2
    if (r2 .le. 0.d0) return
    al = dble(isl_m)*atan2(Z, x) + dble(isl_n)*phi
    sa = sin(al)
    ca = cos(al)
    K  = isl_C*dble(isl_n)
    dA_R = -isl_C*ca*Z/r2
    dA_Z =  isl_C*ca*x/r2
    g    = 1.d0/(R*r2)
    dgdR = -1.d0/(R**2*r2) - 2.d0*x/(R*r2**2)
    dgdZ = -2.d0*Z/(R*r2**2)
    daldR = -dble(isl_m)*Z/r2
    daldZ =  dble(isl_m)*x/r2
    dBR = -K*x*g*sa
    dBZ = -K*Z*g*sa
    dB(1) = -K*(g*sa + x*dgdR*sa + x*g*ca*daldR)
    dB(2) = -K*x*g*ca*dble(isl_n)
    dB(3) = -K*(x*dgdZ*sa + x*g*ca*daldZ)
    dB(7) = -K*(Z*dgdR*sa + Z*g*ca*daldR)
    dB(8) = -K*Z*g*ca*dble(isl_n)
    dB(9) = -K*(g*sa + Z*dgdZ*sa + Z*g*ca*daldZ)
  end subroutine eval_island_analytic_circ


  subroutine island_envelope(r, f, df)
    ! f(r - r_s): 1 inside isl_env_in, cos^2 ramp to 0 at isl_env_out; df = df/dr.
    double precision, intent(in)  :: r
    double precision, intent(out) :: f, df
    double precision, parameter :: pi = 3.14159265358979323846d0
    double precision :: ax, u
    ax = abs(r - isl_rs)
    if (ax <= isl_env_in) then
      f = 1.d0; df = 0.d0
    else if (ax >= isl_env_out) then
      f = 0.d0; df = 0.d0
    else
      u = (ax - isl_env_in)/(isl_env_out - isl_env_in)
      f = cos(0.5d0*pi*u)**2
      df = -0.5d0*pi/(isl_env_out - isl_env_in)*sin(pi*u)*sign(1.d0, r - isl_rs)
    end if
  end subroutine island_envelope


  subroutine eval_island_envelope(R, phi, Z, dA_R, dA_Z, dBR, dBZ)
    ! dA = C [ (f'/m) sin(alpha) grad r + f cos(alpha) grad theta ] (dB_phi = 0):
    ! dB = -(n C/R) [ f sin(alpha)/r e_r + (f'/m) cos(alpha) e_theta ].
    double precision, intent(in)  :: R, phi, Z
    double precision, intent(out) :: dA_R, dA_Z, dBR, dBZ
    double precision :: x, rho, al, sa, ca, f, df, ar, at, br, bt
    dA_R = 0.d0; dA_Z = 0.d0; dBR = 0.d0; dBZ = 0.d0
    x = R - R0_ac
    rho = sqrt(x**2 + Z**2)
    if (rho <= 0.d0) return
    call island_envelope(rho, f, df)
    if (f == 0.d0 .and. df == 0.d0) return
    al = dble(isl_m)*atan2(Z, x) + dble(isl_n)*phi
    sa = sin(al); ca = cos(al)
    ar = isl_C*df/dble(isl_m)*sa          ! covariant dA_r
    at = isl_C*f*ca                         ! covariant dA_theta
    dA_R = ar*x/rho - at*Z/rho**2
    dA_Z = ar*Z/rho + at*x/rho**2
    br = -dble(isl_n)*isl_C/R*f*sa/rho      ! physical dB_r
    bt = -dble(isl_n)*isl_C/R*df/dble(isl_m)*ca   ! physical dB_theta
    dBR = br*x/rho - bt*Z/rho
    dBZ = br*Z/rho + bt*x/rho
  end subroutine eval_island_envelope


  subroutine island_envelope_derivatives(R, phi, Z, dB)
    ! Central differences of (dB_R, 0, dB_Z) in field() order.
    double precision, intent(in)  :: R, phi, Z
    double precision, intent(out) :: dB(9)
    double precision, parameter :: h = 1.d-4, hp = 1.d-7
    double precision :: a1, a2, p1(2), m1(2)
    dB = 0.d0
    call eval_island_envelope(R + h, phi, Z, a1, a2, p1(1), p1(2))
    call eval_island_envelope(R - h, phi, Z, a1, a2, m1(1), m1(2))
    dB(1) = (p1(1) - m1(1))/(2*h); dB(7) = (p1(2) - m1(2))/(2*h)
    call eval_island_envelope(R, phi + hp, Z, a1, a2, p1(1), p1(2))
    call eval_island_envelope(R, phi - hp, Z, a1, a2, m1(1), m1(2))
    dB(2) = (p1(1) - m1(1))/(2*hp); dB(8) = (p1(2) - m1(2))/(2*hp)
    call eval_island_envelope(R, phi, Z + h, a1, a2, p1(1), p1(2))
    call eval_island_envelope(R, phi, Z - h, a1, a2, m1(1), m1(2))
    dB(3) = (p1(1) - m1(1))/(2*h); dB(9) = (p1(2) - m1(2))/(2*h)
  end subroutine island_envelope_derivatives


  subroutine load_q_table(fname)
    ! Read (r[cm], q) table, spline q(r), integrate psi_pol = B0*int_0^r r'/q dr'
    ! (trapezoidal on the table grid; psi(r1) seeded assuming q~const below r1),
    ! and spline psi(r).  Sets tabulated_ac = .true.
    character(len=*), intent(in) :: fname
    integer :: iu, ios, n, i
    character(len=512) :: line
    double precision :: rr, qq

    open(newunit=iu, file=fname, status='old', action='read', iostat=ios)
    if (ios /= 0) then
      print *, 'ERROR field_analytic_circ: cannot open q_profile_file: ', trim(fname); stop
    end if
    n = 0
    do
      read(iu,'(A)',iostat=ios) line
      if (ios /= 0) exit
      line = adjustl(line)
      if (len_trim(line) == 0 .or. line(1:1) == '#') cycle
      n = n + 1
    end do
    rewind(iu)
    ntab_ac = n
    allocate(rt_ac(n), qt_ac(n), qy2_ac(n), pt_ac(n), py2_ac(n))
    i = 0
    do
      read(iu,'(A)',iostat=ios) line
      if (ios /= 0) exit
      line = adjustl(line)
      if (len_trim(line) == 0 .or. line(1:1) == '#') cycle
      i = i + 1
      read(line,*) rr, qq
      rt_ac(i) = rr
      qt_ac(i) = abs(qq)            ! use |q|; sign handled by mode/field convention
    end do
    close(iu)

    call spline_setup(rt_ac, qt_ac, ntab_ac, qy2_ac)

    ! psi_pol = B0 * int_0^r r'/q dr' ; seed psi(r1) ~ B0*r1^2/(2 q(r1))
    pt_ac(1) = B0_ac * rt_ac(1)**2 / (2.d0*qt_ac(1))
    do i = 2, ntab_ac
      pt_ac(i) = pt_ac(i-1) + B0_ac * 0.5d0 * &
                 (rt_ac(i)/qt_ac(i) + rt_ac(i-1)/qt_ac(i-1)) * (rt_ac(i)-rt_ac(i-1))
    end do
    call spline_setup(rt_ac, pt_ac, ntab_ac, py2_ac)

    tabulated_ac = .true.
    print *, '[field_analytic_circ] tabulated q-profile loaded: ', trim(fname), &
             '  npts=', ntab_ac
  end subroutine load_q_table


  double precision function psi_tabulated(rho)
    double precision, intent(in) :: rho
    psi_tabulated = splint_val(rt_ac, pt_ac, py2_ac, ntab_ac, rho)
  end function psi_tabulated


  ! Safety factor q at minor radius rho (tabulated spline or analytic q0+q1(r/a)^p).
  double precision function q_analytic_circ(rho) result(q)
    double precision, intent(in) :: rho
    if (tabulated_ac) then
      q = splint_val(rt_ac, qt_ac, qy2_ac, ntab_ac, rho)
    else
      q = q0_ac + q1_ac*(rho/a_ac)**p_ac
    end if
  end function q_analytic_circ


  ! Poloidal flux psi_pol(rho) for the analytic circular tokamak.  Single source
  ! of truth used by BOTH field_divB0 (-> tetra_physics%Aphi1) and the internal
  ! flux_functions writer, so the equil-mapping is consistent with Aphi1 by
  ! construction.  Tabulated -> psi_tabulated; analytic -> closed-form parabola
  ! (p=2) or arctan (p=4) of psi_pol = B0 int_0^r r'/q dr'.
  double precision function psi_pol_analytic_circ(rho) result(psi)
    double precision, intent(in) :: rho
    double precision :: q_loc
    if (tabulated_ac) then
      psi = psi_tabulated(rho)
    else if (q1_ac .eq. 0.d0) then
      psi = B0_ac * rho**2 / (2.d0*q0_ac)
    else if (p_ac .eq. 2) then
      q_loc = q0_ac + q1_ac*(rho/a_ac)**2
      if (q1_ac .ne. 0.d0 .and. abs(q0_ac) .gt. 1.d-10 .and. q_loc/q0_ac .gt. 0.d0) then
        psi = B0_ac * a_ac**2 / (2.d0*q1_ac) * log(q_loc/q0_ac)
      else
        psi = 0.d0
      end if
    else
      psi = sign(1.d0, q0_ac) * B0_ac * a_ac**2 &
            / (2.d0*sqrt(q0_ac*q1_ac)) &
            * atan( (rho/a_ac)**2 * sqrt(q1_ac/q0_ac) )
    end if
  end function psi_pol_analytic_circ


  ! Toroidal flux per toroidal radian of B_phi = B0*R0/R inside the circle rho:
  ! psi_tor = B0*R0*(R0 - sqrt(R0^2 - rho^2)), written in a form stable near the axis.
  ! s = psi_tor(rho)/psi_tor(a) is the radial label of the grid_kind=5 mesh.
  double precision function psi_tor_analytic_circ(rho) result(psi)
    double precision, intent(in) :: rho
    psi = B0_ac*R0_ac*rho**2/(R0_ac + sqrt(R0_ac**2 - rho**2))
  end function psi_tor_analytic_circ


  ! Write a SELF-CONSISTENT flux_functions.dat (R_beg, r, q, psi_pol, psi_tor)
  ! for grid_kind=5 directly from the analytic field -- so grid_kind=5 never
  ! depends on an externally provided (and possibly inconsistent) equil-mapping.
  ! Mirrors preload_for_SYNCH for EFIT/grid_kind=2.  Columns:
  !   r       : minor radius grid [0, a]
  !   s       : geometric flux label (R0-sqrt(R0^2-r^2))/s_edge, encoded in psi_tor
  !             so s_grid = psi_tor/psi_tor(edge) == the mesh eval_s_local s
  !   psi_pol : = psi_pol_analytic_circ(r) == field_divB0 psif == tetra_physics%Aphi1
  !   q       : field-line winding dpsi_tor/dpsi_pol at finite aspect ratio
  subroutine write_flux_functions_analytic_circ()
    integer, parameter :: nf = 1001
    integer :: iu, i
    double precision :: r, psi_tor, q_winding
    open(newunit=iu, file='flux_functions.dat', status='replace', action='write')
    write(iu,'(A)') ' # R_beg, r,  q, psi_pol, psi_tor'
    do i = 1, nf
      r = dble(i-1)/dble(nf-1) * a_ac
      if (i .eq. 1) r = 1.d-6
        psi_tor = psi_tor_analytic_circ(r)
        q_winding = q_analytic_circ(r)*R0_ac/sqrt(R0_ac**2 - r**2)
        write(iu, '(5(1x,ES23.16))') R0_ac + r, r, q_winding, &
            psi_pol_analytic_circ(r), psi_tor
    end do
    close(iu)
    print *, '[field_analytic_circ] wrote self-consistent flux_functions.dat, nf=', nf
  end subroutine write_flux_functions_analytic_circ


  subroutine field_analytic_circ(r, p, z,                          &
      Br, Bp, Bz,                                                   &
      dBrdR, dBrdp, dBrdZ, dBpdR, dBpdp, dBpdZ, dBzdR, dBzdp, dBzdZ)
    use field_eq_mod, only: psif

    double precision, intent(in)  :: r, p, z
    double precision, intent(out) :: Br, Bp, Bz
    double precision, intent(out) :: dBrdR, dBrdp, dBrdZ
    double precision, intent(out) :: dBpdR, dBpdp, dBpdZ
    double precision, intent(out) :: dBzdR, dBzdp, dBzdZ

    double precision :: rho, q, dqdR, dqdZ, Rshift, dqdrho

    Rshift = r - R0_ac                    ! R - R0
    rho    = sqrt(Rshift**2 + z**2)       ! minor radius
    psif   = psi_pol_analytic_circ(rho)

    if (tabulated_ac) then
      q      = splint_val(rt_ac, qt_ac, qy2_ac, ntab_ac, rho)
      dqdrho = splint_der(rt_ac, qt_ac, qy2_ac, ntab_ac, rho)
      dqdR   = dqdrho * Rshift / rho      ! drho/dR = Rshift/rho (rho>0 in annulus)
      dqdZ   = dqdrho * z      / rho
    else
      q    = q0_ac + q1_ac*(rho/a_ac)**p_ac
      dqdR = q1_ac*dble(p_ac)*rho**(p_ac-2)*Rshift / a_ac**p_ac   ! dq/dR
      dqdZ = q1_ac*dble(p_ac)*rho**(p_ac-2)*z      / a_ac**p_ac   ! dq/dZ
    end if

    ! --- field components ---
    Bp = B0_ac*R0_ac / r                  ! toroidal
    Br = -B0_ac*z          / (r*q)        ! radial
    Bz = B0_ac*Rshift      / (r*q)        ! vertical

    ! --- phi derivatives vanish (axisymmetric) ---
    dBrdp = 0.d0
    dBpdp = 0.d0
    dBzdp = 0.d0

    ! --- toroidal field derivatives ---
    dBpdR = -B0_ac*R0_ac / r**2
    dBpdZ = 0.d0

    ! --- radial field derivatives ---
    dBrdR = B0_ac*z * (1.d0/(r**2*q) + dqdR/(r*q**2))
    dBrdZ = -B0_ac/(r*q) + B0_ac*z*dqdZ/(r*q**2)

    ! --- vertical field derivatives ---
    dBzdR = B0_ac*(1.d0/(r*q) - Rshift/(r**2*q) - Rshift*dqdR/(r*q**2))
    dBzdZ = -B0_ac*Rshift*dqdZ / (r*q**2)

  end subroutine field_analytic_circ


  ! ---------- self-contained natural cubic spline (value + 1st derivative) ----------
  subroutine spline_setup(x, y, n, y2)
    integer, intent(in) :: n
    double precision, intent(in)  :: x(n), y(n)
    double precision, intent(out) :: y2(n)
    integer :: i, k
    double precision :: sig, pp, u(n)
    y2(1) = 0.d0; u(1) = 0.d0                      ! natural BC
    do i = 2, n-1
      sig = (x(i)-x(i-1))/(x(i+1)-x(i-1))
      pp  = sig*y2(i-1) + 2.d0
      y2(i) = (sig-1.d0)/pp
      u(i) = (6.d0*((y(i+1)-y(i))/(x(i+1)-x(i)) - (y(i)-y(i-1))/(x(i)-x(i-1))) &
              /(x(i+1)-x(i-1)) - sig*u(i-1))/pp
    end do
    y2(n) = 0.d0                                    ! natural BC
    do k = n-1, 1, -1
      y2(k) = y2(k)*y2(k+1) + u(k)
    end do
  end subroutine spline_setup

  subroutine locate(x, n, xx, klo)
    integer, intent(in) :: n
    double precision, intent(in) :: x(n), xx
    integer, intent(out) :: klo
    integer :: khi, k
    if (xx <= x(1)) then; klo = 1; return; end if
    if (xx >= x(n)) then; klo = n-1; return; end if
    klo = 1; khi = n
    do while (khi-klo > 1)
      k = (khi+klo)/2
      if (x(k) > xx) then; khi = k; else; klo = k; end if
    end do
  end subroutine locate

  double precision function splint_val(x, y, y2, n, xx)
    integer, intent(in) :: n
    double precision, intent(in) :: x(n), y(n), y2(n), xx
    integer :: klo, khi
    double precision :: h, a, b
    call locate(x, n, xx, klo); khi = klo+1
    h = x(khi)-x(klo); a = (x(khi)-xx)/h; b = (xx-x(klo))/h
    splint_val = a*y(klo) + b*y(khi) + ((a**3-a)*y2(klo) + (b**3-b)*y2(khi))*h*h/6.d0
  end function splint_val

  double precision function splint_der(x, y, y2, n, xx)
    integer, intent(in) :: n
    double precision, intent(in) :: x(n), y(n), y2(n), xx
    integer :: klo, khi
    double precision :: h, a, b
    call locate(x, n, xx, klo); khi = klo+1
    h = x(khi)-x(klo); a = (x(khi)-xx)/h; b = (xx-x(klo))/h
    splint_der = (y(khi)-y(klo))/h - (3.d0*a*a-1.d0)/6.d0*h*y2(klo) &
                 + (3.d0*b*b-1.d0)/6.d0*h*y2(khi)
  end function splint_der

end module field_analytic_circ_mod
