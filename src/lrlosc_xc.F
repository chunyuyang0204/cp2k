!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Unscreened same-spin parent XC curvature of periodic lrLOSC2:
!>        kappa_xc^q_ij = int_cell rho_i^q(r)^* f_aa(r) rho_j^q(r),
!>        rho_i^q(r) = (1/Nk) sum_k phi_k,i(r)^* phi_k+q,i(r),
!>        with analytic gradients of the Bloch products. f_aa is the alpha-alpha kernel in the
!>        variables (rho_a, grad rho_a) at rho_a = rho_b = rho/2, assembled by the chain rule from
!>        the CP2K LSD functional derivatives with respect to rho, rho_a, |grad rho_a|, |grad rho|.
!>        Two quadratures: the CP2K plane-wave grid with the SCF density (GPW only), or atom-centred
!>        Becke grids (radial x Lebedev, periodic images in the partition) with the density built
!>        from the k-point MOs, which also covers all-electron GAPW references.
!> \par History
!>       2026.11 created
! **************************************************************************************************
MODULE lrlosc_xc

   USE basis_set_types,                 ONLY: get_gto_basis_set,&
                                              gto_basis_set_type
   USE cp_array_utils,                  ONLY: cp_3d_r_cp_type
   USE input_section_types,             ONLY: section_vals_get_subs_vals,&
                                              section_vals_type,&
                                              section_vals_val_get
   USE kinds,                           ONLY: dp
   USE lrlosc_integrals,                ONLY: lrlosc_basis_type
   USE lrlosc_linalg,                   ONLY: z_one,&
                                              z_zero,&
                                              zmm
   USE lebedev,                         ONLY: get_number_of_lebedev_grid,&
                                              lebedev_grid
   USE lrlosc_types,                    ONLY: lrlosc_control_type,&
                                              lrlosc_kp_type,&
                                              lrlosc_xc_grid_atomic
   USE mathconstants,                   ONLY: pi,&
                                              twopi
   USE message_passing,                 ONLY: mp_para_env_type
   USE orbital_pointers,                ONLY: coset,&
                                              ncoset
   USE pw_env_types,                    ONLY: pw_env_get,&
                                              pw_env_type
   USE pw_methods,                      ONLY: pw_copy,&
                                              pw_scale
   USE pw_pool_types,                   ONLY: pw_pool_type
   USE pw_types,                        ONLY: pw_r3d_rs_type
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE qs_rho_types,                    ONLY: qs_rho_get,&
                                              qs_rho_type
   USE xc,                              ONLY: divide_by_norm_drho,&
                                              xc_prep_2nd_deriv
   USE xc_atom,                         ONLY: fill_rho_set,&
                                              xc_rho_set_atom_update
   USE xc_derivatives,                  ONLY: xc_functionals_eval,&
                                              xc_functionals_get_needs
   USE xc_derivative_desc,              ONLY: deriv_norm_drho,&
                                              deriv_norm_drhoa,&
                                              deriv_rho,&
                                              deriv_rhoa
   USE xc_derivative_set_types,         ONLY: xc_derivative_set_type,&
                                              xc_dset_create,&
                                              xc_dset_get_derivative,&
                                              xc_dset_release
   USE xc_derivative_types,             ONLY: xc_derivative_get,&
                                              xc_derivative_type
   USE xc_rho_cflags_types,             ONLY: xc_rho_cflags_type
   USE xc_rho_set_types,                ONLY: xc_rho_set_create,&
                                              xc_rho_set_get,&
                                              xc_rho_set_release,&
                                              xc_rho_set_type
#include "./base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(len=*), PARAMETER, PRIVATE :: moduleN = 'lrlosc_xc'

   INTEGER, PARAMETER :: batch_size = 256, nderiv = 12

   TYPE deriv_ptr_type
      REAL(KIND=dp), DIMENSION(:, :, :), POINTER :: p => NULL()
   END TYPE deriv_ptr_type

   PUBLIC :: lrlosc_xc_curvature, lrlosc_bloch_ao, lrlosc_cells_within, lrlosc_xc_atomic_points, &
             lrlosc_xc_point_kernel, lrlosc_xc_density_on_points, lrlosc_xc_pw_points

CONTAINS

! **************************************************************************************************
!> \brief kappa_xc(nlo, nlo, nq) of the localized orbitals c_lo(nao, nlo, nk)
!> \param qs_env ...
!> \param kp ...
!> \param orb ...
!> \param c_lo ...
!> \param ctrl quadrature selection (XC_GRID, XC_RADIAL_POINTS, XC_ANGULAR_POINTS)
!> \param kappa_xc ...
!> \param charges optional cell integrals (1/Nk) sum_k int |phi_k,i|^2 on the grid
!> \param unit_nr ...
! **************************************************************************************************
   SUBROUTINE lrlosc_xc_curvature(qs_env, kp, orb, c_lo, ctrl, kappa_xc, charges, unit_nr)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(lrlosc_kp_type), INTENT(IN)                   :: kp
      TYPE(lrlosc_basis_type), INTENT(IN)                :: orb
      COMPLEX(KIND=dp), DIMENSION(:, :, :), INTENT(IN)   :: c_lo
      TYPE(lrlosc_control_type), INTENT(IN)              :: ctrl
      COMPLEX(KIND=dp), DIMENSION(:, :, :), INTENT(OUT)  :: kappa_xc
      REAL(KIND=dp), DIMENSION(:), INTENT(OUT), OPTIONAL :: charges
      INTEGER, INTENT(IN)                                :: unit_nr

      CHARACTER(len=*), PARAMETER :: routineN = 'lrlosc_xc_curvature'

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: frho, rq
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)  :: ao, kxc_loc, lo
      INTEGER                                            :: handle, i, ib, ik, ikq, ip, iq, ix, iy, &
                                                            nao, nb, nk, nlo, npt, o
      INTEGER, ALLOCATABLE, DIMENSION(:, :)              :: cells
      LOGICAL                                            :: gga
      REAL(KIND=dp)                                      :: nel, rmax, vol
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: chg_loc, my_charges, wts
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: rho4, xyz
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: fker
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(section_vals_type), POINTER                   :: input, xc_section

      CALL timeset(routineN, handle)
      NULLIFY (para_env, input, xc_section)
      CALL get_qs_env(qs_env, para_env=para_env, input=input)
      xc_section => section_vals_get_subs_vals(input, "DFT%XC")
      nk = kp%nk
      nao = kp%nao
      nlo = SIZE(c_lo, 2)

      ! quadrature points (this rank's share), weights and the 4 x 4 kernel at every point
      IF (ctrl%xc_grid == lrlosc_xc_grid_atomic) THEN
         CALL lrlosc_xc_atomic_points(kp, para_env, ctrl%xc_nrad, ctrl%xc_nang, MAXVAL(orb%radius), xyz, wts)
         npt = SIZE(wts)
         ALLOCATE (rho4(4, npt), fker(4, 4, npt))
         CALL lrlosc_xc_density_on_points(kp, orb, xyz, rho4)
         CALL lrlosc_xc_point_kernel(xc_section, rho4, fker, gga)
         vol = SUM(wts)
         nel = 2.0_dp*SUM(wts*rho4(1, :))
         CALL para_env%sum(vol)
         CALL para_env%sum(nel)
         IF (unit_nr > 0) THEN
            WRITE (unit_nr, '(T3,A,T56,2I12)') "LRLOSC| XC atomic grid: radial x angular points", &
               ctrl%xc_nrad, ctrl%xc_nang
            WRITE (unit_nr, '(T3,A,T56,2F12.6)') "LRLOSC| XC atomic grid: volume / cell volume", vol, kp%volume
            WRITE (unit_nr, '(T3,A,T56,F25.8)') "LRLOSC| XC atomic grid: electrons per cell", nel
         END IF
         DEALLOCATE (rho4)
      ELSE
         CALL lrlosc_xc_pw_points(qs_env, xc_section, xyz, wts, fker, gga)
         npt = SIZE(wts)
      END IF

      rmax = MAXVAL(orb%radius) + MAXVAL([(NORM2(kp%ratom(:, i)), i=1, kp%natom)])
      DO ip = 1, npt
         rmax = MAX(rmax, MAXVAL(orb%radius) + NORM2(xyz(:, ip)) + MAXVAL([(NORM2(kp%ratom(:, i)), i=1, kp%natom)]))
      END DO
      CALL lrlosc_cells_within(kp%hmat, rmax, cells)

      ALLOCATE (my_charges(nlo))
      my_charges = 0.0_dp
      kappa_xc = z_zero
      ! batches of points are independent: every thread keeps its own buffers and partial sums
!$OMP PARALLEL DEFAULT(NONE) &
!$OMP SHARED(npt, nk, nao, nlo, kp, orb, cells, xyz, wts, gga, c_lo, fker, kappa_xc, my_charges) &
!$OMP PRIVATE(ib, nb, ik, ix, iy, o, i, iq, ikq, ip, ao, lo, rq, frho, kxc_loc, chg_loc)
      ALLOCATE (ao(batch_size, nao, 4), lo(4*batch_size, nlo, nk), rq(4*batch_size, nlo), &
                frho(4*batch_size, nlo), kxc_loc(nlo, nlo, nk), chg_loc(nlo))
      kxc_loc = z_zero
      chg_loc = 0.0_dp
!$OMP DO SCHEDULE(DYNAMIC)
      DO ib = 1, npt, batch_size
         nb = MIN(batch_size, npt - ib + 1)
         ! LO values and gradients at every k: lo((x-1)*batch + p, i, k)
         lo = z_zero
         DO ik = 1, nk
            CALL lrlosc_bloch_ao(kp, orb, cells, xyz(:, ib:ib + nb - 1), kp%xkp(:, ik), gga, ao)
            DO ix = 1, 4
               IF (ix > 1 .AND. .NOT. gga) EXIT
               o = (ix - 1)*batch_size
               CALL zmm('N', 'N', ao(1:nb, :, ix), c_lo(:, :, ik), lo(o + 1:o + nb, :, ik))
            END DO
            DO i = 1, nlo
               chg_loc(i) = chg_loc(i) + SUM(wts(ib:ib + nb - 1)*ABS(lo(1:nb, i, ik))**2)/REAL(nk, dp)
            END DO
         END DO
         DO iq = 1, nk
            ! rho_i^q and its gradient: rq((x-1)*batch + p, i)
            rq = z_zero
            DO ik = 1, nk
               ikq = kp%kpq(ik, iq)
               rq(1:nb, :) = rq(1:nb, :) + CONJG(lo(1:nb, :, ik))*lo(1:nb, :, ikq)
               IF (gga) THEN
                  DO ix = 2, 4
                     o = (ix - 1)*batch_size
                     rq(o + 1:o + nb, :) = rq(o + 1:o + nb, :) + &
                                           CONJG(lo(o + 1:o + nb, :, ik))*lo(1:nb, :, ikq) + &
                                           CONJG(lo(1:nb, :, ik))*lo(o + 1:o + nb, :, ikq)
                  END DO
               END IF
            END DO
            rq = rq/REAL(nk, dp)
            ! weighted kernel times rho
            frho = z_zero
            DO ip = 1, nb
               DO ix = 1, 4
                  DO iy = 1, 4
                     IF (fker(ix, iy, ib + ip - 1) == 0.0_dp) CYCLE
                     frho((ix - 1)*batch_size + ip, :) = frho((ix - 1)*batch_size + ip, :) + &
                                                         wts(ib + ip - 1)*fker(ix, iy, ib + ip - 1)* &
                                                         rq((iy - 1)*batch_size + ip, :)
                  END DO
               END DO
            END DO
            CALL zmm('C', 'N', rq, frho, kxc_loc(:, :, iq), beta=z_one)
         END DO
      END DO
!$OMP END DO
!$OMP CRITICAL(lrlosc_xc_add)
      kappa_xc = kappa_xc + kxc_loc
      my_charges = my_charges + chg_loc
!$OMP END CRITICAL(lrlosc_xc_add)
      DEALLOCATE (ao, lo, rq, frho, kxc_loc, chg_loc)
!$OMP END PARALLEL
      CALL para_env%sum(kappa_xc)
      CALL para_env%sum(my_charges)
      DO iq = 1, nk
         kappa_xc(:, :, iq) = 0.5_dp*(kappa_xc(:, :, iq) + CONJG(TRANSPOSE(kappa_xc(:, :, iq))))
      END DO
      IF (PRESENT(charges)) charges(:) = my_charges

      DEALLOCATE (xyz, wts, fker, cells, my_charges)
      CALL timestop(handle)
   END SUBROUTINE lrlosc_xc_curvature

! **************************************************************************************************
!> \brief Points of the CP2K plane-wave grid, weights dvol and the kernel of the SCF density
!> \param qs_env ...
!> \param xc_section ...
!> \param xyz ...
!> \param wts ...
!> \param fker ...
!> \param gga ...
!> \param rho4 optional (4, npt): rho_a and the grad rho_a of the XC module at the points
!> \param rho_ext optional density instead of the Quickstep one (the parent density in force runs)
! **************************************************************************************************
   SUBROUTINE lrlosc_xc_pw_points(qs_env, xc_section, xyz, wts, fker, gga, rho4, rho_ext)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(section_vals_type), POINTER                   :: xc_section
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: xyz
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: wts
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: fker
      LOGICAL, INTENT(OUT)                               :: gga
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :), &
         OPTIONAL                                        :: rho4
      TYPE(qs_rho_type), OPTIONAL, POINTER               :: rho_ext

      INTEGER                                            :: i, ip, j, k, m, npt
      INTEGER, DIMENSION(2, 3)                           :: bo
      REAL(KIND=dp)                                      :: drho_cut
      REAL(KIND=dp), DIMENSION(3)                        :: gvec
      REAL(KIND=dp), DIMENSION(nderiv)                   :: v
      REAL(KIND=dp), DIMENSION(:, :, :), POINTER         :: norm_drhoa
      TYPE(cp_3d_r_cp_type), DIMENSION(3)                :: drhoa
      TYPE(deriv_ptr_type), DIMENSION(nderiv)            :: d
      TYPE(pw_env_type), POINTER                         :: pw_env
      TYPE(pw_pool_type), POINTER                        :: pw_pool
      TYPE(pw_r3d_rs_type), DIMENSION(:), POINTER        :: rho_r, rho_r2
      TYPE(pw_r3d_rs_type), POINTER                      :: weights
      TYPE(qs_rho_type), POINTER                         :: rho
      TYPE(xc_derivative_set_type)                       :: deriv_set
      TYPE(xc_rho_set_type)                              :: rho_set

      NULLIFY (pw_env, pw_pool, rho_r, rho, weights, norm_drhoa)
      CALL get_qs_env(qs_env, pw_env=pw_env, rho=rho)
      IF (PRESENT(rho_ext)) rho => rho_ext
      CALL pw_env_get(pw_env, auxbas_pw_pool=pw_pool)
      CALL qs_rho_get(rho, rho_r=rho_r)
      ! spin-polarized parent density rho_a = rho_b = rho/2 and its second derivatives
      ALLOCATE (rho_r2(2))
      DO i = 1, 2
         CALL pw_pool%create_pw(rho_r2(i))
         CALL pw_copy(rho_r(1), rho_r2(i))
         CALL pw_scale(rho_r2(i), 0.5_dp)
      END DO
      CALL xc_prep_2nd_deriv(deriv_set, rho_set, rho_r2, pw_pool, weights, xc_section)
      CALL get_derivs(deriv_set, d, gga)
      CALL xc_rho_set_get(rho_set, drho_cutoff=drho_cut)
      IF (gga) CALL xc_rho_set_get(rho_set, drhoa=drhoa, norm_drhoa=norm_drhoa)

      bo = rho_r(1)%pw_grid%bounds_local
      npt = PRODUCT(bo(2, :) - bo(1, :) + 1)
      ALLOCATE (xyz(3, npt), wts(npt), fker(4, 4, npt))
      IF (PRESENT(rho4)) ALLOCATE (rho4(4, npt))
      wts(:) = rho_r(1)%pw_grid%dvol
      ip = 0
      DO k = bo(1, 3), bo(2, 3)
         DO j = bo(1, 2), bo(2, 2)
            DO i = bo(1, 1), bo(2, 1)
               ip = ip + 1
               ! grid point r = dh (index - global lower bound), as everywhere in CP2K
               xyz(:, ip) = MATMUL(rho_r(1)%pw_grid%dh, REAL([i, j, k] - rho_r(1)%pw_grid%bounds(1, :), dp))
               v = 0.0_dp
               DO m = 1, nderiv
                  IF (ASSOCIATED(d(m)%p)) v(m) = d(m)%p(i, j, k)
               END DO
               gvec = 0.0_dp
               IF (gga) gvec = [drhoa(1)%array(i, j, k), drhoa(2)%array(i, j, k), drhoa(3)%array(i, j, k)]
               CALL assemble_kernel(v, gvec, drho_cut, gga, fker(:, :, ip))
               IF (PRESENT(rho4)) rho4(:, ip) = [rho_r2(1)%array(i, j, k), gvec]
            END DO
         END DO
      END DO
      CALL xc_rho_set_release(rho_set, pw_pool)
      CALL xc_dset_release(deriv_set)
      DO i = 1, 2
         CALL pw_pool%give_back_pw(rho_r2(i))
      END DO
      DEALLOCATE (rho_r2)
   END SUBROUTINE lrlosc_xc_pw_points

! **************************************************************************************************
!> \brief Derivative arrays of the kernel: (ra,ra) (ra,r) (r,r) (ra,ga) (r,ga) (ra,g) (r,g) (ga,ga)
!>        (ga,g) (g,g) (ga) (g), with r = rho, ra = rho_a, g = |grad rho|, ga = |grad rho_a|
!> \param deriv_set ...
!> \param d ...
!> \param gga ...
! **************************************************************************************************
   SUBROUTINE get_derivs(deriv_set, d, gga)
      TYPE(xc_derivative_set_type), INTENT(IN)           :: deriv_set
      TYPE(deriv_ptr_type), DIMENSION(nderiv)            :: d
      LOGICAL, INTENT(OUT)                               :: gga

      INTEGER                                            :: i

      CALL get_deriv(deriv_set, [deriv_rhoa, deriv_rhoa], d(1)%p)
      CALL get_deriv(deriv_set, [deriv_rhoa, deriv_rho], d(2)%p)
      CALL get_deriv(deriv_set, [deriv_rho, deriv_rho], d(3)%p)
      CALL get_deriv(deriv_set, [deriv_rhoa, deriv_norm_drhoa], d(4)%p)
      CALL get_deriv(deriv_set, [deriv_rho, deriv_norm_drhoa], d(5)%p)
      CALL get_deriv(deriv_set, [deriv_rhoa, deriv_norm_drho], d(6)%p)
      CALL get_deriv(deriv_set, [deriv_rho, deriv_norm_drho], d(7)%p)
      CALL get_deriv(deriv_set, [deriv_norm_drhoa, deriv_norm_drhoa], d(8)%p)
      CALL get_deriv(deriv_set, [deriv_norm_drhoa, deriv_norm_drho], d(9)%p)
      CALL get_deriv(deriv_set, [deriv_norm_drho, deriv_norm_drho], d(10)%p)
      CALL get_deriv(deriv_set, [deriv_norm_drhoa], d(11)%p)
      CALL get_deriv(deriv_set, [deriv_norm_drho], d(12)%p)
      gga = .FALSE.
      DO i = 4, nderiv
         IF (ASSOCIATED(d(i)%p)) gga = .TRUE.
      END DO
   END SUBROUTINE get_derivs

! **************************************************************************************************
!> \brief alpha-alpha kernel in (rho_a, d_x rho_a, d_y rho_a, d_z rho_a) from the derivative values v
!>        (after divide_by_norm_drho) and grad rho_a at one point
!> \param v ...
!> \param gvec ...
!> \param drho_cut ...
!> \param gga ...
!> \param f ...
! **************************************************************************************************
   PURE SUBROUTINE assemble_kernel(v, gvec, drho_cut, gga, f)
      REAL(KIND=dp), DIMENSION(nderiv), INTENT(IN)       :: v
      REAL(KIND=dp), DIMENSION(3), INTENT(IN)            :: gvec
      REAL(KIND=dp), INTENT(IN)                          :: drho_cut
      LOGICAL, INTENT(IN)                                :: gga
      REAL(KIND=dp), DIMENSION(4, 4), INTENT(OUT)        :: f

      INTEGER                                            :: x, y
      REAL(KIND=dp)                                      :: e_g, e_ga, e_gag, e_gaga, e_gg, ga, gae, &
                                                            gt, gte, r_g, r_ga
      REAL(KIND=dp), DIMENSION(3)                        :: na

      f = 0.0_dp
      ! d rho_a = d rho = delta
      f(1, 1) = v(1) + 2.0_dp*v(2) + v(3)
      IF (.NOT. gga) RETURN
      ga = NORM2(gvec)
      ! closed shell: grad rho = 2 grad rho_a, so both unit vectors coincide
      gt = 2.0_dp*ga
      ! the derivatives were divided once per gradient variable by MAX(|grad|, cutoff)
      ! (divide_by_norm_drho); undo exactly that. The first derivatives are needed as e_g/g, whose
      ! limit 2 de/dsigma stays finite for a vanishing gradient (e.g. at a nucleus).
      gae = MAX(ga, drho_cut)
      gte = MAX(gt, drho_cut)
      IF (ga > 0.0_dp) THEN
         e_ga = v(11)*gae/ga
         e_g = v(12)*gte/gt
      ELSE
         e_ga = 0.0_dp
         e_g = 0.0_dp
      END IF
      DO x = 1, 3
         f(x + 1, x + 1) = e_ga + e_g
      END DO
      IF (ga <= 0.0_dp) RETURN
      na = gvec/ga
      r_ga = (v(4) + v(5))*gae
      r_g = (v(6) + v(7))*gte
      e_gaga = v(8)*gae*gae
      e_gag = v(9)*gae*gte
      e_gg = v(10)*gte*gte
      DO x = 1, 3
         f(1, x + 1) = (r_ga + r_g)*na(x)
         f(x + 1, 1) = f(1, x + 1)
         DO y = 1, 3
            f(x + 1, y + 1) = f(x + 1, y + 1) + (e_gaga + 2.0_dp*e_gag + e_gg - e_ga - e_g)*na(x)*na(y)
         END DO
      END DO
   END SUBROUTINE assemble_kernel

! **************************************************************************************************
!> \brief Kernel at arbitrary points from rho_a and grad rho_a, using the CP2K functionals on a
!>        point-list density set (the GAPW atom-grid route of the XC module)
!> \param xc_section ...
!> \param rho4 (4, npt): rho_a, d_x, d_y, d_z rho_a
!> \param fker ...
!> \param gga ...
! **************************************************************************************************
   SUBROUTINE lrlosc_xc_point_kernel(xc_section, rho4, fker, gga)
      TYPE(section_vals_type), POINTER                   :: xc_section
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: rho4
      REAL(KIND=dp), DIMENSION(:, :, :), INTENT(OUT)     :: fker
      LOGICAL, INTENT(OUT)                               :: gga

      INTEGER                                            :: ip, ispin, m, npt
      INTEGER, DIMENSION(2, 3)                           :: bo
      REAL(KIND=dp)                                      :: density_cut, drho_cut, tau_cut
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: rho, tau
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :, :)  :: drho
      REAL(KIND=dp), DIMENSION(nderiv)                   :: v
      TYPE(deriv_ptr_type), DIMENSION(nderiv)            :: d
      TYPE(section_vals_type), POINTER                   :: xc_fun_section
      TYPE(xc_derivative_set_type)                       :: deriv_set
      TYPE(xc_rho_cflags_type)                           :: needs
      TYPE(xc_rho_set_type)                              :: rho_set

      npt = SIZE(rho4, 2)
      ! with no local points a single dummy point keeps the GGA flag consistent over the ranks
      xc_fun_section => section_vals_get_subs_vals(xc_section, "XC_FUNCTIONAL")
      CALL section_vals_val_get(xc_section, "DENSITY_CUTOFF", r_val=density_cut)
      CALL section_vals_val_get(xc_section, "GRADIENT_CUTOFF", r_val=drho_cut)
      CALL section_vals_val_get(xc_section, "TAU_CUTOFF", r_val=tau_cut)
      needs = xc_functionals_get_needs(xc_fun_section, lsd=.TRUE., calc_potential=.TRUE.)
      bo(1, :) = 1
      bo(2, :) = [MAX(npt, 1), 1, 1]
      CALL xc_dset_create(deriv_set, local_bounds=bo)
      CALL xc_rho_set_create(rho_set, bo, rho_cutoff=density_cut, drho_cutoff=drho_cut, tau_cutoff=tau_cut)
      CALL xc_rho_set_atom_update(rho_set, needs, 2, bo)
      ALLOCATE (rho(bo(2, 1), 1, 2), drho(4, bo(2, 1), 1, 2), tau(bo(2, 1), 1, 2))
      rho = 0.0_dp
      drho = 0.0_dp
      tau = 0.0_dp
      DO ispin = 1, 2
         rho(1:npt, 1, ispin) = rho4(1, 1:npt)
         drho(1:3, 1:npt, 1, ispin) = rho4(2:4, 1:npt)
         DO ip = 1, npt
            drho(4, ip, 1, ispin) = NORM2(rho4(2:4, ip))
         END DO
      END DO
      CALL fill_rho_set(rho_set, .TRUE., 2, needs, rho, drho, tau, bo(2, 1), 1)
      CALL xc_functionals_eval(xc_fun_section, .TRUE., rho_set, deriv_set, 2)
      CALL divide_by_norm_drho(deriv_set, rho_set, .TRUE.)
      CALL get_derivs(deriv_set, d, gga)
      DO ip = 1, npt
         v = 0.0_dp
         DO m = 1, nderiv
            IF (ASSOCIATED(d(m)%p)) v(m) = d(m)%p(ip, 1, 1)
         END DO
         CALL assemble_kernel(v, rho4(2:4, ip), drho_cut, gga, fker(:, :, ip))
      END DO
      DEALLOCATE (rho, drho, tau)
      CALL xc_rho_set_release(rho_set)
      CALL xc_dset_release(deriv_set)
   END SUBROUTINE lrlosc_xc_point_kernel

! **************************************************************************************************
!> \brief Parent alpha density rho_a = (1/Nk) sum_k sum_occ |psi|^2 and its gradient at points
!> \param kp ...
!> \param orb ...
!> \param xyz ...
!> \param rho4 (4, npt)
! **************************************************************************************************
   SUBROUTINE lrlosc_xc_density_on_points(kp, orb, xyz, rho4)
      TYPE(lrlosc_kp_type), INTENT(IN)                   :: kp
      TYPE(lrlosc_basis_type), INTENT(IN)                :: orb
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: xyz
      REAL(KIND=dp), DIMENSION(:, :), INTENT(OUT)        :: rho4

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: psi
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)  :: ao
      INTEGER                                            :: i, ib, ik, ix, nb, nocc, npt
      INTEGER, ALLOCATABLE, DIMENSION(:, :)              :: cells
      REAL(KIND=dp)                                      :: rmax

      npt = SIZE(xyz, 2)
      nocc = kp%nocc
      rho4 = 0.0_dp
      IF (npt == 0) RETURN
      rmax = MAXVAL(orb%radius) + MAXVAL([(NORM2(xyz(:, i)), i=1, npt)]) + &
             MAXVAL([(NORM2(kp%ratom(:, i)), i=1, kp%natom)])
      CALL lrlosc_cells_within(kp%hmat, rmax, cells)
!$OMP PARALLEL DEFAULT(NONE) SHARED(npt, kp, orb, cells, xyz, rho4, nocc) &
!$OMP PRIVATE(ib, nb, ik, ix, ao, psi)
      ALLOCATE (ao(batch_size, kp%nao, 4), psi(batch_size*4, nocc))
!$OMP DO SCHEDULE(DYNAMIC)
      DO ib = 1, npt, batch_size
         nb = MIN(batch_size, npt - ib + 1)
         DO ik = 1, kp%nk
            CALL lrlosc_bloch_ao(kp, orb, cells, xyz(:, ib:ib + nb - 1), kp%xkp(:, ik), .TRUE., ao)
            DO ix = 1, 4
               CALL zmm('N', 'N', ao(1:nb, :, ix), kp%c(:, 1:nocc, ik), &
                        psi((ix - 1)*batch_size + 1:(ix - 1)*batch_size + nb, :))
            END DO
            ! closed shell: occupation 2, i.e. one alpha electron per occupied band
            rho4(1, ib:ib + nb - 1) = rho4(1, ib:ib + nb - 1) + &
                                      SUM(ABS(psi(1:nb, :))**2, DIM=2)/REAL(kp%nk, dp)
            DO ix = 2, 4
               rho4(ix, ib:ib + nb - 1) = rho4(ix, ib:ib + nb - 1) + 2.0_dp* &
                                          SUM(REAL(CONJG(psi(1:nb, :))* &
                                                   psi((ix - 1)*batch_size + 1:(ix - 1)*batch_size + nb, :), dp), &
                                              DIM=2)/REAL(kp%nk, dp)
            END DO
         END DO
      END DO
!$OMP END DO
      DEALLOCATE (ao, psi)
!$OMP END PARALLEL
      DEALLOCATE (cells)
   END SUBROUTINE lrlosc_xc_density_on_points

! **************************************************************************************************
!> \brief Becke-partitioned atomic quadrature of one cell: for every atom of the home cell a radial
!>        Gauss-Chebyshev (second kind, Becke mapping r = R (1+x)/(1-x)) times Lebedev grid; the
!>        fuzzy-cell weights include all periodic images. Points are distributed over the ranks.
!> \param kp ...
!> \param para_env ...
!> \param nrad ...
!> \param nang ...
!> \param rcut_ao radial extent of every atomic grid (largest AO radius)
!> \param xyz ...
!> \param wts ...
!> \param owner optional: home-cell atom each point is attached to (it moves with that atom)
!> \param fval optional integrand values at this rank's points (same order); with grad, accumulates
!>        sum_p fval_p d w_p / d R_atom, the point positions moving with their owner atoms
!> \param grad (3, natom)
! **************************************************************************************************
   SUBROUTINE lrlosc_xc_atomic_points(kp, para_env, nrad, nang, rcut_ao, xyz, wts, owner, fval, grad)
      TYPE(lrlosc_kp_type), INTENT(IN)                   :: kp
      TYPE(mp_para_env_type), POINTER                    :: para_env
      INTEGER, INTENT(IN)                                :: nrad, nang
      REAL(KIND=dp), INTENT(IN)                          :: rcut_ao
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: xyz
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: wts
      INTEGER, ALLOCATABLE, DIMENSION(:), OPTIONAL       :: owner
      REAL(KIND=dp), DIMENSION(:), INTENT(IN), OPTIONAL  :: fval
      REAL(KIND=dp), DIMENSION(:, :), INTENT(INOUT), &
         OPTIONAL                                        :: grad

      REAL(KIND=dp), PARAMETER                           :: rmap = 1.0_dp, wtiny = 1.0E-16_dp

      INTEGER                                            :: c, cc, dd, i, iang, iat, icell, icount, &
                                                            il, img, ir, n, na, ncand, nimg, pass
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: cand
      INTEGER, ALLOCATABLE, DIMENSION(:, :)              :: cells
      REAL(KIND=dp)                                      :: dc, mu, pa, psum, q, rcut, rimg, rsw1, &
                                                            rsw2, t, theta, wr, x
      LOGICAL                                            :: do_force
      INTEGER                                            :: ac, ad, ee, icen
      REAL(KIND=dp)                                      :: coef, rcd, w0
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: dist, dsig, pc, qc, rr, sig, wrad
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: dpa, dpc, dps, rimgs, smat
      REAL(KIND=dp), DIMENSION(3)                        :: dmu_c, dmu_d, dmu_r, ecd, r, uc, ud

      ! radial quadrature for int_0^inf g(r) r^2 dr
      ALLOCATE (rr(nrad), wrad(nrad))
      DO ir = 1, nrad
         theta = REAL(ir, dp)*pi/REAL(nrad + 1, dp)
         x = COS(theta)
         rr(ir) = rmap*(1.0_dp + x)/(1.0_dp - x)
         wrad(ir) = pi/REAL(nrad + 1, dp)*SIN(theta)*rr(ir)**2*2.0_dp*rmap/(1.0_dp - x)**2
      END DO
      il = get_number_of_lebedev_grid(n=nang)
      na = lebedev_grid(il)%n

      ! The quadrature is a smooth function of the atoms (needed for forces): fixed radial extent
      ! rcut (largest AO radius), and each image's fuzzy cell switched off smoothly (C2) between
      ! rsw1 and rsw2 = rcut from the point instead of a hard neighbour cut.
      rcut = rcut_ao
      rsw2 = rcut
      rsw1 = 0.6_dp*rcut
      rimg = rsw2 + rcut + MAXVAL([(NORM2(kp%ratom(:, i)), i=1, kp%natom)])
      CALL lrlosc_cells_within(kp%hmat, rimg, cells)
      nimg = kp%natom*SIZE(cells, 2)
      ALLOCATE (rimgs(3, nimg), dist(nimg), cand(nimg), pc(nimg), qc(nimg), sig(nimg), dsig(nimg), smat(1, 1))
      img = 0
      DO icell = 1, SIZE(cells, 2)
         DO c = 1, kp%natom
            img = img + 1
            rimgs(:, img) = kp%ratom(:, c) + MATMUL(kp%hmat, REAL(cells(:, icell), dp))
         END DO
      END DO

      do_force = PRESENT(fval) .AND. PRESENT(grad)
      IF (do_force) ALLOCATE (dpa(3, kp%natom), dps(3, kp%natom), dpc(3, kp%natom))
      DO pass = 1, 2
         n = 0
         icount = 0
         DO iat = 1, kp%natom
            DO ir = 1, nrad
               IF (rr(ir) > rcut) CYCLE
               DO iang = 1, na
                  icount = icount + 1
                  IF (MODULO(icount - 1, para_env%num_pe) /= para_env%mepos) CYCLE
                  r = kp%ratom(:, iat) + rr(ir)*lebedev_grid(il)%r(:, iang)
                  ! fuzzy cells P_c = sig(|r-R_c|) prod_d s(mu_cd) over the images within the switch
                  ! radius; the centre atom is image "iat" of cell 0
                  ncand = 0
                  icen = 0
                  DO img = 1, nimg
                     dc = NORM2(r - rimgs(:, img))
                     IF (dc >= rsw2) CYCLE
                     ncand = ncand + 1
                     cand(ncand) = img
                     dist(ncand) = dc
                     t = MAX(0.0_dp, (dc - rsw1)/(rsw2 - rsw1))
                     sig(ncand) = 1.0_dp - t**3*(10.0_dp - 15.0_dp*t + 6.0_dp*t**2)
                     dsig(ncand) = -30.0_dp*t**2*(1.0_dp - t)**2/(rsw2 - rsw1)
                     IF (NORM2(rimgs(:, img) - kp%ratom(:, iat)) < 1.0E-10_dp) icen = ncand
                  END DO
                  IF (icen == 0) CYCLE
                  IF (SIZE(smat, 1) < ncand) THEN
                     DEALLOCATE (smat)
                     ALLOCATE (smat(ncand, ncand))
                  END IF
                  psum = 0.0_dp
                  DO cc = 1, ncand
                     q = 1.0_dp
                     DO dd = 1, ncand
                        IF (dd == cc) CYCLE
                        mu = (dist(cc) - dist(dd))/NORM2(rimgs(:, cand(cc)) - rimgs(:, cand(dd)))
                        smat(cc, dd) = becke_s(mu)
                        q = q*smat(cc, dd)
                     END DO
                     qc(cc) = q
                     pc(cc) = sig(cc)*q
                     psum = psum + pc(cc)
                  END DO
                  pa = pc(icen)
                  IF (psum <= 0.0_dp .OR. pa <= 0.0_dp) CYCLE
                  w0 = wrad(ir)*4.0_dp*pi*lebedev_grid(il)%w(iang)
                  wr = w0*pa/psum
                  IF (wr < wtiny) CYCLE
                  n = n + 1
                  IF (pass == 2) THEN
                     xyz(:, n) = r
                     wts(n) = wr
                     IF (PRESENT(owner)) owner(n) = iat
                     IF (do_force) THEN
                        ! w = w0 P_A / sum_c P_c, mu_cd = (|r-R_c| - |r-R_d|)/|R_c-R_d|;
                        ! r moves with atom iat, image R_c with its atom
                        dps = 0.0_dp
                        dpa = 0.0_dp
                        DO cc = 1, ncand
                           dpc = 0.0_dp
                           ac = MODULO(cand(cc) - 1, kp%natom) + 1
                           uc = (r - rimgs(:, cand(cc)))/dist(cc)
                           DO dd = 1, ncand
                              IF (dd == cc) CYCLE
                              ad = MODULO(cand(dd) - 1, kp%natom) + 1
                              ! prod_{e /= c, d} s(mu_ce)
                              IF (smat(cc, dd) > 1.0E-100_dp) THEN
                                 coef = qc(cc)/smat(cc, dd)
                              ELSE
                                 coef = 1.0_dp
                                 DO ee = 1, ncand
                                    IF (ee == cc .OR. ee == dd) CYCLE
                                    coef = coef*smat(cc, ee)
                                 END DO
                              END IF
                              IF (coef == 0.0_dp) CYCLE
                              ecd = rimgs(:, cand(cc)) - rimgs(:, cand(dd))
                              rcd = NORM2(ecd)
                              ecd = ecd/rcd
                              mu = (dist(cc) - dist(dd))/rcd
                              coef = coef*becke_ds(mu)*sig(cc)
                              ud = (r - rimgs(:, cand(dd)))/dist(dd)
                              dmu_r = (uc - ud)/rcd
                              dmu_c = -uc/rcd - mu*ecd/rcd
                              dmu_d = ud/rcd + mu*ecd/rcd
                              dpc(:, iat) = dpc(:, iat) + coef*dmu_r
                              dpc(:, ac) = dpc(:, ac) + coef*dmu_c
                              dpc(:, ad) = dpc(:, ad) + coef*dmu_d
                           END DO
                           ! switch: d sig = sig' (u_c . dr - u_c . dR_c)
                           dpc(:, iat) = dpc(:, iat) + qc(cc)*dsig(cc)*uc
                           dpc(:, ac) = dpc(:, ac) - qc(cc)*dsig(cc)*uc
                           dps = dps + dpc
                           IF (icen == cc) dpa = dpc
                        END DO
                        grad(:, :) = grad + fval(n)*w0*(dpa*psum - pa*dps)/psum**2
                     END IF
                  END IF
               END DO
            END DO
         END DO
         IF (pass == 1) THEN
            IF (ALLOCATED(xyz)) DEALLOCATE (xyz)
            IF (ALLOCATED(wts)) DEALLOCATE (wts)
            ALLOCATE (xyz(3, n), wts(n))
            IF (PRESENT(owner)) THEN
               IF (ALLOCATED(owner)) DEALLOCATE (owner)
               ALLOCATE (owner(n))
            END IF
            IF (do_force) THEN
               IF (SIZE(fval) /= n) CALL cp_abort(__LOCATION__, "lrLOSC2 XC grid: point set changed")
            END IF
         END IF
      END DO
      IF (do_force) DEALLOCATE (dpa, dps, dpc)
      DEALLOCATE (rr, wrad, cells, rimgs, dist, cand, pc, qc, sig, dsig, smat)
   CONTAINS
      PURE FUNCTION becke_s(m) RESULT(s)
         REAL(KIND=dp), INTENT(IN)                       :: m
         REAL(KIND=dp)                                   :: s

         REAL(KIND=dp)                                   :: f

         f = 1.5_dp*m - 0.5_dp*m**3
         f = 1.5_dp*f - 0.5_dp*f**3
         f = 1.5_dp*f - 0.5_dp*f**3
         s = 0.5_dp*(1.0_dp - f)
      END FUNCTION becke_s
      PURE FUNCTION becke_ds(m) RESULT(ds)
         REAL(KIND=dp), INTENT(IN)                       :: m
         REAL(KIND=dp)                                   :: ds

         REAL(KIND=dp)                                   :: f1, f2

         f1 = 1.5_dp*m - 0.5_dp*m**3
         f2 = 1.5_dp*f1 - 0.5_dp*f1**3
         ds = -0.5_dp*(1.5_dp - 1.5_dp*f2**2)*(1.5_dp - 1.5_dp*f1**2)*(1.5_dp - 1.5_dp*m**2)
      END FUNCTION becke_ds
   END SUBROUTINE lrlosc_xc_atomic_points

! **************************************************************************************************
!> \brief Pointer to a derivative array of the set, or NULL
!> \param deriv_set ...
!> \param desc ...
!> \param p ...
! **************************************************************************************************
   SUBROUTINE get_deriv(deriv_set, desc, p)
      TYPE(xc_derivative_set_type), INTENT(IN)           :: deriv_set
      INTEGER, DIMENSION(:), INTENT(IN)                  :: desc
      REAL(KIND=dp), DIMENSION(:, :, :), POINTER         :: p

      TYPE(xc_derivative_type), POINTER                  :: deriv

      NULLIFY (p)
      deriv => xc_dset_get_derivative(deriv_set, desc)
      IF (ASSOCIATED(deriv)) CALL xc_derivative_get(deriv, deriv_data=p)
   END SUBROUTINE get_deriv

! **************************************************************************************************
!> \brief Lattice vectors T with |h T| <= rmax
!> \param hmat ...
!> \param rmax ...
!> \param cells ...
! **************************************************************************************************
   SUBROUTINE lrlosc_cells_within(hmat, rmax, cells)
      REAL(KIND=dp), DIMENSION(3, 3), INTENT(IN)         :: hmat
      REAL(KIND=dp), INTENT(IN)                          :: rmax
      INTEGER, ALLOCATABLE, DIMENSION(:, :)              :: cells

      INTEGER                                            :: i, ix, iy, iz, n, pass
      INTEGER, DIMENSION(3)                              :: nmax
      REAL(KIND=dp)                                      :: deth
      REAL(KIND=dp), DIMENSION(3)                        :: c

      deth = ABS(hmat(1, 1)*(hmat(2, 2)*hmat(3, 3) - hmat(3, 2)*hmat(2, 3)) - &
                 hmat(1, 2)*(hmat(2, 1)*hmat(3, 3) - hmat(3, 1)*hmat(2, 3)) + &
                 hmat(1, 3)*(hmat(2, 1)*hmat(3, 2) - hmat(3, 1)*hmat(2, 2)))
      DO i = 1, 3
         c = cross(hmat(:, MODULO(i, 3) + 1), hmat(:, MODULO(i + 1, 3) + 1))
         nmax(i) = CEILING(rmax*NORM2(c)/deth) + 1
      END DO
      DO pass = 1, 2
         n = 0
         DO ix = -nmax(1), nmax(1)
            DO iy = -nmax(2), nmax(2)
               DO iz = -nmax(3), nmax(3)
                  IF (NORM2(MATMUL(hmat, REAL([ix, iy, iz], dp))) > rmax) CYCLE
                  n = n + 1
                  IF (pass == 2) cells(:, n) = [ix, iy, iz]
               END DO
            END DO
         END DO
         IF (pass == 1) ALLOCATE (cells(3, n))
      END DO
   CONTAINS
      PURE FUNCTION cross(a, b) RESULT(cc)
         REAL(KIND=dp), DIMENSION(3), INTENT(IN)         :: a, b
         REAL(KIND=dp), DIMENSION(3)                     :: cc

         cc = [a(2)*b(3) - a(3)*b(2), a(3)*b(1) - a(1)*b(3), a(1)*b(2) - a(2)*b(1)]
      END FUNCTION cross
   END SUBROUTINE lrlosc_cells_within

! **************************************************************************************************
!> \brief Bloch AOs phi_k,mu(r) = sum_T exp(2 pi i k.T) chi_mu(r - R_mu - h T) and gradients at
!>        Cartesian points
!> \param kp ...
!> \param orb ...
!> \param cells lattice vectors T covering |r - R_mu - h T| <= radius for all points
!> \param xyz (3, np) Cartesian points
!> \param xk ...
!> \param do_grad ...
!> \param ao (batch, nao, 4): value, d/dx, d/dy, d/dz
!> \param hess optional (batch, nao, 6): xx, xy, xz, yy, yz, zz
! **************************************************************************************************
   SUBROUTINE lrlosc_bloch_ao(kp, orb, cells, xyz, xk, do_grad, ao, hess)
      TYPE(lrlosc_kp_type), INTENT(IN)                   :: kp
      TYPE(lrlosc_basis_type), INTENT(IN)                :: orb
      INTEGER, DIMENSION(:, :), INTENT(IN)               :: cells
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: xyz
      REAL(KIND=dp), DIMENSION(3), INTENT(IN)            :: xk
      LOGICAL, INTENT(IN)                                :: do_grad
      COMPLEX(KIND=dp), DIMENSION(:, :, :), INTENT(OUT)  :: ao
      COMPLEX(KIND=dp), DIMENSION(:, :, :), INTENT(OUT), &
         OPTIONAL                                        :: hess

      COMPLEX(KIND=dp)                                   :: phase
      INTEGER                                            :: iat, icell, ico, ip, ipgf, iset, isgf, &
                                                            l, lx, ly, lz, ncoa, nset, sgf0
      LOGICAL                                            :: do_hess
      REAL(KIND=dp)                                      :: az
      REAL(KIND=dp), DIMENSION(3)                        :: d1, d2, p0
      INTEGER, DIMENSION(:), POINTER                     :: lmax, lmin, npgf, nsgf_set
      INTEGER, DIMENSION(:, :), POINTER                  :: first_sgf
      REAL(KIND=dp)                                      :: ex, r2
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: prim
      REAL(KIND=dp), DIMENSION(0:14, 3)                  :: pw
      REAL(KIND=dp), DIMENSION(3)                        :: d, rc
      REAL(KIND=dp), DIMENSION(:), POINTER               :: set_radius
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: sphi, zet
      TYPE(gto_basis_set_type), POINTER                  :: basis

      ao = z_zero
      do_hess = PRESENT(hess)
      IF (do_hess) hess = z_zero
      DO iat = 1, kp%natom
         basis => orb%kinds(orb%kind_of(iat))%gto_basis_set
         CALL get_gto_basis_set(basis, lmax=lmax, lmin=lmin, npgf=npgf, nset=nset, nsgf_set=nsgf_set, &
                                first_sgf=first_sgf, sphi=sphi, zet=zet, set_radius=set_radius)
         DO icell = 1, SIZE(cells, 2)
            phase = EXP(CMPLX(0.0_dp, twopi*DOT_PRODUCT(xk, REAL(cells(:, icell), dp)), KIND=dp))
            rc = kp%ratom(:, iat) + MATMUL(kp%hmat, REAL(cells(:, icell), dp))
            DO ip = 1, SIZE(xyz, 2)
               d = xyz(:, ip) - rc
               r2 = SUM(d*d)
               IF (r2 > orb%radius(iat)**2) CYCLE
               DO iset = 1, nset
                  IF (r2 > set_radius(iset)**2) CYCLE
                  ncoa = npgf(iset)*ncoset(lmax(iset))
                  ALLOCATE (prim(ncoa, MERGE(10, 4, do_hess)))
                  prim = 0.0_dp
                  ! powers of the displacement
                  DO l = 0, 1
                     pw(l, :) = d**l
                  END DO
                  DO l = 2, lmax(iset) + 2
                     pw(l, :) = pw(l - 1, :)*d
                  END DO
                  DO ipgf = 1, npgf(iset)
                     ex = EXP(-zet(ipgf, iset)*r2)
                     DO l = lmin(iset), lmax(iset)
                        DO lx = 0, l
                           DO ly = 0, l - lx
                              lz = l - lx - ly
                              ico = (ipgf - 1)*ncoset(lmax(iset)) + coset(lx, ly, lz)
                              prim(ico, 1) = pw(lx, 1)*pw(ly, 2)*pw(lz, 3)*ex
                              IF (do_grad) THEN
                                 prim(ico, 2) = (dpow(lx, 1) - 2.0_dp*zet(ipgf, iset)*pw(lx + 1, 1))* &
                                                pw(ly, 2)*pw(lz, 3)*ex
                                 prim(ico, 3) = pw(lx, 1)*(dpow(ly, 2) - 2.0_dp*zet(ipgf, iset)*pw(ly + 1, 2))* &
                                                pw(lz, 3)*ex
                                 prim(ico, 4) = pw(lx, 1)*pw(ly, 2)* &
                                                (dpow(lz, 3) - 2.0_dp*zet(ipgf, iset)*pw(lz + 1, 3))*ex
                              END IF
                              IF (do_hess) THEN
                                 ! per direction: value, first and second derivative factors of x^l exp(-a x^2)
                                 az = zet(ipgf, iset)
                                 p0 = [pw(lx, 1), pw(ly, 2), pw(lz, 3)]
                                 d1 = [dpow(lx, 1) - 2.0_dp*az*pw(lx + 1, 1), dpow(ly, 2) - 2.0_dp*az*pw(ly + 1, 2), &
                                       dpow(lz, 3) - 2.0_dp*az*pw(lz + 1, 3)]
                                 d2 = [d2pow(lx, 1) - 2.0_dp*az*REAL(2*lx + 1, dp)*pw(lx, 1) + 4.0_dp*az*az*pw(lx + 2, 1), &
                                       d2pow(ly, 2) - 2.0_dp*az*REAL(2*ly + 1, dp)*pw(ly, 2) + 4.0_dp*az*az*pw(ly + 2, 2), &
                                       d2pow(lz, 3) - 2.0_dp*az*REAL(2*lz + 1, dp)*pw(lz, 3) + 4.0_dp*az*az*pw(lz + 2, 3)]
                                 prim(ico, 5) = d2(1)*p0(2)*p0(3)*ex
                                 prim(ico, 6) = d1(1)*d1(2)*p0(3)*ex
                                 prim(ico, 7) = d1(1)*p0(2)*d1(3)*ex
                                 prim(ico, 8) = p0(1)*d2(2)*p0(3)*ex
                                 prim(ico, 9) = p0(1)*d1(2)*d1(3)*ex
                                 prim(ico, 10) = p0(1)*p0(2)*d2(3)*ex
                              END IF
                           END DO
                        END DO
                     END DO
                  END DO
                  sgf0 = first_sgf(1, iset)
                  DO isgf = 1, nsgf_set(iset)
                     DO l = 1, 4
                        IF (l > 1 .AND. .NOT. do_grad) EXIT
                        ao(ip, orb%first(iat) + sgf0 + isgf - 2, l) = &
                           ao(ip, orb%first(iat) + sgf0 + isgf - 2, l) + &
                           phase*SUM(sphi(1:ncoa, sgf0 + isgf - 1)*prim(:, l))
                     END DO
                     IF (do_hess) THEN
                        DO l = 1, 6
                           hess(ip, orb%first(iat) + sgf0 + isgf - 2, l) = &
                              hess(ip, orb%first(iat) + sgf0 + isgf - 2, l) + &
                              phase*SUM(sphi(1:ncoa, sgf0 + isgf - 1)*prim(:, 4 + l))
                        END DO
                     END IF
                  END DO
                  DEALLOCATE (prim)
               END DO
            END DO
         END DO
      END DO
   CONTAINS
      PURE FUNCTION dpow(n, ix) RESULT(res)
         INTEGER, INTENT(IN)                             :: n, ix
         REAL(KIND=dp)                                   :: res

         IF (n == 0) THEN
            res = 0.0_dp
         ELSE
            res = REAL(n, dp)*pw(n - 1, ix)
         END IF
      END FUNCTION dpow
      PURE FUNCTION d2pow(n, ix) RESULT(res)
         INTEGER, INTENT(IN)                             :: n, ix
         REAL(KIND=dp)                                   :: res

         IF (n < 2) THEN
            res = 0.0_dp
         ELSE
            res = REAL(n*(n - 1), dp)*pw(n - 2, ix)
         END IF
      END FUNCTION d2pow
   END SUBROUTINE lrlosc_bloch_ao

END MODULE lrlosc_xc
