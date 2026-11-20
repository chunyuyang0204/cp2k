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
!> \par History
!>       2026.11 created
! **************************************************************************************************
MODULE lrlosc_xc

   USE basis_set_types,                 ONLY: get_gto_basis_set,&
                                              gto_basis_set_type
   USE cp_array_utils,                  ONLY: cp_3d_r_cp_type
   USE input_section_types,             ONLY: section_vals_get_subs_vals,&
                                              section_vals_type
   USE kinds,                           ONLY: dp
   USE lrlosc_integrals,                ONLY: lrlosc_basis_type
   USE lrlosc_linalg,                   ONLY: z_one,&
                                              z_zero,&
                                              zmm
   USE lrlosc_types,                    ONLY: lrlosc_kp_type
   USE mathconstants,                   ONLY: twopi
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
   USE xc,                              ONLY: xc_prep_2nd_deriv
   USE xc_derivative_desc,              ONLY: deriv_norm_drho,&
                                              deriv_norm_drhoa,&
                                              deriv_rho,&
                                              deriv_rhoa
   USE xc_derivative_set_types,         ONLY: xc_derivative_set_type,&
                                              xc_dset_get_derivative,&
                                              xc_dset_release
   USE xc_derivative_types,             ONLY: xc_derivative_get,&
                                              xc_derivative_type
   USE xc_rho_set_types,                ONLY: xc_rho_set_get,&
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

   PUBLIC :: lrlosc_xc_curvature, lrlosc_bloch_ao, lrlosc_cells_within

CONTAINS

! **************************************************************************************************
!> \brief kappa_xc(nlo, nlo, nq) of the localized orbitals c_lo(nao, nlo, nk)
!> \param qs_env ...
!> \param kp ...
!> \param orb ...
!> \param c_lo ...
!> \param kappa_xc ...
!> \param charges optional cell integrals (1/Nk) sum_k int |phi_k,i|^2 on the grid
! **************************************************************************************************
   SUBROUTINE lrlosc_xc_curvature(qs_env, kp, orb, c_lo, kappa_xc, charges)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(lrlosc_kp_type), INTENT(IN)                   :: kp
      TYPE(lrlosc_basis_type), INTENT(IN)                :: orb
      COMPLEX(KIND=dp), DIMENSION(:, :, :), INTENT(IN)   :: c_lo
      COMPLEX(KIND=dp), DIMENSION(:, :, :), INTENT(OUT)  :: kappa_xc
      REAL(KIND=dp), DIMENSION(:), INTENT(OUT), OPTIONAL :: charges

      CHARACTER(len=*), PARAMETER :: routineN = 'lrlosc_xc_curvature'

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: frho, rq
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)  :: ao, kxc_loc, lo
      INTEGER                                            :: handle, i, ib, ik, ikq, ip, iq, ix, iy, &
                                                            j, k, nao, nb, nk, nlo, npt, o
      INTEGER, ALLOCATABLE, DIMENSION(:, :)              :: cells, pts
      INTEGER, DIMENSION(2, 3)                           :: bo
      LOGICAL                                            :: gga
      REAL(KIND=dp)                                      :: drho_cut, dvol, rmax
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: chg_loc, my_charges
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: fker
      REAL(KIND=dp), DIMENSION(3, 3)                     :: dh
      REAL(KIND=dp), DIMENSION(:, :, :), POINTER         :: norm_drhoa
      TYPE(cp_3d_r_cp_type), DIMENSION(3)                :: drhoa
      TYPE(deriv_ptr_type), DIMENSION(nderiv)            :: d
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(pw_env_type), POINTER                         :: pw_env
      TYPE(pw_pool_type), POINTER                        :: pw_pool
      TYPE(pw_r3d_rs_type), DIMENSION(:), POINTER        :: rho_r, rho_r2
      TYPE(pw_r3d_rs_type), POINTER                      :: weights
      TYPE(qs_rho_type), POINTER                         :: rho
      TYPE(section_vals_type), POINTER                   :: input, xc_section
      TYPE(xc_derivative_set_type)                       :: deriv_set
      TYPE(xc_rho_set_type)                              :: rho_set

      CALL timeset(routineN, handle)
      NULLIFY (para_env, pw_env, pw_pool, rho_r, rho, input, xc_section, weights, norm_drhoa)
      CALL get_qs_env(qs_env, para_env=para_env, pw_env=pw_env, rho=rho, input=input)
      xc_section => section_vals_get_subs_vals(input, "DFT%XC")
      CALL pw_env_get(pw_env, auxbas_pw_pool=pw_pool)
      CALL qs_rho_get(rho, rho_r=rho_r)

      nk = kp%nk
      nao = kp%nao
      nlo = SIZE(c_lo, 2)

      ! spin-polarized parent density rho_a = rho_b = rho/2 and its second derivatives
      ALLOCATE (rho_r2(2))
      DO i = 1, 2
         CALL pw_pool%create_pw(rho_r2(i))
         CALL pw_copy(rho_r(1), rho_r2(i))
         CALL pw_scale(rho_r2(i), 0.5_dp)
      END DO
      CALL xc_prep_2nd_deriv(deriv_set, rho_set, rho_r2, pw_pool, weights, xc_section)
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
      CALL xc_rho_set_get(rho_set, drho_cutoff=drho_cut)
      IF (gga) CALL xc_rho_set_get(rho_set, drhoa=drhoa, norm_drhoa=norm_drhoa)

      bo = rho_r(1)%pw_grid%bounds_local
      dh = rho_r(1)%pw_grid%dh
      dvol = rho_r(1)%pw_grid%dvol

      ! local grid points and the 4 x 4 kernel at each of them
      npt = PRODUCT(bo(2, :) - bo(1, :) + 1)
      ALLOCATE (pts(3, npt), fker(4, 4, npt))
      ip = 0
      DO k = bo(1, 3), bo(2, 3)
         DO j = bo(1, 2), bo(2, 2)
            DO i = bo(1, 1), bo(2, 1)
               ip = ip + 1
               ! grid point r = dh (index - global lower bound), as everywhere in CP2K
               pts(:, ip) = [i, j, k] - rho_r(1)%pw_grid%bounds(1, :)
               CALL kernel_at(i, j, k, fker(:, :, ip))
            END DO
         END DO
      END DO
      CALL xc_rho_set_release(rho_set, pw_pool)
      CALL xc_dset_release(deriv_set)
      DO i = 1, 2
         CALL pw_pool%give_back_pw(rho_r2(i))
      END DO
      DEALLOCATE (rho_r2)

      rmax = MAXVAL(orb%radius) + SQRT(SUM(kp%hmat**2)) + MAXVAL([(NORM2(kp%ratom(:, i)), i=1, kp%natom)])
      CALL lrlosc_cells_within(kp%hmat, rmax, cells)

      ALLOCATE (my_charges(nlo))
      my_charges = 0.0_dp
      kappa_xc = z_zero
      ! grid batches are independent: every thread keeps its own buffers and partial sums
!$OMP PARALLEL DEFAULT(NONE) &
!$OMP SHARED(npt, nk, nao, nlo, kp, orb, cells, dh, pts, gga, c_lo, dvol, fker, kappa_xc, my_charges) &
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
            CALL lrlosc_bloch_ao(kp, orb, cells, dh, pts(:, ib:ib + nb - 1), kp%xkp(:, ik), gga, ao)
            DO ix = 1, 4
               IF (ix > 1 .AND. .NOT. gga) EXIT
               o = (ix - 1)*batch_size
               CALL zmm('N', 'N', ao(1:nb, :, ix), c_lo(:, :, ik), lo(o + 1:o + nb, :, ik))
            END DO
            DO i = 1, nlo
               chg_loc(i) = chg_loc(i) + dvol*SUM(ABS(lo(1:nb, i, ik))**2)/REAL(nk, dp)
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
            frho = z_zero
            DO ip = 1, nb
               DO ix = 1, 4
                  DO iy = 1, 4
                     IF (fker(ix, iy, ib + ip - 1) == 0.0_dp) CYCLE
                     frho((ix - 1)*batch_size + ip, :) = frho((ix - 1)*batch_size + ip, :) + &
                                                         fker(ix, iy, ib + ip - 1)*rq((iy - 1)*batch_size + ip, :)
                  END DO
               END DO
            END DO
            CALL zmm('C', 'N', rq, frho, kxc_loc(:, :, iq), alpha=CMPLX(dvol, 0.0_dp, KIND=dp), beta=z_one)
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

      DEALLOCATE (pts, fker, cells, my_charges)
      CALL timestop(handle)

   CONTAINS

! **************************************************************************************************
!> \brief alpha-alpha kernel in (rho_a, d_x rho_a, d_y rho_a, d_z rho_a) at one grid point
!> \param i ...
!> \param j ...
!> \param k ...
!> \param f ...
! **************************************************************************************************
      SUBROUTINE kernel_at(i, j, k, f)
         INTEGER, INTENT(IN)                             :: i, j, k
         REAL(KIND=dp), DIMENSION(4, 4), INTENT(OUT)     :: f

         INTEGER                                         :: m, x, y
         REAL(KIND=dp)                                   :: e_g, e_ga, e_gag, e_gaga, e_gg, ga, gae, &
                                                            gt, gte, r_g, r_ga
         REAL(KIND=dp), DIMENSION(3)                     :: na
         REAL(KIND=dp), DIMENSION(nderiv)                :: v

         v = 0.0_dp
         DO m = 1, nderiv
            IF (ASSOCIATED(d(m)%p)) v(m) = d(m)%p(i, j, k)
         END DO
         f = 0.0_dp
         ! d rho_a = d rho = delta
         f(1, 1) = v(1) + 2.0_dp*v(2) + v(3)
         IF (.NOT. gga) RETURN
         ga = norm_drhoa(i, j, k)
         ! closed shell: grad rho = 2 grad rho_a, so both unit vectors coincide
         gt = 2.0_dp*ga
         ! xc_prep_2nd_deriv divided every derivative once per gradient variable by MAX(|grad|, cutoff)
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
         DO x = 1, 3
            na(x) = drhoa(x)%array(i, j, k)/ga
         END DO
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
      END SUBROUTINE kernel_at

   END SUBROUTINE lrlosc_xc_curvature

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
!>        grid points r = dh (i, j, k), with indices relative to the global lower bound
!> \param kp ...
!> \param orb ...
!> \param cells ...
!> \param dh ...
!> \param pts (3, np) grid indices
!> \param xk ...
!> \param do_grad ...
!> \param ao (batch, nao, 4): value, d/dx, d/dy, d/dz
! **************************************************************************************************
   SUBROUTINE lrlosc_bloch_ao(kp, orb, cells, dh, pts, xk, do_grad, ao)
      TYPE(lrlosc_kp_type), INTENT(IN)                   :: kp
      TYPE(lrlosc_basis_type), INTENT(IN)                :: orb
      INTEGER, DIMENSION(:, :), INTENT(IN)               :: cells
      REAL(KIND=dp), DIMENSION(3, 3), INTENT(IN)         :: dh
      INTEGER, DIMENSION(:, :), INTENT(IN)               :: pts
      REAL(KIND=dp), DIMENSION(3), INTENT(IN)            :: xk
      LOGICAL, INTENT(IN)                                :: do_grad
      COMPLEX(KIND=dp), DIMENSION(:, :, :), INTENT(OUT)  :: ao

      COMPLEX(KIND=dp)                                   :: phase
      INTEGER                                            :: iat, icell, ico, ip, ipgf, iset, isgf, &
                                                            l, lx, ly, lz, ncoa, nset, sgf0
      INTEGER, DIMENSION(:), POINTER                     :: lmax, lmin, npgf, nsgf_set
      INTEGER, DIMENSION(:, :), POINTER                  :: first_sgf
      REAL(KIND=dp)                                      :: ex, r2
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: prim
      REAL(KIND=dp), DIMENSION(0:12, 3)                  :: pw
      REAL(KIND=dp), DIMENSION(3)                        :: d, r, rc
      REAL(KIND=dp), DIMENSION(:), POINTER               :: set_radius
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: sphi, zet
      TYPE(gto_basis_set_type), POINTER                  :: basis

      ao = z_zero
      DO iat = 1, kp%natom
         basis => orb%kinds(orb%kind_of(iat))%gto_basis_set
         CALL get_gto_basis_set(basis, lmax=lmax, lmin=lmin, npgf=npgf, nset=nset, nsgf_set=nsgf_set, &
                                first_sgf=first_sgf, sphi=sphi, zet=zet, set_radius=set_radius)
         DO icell = 1, SIZE(cells, 2)
            phase = EXP(CMPLX(0.0_dp, twopi*DOT_PRODUCT(xk, REAL(cells(:, icell), dp)), KIND=dp))
            rc = kp%ratom(:, iat) + MATMUL(kp%hmat, REAL(cells(:, icell), dp))
            DO ip = 1, SIZE(pts, 2)
               r = MATMUL(dh, REAL(pts(:, ip), dp))
               d = r - rc
               r2 = SUM(d*d)
               IF (r2 > orb%radius(iat)**2) CYCLE
               DO iset = 1, nset
                  IF (r2 > set_radius(iset)**2) CYCLE
                  ncoa = npgf(iset)*ncoset(lmax(iset))
                  ALLOCATE (prim(ncoa, 4))
                  prim = 0.0_dp
                  ! powers of the displacement
                  DO l = 0, 1
                     pw(l, :) = d**l
                  END DO
                  DO l = 2, lmax(iset) + 1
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
   END SUBROUTINE lrlosc_bloch_ao

END MODULE lrlosc_xc
