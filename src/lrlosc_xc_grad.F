!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Explicit nuclear derivative of the lrLOSC2 XC curvature at frozen orbital coefficients
!>        (stage 2b of the SCF 1 forces), atom-centred Becke quadrature.
!>
!>        K = Re sum_q <g_q, kappa_xc^q> = sum_p w_p F_p,
!>          F_p = Re sum_q sum_xy H^q_xy(p) f_xy(p),  H^q_xy = sum_j conj((rho^x g)_j) rho^y_j,
!>        with rho^x_i the Bloch LO products (value and gradient, lrlosc_xc_curvature) and f the
!>        alpha-alpha kernel at the parent density rho4 = (rho_a, grad rho_a). Moving an atom moves
!>          (a) the AOs in the LO products: adjoints of the products -> LO fields -> AO values and
!>              gradients, contracted with AO gradients and Hessians;
!>          (b) the parent density in the kernel: T_z = sum_xy Re H_xy d f_xy / d rho4_z, obtained by
!>              fourth-order central differences of the analytic second-derivative kernel (CP2K's
!>              LSD functionals give no third derivatives for most GGAs), then the same AO chain
!>              through the occupied parent orbitals;
!>          (c) the grid: points attached to atom A move with it (by translation invariance
!>              grad_r F = -sum_C dF/dR_C, so the explicit per-point contributions are moved to A),
!>              and the Becke weights (lrlosc_xc_atomic_points with fval).
!>        On the plane-wave grid (XC_GRID PW) the points are fixed, so (c) is absent, and the parent
!>        density is the collocated Quickstep rho with the gradient of the XC module: (b) becomes the
!>        potential v = (T_1 - div T_grad)/2 (div in the same derivative scheme), whose force is
!>        integrate_v_rspace with P(R).
!> \par History
!>       2026.11 created
! **************************************************************************************************
MODULE lrlosc_xc_grad
   USE atomic_kind_types,               ONLY: atomic_kind_type,&
                                              get_atomic_kind_set
   USE cp_dbcsr_api,                    ONLY: dbcsr_copy,&
                                              dbcsr_create,&
                                              dbcsr_p_type,&
                                              dbcsr_set
   USE cp_dbcsr_operations,             ONLY: dbcsr_allocate_matrix_set,&
                                              dbcsr_deallocate_matrix_set
   USE input_section_types,             ONLY: section_vals_get_subs_vals,&
                                              section_vals_type,&
                                              section_vals_val_get
   USE kinds,                           ONLY: dp
   USE lrlosc_integrals,                ONLY: lrlosc_basis_type
   USE lrlosc_kp_data,                  ONLY: lrlosc_rs_to_k
   USE lrlosc_linalg,                   ONLY: z_one,&
                                              z_zero,&
                                              zmm
   USE lrlosc_types,                    ONLY: lrlosc_control_type,&
                                              lrlosc_kp_type,&
                                              lrlosc_xc_grid_atomic
   USE lrlosc_xc,                       ONLY: lrlosc_bloch_ao,&
                                              lrlosc_cells_within,&
                                              lrlosc_xc_atomic_points,&
                                              lrlosc_xc_density_on_points,&
                                              lrlosc_xc_point_kernel,&
                                              lrlosc_xc_pw_points
   USE message_passing,                 ONLY: mp_para_env_type
   USE pw_env_types,                    ONLY: pw_env_get,&
                                              pw_env_type
   USE pw_methods,                      ONLY: pw_scale,&
                                              pw_zero
   USE pw_pool_types,                   ONLY: pw_pool_type
   USE pw_types,                        ONLY: pw_c1d_gs_type,&
                                              pw_r3d_rs_type
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE qs_force_types,                  ONLY: allocate_qs_force,&
                                              qs_force_type,&
                                              zero_qs_force
   USE qs_integrate_potential,          ONLY: integrate_v_rspace
   USE qs_rho_types,                    ONLY: qs_rho_get,&
                                              qs_rho_type
   USE qs_subsys_types,                 ONLY: qs_subsys_set,&
                                              qs_subsys_type
   USE virial_types,                    ONLY: virial_type
   USE xc_input_constants,              ONLY: xc_rho_no_smooth
   USE xc_util,                         ONLY: xc_pw_divergence,&
                                              xc_requires_tmp_g
#include "./base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(len=*), PARAMETER, PRIVATE :: moduleN = 'lrlosc_xc_grad'

   INTEGER, PARAMETER :: bs = 256
   ! index of d_a d_b in the Hessian layout xx, xy, xz, yy, yz, zz
   INTEGER, DIMENSION(3, 3), PARAMETER :: hidx = RESHAPE([1, 2, 3, 2, 4, 5, 3, 5, 6], [3, 3])
   ! relative step of the kernel differences and the fourth-order stencil
   REAL(KIND=dp), PARAMETER :: kernel_step = 1.0E-4_dp
   REAL(KIND=dp), DIMENSION(4), PARAMETER :: stencil_x = [2.0_dp, 1.0_dp, -1.0_dp, -2.0_dp], &
                                             stencil_c = [-1.0_dp, 8.0_dp, -8.0_dp, 1.0_dp]/12.0_dp

   PUBLIC :: lrlosc_xc_kappa_grad

CONTAINS

! **************************************************************************************************
!> \brief Explicit nuclear gradient of K = Re sum_q <g_q, kappa_xc^q> at frozen kp%c and c_lo
!> \param qs_env ...
!> \param kp ...
!> \param orb ...
!> \param c_lo (nao, nlo, nk)
!> \param ctrl ...
!> \param g_q (nlo, nlo, nq) weights (Hermitian part used)
!> \param grad (3, natom), accumulated
!> \param kval K evaluated on the same quadrature
!> \param clo_bar optional (nao, nlo, nk), accumulated: adjoint of C_lo (LO fields lo = AO C_lo)
!> \param cpar_bar optional (nao, nmo, nk), accumulated: adjoint of the occupied parent MOs of the kernel
!>        density (ATOMIC: psi = AO C_occ; PW: Cbar_i = 2 w_k f_i V_k C_i from the kernel potential)
!> \param rho_par optional parent density of the PW kernel (Quickstep holds the SCF 1 density then)
! **************************************************************************************************
   SUBROUTINE lrlosc_xc_kappa_grad(qs_env, kp, orb, c_lo, ctrl, g_q, grad, kval, clo_bar, cpar_bar, rho_par)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(lrlosc_kp_type), INTENT(IN)                   :: kp
      TYPE(lrlosc_basis_type), INTENT(IN)                :: orb
      COMPLEX(KIND=dp), DIMENSION(:, :, :), INTENT(IN)   :: c_lo, g_q
      TYPE(lrlosc_control_type), INTENT(IN)              :: ctrl
      REAL(KIND=dp), DIMENSION(:, :), INTENT(INOUT)      :: grad
      REAL(KIND=dp), INTENT(OUT)                         :: kval
      COMPLEX(KIND=dp), DIMENSION(:, :, :), INTENT(INOUT), &
         OPTIONAL                                        :: clo_bar, cpar_bar
      TYPE(qs_rho_type), OPTIONAL, POINTER               :: rho_par

      CHARACTER(len=*), PARAMETER :: routineN = 'lrlosc_xc_kappa_grad'

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: fr, psi, psib, rb, rg, rq, xb
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)  :: ao, cbl, cbt, cpl, cpt, g, hs, lo, lob
      INTEGER                                            :: handle, i, ib, ik, ikq, ip, iq, ist, ix, &
                                                            ismooth, iy, iz, natom, nao, nb, ncomp, &
                                                            nk, nlo, nocc, npt, o, ox, oy, p
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: owner
      INTEGER, ALLOCATABLE, DIMENSION(:, :)              :: cells
      LOGICAL                                            :: gga, gga2, pw
      REAL(KIND=dp)                                      :: rmax, sx
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: del, fval, wts, wts2
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: gl, gt, rho4, rp, tz, xyz, xyz2
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: fker, fp, hre
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(section_vals_type), POINTER                   :: input, xc_section

      CALL timeset(routineN, handle)
      NULLIFY (para_env, input, xc_section)
      CALL get_qs_env(qs_env, para_env=para_env, input=input)
      xc_section => section_vals_get_subs_vals(input, "DFT%XC")
      pw = (ctrl%xc_grid /= lrlosc_xc_grid_atomic)
      nk = kp%nk
      nao = kp%nao
      nlo = SIZE(c_lo, 2)
      natom = kp%natom
      nocc = kp%nocc

      ! points, parent density and kernel, as in lrlosc_xc_curvature
      IF (pw) THEN
         CALL section_vals_val_get(xc_section, "XC_GRID%XC_SMOOTH_RHO", i_val=ismooth)
         IF (ismooth /= xc_rho_no_smooth) CALL cp_abort(__LOCATION__, &
            "lrLOSC2 XC curvature gradient on the plane-wave grid needs XC_SMOOTH_RHO NONE")
         ! fixed grid points (owner 0); the kernel and its differences come from one route, the
         ! debug print "K_xc forward / gradient grid" compares it with the plane-wave kernel
         CALL lrlosc_xc_pw_points(qs_env, xc_section, xyz, wts, fker, gga, rho4, rho_par)
         npt = SIZE(wts)
         ALLOCATE (owner(npt))
         owner = 0
      ELSE
         ! points attached to atoms
         CALL lrlosc_xc_atomic_points(kp, para_env, ctrl%xc_nrad, ctrl%xc_nang, MAXVAL(orb%radius), xyz, wts, &
                                      owner=owner)
         npt = SIZE(wts)
         ALLOCATE (rho4(4, npt), fker(4, 4, npt))
         CALL lrlosc_xc_density_on_points(kp, orb, xyz, rho4)
      END IF
      CALL lrlosc_xc_point_kernel(xc_section, rho4, fker, gga)
      ALLOCATE (fval(npt), hre(4, 4, npt), tz(4, npt), gl(3, natom))
      ncomp = MERGE(4, 1, gga)
      rmax = MAXVAL(orb%radius) + MAXVAL([(NORM2(kp%ratom(:, i)), i=1, natom)])
      DO ip = 1, npt
         rmax = MAX(rmax, MAXVAL(orb%radius) + NORM2(xyz(:, ip)) + MAXVAL([(NORM2(kp%ratom(:, i)), i=1, natom)]))
      END DO
      CALL lrlosc_cells_within(kp%hmat, rmax, cells)
      ALLOCATE (g(nlo, nlo, nk))
      DO iq = 1, nk
         g(:, :, iq) = 0.5_dp*(g_q(:, :, iq) + CONJG(TRANSPOSE(g_q(:, :, iq))))
      END DO
      fval = 0.0_dp
      hre = 0.0_dp
      gl = 0.0_dp
      ALLOCATE (cbt(nao, nlo, nk))
      cbt = z_zero

      ! (a) LO products: integrand, H, product adjoints rb = 2 w f (rho g), LO-field adjoints lob
!$OMP PARALLEL DEFAULT(NONE) &
!$OMP SHARED(npt, nk, nao, nlo, natom, ncomp, gga, kp, orb, cells, xyz, wts, c_lo, g, fker, fval, hre, &
!$OMP        owner, gl, cbt) &
!$OMP PRIVATE(ib, nb, ik, ikq, iq, ix, iy, ip, p, o, ox, oy, ao, hs, lo, lob, rq, rg, fr, rb, xb, gt, cbl)
      ALLOCATE (ao(bs, nao, 4), hs(bs, nao, 6), lo(4*bs, nlo, nk), lob(4*bs, nlo, nk), rq(4*bs, nlo), &
                rg(4*bs, nlo), fr(4*bs, nlo), rb(4*bs, nlo), xb(bs, nao), gt(3, natom), cbl(nao, nlo, nk))
      gt = 0.0_dp
      cbl = z_zero
!$OMP DO SCHEDULE(DYNAMIC)
      DO ib = 1, npt, bs
         nb = MIN(bs, npt - ib + 1)
         lo = z_zero
         DO ik = 1, nk
            CALL lrlosc_bloch_ao(kp, orb, cells, xyz(:, ib:ib + nb - 1), kp%xkp(:, ik), gga, ao)
            DO ix = 1, ncomp
               o = (ix - 1)*bs
               CALL zmm('N', 'N', ao(1:nb, :, ix), c_lo(:, :, ik), lo(o + 1:o + nb, :, ik))
            END DO
         END DO
         lob = z_zero
         DO iq = 1, nk
            rq = z_zero
            DO ik = 1, nk
               ikq = kp%kpq(ik, iq)
               rq(1:nb, :) = rq(1:nb, :) + CONJG(lo(1:nb, :, ik))*lo(1:nb, :, ikq)
               DO ix = 2, ncomp
                  o = (ix - 1)*bs
                  rq(o + 1:o + nb, :) = rq(o + 1:o + nb, :) + &
                                        CONJG(lo(o + 1:o + nb, :, ik))*lo(1:nb, :, ikq) + &
                                        CONJG(lo(1:nb, :, ik))*lo(o + 1:o + nb, :, ikq)
               END DO
            END DO
            rq = rq/REAL(nk, dp)
            DO ix = 1, ncomp
               o = (ix - 1)*bs
               CALL zmm('N', 'N', rq(o + 1:o + nb, :), g(:, :, iq), rg(o + 1:o + nb, :))
            END DO
            fr = z_zero
            rb = z_zero
            DO ip = 1, nb
               p = ib + ip - 1
               DO ix = 1, ncomp
                  ox = (ix - 1)*bs + ip
                  DO iy = 1, ncomp
                     oy = (iy - 1)*bs + ip
                     hre(ix, iy, p) = hre(ix, iy, p) + REAL(SUM(CONJG(rg(ox, :))*rq(oy, :)), dp)
                     IF (fker(ix, iy, p) == 0.0_dp) CYCLE
                     fr(ox, :) = fr(ox, :) + fker(ix, iy, p)*rq(oy, :)
                     rb(oy, :) = rb(oy, :) + 2.0_dp*wts(p)*fker(ix, iy, p)*rg(ox, :)
                  END DO
                  fval(p) = fval(p) + REAL(SUM(CONJG(rg(ox, :))*fr(ox, :)), dp)
               END DO
            END DO
            ! rho^1 = <phi_k|phi_k+q>/Nk, rho^x = (<d_x phi_k|phi_k+q> + <phi_k|d_x phi_k+q>)/Nk
            rb = rb/REAL(nk, dp)
            DO ik = 1, nk
               ikq = kp%kpq(ik, iq)
               lob(1:nb, :, ik) = lob(1:nb, :, ik) + CONJG(rb(1:nb, :))*lo(1:nb, :, ikq)
               lob(1:nb, :, ikq) = lob(1:nb, :, ikq) + rb(1:nb, :)*lo(1:nb, :, ik)
               DO ix = 2, ncomp
                  o = (ix - 1)*bs
                  lob(1:nb, :, ik) = lob(1:nb, :, ik) + CONJG(rb(o + 1:o + nb, :))*lo(o + 1:o + nb, :, ikq)
                  lob(1:nb, :, ikq) = lob(1:nb, :, ikq) + rb(o + 1:o + nb, :)*lo(o + 1:o + nb, :, ik)
                  lob(o + 1:o + nb, :, ik) = lob(o + 1:o + nb, :, ik) + CONJG(rb(o + 1:o + nb, :))*lo(1:nb, :, ikq)
                  lob(o + 1:o + nb, :, ikq) = lob(o + 1:o + nb, :, ikq) + rb(o + 1:o + nb, :)*lo(1:nb, :, ik)
               END DO
            END DO
         END DO
         ! AO-centre derivatives of the LO fields
         DO ik = 1, nk
            IF (gga) THEN
               CALL lrlosc_bloch_ao(kp, orb, cells, xyz(:, ib:ib + nb - 1), kp%xkp(:, ik), .TRUE., ao, hs)
            ELSE
               CALL lrlosc_bloch_ao(kp, orb, cells, xyz(:, ib:ib + nb - 1), kp%xkp(:, ik), .TRUE., ao)
            END IF
            DO ix = 1, ncomp
               o = (ix - 1)*bs
               CALL zmm('N', 'C', lob(o + 1:o + nb, :, ik), c_lo(:, :, ik), xb(1:nb, :))
               CALL explicit_accumulate(kp, ix, nb, ib, xb, ao, hs, owner, gt)
               ! lo = ao C_lo: Cbar += ao^H lob
               CALL zmm('C', 'N', ao(1:nb, :, ix), lob(o + 1:o + nb, :, ik), cbl(:, :, ik), beta=z_one)
            END DO
         END DO
      END DO
!$OMP END DO
!$OMP CRITICAL(lrlosc_xc_grad_add)
      gl = gl + gt
      cbt = cbt + cbl
!$OMP END CRITICAL(lrlosc_xc_grad_add)
      DEALLOCATE (ao, hs, lo, lob, rq, rg, fr, rb, xb, gt, cbl)
!$OMP END PARALLEL

      ! (b) kernel response to the parent density, T_z = sum_xy Re H_xy d f_xy / d rho4_z
      tz = 0.0_dp
      ALLOCATE (rp(4, npt), fp(4, 4, npt), del(npt))
      DO ip = 1, npt
         del(ip) = kernel_step*(rho4(1, ip) + NORM2(rho4(2:4, ip))) + 1.0E-14_dp
      END DO
      DO iz = 1, ncomp
         DO ist = 1, 4
            rp(:, :) = rho4
            rp(iz, :) = rp(iz, :) + stencil_x(ist)*del
            CALL lrlosc_xc_point_kernel(xc_section, rp, fp, gga2)
            DO ip = 1, npt
               tz(iz, ip) = tz(iz, ip) + stencil_c(ist)*SUM(hre(:, :, ip)*fp(:, :, ip))/del(ip)
            END DO
         END DO
      END DO
      DEALLOCATE (rp, fp, del)
      CALL para_env%sum(cbt)
      IF (PRESENT(clo_bar)) clo_bar(:, :, :) = clo_bar + cbt
      DEALLOCATE (cbt)
      IF (pw) THEN
         CALL pw_kernel_force(qs_env, xc_section, tz, gga, gl, kp, rho_par, cpar_bar)
         kval = SUM(wts*fval)
         CALL para_env%sum(kval)
         CALL para_env%sum(gl)
         grad(:, 1:natom) = grad(:, 1:natom) + gl
         DEALLOCATE (xyz, wts, owner, rho4, fker, fval, hre, tz, gl, cells, g)
         CALL timestop(handle)
         RETURN
      END IF
      ! rho_a = (1/Nk) sum |psi|^2, d_x rho_a = (2/Nk) sum Re conj(psi) d_x psi
      ALLOCATE (cpt(nao, MAX(nocc, 1), nk))
      cpt = z_zero
!$OMP PARALLEL DEFAULT(NONE) &
!$OMP SHARED(npt, nk, nao, nocc, natom, ncomp, gga, kp, orb, cells, xyz, wts, tz, owner, gl, cpt) &
!$OMP PRIVATE(ib, nb, ik, ix, ip, p, o, sx, ao, hs, psi, psib, xb, gt, cpl)
      ALLOCATE (ao(bs, nao, 4), hs(bs, nao, 6), psi(4*bs, MAX(nocc, 1)), psib(4*bs, MAX(nocc, 1)), &
                xb(bs, nao), gt(3, natom), cpl(nao, MAX(nocc, 1), nk))
      gt = 0.0_dp
      cpl = z_zero
!$OMP DO SCHEDULE(DYNAMIC)
      DO ib = 1, npt, bs
         nb = MIN(bs, npt - ib + 1)
         DO ik = 1, nk
            IF (gga) THEN
               CALL lrlosc_bloch_ao(kp, orb, cells, xyz(:, ib:ib + nb - 1), kp%xkp(:, ik), .TRUE., ao, hs)
            ELSE
               CALL lrlosc_bloch_ao(kp, orb, cells, xyz(:, ib:ib + nb - 1), kp%xkp(:, ik), .TRUE., ao)
            END IF
            DO ix = 1, ncomp
               o = (ix - 1)*bs
               CALL zmm('N', 'N', ao(1:nb, :, ix), kp%c(:, 1:nocc, ik), psi(o + 1:o + nb, 1:nocc))
            END DO
            DO ip = 1, nb
               p = ib + ip - 1
               sx = 2.0_dp*wts(p)*tz(1, p)/REAL(nk, dp)
               psib(ip, 1:nocc) = sx*psi(ip, 1:nocc)
               DO ix = 2, ncomp
                  o = (ix - 1)*bs
                  sx = 2.0_dp*wts(p)*tz(ix, p)/REAL(nk, dp)
                  psib(ip, 1:nocc) = psib(ip, 1:nocc) + sx*psi(o + ip, 1:nocc)
                  psib(o + ip, 1:nocc) = sx*psi(ip, 1:nocc)
               END DO
            END DO
            DO ix = 1, ncomp
               o = (ix - 1)*bs
               CALL zmm('N', 'C', psib(o + 1:o + nb, 1:nocc), kp%c(:, 1:nocc, ik), xb(1:nb, :))
               CALL explicit_accumulate(kp, ix, nb, ib, xb, ao, hs, owner, gt)
               ! psi = ao C_occ: Cbar_occ += ao^H psib
               CALL zmm('C', 'N', ao(1:nb, :, ix), psib(o + 1:o + nb, 1:nocc), cpl(:, :, ik), beta=z_one)
            END DO
         END DO
      END DO
!$OMP END DO
!$OMP CRITICAL(lrlosc_xc_grad_add2)
      gl = gl + gt
      cpt = cpt + cpl
!$OMP END CRITICAL(lrlosc_xc_grad_add2)
      DEALLOCATE (ao, hs, psi, psib, xb, gt, cpl)
!$OMP END PARALLEL
      CALL para_env%sum(cpt)
      IF (PRESENT(cpar_bar)) cpar_bar(:, 1:nocc, :) = cpar_bar(:, 1:nocc, :) + cpt
      DEALLOCATE (cpt)

      ! (c) Becke weights, the points moving with their atoms
      CALL lrlosc_xc_atomic_points(kp, para_env, ctrl%xc_nrad, ctrl%xc_nang, MAXVAL(orb%radius), xyz2, wts2, &
                                   fval=fval, grad=gl)
      kval = SUM(wts*fval)
      CALL para_env%sum(kval)
      CALL para_env%sum(gl)
      grad(:, 1:natom) = grad(:, 1:natom) + gl
      DEALLOCATE (xyz, wts, xyz2, wts2, owner, rho4, fker, fval, hre, tz, gl, cells, g)
      CALL timestop(handle)
   END SUBROUTINE lrlosc_xc_kappa_grad

! **************************************************************************************************
!> \brief Explicit AO-centre derivative of one field component at nb points: with the AO adjoint
!>        xb (dK = Re sum conj(xb) d chi), d chi^(ix)/dR_C = -grad chi^(ix) for the AOs on C.
!>        Points with an owner atom move with it, so the same contribution is removed there.
!> \param kp ...
!> \param ix 1 value, 2-4 d/dx, d/dy, d/dz
!> \param nb ...
!> \param ib first point of the batch
!> \param xb (bs, nao)
!> \param ao (bs, nao, 4)
!> \param hs (bs, nao, 6)
!> \param owner ...
!> \param gt (3, natom), accumulated
! **************************************************************************************************
   SUBROUTINE explicit_accumulate(kp, ix, nb, ib, xb, ao, hs, owner, gt)
      TYPE(lrlosc_kp_type), INTENT(IN)                   :: kp
      INTEGER, INTENT(IN)                                :: ix, nb, ib
      COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(IN)      :: xb
      COMPLEX(KIND=dp), DIMENSION(:, :, :), INTENT(IN)   :: ao, hs
      INTEGER, DIMENSION(:), INTENT(IN)                  :: owner
      REAL(KIND=dp), DIMENSION(:, :), INTENT(INOUT)      :: gt

      INTEGER                                            :: ib0, ic, ip, mu
      REAL(KIND=dp), DIMENSION(3)                        :: v

      DO mu = 1, kp%nao
         ic = kp%ao_atom(mu)
         DO ip = 1, nb
            IF (ix == 1) THEN
               v(:) = -REAL(CONJG(xb(ip, mu))*ao(ip, mu, 2:4), dp)
            ELSE
               DO ib0 = 1, 3
                  v(ib0) = -REAL(CONJG(xb(ip, mu))*hs(ip, mu, hidx(ix - 1, ib0)), dp)
               END DO
            END IF
            gt(:, ic) = gt(:, ic) + v
            IF (owner(ib + ip - 1) > 0) gt(:, owner(ib + ip - 1)) = gt(:, owner(ib + ip - 1)) - v
         END DO
      END DO
   END SUBROUTINE explicit_accumulate

! **************************************************************************************************
!> \brief Plane-wave grid: force of the kernel response to the collocated parent density.
!>        dK = dvol sum_r [T_1 d rho_a + T_grad . D d rho_a] = sum_r dvol (T_1 - D^T T_grad)/2 d rho,
!>        with D the gradient of the XC module (its transpose by xc_pw_divergence, as in xc.F), and
!>        d rho / dR from integrate_v_rspace with P(R). The Quickstep force and virial are restored.
!> \param qs_env ...
!> \param xc_section ...
!> \param tz (4, npt) on this rank's grid points, in the order of lrlosc_xc_pw_points
!> \param gga ...
!> \param gl (3, natom), accumulated (this rank's part)
!> \param kp parent state (MOs, occupations, k weights)
!> \param rho_par optional parent density (default: Quickstep density)
!> \param cpar_bar optional parent-MO adjoint, accumulated (replicated)
! **************************************************************************************************
   SUBROUTINE pw_kernel_force(qs_env, xc_section, tz, gga, gl, kp, rho_par, cpar_bar)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(section_vals_type), POINTER                   :: xc_section
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: tz
      LOGICAL, INTENT(IN)                                :: gga
      REAL(KIND=dp), DIMENSION(:, :), INTENT(INOUT)      :: gl
      TYPE(lrlosc_kp_type), INTENT(IN)                   :: kp
      TYPE(qs_rho_type), OPTIONAL, POINTER               :: rho_par
      COMPLEX(KIND=dp), DIMENSION(:, :, :), INTENT(INOUT), &
         OPTIONAL                                        :: cpar_bar

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: vc
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)  :: vk
      INTEGER                                            :: ik, n
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: h2
      INTEGER                                            :: deriv_id, i, iatom, idir, img, ip, j, k, &
                                                            natom, nimg
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: atom_of_kind, kind_of, natom_of_kind
      INTEGER, DIMENSION(2, 3)                           :: bo
      LOGICAL                                            :: need_g
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: fsave
      REAL(KIND=dp), DIMENSION(3, 3)                     :: pv_save
      TYPE(atomic_kind_type), DIMENSION(:), POINTER      :: atomic_kind_set
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: hmat, pmat
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_ks_kp, rho_ao_kp
      TYPE(pw_c1d_gs_type)                               :: tmp_g, vxc_g
      TYPE(pw_env_type), POINTER                         :: pw_env
      TYPE(pw_pool_type), POINTER                        :: pw_pool
      TYPE(pw_r3d_rs_type)                               :: v
      TYPE(pw_r3d_rs_type), DIMENSION(3)                 :: tg
      TYPE(qs_force_type), DIMENSION(:), POINTER         :: force
      TYPE(qs_rho_type), POINTER                         :: rho
      TYPE(qs_subsys_type), POINTER                      :: subsys
      TYPE(virial_type), POINTER                         :: virial

      NULLIFY (atomic_kind_set, hmat, pmat, matrix_ks_kp, rho_ao_kp, pw_env, pw_pool, force, rho, subsys, &
               virial)
      CALL get_qs_env(qs_env, pw_env=pw_env, rho=rho, matrix_ks_kp=matrix_ks_kp, force=force, &
                      atomic_kind_set=atomic_kind_set, subsys=subsys, virial=virial, natom=natom)
      CALL pw_env_get(pw_env, auxbas_pw_pool=pw_pool)
      IF (PRESENT(rho_par)) rho => rho_par
      CALL qs_rho_get(rho, rho_ao_kp=rho_ao_kp)
      CALL section_vals_val_get(xc_section, "XC_GRID%XC_DERIV", i_val=deriv_id)

      ! v = T_1 - div T_grad on the auxiliary grid (the grid of lrlosc_xc_pw_points)
      CALL pw_pool%create_pw(v)
      CALL pw_zero(v)
      IF (gga) THEN
         DO idir = 1, 3
            CALL pw_pool%create_pw(tg(idir))
            CALL pw_zero(tg(idir))
         END DO
      END IF
      bo = v%pw_grid%bounds_local
      ip = 0
      DO k = bo(1, 3), bo(2, 3)
         DO j = bo(1, 2), bo(2, 2)
            DO i = bo(1, 1), bo(2, 1)
               ip = ip + 1
               v%array(i, j, k) = tz(1, ip)
               IF (gga) THEN
                  DO idir = 1, 3
                     tg(idir)%array(i, j, k) = -tz(idir + 1, ip)
                  END DO
               END IF
            END DO
         END DO
      END DO
      CPASSERT(ip == SIZE(tz, 2))
      IF (gga) THEN
         need_g = xc_requires_tmp_g(deriv_id)
         IF (need_g) THEN
            CALL pw_pool%create_pw(tmp_g)
            CALL pw_pool%create_pw(vxc_g)
         END IF
         CALL xc_pw_divergence(deriv_id, tg, tmp_g, vxc_g, v)
         IF (need_g) THEN
            CALL pw_pool%give_back_pw(tmp_g)
            CALL pw_pool%give_back_pw(vxc_g)
         END IF
         DO idir = 1, 3
            CALL pw_pool%give_back_pw(tg(idir))
         END DO
      END IF
      ! rho_a = rho/2; integrate_v_rspace takes the potential times dvol
      CALL pw_scale(v, 0.5_dp*v%pw_grid%dvol)

      ! scratch operator matrices with the Kohn-Sham structure (the matrix part is not needed here)
      nimg = SIZE(rho_ao_kp, 2)
      CALL dbcsr_allocate_matrix_set(hmat, nimg)
      DO img = 1, nimg
         ALLOCATE (hmat(img)%matrix)
         CALL dbcsr_create(hmat(img)%matrix, template=matrix_ks_kp(1, img)%matrix)
         CALL dbcsr_copy(hmat(img)%matrix, matrix_ks_kp(1, img)%matrix)
         CALL dbcsr_set(hmat(img)%matrix, 0.0_dp)
      END DO
      pmat => rho_ao_kp(1, :)
      IF (.NOT. ASSOCIATED(force)) THEN
         CALL get_atomic_kind_set(atomic_kind_set, natom_of_kind=natom_of_kind)
         CALL allocate_qs_force(force, natom_of_kind)
         DEALLOCATE (natom_of_kind)
         CALL zero_qs_force(force)
         CALL qs_subsys_set(subsys, force=force)
      END IF
      CALL get_atomic_kind_set(atomic_kind_set, atom_of_kind=atom_of_kind, kind_of=kind_of)
      ALLOCATE (fsave(3, natom))
      DO iatom = 1, natom
         fsave(:, iatom) = force(kind_of(iatom))%rho_elec(:, atom_of_kind(iatom))
      END DO
      pv_save = virial%pv_virial
      CALL integrate_v_rspace(v_rspace=v, hmat_kp=hmat, pmat_kp=pmat, qs_env=qs_env, calculate_forces=.TRUE.)
      ! Quickstep force arrays hold dE/dR
      DO iatom = 1, natom
         gl(:, iatom) = gl(:, iatom) + force(kind_of(iatom))%rho_elec(:, atom_of_kind(iatom)) - fsave(:, iatom)
         force(kind_of(iatom))%rho_elec(:, atom_of_kind(iatom)) = fsave(:, iatom)
      END DO
      virial%pv_virial = pv_save
      DEALLOCATE (fsave, atom_of_kind, kind_of)
      ! parent MOs: dK = sum_k w_k Tr[V_k dP_k], P_k = C f C^H: Cbar_i += 2 w_k f_i V_k C_i
      IF (PRESENT(cpar_bar)) THEN
         ALLOCATE (h2(1, nimg), vk(kp%nao, kp%nao, kp%nk), vc(kp%nao, kp%nmo))
         DO img = 1, nimg
            h2(1, img)%matrix => hmat(img)%matrix
         END DO
         CALL lrlosc_rs_to_k(qs_env, h2, 1, kp%xkp, vk)
         DEALLOCATE (h2)
         DO ik = 1, kp%nk
            vk(:, :, ik) = 0.5_dp*(vk(:, :, ik) + CONJG(TRANSPOSE(vk(:, :, ik))))
            CALL zmm('N', 'N', vk(:, :, ik), kp%c(:, :, ik), vc)
            DO n = 1, kp%nmo
               cpar_bar(:, n, ik) = cpar_bar(:, n, ik) + 2.0_dp*kp%wkp(ik)*kp%occ(n, ik)*vc(:, n)
            END DO
         END DO
         DEALLOCATE (vk, vc)
      END IF
      CALL dbcsr_deallocate_matrix_set(hmat)
      CALL pw_pool%give_back_pw(v)
   END SUBROUTINE pw_kernel_force

END MODULE lrlosc_xc_grad
