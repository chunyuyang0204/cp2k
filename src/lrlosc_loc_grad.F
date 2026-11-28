!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Nuclear derivative of the self-localized lrLOSC2 orbitals at frozen parent MOs and energies
!>        (stage 3 of the SCF 1 forces). With C and eps fixed, C_lo(k) = C(k) full(k) moves with the
!>        geometry only through S(k), S_min(k) and S_orb,min(k):
!>          IAO(S, S_min, S_orb,min; C_occ) -> W = IAO^H S C -> VVO span (projector Pi of the nonzero
!>          left singular vectors of C_vir^H S IAO) and the semicanonical frozen complement ->
!>          localization data (W B, B^H e B, B^H e^2 B) -> stationary rotations U(k).
!>        The active columns B U only depend on the span of B (a rotation within it is absorbed by U),
!>        so dB = dPi B. For a function L(C_lo), the adjoint runs backwards through these steps and
!>        ends in overlap adjoints, contracted with the lattice-sum derivatives.
!> \par History
!>       2026.11 created
! **************************************************************************************************
MODULE lrlosc_loc_grad
   USE integral_library_types,          ONLY: coulomb_operator_type
   USE kinds,                           ONLY: dp
   USE lrlosc_integrals,                ONLY: lrlosc_basis_init,&
                                              lrlosc_basis_release,&
                                              lrlosc_basis_type,&
                                              lrlosc_lattice_2c,&
                                              lrlosc_lattice_2c_force,&
                                              lrlosc_metric_operator,&
                                              lrlosc_op_overlap
   USE lrlosc_linalg,                   ONLY: chol_solve,&
                                              herm_power,&
                                              herm_power_adjoint,&
                                              z_one,&
                                              z_zero,&
                                              zmm
   USE lrlosc_localization,             ONLY: lrlosc_iao_coefficients,&
                                              lrlosc_loc_block_response,&
                                              lrlosc_loc_blocks,&
                                              lrlosc_loc_space
   USE lrlosc_types,                    ONLY: lrlosc_control_type,&
                                              lrlosc_gauge_ao_pivot,&
                                              lrlosc_kp_release,&
                                              lrlosc_kp_type,&
                                              lrlosc_lo_type
   USE mathconstants,                   ONLY: twopi
   USE qs_environment_types,            ONLY: qs_environment_type
#include "./base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(len=*), PARAMETER, PRIVATE :: moduleN = 'lrlosc_loc_grad'

   ! relative gap below which the semicanonical frozen complement is not differentiable
   REAL(KIND=dp), PARAMETER :: min_gap = 1.0E-6_dp

   PUBLIC :: lrlosc_loc_gradient, lrlosc_debug_loc_gradient

CONTAINS

! **************************************************************************************************
!> \brief dL/dR through the localization at frozen kp%c, kp%eps for dL = Re sum conj(clo_bar) dC_lo
!> \param qs_env ...
!> \param kp ...
!> \param ctrl ...
!> \param lo self-localized LOs (lo%order set by lrlosc_localize)
!> \param orb ...
!> \param clo_bar (nao, nmo, nk), columns in the order of lo%c_lo; gauge invariant L assumed
!> \param grad (3, natom), accumulated
!> \param unit_nr ...
!> \param cpar_bar optional (nao, nmo, nk), accumulated: adjoint w.r.t. the parent MOs lo%loc_c
!> \param eps_bar optional (nmo, nk), accumulated: adjoint w.r.t. the parent energies lo%loc_eps
! **************************************************************************************************
   SUBROUTINE lrlosc_loc_gradient(qs_env, kp, ctrl, lo, orb, clo_bar, grad, unit_nr, cpar_bar, eps_bar)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(lrlosc_kp_type), INTENT(IN)                   :: kp
      TYPE(lrlosc_control_type), INTENT(IN)              :: ctrl
      TYPE(lrlosc_lo_type), INTENT(IN)                   :: lo
      TYPE(lrlosc_basis_type), INTENT(IN)                :: orb
      COMPLEX(KIND=dp), DIMENSION(:, :, :), INTENT(IN)   :: clo_bar
      REAL(KIND=dp), DIMENSION(:, :), INTENT(INOUT)      :: grad
      INTEGER, INTENT(IN)                                :: unit_nr
      COMPLEX(KIND=dp), DIMENSION(:, :, :), INTENT(INOUT), &
         OPTIONAL                                        :: cpar_bar
      REAL(KIND=dp), DIMENSION(:, :), INTENT(INOUT), &
         OPTIONAL                                        :: eps_bar

      CHARACTER(len=*), PARAMETER :: routineN = 'lrlosc_loc_gradient'

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: abar, bv, bvbar, fbar, mbar, mm, &
                                                            pibar, pinv, pproj, tmp, tmp2, y
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)  :: b, bbar, fr, full, fullbar, iao, s_bar, &
                                                            smin, smin_bar, som, som_bar, u, ubar, w, &
                                                            wbar
      INTEGER                                            :: c0, c1, handle, iat, iblock, ik, j, &
                                                            nact, nao, nblock, nfroz, niao, nk, nmo, &
                                                            nocc, nvir, nvvo
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: iao_atom
      INTEGER, DIMENSION(2, 2)                           :: blocks
      REAL(KIND=dp)                                      :: op_range
      TYPE(coulomb_operator_type)                        :: op
      TYPE(lrlosc_basis_type)                            :: minb
      TYPE(lrlosc_kp_type)                               :: kpl
      LOGICAL                                            :: do_par
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: cbv, fs
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)  :: cb
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: eb

      CALL timeset(routineN, handle)
      IF (.NOT. ALLOCATED(lo%loc_full)) CPABORT("lrLOSC2 localization gradient: no self-localized LOs")
      ! the MO coordinates of the localization (the time-reversal gauge may have changed kp%c since)
      kpl = kp
      kpl%c(:, :, :) = lo%loc_c
      kpl%eps(:, :) = lo%loc_eps
      nk = kp%nk
      nao = kp%nao
      nmo = kp%nmo
      nocc = kp%nocc
      nvir = nmo - nocc

      ! forward data, exactly as in lrlosc_post_scf / lrlosc_localize
      CALL lrlosc_basis_init(qs_env, "MIN", minb)
      niao = minb%nbf
      nvvo = niao - nocc
      nact = niao
      nfroz = nmo - nact
      CALL lrlosc_metric_operator(.TRUE., 0.0_dp, 1.0_dp, op, op_range)
      ALLOCATE (smin(niao, niao, nk), som(nao, niao, nk), iao(nao, niao, nk), iao_atom(niao))
      CALL lrlosc_lattice_2c(qs_env, kp, minb, minb, lrlosc_op_overlap, op, 0.0_dp, kp%xkp, smin)
      CALL lrlosc_lattice_2c(qs_env, kp, orb, minb, lrlosc_op_overlap, op, 0.0_dp, kp%xkp, som)
      DO iat = 1, kp%natom
         iao_atom(minb%first(iat):minb%first(iat) + minb%nsgf(iat) - 1) = iat
      END DO
      CALL lrlosc_iao_coefficients(kpl, smin, som, iao)
      ALLOCATE (w(niao, nmo, nk), b(nmo, nact, nk), fr(nmo, MAX(nfroz, 1), nk))
      CALL lrlosc_loc_space(kpl, iao, 1.0E10_dp, w, b, fr, ctrl%complement_phase == lrlosc_gauge_ao_pivot)
      CALL lrlosc_loc_blocks(ctrl, nocc, nact, nblock, blocks)

      ! unsorted full(k) and its adjoint full_bar = C^H clo_bar (C_lo(:, j) = C full(:, order(j)))
      ALLOCATE (full(nmo, nmo, nk), fullbar(nmo, nmo, nk), tmp(nmo, nmo))
      full(:, :, :) = lo%loc_full
      DO ik = 1, nk
         CALL zmm('C', 'N', kpl%c(:, :, ik), clo_bar(:, :, ik), tmp)
         DO j = 1, nmo
            fullbar(:, lo%order(j), ik) = tmp(:, j)
         END DO
      END DO
      DEALLOCATE (tmp)
      do_par = PRESENT(cpar_bar) .OR. PRESENT(eps_bar)
      ALLOCATE (cb(nao, nmo, nk), eb(nmo, nk), cbv(nao, nvir), fs(nmo, nmo))
      cb = z_zero
      eb = 0.0_dp
      ! C_lo = C full(:, order): Cbar += clo_bar full_sorted^H
      IF (do_par) THEN
         DO ik = 1, nk
            DO j = 1, nmo
               fs(:, j) = full(:, lo%order(j), ik)
            END DO
            CALL zmm('N', 'C', clo_bar(:, :, ik), fs, cb(:, :, ik))
         END DO
      END IF

      ! active blocks: full = B U; explicit Bbar and Ubar, then the stationarity response
      ALLOCATE (wbar(niao, nmo, nk), bbar(nmo, nact, nk))
      wbar = z_zero
      bbar = z_zero
      DO iblock = 1, nblock
         c0 = blocks(1, iblock)
         c1 = blocks(2, iblock)
         IF (c1 < c0) CYCLE
         ALLOCATE (u(c1 - c0 + 1, c1 - c0 + 1, nk), ubar(c1 - c0 + 1, c1 - c0 + 1, nk))
         DO ik = 1, nk
            CALL zmm('C', 'N', b(:, c0:c1, ik), full(:, c0:c1, ik), u(:, :, ik))
            CALL zmm('C', 'N', b(:, c0:c1, ik), fullbar(:, c0:c1, ik), ubar(:, :, ik))
            CALL zmm('N', 'C', fullbar(:, c0:c1, ik), u(:, :, ik), bbar(:, c0:c1, ik), beta=z_one)
         END DO
         CALL lrlosc_loc_block_response(kpl, ctrl, w, b(:, c0:c1, :), iao_atom, u, ubar, wbar, &
                                        bbar(:, c0:c1, :), unit_nr, eb)
         DEALLOCATE (u, ubar)
      END DO

      ! back to the overlaps, k by k
      ALLOCATE (s_bar(nao, nao, nk), smin_bar(niao, niao, nk), som_bar(nao, niao, nk))
      s_bar = z_zero
      smin_bar = z_zero
      som_bar = z_zero
      ALLOCATE (bv(nvir, nvvo), bvbar(nvir, nvvo), pibar(nvir, nvir), pproj(nvir, nvir), &
                mm(nvir, niao), pinv(nvir, niao), mbar(nvir, niao), tmp(nvvo, nvvo), tmp2(nvvo, niao), &
                y(nvir, MAX(nfroz, 1)), fbar(nvir, MAX(nfroz, 1)), abar(nao, niao))
      DO ik = 1, nk
         ! VVO span: dB_v = dPi B_v, so Pibar = Bbar_v B_v^H
         bv(:, :) = b(nocc + 1:nmo, nocc + 1:nact, ik)
         bvbar(:, :) = bbar(nocc + 1:nmo, nocc + 1:nact, ik)
         CALL zmm('N', 'C', bvbar, bv, pibar)
         CALL zmm('N', 'C', bv, bv, pproj)
         ! frozen complement: semicanonical in the complement of Pi, phase of the largest entry fixed
         IF (nfroz > 0) THEN
            y(:, :) = fr(nocc + 1:nmo, 1:nfroz, ik)
            fbar(:, :) = fullbar(nocc + 1:nmo, nact + 1:nmo, ik)
            cbv = z_zero
            IF (ctrl%complement_phase == lrlosc_gauge_ao_pivot) THEN
               CALL complement_adjoint(y, kpl%eps(nocc + 1:nmo, ik), pproj, fbar, pibar, kpl%c(:, nocc + 1:nmo, ik), &
                                       eb(nocc + 1:nmo, ik), cbv)
            ELSE
               CALL complement_adjoint(y, kpl%eps(nocc + 1:nmo, ik), pproj, fbar, pibar, ebar=eb(nocc + 1:nmo, ik))
            END IF
            cb(:, nocc + 1:nmo, ik) = cb(:, nocc + 1:nmo, ik) + cbv
         END IF
         ! M = C_vir^H S IAO (nvir, niao): dPi = (1 - Pi) dM M^+ + h.c.,
         ! Mbar = (1 - Pi)(Pibar + Pibar^H) (M^+)^H, (M^+)^H = B_v (B_v^H M M^H B_v)^-1 B_v^H M
         mm(:, :) = CONJG(TRANSPOSE(w(:, nocc + 1:nmo, ik)))
         IF (nvvo > 0) THEN
            CALL zmm('C', 'N', bv, mm, tmp2)
            CALL zmm('N', 'C', tmp2, tmp2, tmp)
            CALL chol_solve(tmp, tmp2)
            CALL zmm('N', 'N', bv, tmp2, pinv)
            pibar(:, :) = pibar + CONJG(TRANSPOSE(pibar))
            CALL zmm('N', 'N', pibar, pinv, mbar)
            CALL zmm('N', 'N', pproj, mbar, pinv)
            mbar(:, :) = mbar - pinv
            ! M = W_vir^H
            wbar(:, nocc + 1:nmo, ik) = wbar(:, nocc + 1:nmo, ik) + CONJG(TRANSPOSE(mbar))
         END IF
         ! W = IAO^H S C: IAObar = S C Wbar^H, Sbar += IAO Wbar C^H
         CALL w_adjoint(kp%s(:, :, ik), kpl%c(:, :, ik), iao(:, :, ik), wbar(:, :, ik), abar, s_bar(:, :, ik), &
                        cb(:, :, ik))
         CALL iao_adjoint(kpl%c(:, 1:nocc, ik), kp%s(:, :, ik), smin(:, :, ik), som(:, :, ik), abar, &
                          s_bar(:, :, ik), smin_bar(:, :, ik), som_bar(:, :, ik), cb(:, 1:nocc, ik))
      END DO
      DEALLOCATE (bv, bvbar, pibar, pproj, mm, pinv, mbar, tmp, tmp2, y, fbar, abar)

      CALL lrlosc_lattice_2c_force(qs_env, kp, orb, orb, lrlosc_op_overlap, op, 0.0_dp, kp%xkp, s_bar, grad)
      CALL lrlosc_lattice_2c_force(qs_env, kp, minb, minb, lrlosc_op_overlap, op, 0.0_dp, kp%xkp, smin_bar, grad)
      CALL lrlosc_lattice_2c_force(qs_env, kp, orb, minb, lrlosc_op_overlap, op, 0.0_dp, kp%xkp, som_bar, grad)

      IF (PRESENT(cpar_bar)) cpar_bar(:, :, :) = cpar_bar + cb
      IF (PRESENT(eps_bar)) eps_bar(:, :) = eps_bar + eb
      DEALLOCATE (cb, eb, cbv, fs)
      DEALLOCATE (smin, som, iao, iao_atom, w, b, fr, full, fullbar, wbar, bbar, s_bar, smin_bar, som_bar)
      CALL lrlosc_basis_release(minb)
      CALL lrlosc_kp_release(kpl)
      CALL timestop(handle)
   END SUBROUTINE lrlosc_loc_gradient

! **************************************************************************************************
!> \brief Adjoint of W = A^H S C: Abar = S C Wbar^H, Sbar += A Wbar C^H, Cbar += S A Wbar
!> \param s ...
!> \param c ...
!> \param a ...
!> \param wbar ...
!> \param abar ...
!> \param sbar accumulated
!> \param cbar accumulated
! **************************************************************************************************
   SUBROUTINE w_adjoint(s, c, a, wbar, abar, sbar, cbar)
      COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(IN)      :: s, c, a, wbar
      COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(OUT)     :: abar
      COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(INOUT)   :: sbar, cbar

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: sc, aw

      ALLOCATE (sc(SIZE(c, 1), SIZE(c, 2)), aw(SIZE(a, 1), SIZE(c, 2)))
      CALL zmm('N', 'N', s, c, sc)
      CALL zmm('N', 'C', sc, wbar, abar)
      CALL zmm('N', 'N', a, wbar, aw)
      CALL zmm('N', 'C', aw, c, sbar, beta=z_one)
      ! Cbar += S A Wbar
      CALL zmm('N', 'N', s, aw, cbar, beta=z_one)
      DEALLOCATE (sc, aw)
   END SUBROUTINE w_adjoint

! **************************************************************************************************
!> \brief Adjoint of the semicanonical frozen complement Y (columns y_j in the complement of Pi,
!>        Y^H e Y = diag(lambda), largest entry of each column real positive) with respect to Pi:
!>          dy_j = -Pi dPi y_j + sum_{l/=j} y_l c_lj + i beta_j y_j,
!>          c_lj = -(y_l^H dPi Pi e y_j + y_l^H e Pi dPi y_j)/(lambda_j - lambda_l),
!>          beta_j = -Im(dy0_j(imax))/y_j(imax)  (MO pivot), or with cvir for the AO pivot
!>          beta_j = -Im((cvir dy0_j)(imax))/(cvir y_j)(imax).
!> \param y (nvir, nf)
!> \param e virtual energies
!> \param pproj Pi (nvir, nvir)
!> \param ybar (nvir, nf), overwritten
!> \param pibar accumulated
!> \param cvir AO coefficients of the virtual MOs (nao, nvir): phase fixed on the largest AO coefficient
!> \param ebar optional (nvir), accumulated: adjoint of e (dM = Q de Q rotates the complement)
!> \param cvir_bar optional (nao, nvir), accumulated: AO-pivot phase adjoint w.r.t. cvir
! **************************************************************************************************
   SUBROUTINE complement_adjoint(y, e, pproj, ybar, pibar, cvir, ebar, cvir_bar)
      COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(IN)      :: y
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: e
      COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(IN)      :: pproj
      COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(INOUT)   :: ybar, pibar
      COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(IN), &
         OPTIONAL                                        :: cvir
      REAL(KIND=dp), DIMENSION(:), INTENT(INOUT), &
         OPTIONAL                                        :: ebar
      COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(INOUT), &
         OPTIONAL                                        :: cvir_bar

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:)        :: phi

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: ey, f, pe, t1
      INTEGER                                            :: imax, j, l, nf, nv
      REAL(KIND=dp)                                      :: gap, omega, scale
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: lam

      nv = SIZE(y, 1)
      nf = SIZE(y, 2)
      ALLOCATE (ey(nv, nf), pe(nv, nf), f(nf, nf), t1(nv, nf), lam(nf))
      DO j = 1, nf
         ey(:, j) = e*y(:, j)
         lam(j) = REAL(DOT_PRODUCT(y(:, j), ey(:, j)), dp)
      END DO
      scale = MAX(MAXVAL(ABS(e)), 1.0_dp)
      ! phase fix: ybar_j += i omega_j e_imax, omega_j = Im(ybar_j^H y_j)/y_j(imax); with the AO pivot
      ! phi = cvir y: ybar_j += i omega_j conj(cvir(imax, :)), omega_j = Im(ybar_j^H y_j)/phi_j(imax)
      IF (PRESENT(cvir)) ALLOCATE (phi(SIZE(cvir, 1)))
      DO j = 1, nf
         IF (PRESENT(cvir)) THEN
            phi(:) = MATMUL(cvir, y(:, j))
            imax = MAXLOC(ABS(phi), 1)
            omega = AIMAG(DOT_PRODUCT(ybar(:, j), y(:, j)))/REAL(phi(imax), dp)
            ybar(:, j) = ybar(:, j) + CMPLX(0.0_dp, omega, KIND=dp)*CONJG(cvir(imax, :))
            ! the pivot also moves with cvir: cvir_bar(imax, :) += i omega conj(y)
            IF (PRESENT(cvir_bar)) cvir_bar(imax, :) = cvir_bar(imax, :) + CMPLX(0.0_dp, omega, KIND=dp)*CONJG(y(:, j))
         ELSE
            imax = MAXLOC(ABS(y(:, j)), 1)
            omega = AIMAG(DOT_PRODUCT(ybar(:, j), y(:, j)))/REAL(y(imax, j), dp)
            ybar(imax, j) = ybar(imax, j) + CMPLX(0.0_dp, omega, KIND=dp)
         END IF
      END DO
      IF (PRESENT(cvir)) DEALLOCATE (phi)
      ! rotations within the complement: K_lj = (y_l^H ybar_j)/(lambda_j - lambda_l)
      CALL zmm('C', 'N', y, ybar, f)
      DO j = 1, nf
         DO l = 1, nf
            IF (l == j) THEN
               f(l, j) = z_zero
            ELSE
               gap = lam(j) - lam(l)
               IF (ABS(gap) < min_gap*scale) CALL cp_abort(__LOCATION__, &
                  "lrLOSC2 localization gradient: degenerate frozen-complement energies")
               f(l, j) = f(l, j)/gap
            END IF
         END DO
      END DO
      ! the energies rotate the complement: c_lj += y_l^H de y_j/(lambda_j - lambda_l)
      IF (PRESENT(ebar)) THEN
         DO j = 1, nf
            DO l = 1, nf
               IF (l == j) CYCLE
               ebar(:) = ebar(:) + REAL(CONJG(f(l, j))*CONJG(y(:, l))*y(:, j), dp)
            END DO
         END DO
      END IF
      CALL zmm('N', 'N', pproj, ey, pe)
      ! Pibar -= Y K PE^H + PE K Y^H + Pi Ybar Y^H
      CALL zmm('N', 'N', y, f, t1)
      CALL zmm('N', 'C', t1, pe, pibar, alpha=-z_one, beta=z_one)
      CALL zmm('N', 'N', pe, f, t1)
      CALL zmm('N', 'C', t1, y, pibar, alpha=-z_one, beta=z_one)
      CALL zmm('N', 'N', pproj, ybar, t1)
      CALL zmm('N', 'C', t1, y, pibar, alpha=-z_one, beta=z_one)
      DEALLOCATE (ey, pe, f, t1, lam)
   END SUBROUTINE complement_adjoint

! **************************************************************************************************
!> \brief Adjoint of Y = vec_lowdin(x, S) = x (x^H S x)^-1/2
!> \param x ...
!> \param s ...
!> \param ybar ...
!> \param xbar accumulated
!> \param sbar accumulated
! **************************************************************************************************
   SUBROUTINE lowdin_adjoint(x, s, ybar, xbar, sbar)
      COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(IN)      :: x, s, ybar
      COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(INOUT)   :: xbar, sbar

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: g, gbar, nbar, nh, sx, t
      INTEGER                                            :: m, n

      m = SIZE(x, 1)
      n = SIZE(x, 2)
      ALLOCATE (sx(m, n), g(n, n), nh(n, n), nbar(n, n), gbar(n, n), t(m, n))
      CALL zmm('N', 'N', s, x, sx)
      CALL zmm('C', 'N', x, sx, g)
      g(:, :) = 0.5_dp*(g + CONJG(TRANSPOSE(g)))
      nh(:, :) = g
      CALL herm_power(nh, -0.5_dp, 0.0_dp)
      ! Y = x N
      CALL zmm('N', 'N', ybar, nh, xbar, beta=z_one)
      CALL zmm('C', 'N', x, ybar, nbar)
      CALL herm_power_adjoint(g, -0.5_dp, 0.0_dp, nbar, gbar)
      ! G = x^H S x with Gbar Hermitian: xbar += 2 S x Gbar, Sbar += x Gbar x^H
      CALL zmm('N', 'N', sx, gbar, xbar, alpha=(2.0_dp, 0.0_dp), beta=z_one)
      CALL zmm('N', 'N', x, gbar, t)
      CALL zmm('N', 'C', t, x, sbar, beta=z_one)
      DEALLOCATE (sx, g, nh, nbar, gbar, t)
   END SUBROUTINE lowdin_adjoint

! **************************************************************************************************
!> \brief Adjoint of X = S^-1 B (Hermitian S): Bbar += S^-1 Xbar, Sbar -= (S^-1 Xbar) X^H
!> \param s ...
!> \param x the solution
!> \param xbar ...
!> \param bbar accumulated
!> \param sbar accumulated
! **************************************************************************************************
   SUBROUTINE solve_adjoint(s, x, xbar, bbar, sbar)
      COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(IN)      :: s, x, xbar
      COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(INOUT)   :: bbar, sbar

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: t

      ALLOCATE (t(SIZE(xbar, 1), SIZE(xbar, 2)))
      t(:, :) = xbar
      CALL chol_solve(s, t)
      bbar(:, :) = bbar + t
      CALL zmm('N', 'C', t, x, sbar, alpha=-z_one, beta=z_one)
      DEALLOCATE (t)
   END SUBROUTINE solve_adjoint

! **************************************************************************************************
!> \brief Adjoint of lrlosc_iao_coefficients at one k (C_occ frozen):
!>          t1 = Smin^-1 Som^H C, c0 = S^-1 Som t1, ct = lowdin(c0), p12 = S^-1 Som,
!>          a = p12 - P2 S p12 - P1 S p12 + 2 P1 S P2 S p12 (P1 = C C^H, P2 = ct ct^H), IAO = lowdin(a)
!> \param cocc ...
!> \param s ...
!> \param smin ...
!> \param som ...
!> \param abar IAO adjoint
!> \param sbar accumulated
!> \param sminbar accumulated
!> \param sombar accumulated
!> \param coccbar accumulated: adjoint w.r.t. C_occ (P1 = C C^H, Som^H C)
! **************************************************************************************************
   SUBROUTINE iao_adjoint(cocc, s, smin, som, abar, sbar, sminbar, sombar, coccbar)
      COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(IN)      :: cocc, s, smin, som, abar
      COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(INOUT)   :: sbar, sminbar, sombar, coccbar

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :) :: a, a_bar, c0, c0_bar, ccs1, ccs1_bar, ccs2, &
                                                        ccs2_bar, ct, ct_bar, p12, p12_bar, p1, p2, &
                                                        p2_bar, t1, t1_bar, t2, t2_bar, t3, t3_bar, &
                                                        y0, y0_bar, z0, z0_bar
      INTEGER                                            :: nao, nmin, nocc

      nao = SIZE(s, 1)
      nmin = SIZE(smin, 1)
      nocc = SIZE(cocc, 2)
      ALLOCATE (a(nao, nmin), a_bar(nao, nmin), c0(nao, nocc), c0_bar(nao, nocc), ccs1(nao, nao), &
                ccs1_bar(nao, nao), ccs2(nao, nao), ccs2_bar(nao, nao), ct(nao, nocc), ct_bar(nao, nocc), &
                p12(nao, nmin), p12_bar(nao, nmin), p1(nao, nao), p2(nao, nao), p2_bar(nao, nao), &
                t1(nmin, nocc), t1_bar(nmin, nocc), t2(nao, nmin), t2_bar(nao, nmin), t3(nao, nmin), &
                t3_bar(nao, nmin), y0(nao, nocc), y0_bar(nao, nocc), z0(nmin, nocc), z0_bar(nmin, nocc))
      ! forward
      CALL zmm('C', 'N', som, cocc, z0)
      t1(:, :) = z0
      CALL chol_solve(smin, t1)
      CALL zmm('N', 'N', som, t1, y0)
      c0(:, :) = y0
      CALL chol_solve(s, c0)
      ct(:, :) = c0
      CALL lowdin_inplace(ct, s)
      p12(:, :) = som
      CALL chol_solve(s, p12)
      CALL zmm('N', 'C', cocc, cocc, p1)
      CALL zmm('N', 'N', p1, s, ccs1)
      CALL zmm('N', 'C', ct, ct, p2)
      CALL zmm('N', 'N', p2, s, ccs2)
      CALL zmm('N', 'N', ccs2, p12, t2)
      CALL zmm('N', 'N', ccs1, p12, t3)
      a(:, :) = p12 - t2 - t3
      CALL zmm('N', 'N', ccs1, t2, a, alpha=(2.0_dp, 0.0_dp), beta=z_one)

      ! IAO = lowdin(a)
      a_bar = z_zero
      CALL lowdin_adjoint(a, s, abar, a_bar, sbar)
      ! a = p12 - t2 - t3 + 2 ccs1 t2
      p12_bar(:, :) = a_bar
      t3_bar(:, :) = -a_bar
      t2_bar(:, :) = -a_bar
      CALL zmm('C', 'N', ccs1, a_bar, t2_bar, alpha=(2.0_dp, 0.0_dp), beta=z_one)
      CALL zmm('N', 'C', a_bar, t2, ccs1_bar, alpha=(2.0_dp, 0.0_dp))
      ! t3 = ccs1 p12, t2 = ccs2 p12
      CALL zmm('N', 'C', t3_bar, p12, ccs1_bar, beta=z_one)
      CALL zmm('C', 'N', ccs1, t3_bar, p12_bar, beta=z_one)
      CALL zmm('N', 'C', t2_bar, p12, ccs2_bar)
      CALL zmm('C', 'N', ccs2, t2_bar, p12_bar, beta=z_one)
      ! ccs1 = P1 S, ccs2 = P2 S; P1 = C C^H: P1bar = ccs1bar S^H, Cbar += (P1bar + P1bar^H) C
      CALL zmm('N', 'N', p1, ccs1_bar, sbar, beta=z_one)
      CALL zmm('N', 'C', ccs1_bar, s, p2_bar)
      CALL zmm('N', 'N', p2_bar + CONJG(TRANSPOSE(p2_bar)), cocc, coccbar, beta=z_one)
      CALL zmm('N', 'N', p2, ccs2_bar, sbar, beta=z_one)
      CALL zmm('N', 'C', ccs2_bar, s, p2_bar)
      ! P2 = ct ct^H
      CALL zmm('N', 'N', p2_bar + CONJG(TRANSPOSE(p2_bar)), ct, ct_bar)
      ! ct = lowdin(c0)
      c0_bar = z_zero
      CALL lowdin_adjoint(c0, s, ct_bar, c0_bar, sbar)
      ! c0 = S^-1 y0, y0 = Som t1
      y0_bar = z_zero
      CALL solve_adjoint(s, c0, c0_bar, y0_bar, sbar)
      CALL zmm('N', 'C', y0_bar, t1, sombar, beta=z_one)
      CALL zmm('C', 'N', som, y0_bar, t1_bar)
      ! t1 = Smin^-1 z0, z0 = Som^H C
      z0_bar = z_zero
      CALL solve_adjoint(smin, t1, t1_bar, z0_bar, sminbar)
      CALL zmm('N', 'C', cocc, z0_bar, sombar, beta=z_one)
      ! z0 = Som^H C: Cbar += Som z0bar
      CALL zmm('N', 'N', som, z0_bar, coccbar, beta=z_one)
      ! p12 = S^-1 Som
      CALL solve_adjoint(s, p12, p12_bar, sombar, sbar)
      DEALLOCATE (a, a_bar, c0, c0_bar, ccs1, ccs1_bar, ccs2, ccs2_bar, ct, ct_bar, p12, p12_bar, p1, p2, &
                  p2_bar, t1, t1_bar, t2, t2_bar, t3, t3_bar, y0, y0_bar, z0, z0_bar)
   END SUBROUTINE iao_adjoint

! **************************************************************************************************
!> \brief x := x (x^H S x)^-1/2, the same operations as vec_lowdin
!> \param x ...
!> \param s ...
! **************************************************************************************************
   SUBROUTINE lowdin_inplace(x, s)
      COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(INOUT)   :: x
      COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(IN)      :: s

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: g, sx, t

      ALLOCATE (sx(SIZE(x, 1), SIZE(x, 2)), g(SIZE(x, 2), SIZE(x, 2)), t(SIZE(x, 1), SIZE(x, 2)))
      CALL zmm('N', 'N', s, x, sx)
      CALL zmm('C', 'N', x, sx, g)
      CALL herm_power(g, -0.5_dp, 0.0_dp)
      CALL zmm('N', 'N', x, g, t)
      x(:, :) = t
      DEALLOCATE (sx, g, t)
   END SUBROUTINE lowdin_inplace

! **************************************************************************************************
!> \brief Debug: L = sum_i g_i sum_R |s_iR|^4, s_iR = (1/Nk) sum_k exp(-2 pi i k.R) t_ik^H C_lo(:, i, k),
!>        for fixed g, t: invariant under the common phase of each LO and under its translation by
!>        a lattice vector (both symmetries of the localization), and dL/dR through the
!>        localization at frozen MOs
!> \param qs_env ...
!> \param kp ...
!> \param ctrl ...
!> \param lo ...
!> \param orb ...
!> \param unit_nr ...
! **************************************************************************************************
   SUBROUTINE lrlosc_debug_loc_gradient(qs_env, kp, ctrl, lo, orb, unit_nr)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(lrlosc_kp_type), INTENT(IN)                   :: kp
      TYPE(lrlosc_control_type), INTENT(IN)              :: ctrl
      TYPE(lrlosc_lo_type), INTENT(IN)                   :: lo
      TYPE(lrlosc_basis_type), INTENT(IN)                :: orb
      INTEGER, INTENT(IN)                                :: unit_nr

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: ph, sv
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)  :: clo_bar, t
      INTEGER                                            :: i, iat, ik, ir, mu, nao, nk, nmo
      REAL(KIND=dp)                                      :: lval
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: gw
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: grad

      nao = kp%nao
      nmo = lo%nlo
      nk = kp%nk
      ALLOCATE (t(nao, nmo, nk), clo_bar(nao, nmo, nk), gw(nmo), grad(3, kp%natom), ph(nk, nk), sv(nk, nmo))
      DO ik = 1, nk
         DO i = 1, nmo
            DO mu = 1, nao
               t(mu, i, ik) = CMPLX(COS(1.0_dp*mu + 2.0_dp*i + 3.7_dp*ik), SIN(0.5_dp*mu - 1.3_dp*i + 2.1_dp*ik), &
                                    KIND=dp)
            END DO
         END DO
         DO ir = 1, nk
            ph(ir, ik) = EXP(CMPLX(0.0_dp, twopi*DOT_PRODUCT(kp%xkp(:, ik), REAL(kp%rvec(:, ir), dp)), &
                                   KIND=dp))/REAL(nk, dp)
         END DO
      END DO
      DO i = 1, nmo
         gw(i) = 1.0_dp + 0.3_dp*COS(1.7_dp*i)
      END DO
      sv = z_zero
      DO i = 1, nmo
         DO ik = 1, nk
            sv(:, i) = sv(:, i) + CONJG(ph(:, ik))*DOT_PRODUCT(t(:, i, ik), lo%c_lo(:, i, ik))
         END DO
      END DO
      lval = 0.0_dp
      clo_bar = z_zero
      DO i = 1, nmo
         lval = lval + gw(i)*SUM(ABS(sv(:, i))**4)
         DO ik = 1, nk
            clo_bar(:, i, ik) = SUM(4.0_dp*gw(i)*ABS(sv(:, i))**2*sv(:, i)*ph(:, ik))*t(:, i, ik)
         END DO
      END DO
      grad = 0.0_dp
      CALL lrlosc_loc_gradient(qs_env, kp, ctrl, lo, orb, clo_bar, grad, unit_nr)
      IF (unit_nr > 0) THEN
         WRITE (unit_nr, '(T3,A,ES25.14)') "LRLOSC| debug L = sum g |s_iR|^4", lval
         DO iat = 1, kp%natom
            WRITE (unit_nr, '(T3,A,I6,3ES25.14)') "LRLOSC| debug dL/dR", iat, grad(:, iat)
         END DO
      END IF
      DEALLOCATE (t, clo_bar, gw, grad, ph, sv)
   END SUBROUTINE lrlosc_debug_loc_gradient

END MODULE lrlosc_loc_grad
