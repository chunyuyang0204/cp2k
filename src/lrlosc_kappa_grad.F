!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Explicit nuclear derivatives of the periodic lrLOSC2 Coulomb curvature at frozen orbital
!>        coefficients (stage 2 of the SCF 1 forces).
!>
!>        For a functional K = sum_R sum_ij g_R,ij kappa_R,ij the curvature enters through
!>          kappa_R = Re sum_q w_q exp(-2 pi i q.R) kappa_q + M_eps z z^T,
!>          kappa_q = D^H eps^-1 D,  D = T R_D,  eps = 1 + T Pi T^H,  T = V^1/2 M^-1,
!>          R_D = sum_k w_k raw_D(k),  Pi = sum_c s_c raw_c raw_c^H,  s_c = 4 w_k / gap_c.
!>        With G_q = Herm(w_q sum_R g_R exp(+2 pi i q.R)) and Y = eps^-1 D (Re Tr[A^H dB] notation):
!>          Dbar = 2 Y G,  epsbar = -Y G Y^H,  Omega = T^H epsbar T,  Rbar_D = T^H Dbar,
!>          Tbar = Dbar R_D^H + 2 epsbar T Pi,  (V^1/2)bar = Tbar M^-1,  (M^-1)bar = V^1/2 Tbar,
!>        followed by the matrix-function adjoints of V^1/2 and M^-1. The record adjoints
!>        raw_c bar = 2 s_c Omega raw_c and raw_D(k) bar = w_k Rbar_D are contracted with the
!>        three-centre derivatives (lrlosc_store_force), Mbar and Vbar with the two-centre lattice sums
!>        and the reciprocal Ewald part. The head adds zbar_i = M_eps sum_Rj (g_R,ij + g_R,ji) z_j
!>        through z_i = mean_k (C_lo^H S_k C_lo)_ii.
!>        Not covered yet: XC curvature, occupation-constrained response, parent-RPA dielectric, the
!>        responses of the coefficients and energies (stages 3 and 4).
!> \par History
!>       2026.11 created
! **************************************************************************************************
MODULE lrlosc_kappa_grad
   USE integral_library_types,          ONLY: coulomb_operator_type
   USE kinds,                           ONLY: dp
   USE lrlosc_integrals,                ONLY: lrlosc_basis_type,&
                                              lrlosc_coulomb_q_force,&
                                              lrlosc_lo_records_adjoint,&
                                              lrlosc_lattice_2c_force,&
                                              lrlosc_metric_operator,&
                                              lrlosc_op_overlap,&
                                              lrlosc_store_force
   USE lrlosc_linalg,                   ONLY: chol_solve,&
                                              herm_eig,&
                                              herm_power,&
                                              herm_power_adjoint,&
                                              identity,&
                                              z_one,&
                                              z_zero,&
                                              zmm
   USE lrlosc_store,                    ONLY: lrlosc_pair,&
                                              lrlosc_store_load_t,&
                                              lrlosc_store_type
   USE lrlosc_curvature,                ONLY: lrlosc_lo_potential,&
                                              lrlosc_nu_potential
   USE lrlosc_loc_grad,                 ONLY: lrlosc_loc_gradient
   USE lrlosc_parent_response,          ONLY: lrlosc_parent_rho_create,&
                                              lrlosc_parent_rho_release
   USE qs_rho_types,                    ONLY: qs_rho_type
   USE lrlosc_xc_grad,                  ONLY: lrlosc_xc_kappa_grad
   USE lrlosc_types,                    ONLY: lrlosc_control_type,&
                                              lrlosc_degen_none,&
                                              lrlosc_degen_smoothstep,&
                                              lrlosc_head_gb,&
                                              lrlosc_kappa_type,&
                                              lrlosc_kp_type,&
                                              lrlosc_lo_type,&
                                              lrlosc_metric_overlap,&
                                              lrlosc_xc_grid_pw
   USE mathconstants,                   ONLY: twopi
   USE message_passing,                 ONLY: mp_para_env_type
   USE particle_types,                  ONLY: particle_type
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
#include "./base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(len=*), PARAMETER, PRIVATE :: moduleN = 'lrlosc_kappa_grad'

   PUBLIC :: lrlosc_coulomb_kappa_grad, lrlosc_debug_kappa_gradient, lrlosc_response_forces, &
             lrlosc_scf2_multiplier, &
             lrlosc_debug_parent_direction

CONTAINS

! **************************************************************************************************
!> \brief Explicit nuclear gradient of K = Re sum_q Tr[G_q^H coulomb_q] at frozen coefficients
!> \param qs_env ...
!> \param kp ...
!> \param ctrl ...
!> \param lo ...
!> \param store compressed records of kp%c and lo%c_lo (reference gauge)
!> \param ri ...
!> \param orb ...
!> \param op RI metric operator of the records
!> \param op_range ...
!> \param m_q ...
!> \param v_q ...
!> \param g_q (nlo, nlo, nq) gradient with respect to the Coulomb curvature
!> \param para_env ...
!> \param grad (3, natom), accumulated
!> \param part debug: 1 replaces K by K2 = Re sum_q <A_q, M_q> + <B_q, V_q>, 2 by
!>        K3 = Re sum_q <A_q, Pi_q> + <B_q, R_D,q> (fixed A, B; g_q unused)
!> \param kpart value of K2 or K3
!> \param rd_bar_out adjoint of R_D,q (naux, nlo, nq): the LO side of the records
!> \param tbar_out adjoint of the T records of every pair (ntr, naux, npair), replicated:
!>        Tbar_p = 2 s T_p Omega_q^T, s = spin w_k/gap (the parent-MO side)
!> \param eps_bar parent-energy adjoint through the gaps (nmo, nk), accumulated (replicated)
!> \param clo_bar DEGENERATE_RESPONSE: C_lo adjoint of the occupation rows, accumulated (replicated)
!> \param cpar_bar DEGENERATE_RESPONSE: parent-MO adjoint of the occupation rows, accumulated (replicated)
!> \param no_force only the adjoints (eps_bar ...): the integral derivatives are skipped, grad unchanged
! **************************************************************************************************
   SUBROUTINE lrlosc_coulomb_kappa_grad(qs_env, kp, ctrl, lo, store, ri, orb, op, op_range, m_q, v_q, g_q, &
                                        para_env, grad, part, kpart, rd_bar_out, tbar_out, eps_bar, clo_bar, &
                                        cpar_bar, no_force)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(lrlosc_kp_type), INTENT(IN)                   :: kp
      TYPE(lrlosc_control_type), INTENT(IN)              :: ctrl
      TYPE(lrlosc_lo_type), INTENT(IN)                   :: lo
      TYPE(lrlosc_store_type), INTENT(INOUT)             :: store
      TYPE(lrlosc_basis_type), INTENT(IN)                :: ri, orb
      TYPE(coulomb_operator_type), INTENT(IN)            :: op
      REAL(KIND=dp), INTENT(IN)                          :: op_range
      COMPLEX(KIND=dp), DIMENSION(:, :, :), INTENT(IN)   :: m_q, v_q, g_q
      TYPE(mp_para_env_type), POINTER                    :: para_env
      REAL(KIND=dp), DIMENSION(:, :), INTENT(INOUT)      :: grad
      INTEGER, INTENT(IN), OPTIONAL                      :: part
      REAL(KIND=dp), INTENT(OUT), OPTIONAL               :: kpart
      COMPLEX(KIND=dp), DIMENSION(:, :, :), INTENT(OUT), &
         OPTIONAL                                        :: rd_bar_out
      COMPLEX(KIND=dp), DIMENSION(:, :, :), INTENT(OUT), &
         OPTIONAL                                        :: tbar_out
      REAL(KIND=dp), DIMENSION(:, :), INTENT(INOUT), &
         OPTIONAL                                        :: eps_bar
      COMPLEX(KIND=dp), DIMENSION(:, :, :), INTENT(INOUT), &
         OPTIONAL                                        :: clo_bar, cpar_bar
      LOGICAL, INTENT(IN), OPTIONAL                      :: no_force

      CHARACTER(len=*), PARAMETER :: routineN = 'lrlosc_coulomb_kappa_grad'
      REAL(KIND=dp), PARAMETER                           :: spin = 4.0_dp

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: b, dbar, dmat, eps, epsbar, g, minv, pim, &
                                                            rd, t, tbar, tbuf, tmp, vsq, w1, y
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)  :: m_bar, omega_q, rd_bar, v_bar
      INTEGER                                            :: handle, i, ia, ik, ikq, iq, j, naux, nk, &
                                                            nlo, nocc, ntr, p, mode
      LOGICAL                                            :: skip_force
      REAL(KIND=dp)                                      :: gbar, kp_val, wk
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: ebl

      CALL timeset(routineN, handle)
      mode = 0
      IF (PRESENT(part)) mode = part
      skip_force = .FALSE.
      IF (PRESENT(no_force)) skip_force = no_force
      IF (ctrl%degen_response /= lrlosc_degen_none .AND. ctrl%screening) THEN
         IF (mode /= 0) CALL cp_abort(__LOCATION__, &
            "lrLOSC2 DEBUG_KAPPA_PART 1/2 are not implemented with DEGENERATE_RESPONSE")
         CALL coulomb_occ_kappa_grad(qs_env, kp, ctrl, lo, store, ri, orb, op, op_range, m_q, v_q, g_q, &
                                     para_env, grad, rd_bar_out, tbar_out, eps_bar, clo_bar, cpar_bar, skip_force)
         CALL timestop(handle)
         RETURN
      END IF
      kp_val = 0.0_dp
      nk = kp%nk
      nlo = lo%nlo
      nocc = kp%nocc
      naux = ri%nbf
      ntr = store%ntr
      ALLOCATE (omega_q(naux, naux, nk), rd_bar(naux, nlo, nk), m_bar(naux, naux, nk), v_bar(naux, naux, nk))
      IF (PRESENT(tbar_out)) tbar_out = z_zero
      ALLOCATE (ebl(kp%nmo, nk))
      ebl = 0.0_dp
      ALLOCATE (minv(naux, naux), vsq(naux, naux), t(naux, naux), eps(naux, naux), epsbar(naux, naux), &
                pim(naux, naux), rd(naux, nlo), dmat(naux, nlo), y(naux, nlo), dbar(naux, nlo), g(nlo, nlo), &
                tbar(naux, naux), tmp(naux, naux), w1(naux, nlo), tbuf(MAX(ntr, 1), naux), b(MAX(ntr, 1), naux))
      DO iq = 1, nk
         minv(:, :) = m_q(:, :, iq)
         CALL herm_power(minv, -1.0_dp, ctrl%eps_ri_metric)
         vsq(:, :) = v_q(:, :, iq)
         CALL herm_power(vsq, 0.5_dp, ctrl%eps_coulomb)
         CALL zmm('N', 'N', vsq, minv, t)
         ! R_D and Pi from the records of the owned pairs
         rd = z_zero
         pim = z_zero
         DO ik = 1, nk
            p = lrlosc_pair(store, ik, iq)
            IF (store%owner(p) /= para_env%mepos) CYCLE
            ikq = kp%kpq(ik, iq)
            wk = kp%wkp(ik)
            rd(:, :) = rd + wk*TRANSPOSE(store%dmem(:, :, store%slot_d(p)))
            IF (.NOT. ctrl%screening .OR. ntr == 0) CYCLE
            CALL lrlosc_store_load_t(store, kp, p, tbuf)
            DO ia = 1, ntr
               i = MODULO(ia - 1, nocc) + 1
               j = (ia - 1)/nocc + 1
               b(ia, :) = SQRT(spin*wk/(kp%eps(nocc + j, ikq) - kp%eps(i, ik)))*tbuf(ia, :)
            END DO
            ! Pi = sum_c s_c raw_c raw_c^H = conj(B^H B)
            CALL zmm('C', 'N', b(1:ntr, :), b(1:ntr, :), tmp)
            pim(:, :) = pim + CONJG(tmp)
         END DO
         CALL para_env%sum(rd)
         CALL para_env%sum(pim)
         IF (mode /= 0) THEN
            omega_q(:, :, iq) = z_zero
            rd_bar(:, :, iq) = z_zero
            m_bar(:, :, iq) = z_zero
            v_bar(:, :, iq) = z_zero
            IF (mode == 1) THEN
               CALL debug_weights(kp, iq, 1, .TRUE., m_bar(:, :, iq))
               CALL debug_weights(kp, iq, 2, .TRUE., v_bar(:, :, iq))
               kp_val = kp_val + REAL(SUM(CONJG(m_bar(:, :, iq))*m_q(:, :, iq)), dp) + &
                        REAL(SUM(CONJG(v_bar(:, :, iq))*v_q(:, :, iq)), dp)
            ELSE
               CALL debug_weights(kp, iq, 3, .TRUE., omega_q(:, :, iq))
               CALL debug_weights(kp, iq, 4, .FALSE., rd_bar(:, :, iq))
               kp_val = kp_val + REAL(SUM(CONJG(omega_q(:, :, iq))*pim), dp) + &
                        REAL(SUM(CONJG(rd_bar(:, :, iq))*rd), dp)
            END IF
            CYCLE
         END IF
         CALL zmm('N', 'N', t, rd, dmat)
         g(:, :) = 0.5_dp*(g_q(:, :, iq) + CONJG(TRANSPOSE(g_q(:, :, iq))))
         IF (ctrl%screening) THEN
            ! eps = 1 + T Pi T^H, Y = eps^-1 D
            CALL zmm('N', 'C', pim, t, tmp)
            CALL zmm('N', 'N', t, tmp, eps)
            eps(:, :) = 0.5_dp*(eps + CONJG(TRANSPOSE(eps))) + identity(naux)
            y(:, :) = dmat
            CALL chol_solve(eps, y)
            CALL zmm('N', 'N', y, g, dbar, alpha=(2.0_dp, 0.0_dp))
            CALL zmm('N', 'N', y, g, w1)
            CALL zmm('N', 'C', w1, y, epsbar, alpha=(-1.0_dp, 0.0_dp))
         ELSE
            CALL zmm('N', 'N', dmat, g, dbar, alpha=(2.0_dp, 0.0_dp))
            epsbar = z_zero
         END IF
         ! Omega = T^H epsbar T, Rbar_D = T^H Dbar
         CALL zmm('N', 'N', epsbar, t, tmp)
         CALL zmm('C', 'N', t, tmp, omega_q(:, :, iq))
         ! parent side: Tbar_p = 2 s T_p Omega^T and the gap adjoint -Re sum_P conj(T) Tbar/(2 gap)
         IF ((PRESENT(tbar_out) .OR. PRESENT(eps_bar)) .AND. ctrl%screening .AND. ntr > 0) THEN
            DO ik = 1, nk
               p = lrlosc_pair(store, ik, iq)
               IF (store%owner(p) /= para_env%mepos) CYCLE
               ikq = kp%kpq(ik, iq)
               wk = kp%wkp(ik)
               CALL lrlosc_store_load_t(store, kp, p, tbuf)
               CALL zmm('N', 'T', tbuf(1:ntr, :), omega_q(:, :, iq), b(1:ntr, :))
               DO ia = 1, ntr
                  i = MODULO(ia - 1, nocc) + 1
                  j = (ia - 1)/nocc + 1
                  b(ia, :) = 2.0_dp*spin*wk/(kp%eps(nocc + j, ikq) - kp%eps(i, ik))*b(ia, :)
                  IF (PRESENT(eps_bar)) THEN
                     gbar = -REAL(SUM(CONJG(tbuf(ia, :))*b(ia, :)), dp)/(2.0_dp*(kp%eps(nocc + j, ikq) - kp%eps(i, ik)))
                     ebl(nocc + j, ikq) = ebl(nocc + j, ikq) + gbar
                     ebl(i, ik) = ebl(i, ik) - gbar
                  END IF
               END DO
               IF (PRESENT(tbar_out)) tbar_out(:, :, p) = b(1:ntr, :)
            END DO
         END IF
         CALL zmm('C', 'N', t, dbar, rd_bar(:, :, iq))
         ! Tbar = Dbar R_D^H + 2 epsbar T Pi
         CALL zmm('N', 'C', dbar, rd, tbar)
         CALL zmm('N', 'N', tmp, pim, tbar, alpha=(2.0_dp, 0.0_dp), beta=z_one)
         ! (V^1/2)bar = Tbar M^-1, (M^-1)bar = V^1/2 Tbar
         CALL zmm('N', 'N', tbar, minv, tmp)
         CALL herm_power_adjoint(v_q(:, :, iq), 0.5_dp, ctrl%eps_coulomb, tmp, v_bar(:, :, iq))
         CALL zmm('N', 'N', vsq, tbar, tmp)
         CALL herm_power_adjoint(m_q(:, :, iq), -1.0_dp, ctrl%eps_ri_metric, tmp, m_bar(:, :, iq))
      END DO
      DEALLOCATE (minv, vsq, t, eps, epsbar, pim, rd, dmat, y, dbar, g, tbar, tmp, w1, tbuf, b)

      IF (mode /= 1 .AND. .NOT. skip_force) &
         CALL lrlosc_store_force(store, kp, ri, orb, op, op_range, para_env, kp%c, nlo, lo%c_lo, omega_q, rd_bar, &
                                 spin, ctrl%max_memory, grad)
      IF (mode /= 2 .AND. .NOT. skip_force) &
         CALL lrlosc_coulomb_q_force(qs_env, kp, ri, ctrl%ri_metric == lrlosc_metric_overlap, ctrl%ri_omega, &
                                     ctrl%eps_integral, m_bar, v_bar, grad)
      IF (PRESENT(kpart)) kpart = kp_val
      IF (PRESENT(rd_bar_out)) rd_bar_out(:, :, :) = rd_bar
      IF (PRESENT(tbar_out)) CALL para_env%sum(tbar_out)
      CALL para_env%sum(ebl)
      IF (PRESENT(eps_bar)) eps_bar(:, :) = eps_bar + ebl
      DEALLOCATE (ebl)
      DEALLOCATE (omega_q, rd_bar, m_bar, v_bar)
      CALL timestop(handle)
   END SUBROUTINE lrlosc_coulomb_kappa_grad

! **************************************************************************************************
!> \brief Curvature gradient with the occupation-constrained response (DEGENERATE_RESPONSE), both
!>        orientations, spin 2 (lrlosc_rpa_coulomb):
!>          kappa = D^H eps^-1 D + A M A^H,  A = D^H eps^-1 X,  M = T K T^H = f(J^H J, G),
!>          G = sum_c J_c^H J_c/g_c - X^H eps^-1 X,  X = T_w Xi,  Xi = sum_c sqrt(spin w) raw_c J_c/g_c,
!>          eps = 1 + T_w Pi T_w^H,  Pi = sum_c (spin w/g_c) raw_c raw_c^H,
!>          J_c,n = sqrt(w) <LO_n|l><r|LO_n> (lo2co = C_lo^H S C of the parent MOs).
!>        The record adjoints of every pair go to lrlosc_store_force; the lo2co adjoint gives C_lo,
!>        parent-MO and explicit overlap terms.
!> \param qs_env ...
!> \param kp parent state
!> \param ctrl ...
!> \param lo ...
!> \param store ...
!> \param ri ...
!> \param orb ...
!> \param op ...
!> \param op_range ...
!> \param m_q ...
!> \param v_q ...
!> \param g_q ...
!> \param para_env ...
!> \param grad ...
!> \param rd_bar_out ...
!> \param tbar_out ...
!> \param eps_bar ...
!> \param clo_bar ...
!> \param cpar_bar ...
!> \param skip_force ...
! **************************************************************************************************
   SUBROUTINE coulomb_occ_kappa_grad(qs_env, kp, ctrl, lo, store, ri, orb, op, op_range, m_q, v_q, g_q, &
                                     para_env, grad, rd_bar_out, tbar_out, eps_bar, clo_bar, cpar_bar, skip_force)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(lrlosc_kp_type), INTENT(IN)                   :: kp
      TYPE(lrlosc_control_type), INTENT(IN)              :: ctrl
      TYPE(lrlosc_lo_type), INTENT(IN)                   :: lo
      TYPE(lrlosc_store_type), INTENT(INOUT)             :: store
      TYPE(lrlosc_basis_type), INTENT(IN)                :: ri, orb
      TYPE(coulomb_operator_type), INTENT(IN)            :: op
      REAL(KIND=dp), INTENT(IN)                          :: op_range
      COMPLEX(KIND=dp), DIMENSION(:, :, :), INTENT(IN)   :: m_q, v_q, g_q
      TYPE(mp_para_env_type), POINTER                    :: para_env
      REAL(KIND=dp), DIMENSION(:, :), INTENT(INOUT)      :: grad
      COMPLEX(KIND=dp), DIMENSION(:, :, :), INTENT(OUT), &
         OPTIONAL                                        :: rd_bar_out, tbar_out
      REAL(KIND=dp), DIMENSION(:, :), INTENT(INOUT), &
         OPTIONAL                                        :: eps_bar
      COMPLEX(KIND=dp), DIMENSION(:, :, :), INTENT(INOUT), &
         OPTIONAL                                        :: clo_bar, cpar_bar
      LOGICAL, INTENT(IN)                                :: skip_force

      REAL(KIND=dp), PARAMETER                           :: spin = 2.0_dp

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:)        :: jb, jr, raw, rawb
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :) :: abar, amat, dbar, dmat, eps, epsbar, g, gmat, gmbar, &
                                                        gram, grambar, igram, mmat, mbar, minv, pim, rd, t, &
                                                        tbar, tbuf, tmp, vsq, w1, w2, xbar, xi, xibar, xm, &
                                                        yd, yx, sb, cs
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)  :: bb, lo2co, m_bar, omega_q, rd_bar, s_bar, tbp, v_bar
      INTEGER                                            :: i, ia, ik, ikq, iori, iq, j, l, lt0, naux, nk, nlo, &
                                                            nmo, nocc, ntr, p, pt, rt0
      LOGICAL                                            :: rev
      REAL(KIND=dp)                                      :: a, gap, gb, op_range_s, sc, wk
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: ebl
      TYPE(coulomb_operator_type)                        :: op_s

      nk = kp%nk
      nlo = lo%nlo
      nmo = kp%nmo
      nocc = kp%nocc
      naux = ri%nbf
      ntr = store%ntr
      ALLOCATE (omega_q(naux, naux, nk), rd_bar(naux, nlo, nk), m_bar(naux, naux, nk), v_bar(naux, naux, nk), &
                tbp(MAX(ntr, 1), naux, nk*nk), bb(nlo, nmo, nk), lo2co(nlo, nmo, nk), ebl(nmo, nk))
      ALLOCATE (minv(naux, naux), vsq(naux, naux), t(naux, naux), eps(naux, naux), epsbar(naux, naux), &
                pim(naux, naux), rd(naux, nlo), dmat(naux, nlo), xi(naux, nlo), xm(naux, nlo), yd(naux, nlo), &
                yx(naux, nlo), dbar(naux, nlo), xbar(naux, nlo), xibar(naux, nlo), g(nlo, nlo), gram(nlo, nlo), &
                igram(nlo, nlo), gmat(nlo, nlo), amat(nlo, nlo), abar(nlo, nlo), mmat(nlo, nlo), mbar(nlo, nlo), &
                grambar(nlo, nlo), gmbar(nlo, nlo), tbar(naux, naux), tmp(naux, naux), w1(naux, nlo), &
                w2(nlo, nlo), tbuf(MAX(ntr, 1), naux), raw(naux), rawb(naux), jr(nlo), jb(nlo))
      tbp = z_zero
      bb = z_zero
      ebl = 0.0_dp
      ! occupation rows of the parent MOs: lo2co = C_lo^H S C
      ALLOCATE (cs(kp%nao, nmo))
      DO ik = 1, nk
         CALL zmm('N', 'N', kp%s(:, :, ik), kp%c(:, :, ik), cs)
         CALL zmm('C', 'N', lo%c_lo(:, :, ik), cs, lo2co(:, :, ik))
      END DO
      DEALLOCATE (cs)

      DO iq = 1, nk
         minv(:, :) = m_q(:, :, iq)
         CALL herm_power(minv, -1.0_dp, ctrl%eps_ri_metric)
         vsq(:, :) = v_q(:, :, iq)
         CALL herm_power(vsq, 0.5_dp, ctrl%eps_coulomb)
         CALL zmm('N', 'N', vsq, minv, t)
         rd = z_zero
         pim = z_zero
         xi = z_zero
         gram = z_zero
         igram = z_zero
         DO ik = 1, nk
            p = lrlosc_pair(store, ik, iq)
            IF (store%owner(p) /= para_env%mepos) CYCLE
            ikq = kp%kpq(ik, iq)
            wk = kp%wkp(ik)
            rd(:, :) = rd + wk*TRANSPOSE(store%dmem(:, :, store%slot_d(p)))
            DO iori = 1, 2
               CALL transitions(iori)
               DO ia = 1, ntr
                  CALL one_transition(ia)
                  sc = spin*wk/gap
                  a = SQRT(spin*wk)/gap
                  DO l = 1, naux
                     pim(:, l) = pim(:, l) + sc*raw*CONJG(raw(l))
                  END DO
                  DO l = 1, nlo
                     xi(:, l) = xi(:, l) + a*raw*jr(l)
                     gram(:, l) = gram(:, l) + CONJG(jr)*jr(l)
                     igram(:, l) = igram(:, l) + CONJG(jr)*jr(l)/gap
                  END DO
               END DO
            END DO
         END DO
         CALL para_env%sum(rd)
         CALL para_env%sum(pim)
         CALL para_env%sum(xi)
         CALL para_env%sum(gram)
         CALL para_env%sum(igram)
         CALL zmm('N', 'N', t, rd, dmat)
         CALL zmm('N', 'N', t, xi, xm)
         CALL zmm('N', 'C', pim, t, tmp)
         CALL zmm('N', 'N', t, tmp, eps)
         eps(:, :) = 0.5_dp*(eps + CONJG(TRANSPOSE(eps))) + identity(naux)
         yd(:, :) = dmat
         CALL chol_solve(eps, yd)
         yx(:, :) = xm
         CALL chol_solve(eps, yx)
         CALL zmm('C', 'N', dmat, yx, amat)
         CALL zmm('C', 'N', xm, yx, gmat)
         gmat(:, :) = igram - 0.5_dp*(gmat + CONJG(TRANSPOSE(gmat)))
         g(:, :) = 0.5_dp*(g_q(:, :, iq) + CONJG(TRANSPOSE(g_q(:, :, iq))))
         ! Mbar = A^H g A, then M and the kernel adjoint (gram, G)
         CALL zmm('N', 'N', g, amat, w2)
         CALL zmm('C', 'N', amat, w2, mbar)
         CALL occ_kernel_adjoint(gram, gmat, ctrl, mbar, mmat, grambar, gmbar)
         ! Abar = 2 g A M
         CALL zmm('N', 'N', w2, mmat, abar, alpha=(2.0_dp, 0.0_dp))
         ! Dbar = 2 Y_D g + Y_X Abar^H, Xbar = Y_D Abar - 2 Y_X Gbar,
         ! epsbar = -Y_D g Y_D^H - Y_D Abar Y_X^H + Y_X Gbar Y_X^H
         CALL zmm('N', 'N', yd, g, dbar, alpha=(2.0_dp, 0.0_dp))
         CALL zmm('N', 'C', yx, abar, dbar, beta=z_one)
         CALL zmm('N', 'N', yd, abar, xbar)
         CALL zmm('N', 'N', yx, gmbar, xbar, alpha=(-2.0_dp, 0.0_dp), beta=z_one)
         CALL zmm('N', 'N', yd, g, w1)
         CALL zmm('N', 'C', w1, yd, epsbar, alpha=(-1.0_dp, 0.0_dp))
         CALL zmm('N', 'N', yd, abar, w1)
         CALL zmm('N', 'C', w1, yx, epsbar, alpha=(-1.0_dp, 0.0_dp), beta=z_one)
         CALL zmm('N', 'N', yx, gmbar, w1)
         CALL zmm('N', 'C', w1, yx, epsbar, beta=z_one)
         epsbar(:, :) = 0.5_dp*(epsbar + CONJG(TRANSPOSE(epsbar)))
         ! Omega = T^H epsbar T, Rbar_D = T^H Dbar, Xibar = T^H Xbar
         CALL zmm('N', 'N', epsbar, t, tmp)
         CALL zmm('C', 'N', t, tmp, omega_q(:, :, iq))
         CALL zmm('C', 'N', t, dbar, rd_bar(:, :, iq))
         CALL zmm('C', 'N', t, xbar, xibar)
         ! Tbar = Dbar R_D^H + Xbar Xi^H + 2 epsbar T Pi
         CALL zmm('N', 'C', dbar, rd, tbar)
         CALL zmm('N', 'C', xbar, xi, tbar, beta=z_one)
         CALL zmm('N', 'N', tmp, pim, tbar, alpha=(2.0_dp, 0.0_dp), beta=z_one)
         CALL zmm('N', 'N', tbar, minv, tmp)
         CALL herm_power_adjoint(v_q(:, :, iq), 0.5_dp, ctrl%eps_coulomb, tmp, v_bar(:, :, iq))
         CALL zmm('N', 'N', vsq, tbar, tmp)
         CALL herm_power_adjoint(m_q(:, :, iq), -1.0_dp, ctrl%eps_ri_metric, tmp, m_bar(:, :, iq))
         ! transitions: record, gap and occupation-row adjoints
         DO ik = 1, nk
            p = lrlosc_pair(store, ik, iq)
            IF (store%owner(p) /= para_env%mepos) CYCLE
            ikq = kp%kpq(ik, iq)
            wk = kp%wkp(ik)
            DO iori = 1, 2
               CALL transitions(iori)
               DO ia = 1, ntr
                  CALL one_transition(ia)
                  sc = spin*wk/gap
                  a = SQRT(spin*wk)/gap
                  ! rawbar = 2 s Omega raw + a Xibar J^H
                  rawb(:) = 2.0_dp*sc*MATMUL(omega_q(:, :, iq), raw) + a*MATMUL(xibar, CONJG(jr))
                  ! gap: s, a and the 1/g of igram
                  gb = -sc/gap*REAL(DOT_PRODUCT(raw, MATMUL(omega_q(:, :, iq), raw)), dp) &
                       - a/gap*REAL(DOT_PRODUCT(raw, MATMUL(xibar, CONJG(jr))), dp) &
                       - REAL(SUM(jr*MATMUL(gmbar, CONJG(jr))), dp)/gap**2
                  ! Jbar = a raw^H Xibar + J (Grambar + Grambar^H) + J (Gbar + Gbar^H)/g
                  jb(:) = a*MATMUL(CONJG(raw), xibar) + MATMUL(jr, grambar + CONJG(TRANSPOSE(grambar))) + &
                          MATMUL(jr, gmbar + CONJG(TRANSPOSE(gmbar)))/gap
                  i = MODULO(ia - 1, nocc) + 1
                  j = (ia - 1)/nocc + 1
                  IF (rev) THEN
                     tbp(ia, :, pt) = tbp(ia, :, pt) + CONJG(rawb)
                     ebl(nocc + j, ik) = ebl(nocc + j, ik) + gb
                     ebl(i, ikq) = ebl(i, ikq) - gb
                     bb(:, nocc + j, ik) = bb(:, nocc + j, ik) + SQRT(wk)*jb*lo2co(:, i, ikq)
                     bb(:, i, ikq) = bb(:, i, ikq) + SQRT(wk)*CONJG(jb)*lo2co(:, nocc + j, ik)
                  ELSE
                     tbp(ia, :, p) = tbp(ia, :, p) + rawb
                     ebl(nocc + j, ikq) = ebl(nocc + j, ikq) + gb
                     ebl(i, ik) = ebl(i, ik) - gb
                     bb(:, i, ik) = bb(:, i, ik) + SQRT(wk)*jb*lo2co(:, nocc + j, ikq)
                     bb(:, nocc + j, ikq) = bb(:, nocc + j, ikq) + SQRT(wk)*CONJG(jb)*lo2co(:, i, ik)
                  END IF
               END DO
            END DO
         END DO
      END DO
      CALL para_env%sum(tbp)
      CALL para_env%sum(bb)
      CALL para_env%sum(ebl)

      ! explicit gradient: records, RI matrices, and the overlap in lo2co = C_lo^H S C (Sbar = C_lo B C^H)
      IF (skip_force) THEN
         IF (PRESENT(eps_bar)) eps_bar(:, :) = eps_bar + ebl
         DEALLOCATE (omega_q, rd_bar, m_bar, v_bar, tbp, bb, lo2co, ebl, minv, vsq, t, eps, epsbar, pim, rd, dmat, &
                     xi, xm, yd, yx, dbar, xbar, xibar, g, gram, igram, gmat, amat, abar, mmat, mbar, grambar, &
                     gmbar, tbar, tmp, w1, w2, tbuf, raw, rawb, jr, jb)
         RETURN
      END IF
      CALL lrlosc_store_force(store, kp, ri, orb, op, op_range, para_env, kp%c, nlo, lo%c_lo, omega_q, rd_bar, &
                              spin, ctrl%max_memory, grad, tbar_pairs=tbp)
      CALL lrlosc_coulomb_q_force(qs_env, kp, ri, ctrl%ri_metric == lrlosc_metric_overlap, ctrl%ri_omega, &
                                  ctrl%eps_integral, m_bar, v_bar, grad)
      ALLOCATE (s_bar(kp%nao, kp%nao, nk), sb(kp%nao, nmo), cs(kp%nao, nmo))
      DO ik = 1, nk
         CALL zmm('N', 'N', lo%c_lo(:, :, ik), bb(:, :, ik), sb)
         CALL zmm('N', 'C', sb, kp%c(:, :, ik), s_bar(:, :, ik))
         ! Cbar_par += S C_lo B, Cbar_lo += S C B^H
         IF (PRESENT(cpar_bar)) CALL zmm('N', 'N', kp%s(:, :, ik), sb, cpar_bar(:, :, ik), beta=z_one)
         IF (PRESENT(clo_bar)) THEN
            CALL zmm('N', 'N', kp%s(:, :, ik), kp%c(:, :, ik), cs)
            CALL zmm('N', 'C', cs, bb(:, :, ik), clo_bar(:, :, ik), beta=z_one)
         END IF
      END DO
      CALL lrlosc_metric_operator(.TRUE., 0.0_dp, 1.0_dp, op_s, op_range_s)
      CALL lrlosc_lattice_2c_force(qs_env, kp, orb, orb, lrlosc_op_overlap, op_s, 0.0_dp, kp%xkp, s_bar, grad)
      IF (PRESENT(rd_bar_out)) rd_bar_out(:, :, :) = rd_bar
      IF (PRESENT(tbar_out)) tbar_out(:, :, :) = tbp
      IF (PRESENT(eps_bar)) eps_bar(:, :) = eps_bar + ebl
      DEALLOCATE (s_bar, sb, cs)
      DEALLOCATE (omega_q, rd_bar, m_bar, v_bar, tbp, bb, lo2co, ebl, minv, vsq, t, eps, epsbar, pim, rd, dmat, xi, &
                  xm, yd, yx, dbar, xbar, xibar, g, gram, igram, gmat, amat, abar, mmat, mbar, grambar, gmbar, tbar, &
                  tmp, w1, w2, tbuf, raw, rawb, jr, jb)
   CONTAINS
      ! orientation: occ(k) -> vir(k+q) from T_p, or vir(k) -> occ(k+q) = conj of the reversed pair
      SUBROUTINE transitions(io)
         INTEGER, INTENT(IN)                               :: io

         rev = io == 2
         IF (rev) THEN
            pt = store%rv(p)
            lt0 = nocc
            rt0 = 0
         ELSE
            pt = p
            lt0 = 0
            rt0 = nocc
         END IF
         CALL lrlosc_store_load_t(store, kp, pt, tbuf)
      END SUBROUTINE transitions
      ! raw projection, gap and occupation row of transition ia of the current orientation
      SUBROUTINE one_transition(ic)
         INTEGER, INTENT(IN)                               :: ic

         INTEGER                                           :: io, jo

         io = MODULO(ic - 1, nocc) + 1
         jo = (ic - 1)/nocc + 1
         IF (rev) THEN
            raw(:) = CONJG(tbuf(ic, :))
            gap = kp%eps(nocc + jo, ik) - kp%eps(io, ikq)
            jr(:) = SQRT(wk)*lo2co(:, nocc + jo, ik)*CONJG(lo2co(:, io, ikq))
         ELSE
            raw(:) = tbuf(ic, :)
            gap = kp%eps(nocc + jo, ikq) - kp%eps(io, ik)
            jr(:) = SQRT(wk)*lo2co(:, io, ik)*CONJG(lo2co(:, nocc + jo, ikq))
         END IF
      END SUBROUTINE one_transition
   END SUBROUTINE coulomb_occ_kappa_grad

! **************************************************************************************************
!> \brief Occupation-mode kernel M = T K T^H of lrlosc_curvature occupation_kernel as a function of
!>        gram = J^H J and G = J^H chi J (modes s > 1e-3 of gram, T = V s^-1/2, q = 1 - r(s)^p,
!>        h = T^H G T, K = h^+ - h^+ Q^1/2 h Q^1/2 h^+), and its adjoint for Mbar (Hermitian)
!> \param gram ...
!> \param gmat ...
!> \param ctrl ...
!> \param mbar ...
!> \param mmat M
!> \param grambar ...
!> \param gmbar ...
! **************************************************************************************************
   SUBROUTINE occ_kernel_adjoint(gram, gmat, ctrl, mbar, mmat, grambar, gmbar)
      COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(IN)      :: gram, gmat
      TYPE(lrlosc_control_type), INTENT(IN)              :: ctrl
      COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(IN)      :: mbar
      COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(OUT)     :: mmat, grambar, gmbar

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: h, hbar, hp, hpbar, kb, km, tb, tm, u, v, vb, wb, wq
      INTEGER                                            :: i, j, m, n, nm
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: sel
      REAL(KIND=dp)                                      :: dr, f, r, sj, tol, x
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: dsig, s, sbar, sig, w

      n = SIZE(gram, 1)
      mmat = z_zero
      grambar = z_zero
      gmbar = z_zero
      ALLOCATE (v(n, n), s(n), sel(n), sig(n), dsig(n))
      v(:, :) = 0.5_dp*(gram + CONJG(TRANSPOSE(gram)))
      CALL herm_eig(v, s)
      nm = 0
      DO j = 1, n
         IF (s(j) <= 1.0E-3_dp) CYCLE
         nm = nm + 1
         sel(nm) = j
         sj = MIN(MAX(s(j), 0.0_dp), 1.0_dp)
         IF (ctrl%degen_response == lrlosc_degen_smoothstep) THEN
            IF (sj > 0.5_dp) THEN
               x = 1.0_dp - sj
               r = 1.0_dp - x*x*x*(10.0_dp + x*(-15.0_dp + 6.0_dp*x))
               dr = 30.0_dp*x*x*(1.0_dp - x)**2
            ELSE
               x = sj
               r = x*x*x*(10.0_dp + x*(-15.0_dp + 6.0_dp*x))
               dr = 30.0_dp*x*x*(1.0_dp - x)**2
            END IF
         ELSE
            r = sj
            dr = 1.0_dp
         END IF
         sig(nm) = SQRT(MAX(1.0_dp - r**ctrl%degen_power, 0.0_dp))
         ! d sigma / ds = -p r^(p-1) r'/(2 sigma) (0 where sigma vanishes)
         IF (sig(nm) > 1.0E-12_dp) THEN
            dsig(nm) = -ctrl%degen_power*r**(ctrl%degen_power - 1.0_dp)*dr/(2.0_dp*sig(nm))
         ELSE
            dsig(nm) = 0.0_dp
         END IF
      END DO
      IF (nm == 0) RETURN
      IF (ALL(sig(1:nm) == 1.0_dp)) RETURN
      ALLOCATE (tm(n, nm), h(nm, nm), u(nm, nm), w(nm), hp(nm, nm), wq(nm, nm), km(nm, nm), kb(nm, nm), &
                tb(n, nm), hpbar(nm, nm), wb(nm, nm), hbar(nm, nm), vb(n, n), sbar(n))
      DO m = 1, nm
         tm(:, m) = v(:, sel(m))/SQRT(s(sel(m)))
      END DO
      h(:, :) = MATMUL(CONJG(TRANSPOSE(tm)), MATMUL(gmat, tm))
      h(:, :) = 0.5_dp*(h + CONJG(TRANSPOSE(h)))
      u(:, :) = h
      CALL herm_eig(u, w)
      tol = 100.0_dp*EPSILON(1.0_dp)*REAL(MAX(1, nm), dp)*MAX(1.0_dp, MAXVAL(ABS(w)))
      hp = z_zero
      DO j = 1, nm
         IF (ABS(w(j)) > tol) hp = hp + MATMUL(u(:, j:j), CONJG(TRANSPOSE(u(:, j:j))))/w(j)
      END DO
      DO j = 1, nm
         wq(:, j) = sig(1:nm)*h(:, j)*sig(j)
      END DO
      km(:, :) = hp - MATMUL(hp, MATMUL(wq, hp))
      km(:, :) = 0.5_dp*(km + CONJG(TRANSPOSE(km)))
      mmat(:, :) = MATMUL(tm, MATMUL(km, CONJG(TRANSPOSE(tm))))

      ! adjoint: Kbar = T^H Mbar T, Tbar = 2 Mbar T K
      kb(:, :) = MATMUL(CONJG(TRANSPOSE(tm)), MATMUL(mbar, tm))
      tb(:, :) = 2.0_dp*MATMUL(mbar, MATMUL(tm, km))
      ! K = hp - hp W hp
      hpbar(:, :) = kb - MATMUL(kb, MATMUL(hp, wq)) - MATMUL(wq, MATMUL(hp, kb))
      hpbar(:, :) = 0.5_dp*(hpbar + CONJG(TRANSPOSE(hpbar)))
      wb(:, :) = -MATMUL(hp, MATMUL(kb, hp))
      ! W = diag(sig) h diag(sig)
      sbar = 0.0_dp
      DO j = 1, nm
         hbar(:, j) = sig(1:nm)*wb(:, j)*sig(j)
         f = 2.0_dp*REAL(SUM(CONJG(wb(:, j))*h(:, j)*sig(1:nm)), dp)
         sbar(sel(j)) = sbar(sel(j)) + f*dsig(j)
      END DO
      ! hp = h^+ (regular h): hbar -= hp hpbar hp
      hbar(:, :) = hbar - MATMUL(hp, MATMUL(hpbar, hp))
      hbar(:, :) = 0.5_dp*(hbar + CONJG(TRANSPOSE(hbar)))
      ! h = T^H G T
      gmbar(:, :) = MATMUL(tm, MATMUL(hbar, CONJG(TRANSPOSE(tm))))
      tb(:, :) = tb + 2.0_dp*MATMUL(gmat, MATMUL(tm, hbar))
      ! T = V_sel s^-1/2
      vb = z_zero
      DO m = 1, nm
         j = sel(m)
         vb(:, j) = tb(:, m)/SQRT(s(j))
         sbar(j) = sbar(j) - 0.5_dp*REAL(DOT_PRODUCT(v(:, j), tb(:, m)), dp)/s(j)**1.5_dp
      END DO
      ! eigen-decomposition gram = V diag(s) V^H
      u = z_zero
      DEALLOCATE (u)
      ALLOCATE (u(n, n))
      u(:, :) = MATMUL(CONJG(TRANSPOSE(v)), vb)
      DO j = 1, n
         DO i = 1, n
            IF (i == j) THEN
               u(i, j) = sbar(j)
            ELSE IF (ABS(s(j) - s(i)) > 1.0E-10_dp*MAX(1.0_dp, ABS(s(i)), ABS(s(j)))) THEN
               u(i, j) = u(i, j)/(s(j) - s(i))
            ELSE
               u(i, j) = z_zero
            END IF
         END DO
      END DO
      grambar(:, :) = MATMUL(v, MATMUL(u, CONJG(TRANSPOSE(v))))
      grambar(:, :) = 0.5_dp*(grambar + CONJG(TRANSPOSE(grambar)))
      DEALLOCATE (tm, h, u, w, hp, wq, km, kb, tb, hpbar, wb, hbar, vb, sbar)
   END SUBROUTINE occ_kernel_adjoint

! **************************************************************************************************
!> \brief Debug weights X_q = w_q sum_R a_R exp(+2 pi i q.R) with fixed real a_R (so X_-q = conj X_q),
!>        Hermitian-projected on request
!> \param kp ...
!> \param iq ...
!> \param seed ...
!> \param herm ...
!> \param x (n1, n2), overwritten
! **************************************************************************************************
   SUBROUTINE debug_weights(kp, iq, seed, herm, x)
      TYPE(lrlosc_kp_type), INTENT(IN)                   :: kp
      INTEGER, INTENT(IN)                                :: iq, seed
      LOGICAL, INTENT(IN)                                :: herm
      COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(OUT)     :: x

      COMPLEX(KIND=dp)                                   :: phase
      INTEGER                                            :: i, ir, j

      x = z_zero
      DO ir = 1, kp%nk
         phase = kp%wkp(iq)*EXP(CMPLX(0.0_dp, twopi*DOT_PRODUCT(kp%xq(:, iq), REAL(kp%rvec(:, ir), dp)), KIND=dp))
         DO j = 1, SIZE(x, 2)
            DO i = 1, SIZE(x, 1)
               x(i, j) = x(i, j) + phase*COS(REAL(seed + i + 2*j + 3*ir, dp))/REAL(1 + ABS(i - j), dp)
            END DO
         END DO
      END DO
      IF (herm) x(:, :) = 0.5_dp*(x + CONJG(TRANSPOSE(x)))
   END SUBROUTINE debug_weights

! **************************************************************************************************
!> \brief SCF 2 (ev-lrLOSC) forces: multiplier of the response energies eps = eps_par + Delta(eps),
!>        Delta_nk = <n|V(k)|n> with V of kappa(eps). Stationarity of
!>          E_L + mu.(eps_par + Delta(eps) - eps)
!>        in eps gives mu = dF/deps with F = E_L + sum mu_nk Delta_nk, solved by iteration: every
!>        pass is a curvature gradient (adjoints only) with the weights dE_L/dkappa + dL/dkappa.
!>        The gradient of F at fixed eps, with mu as the parent-energy adjoint, is the force
!>        (lrlosc_response_forces with mu).
!> \param qs_env ...
!> \param kl state of the occupations of E_L (SCF 2: kp; SCF 5: the SCF 1 orbitals)
!> \param lo2co_l lo2co of kl
!> \param kp parent state after the ev iterations (parent MOs, response energies)
!> \param lo2co_par lo2co of the parent MOs (the band corrections Delta)
!> \param ctrl ...
!> \param lo ...
!> \param kappa ...
!> \param store ...
!> \param ri ...
!> \param orb ...
!> \param op ...
!> \param op_range ...
!> \param m_q ...
!> \param v_q ...
!> \param para_env ...
!> \param unit_nr ...
!> \param mu (nmo, nk)
! **************************************************************************************************
   SUBROUTINE lrlosc_scf2_multiplier(qs_env, kl, lo2co_l, kp, lo2co_par, ctrl, lo, kappa, store, ri, orb, op, &
                                     op_range, m_q, v_q, para_env, unit_nr, mu)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(lrlosc_kp_type), INTENT(IN)                   :: kl
      COMPLEX(KIND=dp), DIMENSION(:, :, :), INTENT(IN)   :: lo2co_l
      TYPE(lrlosc_kp_type), INTENT(IN)                   :: kp
      COMPLEX(KIND=dp), DIMENSION(:, :, :), INTENT(IN)   :: lo2co_par
      TYPE(lrlosc_control_type), INTENT(IN)              :: ctrl
      TYPE(lrlosc_lo_type), INTENT(IN)                   :: lo
      TYPE(lrlosc_kappa_type), INTENT(IN)                :: kappa
      TYPE(lrlosc_store_type), INTENT(INOUT)             :: store
      TYPE(lrlosc_basis_type), INTENT(IN)                :: ri, orb
      TYPE(coulomb_operator_type), INTENT(IN)            :: op
      REAL(KIND=dp), INTENT(IN)                          :: op_range
      COMPLEX(KIND=dp), DIMENSION(:, :, :), INTENT(IN)   :: m_q, v_q
      TYPE(mp_para_env_type), POINTER                    :: para_env
      INTEGER, INTENT(IN)                                :: unit_nr
      REAL(KIND=dp), DIMENSION(:, :), INTENT(OUT)        :: mu

      CHARACTER(len=*), PARAMETER :: routineN = 'lrlosc_scf2_multiplier'
      INTEGER, PARAMETER                                 :: max_iter = 300
      REAL(KIND=dp), PARAMETER                           :: eps_mu = 1.0E-11_dp

      COMPLEX(KIND=dp)                                   :: phase
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: cw
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)  :: g_q, lam_k, lam_r, vnu
      INTEGER                                            :: handle, i, ik, iq, ir, it, n, nk, nlo, nmo
      REAL(KIND=dp)                                      :: dmu
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: ebar, grad
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: ge, gr

      CALL timeset(routineN, handle)
      nk = kp%nk
      nlo = lo%nlo
      nmo = kp%nmo
      ALLOCATE (lam_k(nlo, nlo, nk), lam_r(nlo, nlo, nk), ge(nlo, nlo, nk), gr(nlo, nlo, nk), &
                g_q(nlo, nlo, nk), vnu(nlo, nlo, nk), cw(nlo, nmo), ebar(nmo, nk), grad(3, kp%natom))
      DO ik = 1, nk
         DO n = 1, nmo
            cw(:, n) = lo2co_l(:, n, ik)*0.5_dp*kl%occ(n, ik)
         END DO
         CALL zmm('N', 'C', cw, lo2co_l(:, :, ik), lam_k(:, :, ik))
      END DO
      lam_r = z_zero
      DO ir = 1, nk
         DO ik = 1, nk
            phase = EXP(CMPLX(0.0_dp, -twopi*DOT_PRODUCT(kp%xkp(:, ik), REAL(kp%rvec(:, ir), dp)), KIND=dp))
            lam_r(:, :, ir) = lam_r(:, :, ir) + phase*lam_k(:, :, ik)/REAL(nk, dp)
         END DO
      END DO
      ge(:, :, :) = -ABS(lam_r)**2
      DO i = 1, nlo
         ge(i, i, kp%home_r) = ge(i, i, kp%home_r) + REAL(lam_r(i, i, kp%home_r), dp)
      END DO
      mu = 0.0_dp
      grad = 0.0_dp
      IF (unit_nr > 0) WRITE (unit_nr, '(/,T3,A)') "LRLOSC| forces: SCF 2 multiplier of the response energies"
      DO it = 1, max_iter
         gr(:, :, :) = ge
         IF (it > 1) THEN
            CALL lrlosc_nu_potential(kp, lo2co_par, kappa%kappa_r, mu, gr, vnu)
            gr(:, :, :) = gr + ge
         END IF
         g_q = z_zero
         DO iq = 1, nk
            DO ir = 1, nk
               phase = EXP(CMPLX(0.0_dp, twopi*DOT_PRODUCT(kp%xq(:, iq), REAL(kp%rvec(:, ir), dp)), KIND=dp))
               g_q(:, :, iq) = g_q(:, :, iq) + kp%wkp(iq)*phase*gr(:, :, ir)
            END DO
         END DO
         ebar = 0.0_dp
         CALL lrlosc_coulomb_kappa_grad(qs_env, kp, ctrl, lo, store, ri, orb, op, op_range, m_q, v_q, g_q, &
                                        para_env, grad, eps_bar=ebar, no_force=.TRUE.)
         dmu = MAXVAL(ABS(ebar - mu))
         mu(:, :) = ebar
         IF (unit_nr > 0) WRITE (unit_nr, '(T3,A,I5,2ES14.4)') "LRLOSC| multiplier iteration, max |mu|, change", &
            it, MAXVAL(ABS(mu)), dmu
         IF (dmu < eps_mu*MAX(1.0_dp, MAXVAL(ABS(mu)))) EXIT
      END DO
      IF (dmu >= eps_mu*MAX(1.0_dp, MAXVAL(ABS(mu)))) &
         CPWARN("lrLOSC2 SCF 2 forces: the response-energy multiplier did not converge")
      DEALLOCATE (lam_k, lam_r, ge, gr, g_q, vnu, cw, ebar, grad)
      CALL timestop(handle)
   END SUBROUTINE lrlosc_scf2_multiplier

! **************************************************************************************************
!> \brief Debug: K = sum_R sum_ij g_R,ij kappa_R,ij for fixed weights g and its explicit nuclear
!>        gradient at frozen coefficients (FD check with FROZEN_STATE_READ)
!> \param qs_env ...
!> \param kp ...
!> \param ctrl ...
!> \param lo ...
!> \param kappa assembled curvature (Coulomb part only)
!> \param store ...
!> \param ri ...
!> \param orb ...
!> \param op ...
!> \param op_range ...
!> \param m_q ...
!> \param v_q ...
!> \param para_env ...
!> \param unit_nr ...
! **************************************************************************************************
   SUBROUTINE lrlosc_debug_kappa_gradient(qs_env, kp, ctrl, lo, kappa, store, ri, orb, op, op_range, m_q, v_q, &
                                          para_env, unit_nr)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(lrlosc_kp_type), INTENT(IN)                   :: kp
      TYPE(lrlosc_control_type), INTENT(IN)              :: ctrl
      TYPE(lrlosc_lo_type), INTENT(IN)                   :: lo
      TYPE(lrlosc_kappa_type), INTENT(IN)                :: kappa
      TYPE(lrlosc_store_type), INTENT(INOUT)             :: store
      TYPE(lrlosc_basis_type), INTENT(IN)                :: ri, orb
      TYPE(coulomb_operator_type), INTENT(IN)            :: op
      REAL(KIND=dp), INTENT(IN)                          :: op_range
      COMPLEX(KIND=dp), DIMENSION(:, :, :), INTENT(IN)   :: m_q, v_q
      TYPE(mp_para_env_type), POINTER                    :: para_env
      INTEGER, INTENT(IN)                                :: unit_nr

      CHARACTER(len=*), PARAMETER :: routineN = 'lrlosc_debug_kappa_gradient'

      COMPLEX(KIND=dp)                                   :: phase
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: cz
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)  :: clo_bar, g_q, rdb
      INTEGER                                            :: handle, i, iat, ik, iq, ir, j, nk, nlo
      REAL(KIND=dp)                                      :: kpart, kval, kxc
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: wm, wv, zbar
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: grad
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: gr

      CALL timeset(routineN, handle)
      IF (ctrl%debug_kappa_part == 3 .AND. .NOT. ctrl%include_xc) CALL cp_abort(__LOCATION__, &
         "lrLOSC2 DEBUG_KAPPA_PART 3 (XC only) needs INCLUDE_XC")
      IF (ctrl%frozen_relocalize .AND. ctrl%debug_kappa_part /= 0) CALL cp_abort(__LOCATION__, &
         "lrLOSC2 DEBUG_KAPPA_GRADIENT with FROZEN_STATE_RELOCALIZE needs DEBUG_KAPPA_PART 0")
      nk = kp%nk
      nlo = lo%nlo
      ALLOCATE (gr(nlo, nlo, nk), g_q(nlo, nlo, nk), grad(3, kp%natom), zbar(nlo))
      DO ir = 1, nk
         DO j = 1, nlo
            DO i = 1, nlo
               gr(i, j, ir) = COS(REAL(i + 2*j + 3*ir, dp))/REAL(1 + ABS(i - j), dp)
            END DO
         END DO
      END DO
      kval = SUM(gr*kappa%kappa_r)
      IF (ctrl%frozen_relocalize) THEN
         ! LOs localized again at every geometry: K = sum_R sum_ij h_ij kappa_R,ij^2 is invariant under
         ! the LO phases and lattice translations; its weights g_R = 2 h kappa_R
         DO ir = 1, nk
            DO j = 1, nlo
               DO i = 1, nlo
                  gr(i, j, ir) = COS(REAL(i + 2*j, dp))/REAL(1 + ABS(i - j), dp)
               END DO
            END DO
         END DO
         kval = SUM(gr*kappa%kappa_r**2)
         gr(:, :, :) = 2.0_dp*gr*kappa%kappa_r
         ALLOCATE (clo_bar(kp%nao, nlo, nk), rdb(SIZE(m_q, 1), nlo, nk))
         clo_bar = z_zero
         rdb = z_zero
      END IF
      ! G_q = w_q sum_R g_R exp(+2 pi i q.R)
      g_q = z_zero
      DO iq = 1, nk
         DO ir = 1, nk
            phase = EXP(CMPLX(0.0_dp, twopi*DOT_PRODUCT(kp%xq(:, iq), REAL(kp%rvec(:, ir), dp)), KIND=dp))
            g_q(:, :, iq) = g_q(:, :, iq) + kp%wkp(iq)*phase*gr(:, :, ir)
         END DO
      END DO
      grad = 0.0_dp
      IF (ctrl%debug_kappa_part /= 3) THEN
         IF (ctrl%frozen_relocalize) THEN
            CALL lrlosc_coulomb_kappa_grad(qs_env, kp, ctrl, lo, store, ri, orb, op, op_range, m_q, v_q, g_q, &
                                           para_env, grad, rd_bar_out=rdb, clo_bar=clo_bar)
            CALL lrlosc_lo_records_adjoint(kp, ri, orb, op, op_range, para_env, nlo, lo%c_lo, rdb, clo_bar)
         ELSE
            CALL lrlosc_coulomb_kappa_grad(qs_env, kp, ctrl, lo, store, ri, orb, op, op_range, m_q, v_q, g_q, &
                                           para_env, grad, part=ctrl%debug_kappa_part, kpart=kpart)
         END IF
         IF (ctrl%debug_kappa_part /= 0) kval = kpart
      END IF
      IF (ctrl%include_xc .AND. (ctrl%debug_kappa_part == 0 .OR. ctrl%debug_kappa_part == 3)) THEN
         IF (ctrl%frozen_relocalize) THEN
            CALL lrlosc_xc_kappa_grad(qs_env, kp, orb, lo%c_lo, ctrl, g_q, grad, kpart, clo_bar)
         ELSE
            CALL lrlosc_xc_kappa_grad(qs_env, kp, orb, lo%c_lo, ctrl, g_q, grad, kpart)
         END IF
         ! the same functional from the forward curvature, Re sum_q <Herm G_q, kappa_xc^q>
         kxc = 0.0_dp
         DO iq = 1, nk
            kxc = kxc + 0.5_dp*REAL(SUM(CONJG(g_q(:, :, iq) + CONJG(TRANSPOSE(g_q(:, :, iq))))*kappa%xc_q(:, :, iq)), dp)
         END DO
         IF (unit_nr > 0) WRITE (unit_nr, '(T3,A,T46,2ES17.8)') "LRLOSC| debug K_xc forward / gradient grid", &
            kxc, kpart
         IF (ctrl%debug_kappa_part == 3) kval = kxc
      END IF
      ! screened head through the LO charges z_i = mean_k (C_lo^H S_k C_lo)_ii
      IF (ctrl%coulomb_head == lrlosc_head_gb .AND. ctrl%debug_kappa_part == 0) THEN
         IF (ctrl%frozen_relocalize) THEN
            CALL head_adjoint(qs_env, kp, lo, kappa, orb, gr, grad, clo_bar)
         ELSE
            CALL head_adjoint(qs_env, kp, lo, kappa, orb, gr, grad)
         END IF
      END IF
      ! response of the LOs localized again (frozen parent MOs)
      IF (ctrl%frozen_relocalize) THEN
         CALL lrlosc_loc_gradient(qs_env, kp, ctrl, lo, orb, clo_bar, grad, unit_nr)
         DEALLOCATE (clo_bar, rdb)
      END IF
      ! spectra of the metric and the Coulomb matrix (conditioning of T = V^1/2 M^-1)
      ALLOCATE (wm(SIZE(m_q, 1)), wv(SIZE(m_q, 1)), cz(SIZE(m_q, 1), SIZE(m_q, 1)))
      DO iq = 1, nk
         cz(:, :) = m_q(:, :, iq)
         CALL herm_eig(cz, wm)
         cz(:, :) = v_q(:, :, iq)
         CALL herm_eig(cz, wv)
         IF (unit_nr > 0) WRITE (unit_nr, '(T3,A,I4,4ES12.3)') "LRLOSC| debug q, M min/max, V min/max", &
            iq, wm(1), wm(SIZE(wm)), wv(1), wv(SIZE(wv))
      END DO
      DEALLOCATE (wm, wv, cz)
      IF (unit_nr > 0) THEN
         WRITE (unit_nr, '(T3,A,T46,ES35.20)') "LRLOSC| debug K = sum g kappa_R", kval
         DO iat = 1, kp%natom
            WRITE (unit_nr, '(T3,A,I6,3ES24.14)') "LRLOSC| debug dK/dR", iat, grad(:, iat)
         END DO
      END IF
      DEALLOCATE (gr, g_q, grad, zbar)
      CALL timestop(handle)
   END SUBROUTINE lrlosc_debug_kappa_gradient


! **************************************************************************************************
!> \brief Explicit gradient of the screened head kappa_R,ij += h z_i z_j through the LO charges
!>        z_i = sum_k w_k (C_lo^H S_k C_lo)_ii for weights g_R = dK/dkappa_R, and optionally Cbar_lo
!> \param qs_env ...
!> \param kp ...
!> \param lo ...
!> \param kappa ...
!> \param orb ...
!> \param gr (nlo, nlo, nk)
!> \param grad accumulated
!> \param clo_bar optional, accumulated
! **************************************************************************************************
   SUBROUTINE head_adjoint(qs_env, kp, lo, kappa, orb, gr, grad, clo_bar)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(lrlosc_kp_type), INTENT(IN)                   :: kp
      TYPE(lrlosc_lo_type), INTENT(IN)                   :: lo
      TYPE(lrlosc_kappa_type), INTENT(IN)                :: kappa
      TYPE(lrlosc_basis_type), INTENT(IN)                :: orb
      REAL(KIND=dp), DIMENSION(:, :, :), INTENT(IN)      :: gr
      REAL(KIND=dp), DIMENSION(:, :), INTENT(INOUT)      :: grad
      COMPLEX(KIND=dp), DIMENSION(:, :, :), INTENT(INOUT), &
         OPTIONAL                                        :: clo_bar

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: cz, sc
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)  :: xbar
      INTEGER                                            :: i, ik, ir, nk, nlo
      REAL(KIND=dp)                                      :: op_range_s
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: zbar
      TYPE(coulomb_operator_type)                        :: op_s

      nk = kp%nk
      nlo = lo%nlo
      ALLOCATE (zbar(nlo), xbar(kp%nao, kp%nao, nk), cz(kp%nao, nlo), sc(kp%nao, nlo))
      DO i = 1, nlo
         zbar(i) = 0.0_dp
         DO ir = 1, nk
            zbar(i) = zbar(i) + kappa%head_screened*SUM((gr(i, :, ir) + gr(:, i, ir))*kappa%charges)
         END DO
      END DO
      DO ik = 1, nk
         DO i = 1, nlo
            cz(:, i) = lo%c_lo(:, i, ik)*zbar(i)
         END DO
         CALL zmm('N', 'C', cz, lo%c_lo(:, :, ik), xbar(:, :, ik))
         xbar(:, :, ik) = kp%wkp(ik)*xbar(:, :, ik)
         IF (PRESENT(clo_bar)) THEN
            ! Cbar += 2 w_k zbar_i S C_lo
            CALL zmm('N', 'N', kp%s(:, :, ik), lo%c_lo(:, :, ik), sc)
            DO i = 1, nlo
               clo_bar(:, i, ik) = clo_bar(:, i, ik) + 2.0_dp*kp%wkp(ik)*zbar(i)*sc(:, i)
            END DO
         END IF
      END DO
      CALL lrlosc_metric_operator(.TRUE., 0.0_dp, 1.0_dp, op_s, op_range_s)
      CALL lrlosc_lattice_2c_force(qs_env, kp, orb, orb, lrlosc_op_overlap, op_s, 0.0_dp, kp%xkp, xbar, grad)
      DEALLOCATE (zbar, xbar, cz, sc)
   END SUBROUTINE head_adjoint

! **************************************************************************************************
!> \brief Curvature and LO responses of the SCF 1 force for self-localized LOs at frozen parent MOs
!>        (FROZEN_STATE_RELOCALIZE; the parent response, stage 4, is not included):
!>          E_L = sum_i kappa_0,ii lam_0,ii - sum_R,ij kappa_R,ij |lam_R,ij|^2,
!>        g_R = dE_L/dkappa_R, the explicit curvature gradient at the parent state, the C_lo adjoints of
!>        the records, the XC LO products, the head and of E_L at fixed kappa,
!>          Cbar_lo += (2/Nk) S P S C_lo V_k,
!>        and their localization response. The gradient is added to the particle forces.
!> \param qs_env ...
!> \param kp SCF 1 state (occupations and orbitals of lam and P)
!> \param kpp parent state of the curvature
!> \param ctrl ...
!> \param lo ...
!> \param kappa ...
!> \param store ...
!> \param ri ...
!> \param orb ...
!> \param op ...
!> \param op_range ...
!> \param m_q ...
!> \param v_q ...
!> \param para_env ...
!> \param unit_nr ...
!> \param cpar_out parent-MO adjoint in the localization coordinates lo%loc_c (stage 4)
!> \param epar_out parent-energy adjoint (stage 4)
!> \param mu SCF 2/5: multiplier of the response energies (lrlosc_scf2_multiplier); adds
!>        L = sum mu_nk <n|V_par(k)|n> (band corrections of the parent MOs kpp) to E_L: its curvature
!>        weights, its lam route (potential vnu) and its band route Bbar = 2 V_par lo2co_par diag(mu)
!>        (C_lo, parent-MO and overlap adjoints)
!> \param lo2co_par with mu: lo2co of the parent MOs kpp%c
! **************************************************************************************************
   SUBROUTINE lrlosc_response_forces(qs_env, kp, kpp, ctrl, lo, kappa, store, ri, orb, op, op_range, m_q, v_q, &
                                     para_env, unit_nr, cpar_out, epar_out, mu, lo2co_par)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(lrlosc_kp_type), INTENT(IN)                   :: kp, kpp
      TYPE(lrlosc_control_type), INTENT(IN)              :: ctrl
      TYPE(lrlosc_lo_type), INTENT(IN)                   :: lo
      TYPE(lrlosc_kappa_type), INTENT(IN)                :: kappa
      TYPE(lrlosc_store_type), INTENT(INOUT)             :: store
      TYPE(lrlosc_basis_type), INTENT(IN)                :: ri, orb
      TYPE(coulomb_operator_type), INTENT(IN)            :: op
      REAL(KIND=dp), INTENT(IN)                          :: op_range
      COMPLEX(KIND=dp), DIMENSION(:, :, :), INTENT(IN)   :: m_q, v_q
      TYPE(mp_para_env_type), POINTER                    :: para_env
      INTEGER, INTENT(IN)                                :: unit_nr
      COMPLEX(KIND=dp), DIMENSION(:, :, :), INTENT(OUT), &
         OPTIONAL                                        :: cpar_out
      REAL(KIND=dp), DIMENSION(:, :), INTENT(OUT), &
         OPTIONAL                                        :: epar_out
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN), &
         OPTIONAL                                        :: mu
      COMPLEX(KIND=dp), DIMENSION(:, :, :), INTENT(IN), &
         OPTIONAL                                        :: lo2co_par

      CHARACTER(len=*), PARAMETER :: routineN = 'lrlosc_response_forces'
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: bnu, snu
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)  :: s_bar, vnu, vpar
      REAL(KIND=dp)                                      :: op_range_s
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: gnu
      TYPE(coulomb_operator_type)                        :: op_s

      COMPLEX(KIND=dp)                                   :: phase
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: cw, pmat, t1, t2
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)  :: clo_bar, cpar, g_q, lam_k, lam_r, rdb, tbar, vk
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: qmat, t3, xdir
      INTEGER                                            :: handle, i, iat, ik, iq, ir, n, nao, nk, nlo, nmo
      REAL(KIND=dp)                                      :: dedt, e_l, kxc
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: ddir
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: epar
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: grad
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: gr
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(qs_rho_type), POINTER                         :: rho_par

      CALL timeset(routineN, handle)
      NULLIFY (rho_par)
      nk = kp%nk
      nao = kp%nao
      nmo = kp%nmo
      nlo = lo%nlo
      ALLOCATE (lam_k(nlo, nlo, nk), lam_r(nlo, nlo, nk), gr(nlo, nlo, nk), g_q(nlo, nlo, nk), &
                clo_bar(nao, nlo, nk), rdb(SIZE(m_q, 1), nlo, nk), vk(nlo, nlo, nk), grad(3, kp%natom), &
                cw(nlo, nmo), pmat(nao, nao), t1(nao, nlo), t2(nao, nlo))
      ! per-spin lam_R of the SCF 1 orbitals and g_R = dE_L/dkappa_R
      DO ik = 1, nk
         DO n = 1, nmo
            cw(:, n) = lo%lo2co(:, n, ik)*0.5_dp*kp%occ(n, ik)
         END DO
         CALL zmm('N', 'C', cw, lo%lo2co(:, :, ik), lam_k(:, :, ik))
      END DO
      lam_r = z_zero
      DO ir = 1, nk
         DO ik = 1, nk
            phase = EXP(CMPLX(0.0_dp, -twopi*DOT_PRODUCT(kp%xkp(:, ik), REAL(kp%rvec(:, ir), dp)), KIND=dp))
            lam_r(:, :, ir) = lam_r(:, :, ir) + phase*lam_k(:, :, ik)/REAL(nk, dp)
         END DO
      END DO
      gr(:, :, :) = -ABS(lam_r)**2
      DO i = 1, nlo
         gr(i, i, kp%home_r) = gr(i, i, kp%home_r) + REAL(lam_r(i, i, kp%home_r), dp)
      END DO
      IF (PRESENT(mu)) THEN
         IF (.NOT. PRESENT(lo2co_par)) CPABORT("lrlosc_response_forces: mu needs lo2co_par")
         ALLOCATE (gnu(nlo, nlo, nk), vnu(nlo, nlo, nk))
         CALL lrlosc_nu_potential(kpp, lo2co_par, kappa%kappa_r, mu, gnu, vnu)
         gr(:, :, :) = gr + gnu
         DEALLOCATE (gnu)
      END IF
      g_q = z_zero
      DO iq = 1, nk
         DO ir = 1, nk
            phase = EXP(CMPLX(0.0_dp, twopi*DOT_PRODUCT(kp%xq(:, iq), REAL(kp%rvec(:, ir), dp)), KIND=dp))
            g_q(:, :, iq) = g_q(:, :, iq) + kp%wkp(iq)*phase*gr(:, :, ir)
         END DO
      END DO

      ! explicit curvature gradient at the parent state, with the LO adjoints
      grad = 0.0_dp
      clo_bar = z_zero
      ! with the parent adjoints: cpar (w.r.t. kpp%c) and epar (kpp%eps)
      ALLOCATE (cpar(nao, nmo, nk), epar(nmo, nk), tbar(MAX(store%ntr, 1), SIZE(m_q, 1), nk*nk))
      cpar = z_zero
      epar = 0.0_dp
      CALL lrlosc_coulomb_kappa_grad(qs_env, kpp, ctrl, lo, store, ri, orb, op, op_range, m_q, v_q, g_q, &
                                     para_env, grad, rd_bar_out=rdb, tbar_out=tbar, eps_bar=epar, &
                                     clo_bar=clo_bar, cpar_bar=cpar)
      CALL lrlosc_lo_records_adjoint(kpp, ri, orb, op, op_range, para_env, nlo, lo%c_lo, rdb, clo_bar, &
                                     c_mo=kpp%c, tbar=tbar, cmo_bar=cpar)
      DEALLOCATE (tbar)
      IF (ctrl%include_xc) THEN
         IF (ctrl%xc_grid == lrlosc_xc_grid_pw) THEN
            ! the kernel of the parent density (Quickstep holds the SCF 1 density now)
            CALL lrlosc_parent_rho_create(qs_env, kpp, rho_par)
            CALL lrlosc_xc_kappa_grad(qs_env, kpp, orb, lo%c_lo, ctrl, g_q, grad, kxc, clo_bar, &
                                      cpar_bar=cpar, rho_par=rho_par)
            CALL lrlosc_parent_rho_release(rho_par)
         ELSE
            CALL lrlosc_xc_kappa_grad(qs_env, kpp, orb, lo%c_lo, ctrl, g_q, grad, kxc, clo_bar, cpar_bar=cpar)
         END IF
      END IF
      ! SCF 2 band functional L at fixed kappa: Bbar = (2/Nk) vnu lo2co f + 2 V lo2co diag(mu) (lo2co =
      ! C_lo^H S C): Cbar_lo += S C Bbar^H, Cbar_par += S C_lo Bbar, Sbar = C_lo Bbar C^H
      CALL lrlosc_lo_potential(kp, lo%lo2co, kappa%kappa_r, e_l, vk)
      IF (PRESENT(mu)) THEN
         ALLOCATE (bnu(nlo, nmo), snu(nao, nmo), s_bar(nao, nao, nk), vpar(nlo, nlo, nk))
         CALL lrlosc_lo_potential(kpp, lo2co_par, kappa%kappa_r, dedt, vpar)
         DO ik = 1, nk
            DO n = 1, nmo
               cw(:, n) = lo2co_par(:, n, ik)*kpp%occ(n, ik)*2.0_dp/REAL(nk, dp)
            END DO
            CALL zmm('N', 'N', vnu(:, :, ik), cw, bnu)
            DO n = 1, nmo
               cw(:, n) = lo2co_par(:, n, ik)*2.0_dp*mu(n, ik)
            END DO
            CALL zmm('N', 'N', vpar(:, :, ik), cw, bnu, beta=z_one)
            CALL zmm('N', 'N', lo%c_lo(:, :, ik), bnu, snu)
            CALL zmm('N', 'C', snu, kpp%c(:, :, ik), s_bar(:, :, ik))
            CALL zmm('N', 'N', kp%s(:, :, ik), snu, cpar(:, :, ik), beta=z_one)
            CALL zmm('N', 'N', kp%s(:, :, ik), kpp%c(:, :, ik), snu)
            CALL zmm('N', 'C', snu, bnu, clo_bar(:, :, ik), beta=z_one)
         END DO
         CALL lrlosc_metric_operator(.TRUE., 0.0_dp, 1.0_dp, op_s, op_range_s)
         CALL lrlosc_lattice_2c_force(qs_env, kp, orb, orb, lrlosc_op_overlap, op_s, 0.0_dp, kp%xkp, s_bar, grad)
         DEALLOCATE (bnu, snu, s_bar, vnu, vpar)
      END IF
      ! to the MO coordinates of the localization: kpp%c = loc_c Q, Q = loc_c^H S kpp%c
      ALLOCATE (qmat(nmo, nmo), t3(nao, nmo))
      DO ik = 1, nk
         CALL zmm('N', 'N', kp%s(:, :, ik), kpp%c(:, :, ik), t3)
         CALL zmm('C', 'N', lo%loc_c(:, :, ik), t3, qmat)
         t3(:, :) = cpar(:, :, ik)
         CALL zmm('N', 'C', t3, qmat, cpar(:, :, ik))
      END DO
      DEALLOCATE (qmat, t3)
      IF (ctrl%coulomb_head == lrlosc_head_gb) CALL head_adjoint(qs_env, kpp, lo, kappa, orb, gr, grad, clo_bar)
      IF (unit_nr > 0) THEN
         DO iat = 1, kp%natom
            WRITE (unit_nr, '(T3,A,I6,3ES20.10)') "LRLOSC| forces: curvature gradient", iat, grad(:, iat)
         END DO
      END IF

      ! E_L at fixed kappa: Cbar += (2/Nk) S P S C_lo V_k, P of the SCF 1 orbitals
      ! SCF 0/2: lam comes from the parent MOs themselves, Cbar_par += 2 w_k S Q S C f (Q = C_lo V C_lo^H)
      IF (ctrl%scf_mode == 0 .OR. ctrl%scf_mode == 2) THEN
         ALLOCATE (qmat(nao, nao), t3(nao, nmo))
         DO ik = 1, nk
            CALL zmm('N', 'N', lo%c_lo(:, :, ik), vk(:, :, ik), t1)
            CALL zmm('N', 'C', t1, lo%c_lo(:, :, ik), qmat)
            ! in the localization coordinates of cpar (P = C f C^H is the same in every MO gauge)
            CALL zmm('N', 'N', kp%s(:, :, ik), lo%loc_c(:, :, ik), t3)
            DO n = 1, nmo
               t3(:, n) = t3(:, n)*kpp%occ(n, ik)
            END DO
            CALL zmm('N', 'N', qmat, t3, t2(:, 1:nmo))
            CALL zmm('N', 'N', kp%s(:, :, ik), t2(:, 1:nmo), cpar(:, :, ik), alpha=CMPLX(2.0_dp*kp%wkp(ik), 0.0_dp, &
                                                                                               KIND=dp), beta=z_one)
         END DO
         DEALLOCATE (qmat, t3)
      END IF
      DO ik = 1, nk
         pmat = z_zero
         DO n = 1, nmo
            IF (kp%occ(n, ik) == 0.0_dp) CYCLE
            CALL zgerc_like(pmat, kp%c(:, n, ik), kp%occ(n, ik))
         END DO
         CALL zmm('N', 'N', kp%s(:, :, ik), lo%c_lo(:, :, ik), t1)
         CALL zmm('N', 'N', pmat, t1, t2)
         CALL zmm('N', 'N', kp%s(:, :, ik), t2, t1)
         CALL zmm('N', 'N', t1, vk(:, :, ik), clo_bar(:, :, ik), alpha=CMPLX(2.0_dp/REAL(nk, dp), 0.0_dp, KIND=dp), &
                  beta=z_one)
      END DO

      ! localization response at the frozen parent MOs
      CALL lrlosc_loc_gradient(qs_env, kpp, ctrl, lo, orb, clo_bar, grad, unit_nr, cpar_bar=cpar, eps_bar=epar)
      IF (unit_nr > 0) THEN
         DO iat = 1, kp%natom
            WRITE (unit_nr, '(T3,A,I6,3ES20.10)') "LRLOSC| forces: curvature + LO response gradient", iat, &
               grad(:, iat)
         END DO
      END IF
      ! debug: derivative along the parent direction C(t) = C exp(t X), eps(t) = eps + t d
      IF (ctrl%debug_parent_direction) THEN
         ALLOCATE (xdir(nmo, nmo), ddir(nmo), t3(nao, nmo))
         dedt = 0.0_dp
         DO ik = 1, nk
            CALL lrlosc_debug_parent_direction(kp, ik, xdir, ddir)
            CALL zmm('N', 'N', lo%loc_c(:, :, ik), xdir, t3)
            dedt = dedt + REAL(SUM(CONJG(cpar(:, :, ik))*t3), dp) + SUM(epar(:, ik)*ddir)
         END DO
         IF (unit_nr > 0) WRITE (unit_nr, '(T3,A,ES25.14)') "LRLOSC| debug dE/dt along the parent direction", dedt
         DEALLOCATE (xdir, ddir, t3)
      END IF
      IF (PRESENT(cpar_out)) cpar_out(:, :, :) = cpar
      IF (PRESENT(epar_out)) epar_out(:, :) = epar
      DEALLOCATE (cpar, epar)
      NULLIFY (particle_set)
      CALL get_qs_env(qs_env, particle_set=particle_set)
      DO iat = 1, kp%natom
         particle_set(iat)%f(:) = particle_set(iat)%f(:) - grad(:, iat)
      END DO
      DEALLOCATE (lam_k, lam_r, gr, g_q, clo_bar, rdb, vk, grad, cw, pmat, t1, t2)
      CALL timestop(handle)
   CONTAINS
      SUBROUTINE zgerc_like(a, x, f)
         COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(INOUT)  :: a
         COMPLEX(KIND=dp), DIMENSION(:), INTENT(IN)        :: x
         REAL(KIND=dp), INTENT(IN)                         :: f

         INTEGER                                           :: j

         DO j = 1, SIZE(x)
            a(:, j) = a(:, j) + f*x(:)*CONJG(x(j))
         END DO
      END SUBROUTINE zgerc_like
   END SUBROUTINE lrlosc_response_forces

! **************************************************************************************************
!> \brief Debug direction in the parent state: X_k anti-Hermitian with zero diagonal and an energy shift d
!> \param kp ...
!> \param ik ...
!> \param x (nmo, nmo)
!> \param d (nmo)
! **************************************************************************************************
   SUBROUTINE lrlosc_debug_parent_direction(kp, ik, x, d)
      TYPE(lrlosc_kp_type), INTENT(IN)                   :: kp
      INTEGER, INTENT(IN)                                :: ik
      COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(OUT)     :: x
      REAL(KIND=dp), DIMENSION(:), INTENT(OUT)           :: d

      INTEGER                                            :: m, n

      x = z_zero
      DO n = 1, kp%nmo
         DO m = 1, n - 1
            x(m, n) = 0.1_dp*CMPLX(COS(REAL(m + 2*n + 3*ik, dp)), SIN(REAL(2*m - n + ik, dp)), KIND=dp)
            x(n, m) = -CONJG(x(m, n))
         END DO
         d(n) = 0.02_dp*COS(1.7_dp*n + 0.9_dp*ik)
      END DO
   END SUBROUTINE lrlosc_debug_parent_direction

END MODULE lrlosc_kappa_grad
