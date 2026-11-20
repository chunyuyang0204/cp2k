!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Periodic lrLOSC2 curvature (rpaAllUnscreenedXC) and the fixed-curvature correction.
!>
!>        For each q, pair densities are fitted in the RI basis with the metric M(q) and
!>        whitened with the q+G=0-excluded Coulomb matrix V(q): L = V^1/2 M^-1 (P|op|rho).
!>          S(q)   = 4 sum_k w_k sum_ia L_ia L_ia^H / (e_a(k+q) - e_i(k)),  eps = 1 + S
!>          D_P,p  = sum_k w_k L_P,pp(k, k+q)
!>          kappa_H^q = D^H eps^-1 D,   kappa^q = kappa_H^q + kappa_xc^q
!>          kappa_R  = sum_q w_q exp(-2 pi i q.R) kappa^q + M_eps z z^T  (Gygi-Baldereschi head)
!>        The correction for one spin with lambda_R = mean_k exp(-2 pi i k.R) lambda_k is
!>          E = 1/2 [sum_i kappa_0,ii lambda_0,ii - sum_Rij kappa_R,ij |lambda_R,ij|^2],
!>          V_R,ij = 1/2 kappa_0,ii delta_R0 delta_ij - kappa_R,ij lambda_R,ij.
!> \par History
!>       2026.11 created
! **************************************************************************************************
MODULE lrlosc_curvature

   USE kinds,                           ONLY: dp
   USE lrlosc_linalg,                   ONLY: chol_solve,&
                                              herm_eig,&
                                              herm_power,&
                                              identity,&
                                              z_one,&
                                              z_zero,&
                                              zmm
   USE message_passing,                 ONLY: mp_para_env_type
   USE lrlosc_types,                    ONLY: lrlosc_control_type,&
                                              lrlosc_head_gb,&
                                              lrlosc_kappa_type,&
                                              lrlosc_kp_type,&
                                              lrlosc_lo_type
   USE mathconstants,                   ONLY: fourpi,&
                                              pi,&
                                              twopi
#include "./base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(len=*), PARAMETER, PRIVATE :: moduleN = 'lrlosc_curvature'

   PUBLIC :: lrlosc_rpa_coulomb, lrlosc_assemble_kappa, lrlosc_correction, lrlosc_madelung, &
             lrlosc_lo_charges, lrlosc_lo_potential, lrlosc_band_correction

CONTAINS

! **************************************************************************************************
!> \brief Bare and screened Coulomb curvatures kappa(nlo, nlo, nq), unweighted in q
!> \param kp ...
!> \param ctrl ...
!> \param c_lo (nao, nlo, nk)
!> \param b3c (nao, nao, naux, nk, iq) = (P|op| phi*_k,mu phi_k+q,nu) for q = q_list(iq)
!> \param q_list q points owned by this rank's q group
!> \param m_q RI metric (naux, naux, nq)
!> \param v_q Coulomb (naux, naux, nq)
!> \param bare ...
!> \param coulomb ...
!> \param para_env all ranks
!> \param para_env_grp ranks of the q group; they share the k points of every owned q
! **************************************************************************************************
   SUBROUTINE lrlosc_rpa_coulomb(kp, ctrl, c_lo, b3c, q_list, m_q, v_q, bare, coulomb, para_env, para_env_grp)
      TYPE(lrlosc_kp_type), INTENT(IN)                   :: kp
      TYPE(lrlosc_control_type), INTENT(IN)              :: ctrl
      COMPLEX(KIND=dp), DIMENSION(:, :, :), INTENT(IN)   :: c_lo
      COMPLEX(KIND=dp), DIMENSION(:, :, :, :, :), &
         INTENT(IN)                                      :: b3c
      INTEGER, DIMENSION(:), INTENT(IN)                  :: q_list
      COMPLEX(KIND=dp), DIMENSION(:, :, :), INTENT(IN)   :: m_q, v_q
      COMPLEX(KIND=dp), DIMENSION(:, :, :), INTENT(OUT)  :: bare, coulomb
      TYPE(mp_para_env_type), POINTER                    :: para_env, para_env_grp

      CHARACTER(len=*), PARAMETER                        :: routineN = 'lrlosc_rpa_coulomb'

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: d, eps, lt, minv, raw_d, sd, smat, t, &
                                                            vsq, x, y
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)  :: raw_t
      INTEGER                                            :: a, handle, i, ik, ikq, ip, iq, iql, naux, &
                                                            nao, nd_m, nd_v, nk, nlo, nocc, nvir
      REAL(KIND=dp)                                      :: gap, wk

      CALL timeset(routineN, handle)
      nk = kp%nk
      nao = kp%nao
      nlo = SIZE(c_lo, 2)
      nocc = kp%nocc
      nvir = kp%nmo - nocc
      naux = SIZE(m_q, 1)
      ALLOCATE (minv(naux, naux), vsq(naux, naux), t(naux, naux), smat(naux, naux), eps(naux, naux), &
                d(naux, nlo), raw_d(naux, nlo), raw_t(naux, nocc, nvir), lt(naux, nocc*nvir), &
                sd(naux, nlo))
      bare = z_zero
      coulomb = z_zero
      DO iql = 1, SIZE(q_list)
         iq = q_list(iql)
         ! whitening transform T = V^1/2 M^-1
         minv(:, :) = m_q(:, :, iq)
         CALL herm_power(minv, -1.0_dp, ctrl%eps_ri_metric, nd_m)
         vsq(:, :) = v_q(:, :, iq)
         CALL herm_power(vsq, 0.5_dp, ctrl%eps_coulomb, nd_v)
         CALL zmm('N', 'N', vsq, minv, t)
         d = z_zero
         smat = z_zero
         DO ik = 1, nk
            IF (MODULO(ik - 1, para_env_grp%num_pe) /= para_env_grp%mepos) CYCLE
            ikq = kp%kpq(ik, iq)
            wk = kp%wkp(ik)
            ! raw projections of the LO pair densities and of the occupied-virtual transitions
!$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(DYNAMIC) &
!$OMP SHARED(naux, nao, b3c, c_lo, kp, ik, ikq, iql, nlo, nocc, nvir, ctrl, raw_d, raw_t) &
!$OMP PRIVATE(ip, i, x, y)
            DO ip = 1, naux
               IF (.NOT. ALLOCATED(x)) ALLOCATE (x(nao, MAX(nlo, nvir)), y(MAX(nlo, nocc), MAX(nlo, nvir)))
               CALL zmm('N', 'N', b3c(:, :, ip, ik, iql), c_lo(:, :, ikq), x(:, 1:nlo))
               CALL zmm('C', 'N', c_lo(:, :, ik), x(:, 1:nlo), y(1:nlo, 1:nlo))
               DO i = 1, nlo
                  raw_d(ip, i) = y(i, i)
               END DO
               IF (ctrl%screening) THEN
                  CALL zmm('N', 'N', b3c(:, :, ip, ik, iql), kp%c(:, nocc + 1:kp%nmo, ikq), x(:, 1:nvir))
                  CALL zmm('C', 'N', kp%c(:, 1:nocc, ik), x(:, 1:nvir), y(1:nocc, 1:nvir))
                  raw_t(ip, :, :) = y(1:nocc, 1:nvir)
               END IF
            END DO
!$OMP END PARALLEL DO
            CALL zmm('N', 'N', t, raw_d, d, alpha=CMPLX(wk, 0.0_dp, KIND=dp), beta=z_one)
            IF (ctrl%screening) THEN
               CALL zmm('N', 'N', t, RESHAPE(raw_t, [naux, nocc*nvir]), lt)
               DO a = 1, nvir
                  DO i = 1, nocc
                     gap = kp%eps(nocc + a, ikq) - kp%eps(i, ik)
                     IF (gap <= 1.0E-10_dp) CALL cp_abort(__LOCATION__, &
                        "lrLOSC2: non-positive transition gap")
                     lt(:, (a - 1)*nocc + i) = lt(:, (a - 1)*nocc + i)*SQRT(4.0_dp*wk/gap)
                  END DO
               END DO
               CALL zmm('N', 'C', lt, lt, smat, beta=z_one)
            END IF
         END DO
         ! k points of this q are shared by the group
         CALL para_env_grp%sum(d)
         IF (ctrl%screening) CALL para_env_grp%sum(smat)
         CALL zmm('C', 'N', d, d, bare(:, :, iq))
         IF (ctrl%screening) THEN
            eps(:, :) = 0.5_dp*(smat + CONJG(TRANSPOSE(smat))) + identity(naux)
            sd(:, :) = d
            CALL chol_solve(eps, sd)
            CALL zmm('C', 'N', d, sd, coulomb(:, :, iq))
         ELSE
            coulomb(:, :, iq) = bare(:, :, iq)
         END IF
         bare(:, :, iq) = 0.5_dp*(bare(:, :, iq) + CONJG(TRANSPOSE(bare(:, :, iq))))
         coulomb(:, :, iq) = 0.5_dp*(coulomb(:, :, iq) + CONJG(TRANSPOSE(coulomb(:, :, iq))))
         ! every member of the group holds the result: only the group root contributes below
         IF (para_env_grp%mepos /= 0) THEN
            bare(:, :, iq) = z_zero
            coulomb(:, :, iq) = z_zero
         END IF
      END DO
      CALL para_env%sum(bare)
      CALL para_env%sum(coulomb)
      DEALLOCATE (minv, vsq, t, smat, eps, d, raw_d, raw_t, lt, sd)
      CALL timestop(handle)
   END SUBROUTINE lrlosc_rpa_coulomb

! **************************************************************************************************
!> \brief Orbital charges z_i = (1/Nk) sum_k C_lo^H S C_lo
!> \param kp ...
!> \param c_lo ...
!> \param z ...
! **************************************************************************************************
   SUBROUTINE lrlosc_lo_charges(kp, c_lo, z)
      TYPE(lrlosc_kp_type), INTENT(IN)                   :: kp
      COMPLEX(KIND=dp), DIMENSION(:, :, :), INTENT(IN)   :: c_lo
      REAL(KIND=dp), DIMENSION(:), INTENT(OUT)           :: z

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: sc
      INTEGER                                            :: i, ik

      ALLOCATE (sc(kp%nao, SIZE(c_lo, 2)))
      z = 0.0_dp
      DO ik = 1, kp%nk
         CALL zmm('N', 'N', kp%s(:, :, ik), c_lo(:, :, ik), sc)
         DO i = 1, SIZE(c_lo, 2)
            z(i) = z(i) + REAL(DOT_PRODUCT(c_lo(:, i, ik), sc(:, i)), dp)/REAL(kp%nk, dp)
         END DO
      END DO
      DEALLOCATE (sc)
   END SUBROUTINE lrlosc_lo_charges

! **************************************************************************************************
!> \brief Dielectric-screened Madelung constant of the BvK supercell, M_I(A eps^-1/2)/sqrt(det eps)
!>        with M_I = -2 E_Ewald(unit point charge + neutralizing background)
!> \param kp ...
!> \param dielectric (3,3) symmetric positive definite
!> \param bare unscreened value
!> \param screened ...
! **************************************************************************************************
   SUBROUTINE lrlosc_madelung(kp, dielectric, bare, screened)
      TYPE(lrlosc_kp_type), INTENT(IN)                   :: kp
      REAL(KIND=dp), DIMENSION(3, 3), INTENT(IN)         :: dielectric
      REAL(KIND=dp), INTENT(OUT)                         :: bare, screened

      COMPLEX(KIND=dp), DIMENSION(3, 3)                  :: ev
      INTEGER                                            :: i
      REAL(KIND=dp), DIMENSION(3)                        :: w
      REAL(KIND=dp), DIMENSION(3, 3)                     :: asc, isq

      DO i = 1, 3
         asc(:, i) = kp%hmat(:, i)*REAL(kp%mesh(i), dp)
      END DO
      bare = -2.0_dp*ewald_point(asc)
      ev = CMPLX(dielectric, 0.0_dp, KIND=dp)
      CALL herm_eig(ev, w)
      IF (MINVAL(w) <= 0.0_dp) CPABORT("lrLOSC2: DIELECTRIC must be positive definite")
      isq = 0.0_dp
      DO i = 1, 3
         isq = isq + w(i)**(-0.5_dp)*REAL(MATMUL(RESHAPE(ev(:, i), [3, 1]), &
                                                 RESHAPE(CONJG(ev(:, i)), [1, 3])), dp)
      END DO
      screened = -2.0_dp*ewald_point(MATMUL(isq, asc))/SQRT(PRODUCT(w))
   END SUBROUTINE lrlosc_madelung

! **************************************************************************************************
!> \brief Ewald energy of one unit point charge per cell (columns of a = lattice vectors) with a
!>        uniform neutralizing background
!> \param a ...
!> \return ...
! **************************************************************************************************
   FUNCTION ewald_point(a) RESULT(e)
      REAL(KIND=dp), DIMENSION(3, 3), INTENT(IN)         :: a
      REAL(KIND=dp)                                      :: e

      INTEGER                                            :: i, ix, iy, iz
      INTEGER, DIMENSION(3)                              :: nr, ng
      REAL(KIND=dp)                                      :: eta, g2, r, vol
      REAL(KIND=dp), DIMENSION(3)                        :: gv, rv
      REAL(KIND=dp), DIMENSION(3, 3)                     :: b

      vol = ABS(a(1, 1)*(a(2, 2)*a(3, 3) - a(3, 2)*a(2, 3)) - a(1, 2)*(a(2, 1)*a(3, 3) - a(3, 1)*a(2, 3)) + &
                a(1, 3)*(a(2, 1)*a(3, 2) - a(3, 1)*a(2, 2)))
      ! reciprocal vectors b = 2 pi (a^-1)^T
      b = inv3(a)
      b = twopi*TRANSPOSE(b)
      eta = SQRT(pi)/vol**(1.0_dp/3.0_dp)
      DO i = 1, 3
         nr(i) = CEILING(6.5_dp/eta*NORM2(b(:, i))/twopi) + 1
         ng(i) = CEILING(2.0_dp*eta*6.5_dp*NORM2(a(:, i))/twopi) + 1
      END DO
      e = -eta/SQRT(pi) - pi/(2.0_dp*vol*eta**2)
      DO ix = -nr(1), nr(1)
         DO iy = -nr(2), nr(2)
            DO iz = -nr(3), nr(3)
               IF (ix == 0 .AND. iy == 0 .AND. iz == 0) CYCLE
               rv = MATMUL(a, REAL([ix, iy, iz], dp))
               r = NORM2(rv)
               e = e + 0.5_dp*ERFC(eta*r)/r
            END DO
         END DO
      END DO
      DO ix = -ng(1), ng(1)
         DO iy = -ng(2), ng(2)
            DO iz = -ng(3), ng(3)
               IF (ix == 0 .AND. iy == 0 .AND. iz == 0) CYCLE
               gv = MATMUL(b, REAL([ix, iy, iz], dp))
               g2 = SUM(gv*gv)
               e = e + twopi/vol*EXP(-g2/(4.0_dp*eta**2))/g2
            END DO
         END DO
      END DO
   CONTAINS
      FUNCTION inv3(m) RESULT(mi)
         REAL(KIND=dp), DIMENSION(3, 3), INTENT(IN)      :: m
         REAL(KIND=dp), DIMENSION(3, 3)                  :: mi

         REAL(KIND=dp)                                   :: det

         det = m(1, 1)*(m(2, 2)*m(3, 3) - m(3, 2)*m(2, 3)) - m(1, 2)*(m(2, 1)*m(3, 3) - m(3, 1)*m(2, 3)) + &
               m(1, 3)*(m(2, 1)*m(3, 2) - m(3, 1)*m(2, 2))
         mi(1, 1) = m(2, 2)*m(3, 3) - m(2, 3)*m(3, 2)
         mi(1, 2) = m(1, 3)*m(3, 2) - m(1, 2)*m(3, 3)
         mi(1, 3) = m(1, 2)*m(2, 3) - m(1, 3)*m(2, 2)
         mi(2, 1) = m(2, 3)*m(3, 1) - m(2, 1)*m(3, 3)
         mi(2, 2) = m(1, 1)*m(3, 3) - m(1, 3)*m(3, 1)
         mi(2, 3) = m(1, 3)*m(2, 1) - m(1, 1)*m(2, 3)
         mi(3, 1) = m(2, 1)*m(3, 2) - m(2, 2)*m(3, 1)
         mi(3, 2) = m(1, 2)*m(3, 1) - m(1, 1)*m(3, 2)
         mi(3, 3) = m(1, 1)*m(2, 2) - m(1, 2)*m(2, 1)
         mi = mi/det
      END FUNCTION inv3
   END FUNCTION ewald_point

! **************************************************************************************************
!> \brief kappa_q = coulomb + xc, kappa_R by the inverse q transform plus the screened head
!> \param kp ...
!> \param ctrl ...
!> \param kappa ...
!> \param unit_nr ...
! **************************************************************************************************
   SUBROUTINE lrlosc_assemble_kappa(kp, ctrl, kappa, unit_nr)
      TYPE(lrlosc_kp_type), INTENT(IN)                   :: kp
      TYPE(lrlosc_control_type), INTENT(IN)              :: ctrl
      TYPE(lrlosc_kappa_type), INTENT(INOUT)             :: kappa
      INTEGER, INTENT(IN)                                :: unit_nr

      COMPLEX(KIND=dp)                                   :: phase
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: acc
      INTEGER                                            :: i, iq, ir, j, nk, nlo
      REAL(KIND=dp)                                      :: imag_err

      nk = kp%nk
      nlo = SIZE(kappa%coulomb_q, 1)
      IF (.NOT. ALLOCATED(kappa%kappa_q)) ALLOCATE (kappa%kappa_q(nlo, nlo, nk))
      kappa%kappa_q(:, :, :) = kappa%coulomb_q
      IF (ctrl%include_xc) kappa%kappa_q(:, :, :) = kappa%kappa_q + kappa%xc_q
      IF (.NOT. ALLOCATED(kappa%kappa_r)) ALLOCATE (kappa%kappa_r(nlo, nlo, nk))
      ALLOCATE (acc(nlo, nlo))
      imag_err = 0.0_dp
      DO ir = 1, nk
         acc = z_zero
         DO iq = 1, nk
            phase = EXP(CMPLX(0.0_dp, -twopi*DOT_PRODUCT(kp%xq(:, iq), REAL(kp%rvec(:, ir), dp)), KIND=dp))
            acc = acc + kp%wkp(iq)*phase*kappa%kappa_q(:, :, iq)
         END DO
         imag_err = MAX(imag_err, MAXVAL(ABS(AIMAG(acc))))
         kappa%kappa_r(:, :, ir) = REAL(acc, dp)
      END DO
      DEALLOCATE (acc)
      kappa%head_bare = 0.0_dp
      kappa%head_screened = 0.0_dp
      IF (ctrl%coulomb_head == lrlosc_head_gb) THEN
         CALL lrlosc_madelung(kp, ctrl%dielectric, kappa%head_bare, kappa%head_screened)
         DO ir = 1, nk
            DO j = 1, nlo
               DO i = 1, nlo
                  kappa%kappa_r(i, j, ir) = kappa%kappa_r(i, j, ir) + &
                                            kappa%head_screened*kappa%charges(i)*kappa%charges(j)
               END DO
            END DO
         END DO
      END IF
      IF (unit_nr > 0) THEN
         WRITE (unit_nr, '(T3,A,T56,ES25.6)') "LRLOSC| max |Im kappa_R| (removed)", imag_err
         WRITE (unit_nr, '(T3,A,T56,2F12.8)') "LRLOSC| Madelung bare / screened", &
            kappa%head_bare, kappa%head_screened
      END IF
   END SUBROUTINE lrlosc_assemble_kappa

! **************************************************************************************************
!> \brief Energy and potential of the fixed-curvature correction; first-order band corrections
!>        (degenerate parent bands within 1e-6 Ha are treated by degenerate perturbation theory)
!> \param kp ...
!> \param lo ...
!> \param kappa_r (nlo, nlo, nk) on kp%rvec, including the head
!> \param energy total restricted energy correction per cell (both spins)
!> \param deps band corrections (nmo, nk)
! **************************************************************************************************
   SUBROUTINE lrlosc_correction(kp, lo, kappa_r, energy, deps)
      TYPE(lrlosc_kp_type), INTENT(IN)                   :: kp
      TYPE(lrlosc_lo_type), INTENT(IN)                   :: lo
      REAL(KIND=dp), DIMENSION(:, :, :), INTENT(IN)      :: kappa_r
      REAL(KIND=dp), INTENT(OUT)                         :: energy
      REAL(KIND=dp), DIMENSION(:, :), INTENT(OUT)        :: deps

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)  :: vk

      ALLOCATE (vk(lo%nlo, lo%nlo, kp%nk))
      CALL lrlosc_lo_potential(kp, lo%lo2co, kappa_r, energy, vk)
      CALL lrlosc_band_correction(kp, lo%lo2co, vk, kp%eps, deps)
      DEALLOCATE (vk)
   END SUBROUTINE lrlosc_correction

! **************************************************************************************************
!> \brief Energy and LO-basis potential V(k) of the fixed-curvature correction for the occupations
!>        kp%occ of the orbitals C = C_lo lo2co
!> \param kp ...
!> \param lo2co (nlo, nmo, nk) = C_lo^H S C
!> \param kappa_r (nlo, nlo, nk) on kp%rvec, including the head
!> \param energy total restricted energy correction per cell (both spins)
!> \param vk (nlo, nlo, nk) Hermitian potential, V_k = sum_R exp(2 pi i k.R) V_R
! **************************************************************************************************
   SUBROUTINE lrlosc_lo_potential(kp, lo2co, kappa_r, energy, vk)
      TYPE(lrlosc_kp_type), INTENT(IN)                   :: kp
      COMPLEX(KIND=dp), DIMENSION(:, :, :), INTENT(IN)   :: lo2co
      REAL(KIND=dp), DIMENSION(:, :, :), INTENT(IN)      :: kappa_r
      REAL(KIND=dp), INTENT(OUT)                         :: energy
      COMPLEX(KIND=dp), DIMENSION(:, :, :), INTENT(OUT)  :: vk

      COMPLEX(KIND=dp)                                   :: phase
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: tmp
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)  :: lam_k, lam_r, pot_r
      INTEGER                                            :: i, ik, ir, n, nk, nlo, nmo
      REAL(KIND=dp)                                      :: e_spin

      nk = kp%nk
      nlo = SIZE(lo2co, 1)
      nmo = SIZE(lo2co, 2)
      ALLOCATE (lam_k(nlo, nlo, nk), lam_r(nlo, nlo, nk), pot_r(nlo, nlo, nk), tmp(nlo, nmo))
      ! per-spin local occupations lambda_k = lo2co diag(f/2) lo2co^H
      DO ik = 1, nk
         DO n = 1, nmo
            tmp(:, n) = lo2co(:, n, ik)*0.5_dp*kp%occ(n, ik)
         END DO
         CALL zmm('N', 'C', tmp, lo2co(:, :, ik), lam_k(:, :, ik))
      END DO
      lam_r = z_zero
      DO ir = 1, nk
         DO ik = 1, nk
            phase = EXP(CMPLX(0.0_dp, -twopi*DOT_PRODUCT(kp%xkp(:, ik), REAL(kp%rvec(:, ir), dp)), KIND=dp))
            lam_r(:, :, ir) = lam_r(:, :, ir) + phase*lam_k(:, :, ik)/REAL(nk, dp)
         END DO
      END DO
      pot_r(:, :, :) = -kappa_r*lam_r
      DO i = 1, nlo
         pot_r(i, i, kp%home_r) = pot_r(i, i, kp%home_r) + 0.5_dp*kappa_r(i, i, kp%home_r)
      END DO
      e_spin = 0.0_dp
      DO i = 1, nlo
         e_spin = e_spin + kappa_r(i, i, kp%home_r)*REAL(lam_r(i, i, kp%home_r), dp)
      END DO
      e_spin = 0.5_dp*(e_spin - SUM(kappa_r*ABS(lam_r)**2))
      energy = 2.0_dp*e_spin
      DO ik = 1, nk
         vk(:, :, ik) = z_zero
         DO ir = 1, nk
            phase = EXP(CMPLX(0.0_dp, twopi*DOT_PRODUCT(kp%xkp(:, ik), REAL(kp%rvec(:, ir), dp)), KIND=dp))
            vk(:, :, ik) = vk(:, :, ik) + phase*pot_r(:, :, ir)
         END DO
         vk(:, :, ik) = 0.5_dp*(vk(:, :, ik) + CONJG(TRANSPOSE(vk(:, :, ik))))
      END DO
      DEALLOCATE (lam_k, lam_r, pot_r, tmp)
   END SUBROUTINE lrlosc_lo_potential

! **************************************************************************************************
!> \brief First-order band corrections <n|V(k)|n>. Within every group of bands degenerate in
!>        eps_ref (1e-6 Ha) the corrections are the eigenvalues of V (gauge invariant); umo returns
!>        the rotation of the bands into these eigenvectors (identity outside the groups).
!> \param kp ...
!> \param lo2co (nlo, nmo, nk)
!> \param vk (nlo, nlo, nk) LO-basis potential
!> \param eps_ref (nmo, nk) energies defining the degenerate groups
!> \param deps (nmo, nk)
!> \param umo (nmo, nmo, nk), optional
! **************************************************************************************************
   SUBROUTINE lrlosc_band_correction(kp, lo2co, vk, eps_ref, deps, umo)
      TYPE(lrlosc_kp_type), INTENT(IN)                   :: kp
      COMPLEX(KIND=dp), DIMENSION(:, :, :), INTENT(IN)   :: lo2co, vk
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: eps_ref
      REAL(KIND=dp), DIMENSION(:, :), INTENT(OUT)        :: deps
      COMPLEX(KIND=dp), DIMENSION(:, :, :), INTENT(OUT), &
         OPTIONAL                                        :: umo

      REAL(KIND=dp), PARAMETER                           :: eps_degen = 1.0E-6_dp

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: tmp, vlo, vsub
      INTEGER                                            :: ik, m, n, nlo, nmo
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: wsub

      nlo = SIZE(lo2co, 1)
      nmo = SIZE(lo2co, 2)
      ALLOCATE (tmp(nlo, nmo), vlo(nmo, nmo))
      IF (PRESENT(umo)) umo = z_zero
      DO ik = 1, kp%nk
         CALL zmm('N', 'N', vk(:, :, ik), lo2co(:, :, ik), tmp)
         CALL zmm('C', 'N', lo2co(:, :, ik), tmp, vlo)
         n = 1
         DO WHILE (n <= nmo)
            m = n
            DO WHILE (m < nmo)
               IF (ABS(eps_ref(m + 1, ik) - eps_ref(n, ik)) > eps_degen) EXIT
               m = m + 1
            END DO
            IF (m == n) THEN
               deps(n, ik) = REAL(vlo(n, n), dp)
               IF (PRESENT(umo)) umo(n, n, ik) = z_one
            ELSE
               ALLOCATE (vsub(m - n + 1, m - n + 1), wsub(m - n + 1))
               vsub(:, :) = vlo(n:m, n:m)
               CALL herm_eig(vsub, wsub)
               deps(n:m, ik) = wsub
               IF (PRESENT(umo)) umo(n:m, n:m, ik) = vsub
               DEALLOCATE (vsub, wsub)
            END IF
            n = m + 1
         END DO
      END DO
      DEALLOCATE (tmp, vlo)
   END SUBROUTINE lrlosc_band_correction

END MODULE lrlosc_curvature
