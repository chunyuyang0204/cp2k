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
   USE lrlosc_store,                    ONLY: lrlosc_pair,&
                                              lrlosc_store_load_t,&
                                              lrlosc_store_type
   USE message_passing,                 ONLY: mp_para_env_type
   USE lrlosc_types,                    ONLY: lrlosc_control_type,&
                                              lrlosc_degen_none,&
                                              lrlosc_degen_smoothstep,&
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
             lrlosc_lo_charges, lrlosc_lo_potential, lrlosc_band_correction, lrlosc_nu_potential

CONTAINS

! **************************************************************************************************
!> \brief Bare and screened Coulomb curvatures kappa(nlo, nlo, nq), unweighted in q, and optionally the
!>        macroscopic RPA dielectric (parent-RPA head) from the Gamma block.
!>
!>        Without the occupation constraint the closed-shell metric uses one orientation and the factor
!>        four. With DEGENERATE_RESPONSE both orientations occ(k)->vir(k+q) and vir(k)->occ(k+q) enter
!>        with the factor two (lib_lrLOSC), and the response sharing LO occupation is removed smoothly:
!>          J_(lr),p = sqrt(w_k) <LO_p|l> <r|LO_p>,  X = sum sqrt(2 w) L J / gap,
!>          kappa_H += (D^H eps^-1 X) T K T^H (X^H eps^-1 D),
!>        with T, K from the occupation-mode kernel. At q = 0 the optical head
!>        h_x,lr = (-1 if reversed) sqrt(4 pi/Omega) <l|-i d/dx|r>/gap gives
!>          eps_M = 1 + sum h h^H/gap - W^H eps^-1 W  (- the occupation correction),
!>        W_P,x = sum L h^*/gap, i.e. the Hartree local fields are eliminated (Schur complement).
!> \param kp ...
!> \param ctrl ...
!> \param c_lo (nao, nlo, nk)
!> \param lo2co (nlo, nmo, nk) = C_lo^H S C, used by the occupation constraint
!> \param store compressed three-centre records; every rank processes the k pairs it owns
!> \param m_q RI metric (naux, naux, nq)
!> \param v_q Coulomb (naux, naux, nq)
!> \param bare ...
!> \param coulomb ...
!> \param para_env all ranks; the results are replicated
!> \param pk momentum -i d/dx (nao, nao, 3, nk); with dielectric, requests the parent-RPA tensor
!> \param dielectric (3, 3) macroscopic dielectric, replicated on exit
! **************************************************************************************************
   SUBROUTINE lrlosc_rpa_coulomb(kp, ctrl, c_lo, lo2co, store, m_q, v_q, bare, coulomb, para_env, pk, dielectric)
      TYPE(lrlosc_kp_type), INTENT(IN)                   :: kp
      TYPE(lrlosc_control_type), INTENT(IN)              :: ctrl
      COMPLEX(KIND=dp), DIMENSION(:, :, :), INTENT(IN)   :: c_lo, lo2co
      TYPE(lrlosc_store_type), INTENT(INOUT)             :: store
      COMPLEX(KIND=dp), DIMENSION(:, :, :), INTENT(IN)   :: m_q, v_q
      COMPLEX(KIND=dp), DIMENSION(:, :, :), INTENT(OUT)  :: bare, coulomb
      TYPE(mp_para_env_type), POINTER                    :: para_env
      COMPLEX(KIND=dp), DIMENSION(:, :, :, :), &
         INTENT(IN), OPTIONAL                            :: pk
      REAL(KIND=dp), DIMENSION(3, 3), INTENT(OUT), &
         OPTIONAL                                        :: dielectric

      CHARACTER(len=*), PARAMETER                        :: routineN = 'lrlosc_rpa_coulomb'

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: ck, coupling, d, eps, gram, hfac, igram, jg, jrow, &
                                                            kmat, lt, minv, mom, ohead, pmx, raw, raw_d, scr, &
                                                            sol, src, t, tbuf, tmode, vsq, wings, xaux
      COMPLEX(KIND=dp), DIMENSION(3, 3)                  :: head, epsm
      INTEGER :: c0, c1, handle, i, ia, idir, ik, ikq, il, iori, ip, iq, ir, j, l0, n, naux, nao, nc, nch, &
         nd_m, nd_v, nk, nl, nlo, nmode, nocc, nori, nr, nsrc, ntr, nvir, p, pt, r0
      LOGICAL                                            :: do_occ, do_opt, gamma_here, rev
      REAL(KIND=dp)                                      :: sgn, spin, wk
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: gaps

      CALL timeset(routineN, handle)
      nk = kp%nk
      nao = kp%nao
      nlo = SIZE(c_lo, 2)
      nocc = kp%nocc
      nvir = kp%nmo - nocc
      naux = SIZE(m_q, 1)
      ntr = nocc*nvir
      do_occ = ctrl%degen_response /= lrlosc_degen_none .AND. ctrl%screening
      do_opt = PRESENT(pk) .AND. PRESENT(dielectric)
      nori = MERGE(2, 1, do_occ)
      spin = MERGE(2.0_dp, 4.0_dp, do_occ)
      IF (PRESENT(dielectric)) dielectric = 0.0_dp
      ! transitions are processed in chunks of nch columns (about 128 MB per buffer)
      nch = MAX(1, MIN(ntr, MAX(256, INT(1.28E8_dp/(16.0_dp*REAL(naux, dp))))))
      ALLOCATE (minv(naux, naux), vsq(naux, naux), t(naux, naux), eps(naux, naux), d(naux, nlo), &
                raw_d(naux, nlo), gaps(MAX(ntr, 1)), xaux(naux, nlo), gram(nlo, nlo), igram(nlo, nlo), &
                wings(naux, 3), ohead(3, nlo), hfac(3, MAX(ntr, 1)), mom(MAX(nocc, nvir), MAX(nocc, nvir)), &
                tmode(nlo, nlo), kmat(nlo, nlo))
      IF (ctrl%screening) ALLOCATE (tbuf(ntr, naux), raw(naux, nch), lt(naux, nch))
      IF (do_occ) ALLOCATE (jrow(nch, nlo), jg(nch, nlo))
      bare = z_zero
      coulomb = z_zero
      DO iq = 1, nk
         gamma_here = do_opt .AND. iq == kp%gamma_q
         ! whitening transform T = V^1/2 M^-1
         minv(:, :) = m_q(:, :, iq)
         CALL herm_power(minv, -1.0_dp, ctrl%eps_ri_metric, nd_m)
         vsq(:, :) = v_q(:, :, iq)
         CALL herm_power(vsq, 0.5_dp, ctrl%eps_coulomb, nd_v)
         CALL zmm('N', 'N', vsq, minv, t)
         d = z_zero
         eps = z_zero
         xaux = z_zero
         gram = z_zero
         igram = z_zero
         head = z_zero
         wings = z_zero
         ohead = z_zero
         DO ik = 1, nk
            p = lrlosc_pair(store, ik, iq)
            IF (store%owner(p) /= para_env%mepos) CYCLE
            ikq = kp%kpq(ik, iq)
            wk = kp%wkp(ik)
            raw_d(:, :) = TRANSPOSE(store%dmem(:, :, store%slot_d(p)))
            CALL zmm('N', 'N', t, raw_d, d, alpha=CMPLX(wk, 0.0_dp, KIND=dp), beta=z_one)
            IF (.NOT. ctrl%screening) CYCLE
            DO iori = 1, nori
               rev = iori == 2
               ! left orbitals at k, right orbitals at k+q; transition ia = (a-1) nocc + i in both
               ! orientations: occ i(k) -> vir a(k+q), or vir a(k) -> occ i(k+q) = adjoint of rv(p)
               IF (rev) THEN
                  l0 = nocc
                  nl = nvir
                  r0 = 0
                  nr = nocc
                  pt = store%rv(p)
               ELSE
                  l0 = 0
                  nl = nocc
                  r0 = nocc
                  nr = nvir
                  pt = p
               END IF
               CALL lrlosc_store_load_t(store, kp, pt, tbuf)
               DO ia = 1, ntr
                  i = MODULO(ia - 1, nocc) + 1
                  j = (ia - 1)/nocc + 1
                  IF (rev) THEN
                     gaps(ia) = kp%eps(nocc + j, ik) - kp%eps(i, ikq)
                  ELSE
                     gaps(ia) = kp%eps(nocc + j, ikq) - kp%eps(i, ik)
                  END IF
                  IF (gaps(ia) <= 1.0E-10_dp) CALL cp_abort(__LOCATION__, "lrLOSC2: non-positive transition gap")
               END DO
               IF (gamma_here) THEN
                  sgn = MERGE(-1.0_dp, 1.0_dp, rev)
                  DO idir = 1, 3
                     ALLOCATE (pmx(nao, nr))
                     CALL zmm('N', 'N', pk(:, :, idir, ik), kp%c(:, r0 + 1:r0 + nr, ik), pmx)
                     CALL zmm('C', 'N', kp%c(:, l0 + 1:l0 + nl, ik), pmx, mom(1:nl, 1:nr))
                     DEALLOCATE (pmx)
                     DO ia = 1, ntr
                        i = MODULO(ia - 1, nocc) + 1
                        j = (ia - 1)/nocc + 1
                        IF (rev) THEN
                           hfac(idir, ia) = sgn*SQRT(fourpi/kp%volume)*mom(j, i)/gaps(ia)
                        ELSE
                           hfac(idir, ia) = sgn*SQRT(fourpi/kp%volume)*mom(i, j)/gaps(ia)
                        END IF
                     END DO
                  END DO
                  DO ia = 1, ntr
                     DO idir = 1, 3
                        head(:, idir) = head(:, idir) + spin*wk*hfac(:, ia)*CONJG(hfac(idir, ia))/gaps(ia)
                     END DO
                  END DO
               END IF
               DO c0 = 1, ntr, nch
                  c1 = MIN(ntr, c0 + nch - 1)
                  nc = c1 - c0 + 1
                  ! raw projections of the chunk; L = T raw
                  IF (rev) THEN
                     raw(:, 1:nc) = CONJG(TRANSPOSE(tbuf(c0:c1, :)))
                  ELSE
                     raw(:, 1:nc) = TRANSPOSE(tbuf(c0:c1, :))
                  END IF
                  CALL zmm('N', 'N', t, raw(:, 1:nc), lt(:, 1:nc))
                  ! occupation rows J_(lr),p = sqrt(w) <LO_p|l><r|LO_p> (lo2co = <LO|MO>)
                  IF (do_occ) THEN
                     DO n = 1, nlo
                        DO ia = c0, c1
                           i = MODULO(ia - 1, nocc) + 1
                           j = (ia - 1)/nocc + 1
                           IF (rev) THEN
                              jrow(ia - c0 + 1, n) = SQRT(wk)*lo2co(n, nocc + j, ik)*CONJG(lo2co(n, i, ikq))
                           ELSE
                              jrow(ia - c0 + 1, n) = SQRT(wk)*lo2co(n, i, ik)*CONJG(lo2co(n, nocc + j, ikq))
                           END IF
                        END DO
                     END DO
                     CALL zmm('C', 'N', jrow(1:nc, :), jrow(1:nc, :), gram, beta=z_one)
                     ! J^H chi0 J = (J/gap)^H (J/gap) gap, and jrow <- J/gap
                     DO ia = 1, nc
                        jrow(ia, :) = jrow(ia, :)/gaps(c0 + ia - 1)
                        jg(ia, :) = jrow(ia, :)*gaps(c0 + ia - 1)
                     END DO
                     CALL zmm('C', 'N', jg(1:nc, :), jrow(1:nc, :), igram, beta=z_one)
                     CALL zmm('N', 'N', lt(:, 1:nc), jrow(1:nc, :), xaux, &
                              alpha=CMPLX(SQRT(spin*wk), 0.0_dp, KIND=dp), beta=z_one)
                     IF (gamma_here) CALL zmm('N', 'N', hfac(:, c0:c1), jrow(1:nc, :), ohead, &
                                              alpha=CMPLX(SQRT(spin*wk), 0.0_dp, KIND=dp), beta=z_one)
                  END IF
                  IF (gamma_here) THEN
                     DO ia = c0, c1
                        DO idir = 1, 3
                           wings(:, idir) = wings(:, idir) + spin*wk*lt(:, ia - c0 + 1)*CONJG(hfac(idir, ia))/gaps(ia)
                        END DO
                     END DO
                  END IF
                  DO ia = 1, nc
                     lt(:, ia) = lt(:, ia)*SQRT(spin*wk/gaps(c0 + ia - 1))
                  END DO
                  CALL zmm('N', 'C', lt(:, 1:nc), lt(:, 1:nc), eps, beta=z_one)
               END DO
            END DO
         END DO
         ! the k points of this q are spread over all ranks
         CALL para_env%sum(d)
         CALL zmm('C', 'N', d, d, bare(:, :, iq))
         IF (ctrl%screening) THEN
            CALL para_env%sum(eps)
            IF (do_occ) THEN
               CALL para_env%sum(xaux)
               CALL para_env%sum(gram)
               CALL para_env%sum(igram)
            END IF
            IF (gamma_here) THEN
               CALL para_env%sum(head)
               CALL para_env%sum(wings)
               IF (do_occ) CALL para_env%sum(ohead)
            END IF
            eps(:, :) = 0.5_dp*(eps + CONJG(TRANSPOSE(eps))) + identity(naux)
            ! right-hand sides [D, X, W] solved with one factorization
            nsrc = nlo + MERGE(nlo, 0, do_occ) + MERGE(3, 0, gamma_here)
            ALLOCATE (src(naux, nsrc), sol(naux, nsrc), scr(nsrc, nsrc))
            src(:, 1:nlo) = d
            n = nlo
            IF (do_occ) THEN
               src(:, n + 1:n + nlo) = xaux
               n = n + nlo
            END IF
            IF (gamma_here) src(:, n + 1:n + 3) = wings
            sol(:, :) = src
            CALL chol_solve(eps, sol)
            CALL zmm('C', 'N', src, sol, scr)
            coulomb(:, :, iq) = scr(1:nlo, 1:nlo)
            nmode = 0
            IF (do_occ) THEN
               igram(:, :) = igram - scr(nlo + 1:2*nlo, nlo + 1:2*nlo)
               CALL occupation_kernel(gram, igram, ctrl, tmode, kmat, nmode)
               IF (nmode > 0) THEN
                  ALLOCATE (coupling(nlo, nmode), ck(nlo, nmode))
                  CALL zmm('N', 'N', scr(1:nlo, nlo + 1:2*nlo), tmode(:, 1:nmode), coupling)
                  CALL zmm('N', 'N', coupling, kmat(1:nmode, 1:nmode), ck)
                  CALL zmm('N', 'C', ck, coupling, coulomb(:, :, iq), beta=z_one)
                  DEALLOCATE (coupling, ck)
               END IF
            END IF
            IF (gamma_here) THEN
               n = nsrc - 3
               epsm(:, :) = head - scr(n + 1:n + 3, n + 1:n + 3)
               DO idir = 1, 3
                  epsm(idir, idir) = epsm(idir, idir) + 1.0_dp
               END DO
               IF (do_occ .AND. nmode > 0) THEN
                  ALLOCATE (coupling(3, nmode), ck(3, nmode))
                  CALL zmm('N', 'N', ohead - scr(n + 1:n + 3, nlo + 1:2*nlo), tmode(:, 1:nmode), coupling)
                  CALL zmm('N', 'N', coupling, kmat(1:nmode, 1:nmode), ck)
                  CALL zmm('N', 'C', ck, coupling, epsm, alpha=(-1.0_dp, 0.0_dp), beta=z_one)
                  DEALLOCATE (coupling, ck)
               END IF
               dielectric(:, :) = 0.5_dp*REAL(epsm + TRANSPOSE(epsm), dp)
            END IF
            DEALLOCATE (src, sol, scr)
         ELSE
            coulomb(:, :, iq) = bare(:, :, iq)
            IF (gamma_here) dielectric(:, :) = RESHAPE([1.0_dp, 0.0_dp, 0.0_dp, &
                                                        0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp], [3, 3])
         END IF
         bare(:, :, iq) = 0.5_dp*(bare(:, :, iq) + CONJG(TRANSPOSE(bare(:, :, iq))))
         coulomb(:, :, iq) = 0.5_dp*(coulomb(:, :, iq) + CONJG(TRANSPOSE(coulomb(:, :, iq))))
      END DO
      DEALLOCATE (minv, vsq, t, eps, d, raw_d, gaps, xaux, gram, igram, wings, ohead, hfac, mom, tmode, kmat)
      IF (ALLOCATED(tbuf)) DEALLOCATE (tbuf, raw, lt)
      IF (ALLOCATED(jrow)) DEALLOCATE (jrow, jg)
      CALL timestop(handle)
   END SUBROUTINE lrlosc_rpa_coulomb

! **************************************************************************************************
!> \brief Occupation-mode kernel of lib_lrLOSC: modes T = V_s/sqrt(s) of J^H J with strength s > 1e-3,
!>        retained weights q = 1 - r(s), H = T^H (J^H chi J) T and K = H^+ - H^+ sqrt(q) H sqrt(q) H^+
!> \param gram J^H J
!> \param igram J^H chi J (RPA response in the LO pair space)
!> \param ctrl ...
!> \param tmode (nlo, nlo), first nmode columns
!> \param kmat (nlo, nlo), leading nmode block
!> \param nmode 0 if nothing is constrained
! **************************************************************************************************
   SUBROUTINE occupation_kernel(gram, igram, ctrl, tmode, kmat, nmode)
      COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(IN)      :: gram, igram
      TYPE(lrlosc_control_type), INTENT(IN)              :: ctrl
      COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(OUT)     :: tmode, kmat
      INTEGER, INTENT(OUT)                               :: nmode

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: h, hp, u, v, wq
      INTEGER                                            :: j, nlo
      REAL(KIND=dp)                                      :: r, sj, tol
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: q, s, w

      nlo = SIZE(gram, 1)
      ALLOCATE (v(nlo, nlo), s(nlo), q(nlo))
      v(:, :) = gram
      CALL herm_eig(v, s)
      IF (s(1) < -1.0E-7_dp .OR. s(nlo) > 1.0_dp + 1.0E-7_dp) &
         CPABORT("lrLOSC2: occupation strengths fall outside [0, 1]")
      tmode = z_zero
      kmat = z_zero
      nmode = 0
      DO j = 1, nlo
         IF (s(j) <= 1.0E-3_dp) CYCLE
         nmode = nmode + 1
         tmode(:, nmode) = v(:, j)/SQRT(s(j))
         sj = MIN(MAX(s(j), 0.0_dp), 1.0_dp)
         IF (ctrl%degen_response == lrlosc_degen_smoothstep) THEN
            IF (sj > 0.5_dp) THEN
               r = 1.0_dp - smoothstep(1.0_dp - sj)
            ELSE
               r = smoothstep(sj)
            END IF
         ELSE
            r = sj
         END IF
         q(nmode) = 1.0_dp - r**ctrl%degen_power
      END DO
      IF (nmode == 0) RETURN
      IF (ALL(q(1:nmode) == 1.0_dp)) THEN
         nmode = 0
         RETURN
      END IF
      ALLOCATE (h(nmode, nmode), hp(nmode, nmode), u(nmode, nmode), wq(nmode, nmode), w(nmode))
      CALL zmm('C', 'N', tmode(:, 1:nmode), MATMUL(igram, tmode(:, 1:nmode)), h)
      h(:, :) = 0.5_dp*(h + CONJG(TRANSPOSE(h)))
      u(:, :) = h
      CALL herm_eig(u, w)
      tol = 100.0_dp*EPSILON(1.0_dp)*REAL(MAX(1, nmode), dp)*MAX(1.0_dp, MAXVAL(ABS(w)))
      hp = z_zero
      DO j = 1, nmode
         IF (ABS(w(j)) > tol) hp = hp + MATMUL(u(:, j:j), CONJG(TRANSPOSE(u(:, j:j))))/w(j)
      END DO
      DO j = 1, nmode
         wq(:, j) = SQRT(q(1:nmode))*h(:, j)*SQRT(q(j))
      END DO
      kmat(1:nmode, 1:nmode) = hp - MATMUL(hp, MATMUL(wq, hp))
      kmat(1:nmode, 1:nmode) = 0.5_dp*(kmat(1:nmode, 1:nmode) + CONJG(TRANSPOSE(kmat(1:nmode, 1:nmode))))
      DEALLOCATE (h, hp, u, wq, w)
   CONTAINS
      PURE FUNCTION smoothstep(x) RESULT(y)
         REAL(KIND=dp), INTENT(IN)                       :: x
         REAL(KIND=dp)                                   :: y

         y = x*x*x*(10.0_dp + x*(-15.0_dp + 6.0_dp*x))
      END FUNCTION smoothstep
   END SUBROUTINE occupation_kernel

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
         CALL lrlosc_madelung(kp, kappa%dielectric, kappa%head_bare, kappa%head_screened)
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
!> \brief SCF 2 forces: the band-energy functional L = sum_nk mu_nk <n|V(k)|n> of the first-order
!>        corrections at fixed bands. With nu_k = lo2co diag(mu_k) lo2co^H and
!>        nu'_R = 1/2 sum_k exp(-2 pi i k.R) nu_k,
!>          L = sum_i kappa_0,ii Re nu'_0,ii - 2 sum_R,ij kappa_R,ij Re(conj(lam_R,ij) nu'_R,ij),
!>        so dL/dkappa_R = gnu_R and the occupation (lam) route of L has the potential vnu of
!>        pot_R = -kappa_R nu'_R (the convention of lrlosc_lo_potential).
!> \param kp ...
!> \param lo2co (nlo, nmo, nk)
!> \param kappa_r (nlo, nlo, nk)
!> \param mu (nmo, nk) band weights
!> \param gnu (nlo, nlo, nk) dL/dkappa_R
!> \param vnu (nlo, nlo, nk) Hermitian potential of the lam route of L
! **************************************************************************************************
   SUBROUTINE lrlosc_nu_potential(kp, lo2co, kappa_r, mu, gnu, vnu)
      TYPE(lrlosc_kp_type), INTENT(IN)                   :: kp
      COMPLEX(KIND=dp), DIMENSION(:, :, :), INTENT(IN)   :: lo2co
      REAL(KIND=dp), DIMENSION(:, :, :), INTENT(IN)      :: kappa_r
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: mu
      REAL(KIND=dp), DIMENSION(:, :, :), INTENT(OUT)     :: gnu
      COMPLEX(KIND=dp), DIMENSION(:, :, :), INTENT(OUT)  :: vnu

      COMPLEX(KIND=dp)                                   :: phase
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: tmp
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)  :: lam_k, lam_r, nu_k, nu_r
      INTEGER                                            :: i, ik, ir, n, nk, nlo, nmo

      nk = kp%nk
      nlo = SIZE(lo2co, 1)
      nmo = SIZE(lo2co, 2)
      ALLOCATE (lam_k(nlo, nlo, nk), lam_r(nlo, nlo, nk), nu_k(nlo, nlo, nk), nu_r(nlo, nlo, nk), tmp(nlo, nmo))
      DO ik = 1, nk
         DO n = 1, nmo
            tmp(:, n) = lo2co(:, n, ik)*0.5_dp*kp%occ(n, ik)
         END DO
         CALL zmm('N', 'C', tmp, lo2co(:, :, ik), lam_k(:, :, ik))
         DO n = 1, nmo
            tmp(:, n) = lo2co(:, n, ik)*mu(n, ik)
         END DO
         CALL zmm('N', 'C', tmp, lo2co(:, :, ik), nu_k(:, :, ik))
      END DO
      lam_r = z_zero
      nu_r = z_zero
      DO ir = 1, nk
         DO ik = 1, nk
            phase = EXP(CMPLX(0.0_dp, -twopi*DOT_PRODUCT(kp%xkp(:, ik), REAL(kp%rvec(:, ir), dp)), KIND=dp))
            lam_r(:, :, ir) = lam_r(:, :, ir) + phase*lam_k(:, :, ik)/REAL(nk, dp)
            nu_r(:, :, ir) = nu_r(:, :, ir) + 0.5_dp*phase*nu_k(:, :, ik)
         END DO
      END DO
      gnu(:, :, :) = -2.0_dp*REAL(CONJG(lam_r)*nu_r, dp)
      DO i = 1, nlo
         gnu(i, i, kp%home_r) = gnu(i, i, kp%home_r) + REAL(nu_r(i, i, kp%home_r), dp)
      END DO
      nu_r(:, :, :) = -kappa_r*nu_r
      DO ik = 1, nk
         vnu(:, :, ik) = z_zero
         DO ir = 1, nk
            phase = EXP(CMPLX(0.0_dp, twopi*DOT_PRODUCT(kp%xkp(:, ik), REAL(kp%rvec(:, ir), dp)), KIND=dp))
            vnu(:, :, ik) = vnu(:, :, ik) + phase*nu_r(:, :, ir)
         END DO
         vnu(:, :, ik) = 0.5_dp*(vnu(:, :, ik) + CONJG(TRANSPOSE(vnu(:, :, ik))))
      END DO
      DEALLOCATE (lam_k, lam_r, nu_k, nu_r, tmp)
   END SUBROUTINE lrlosc_nu_potential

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
