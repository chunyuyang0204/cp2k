!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Periodic lrLOSC2 localization: k-point IAOs, occupied + valence-virtual (VVO) active
!>        space and the Pipek-Mezey + energy "fluctuation" objective
!>          J = sqrt(sbar^2 + gamma ebar^2 + eta^2) - eta,
!>          sbar = mean_i (1 - sum_{R,A} q_{RA,i}^2),
!>          ebar = mean_i [ mean_k (U^H K U)_ii - (mean_k (U^H H U)_ii)^2 ] / E0^2,
!>        with IAO populations labelled by BvK cell and atom. The rotations U(k) are optimized
!>        by a Riemannian L-BFGS on U(n)^Nk with the retraction U <- U exp(X).
!>        All rotations act in the parent-MO coordinates of each k point.
!> \par History
!>       2026.11 created
! **************************************************************************************************
MODULE lrlosc_localization

   USE kinds,                           ONLY: dp,&
                                              int_8
   USE lrlosc_linalg,                   ONLY: chol_solve,&
                                              expm_antiherm,&
                                              herm_eig,&
                                              identity,&
                                              svd_left,&
                                              vec_lowdin,&
                                              z_one,&
                                              z_zero,&
                                              zmm
   USE lrlosc_types,                    ONLY: lrlosc_control_type,&
                                              lrlosc_guess_random,&
                                              lrlosc_kp_type,&
                                              lrlosc_lo_type,&
                                              lrlosc_loc_joint
   USE mathconstants,                   ONLY: twopi
#include "./base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(len=*), PARAMETER, PRIVATE :: moduleN = 'lrlosc_localization'

   ! **************************************************************************************************
   !> \brief Fixed data of one localization block
   ! **************************************************************************************************
   TYPE loc_problem_type
      INTEGER                                            :: nk = 0, n = 0, niao = 0, nr = 0, natom = 0
      REAL(KIND=dp)                                      :: ce = 0.0_dp, eta = 0.0_dp
      ! factors f((r-1)*niao + a, i, k) = exp(2 pi i k.R_r)/Nk A_k(a, i)
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)  :: f
      ! centred energy moments in the block basis
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)  :: h1, h2
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: iao_atom
   END TYPE loc_problem_type

   PUBLIC :: lrlosc_localize, lrlosc_iao_coefficients

CONTAINS

! **************************************************************************************************
!> \brief Orthonormal IAOs per k from the occupied space (PySCF lo.iao construction + Lowdin)
!> \param kp ...
!> \param smin S_min(k) (nmin, nmin, nk)
!> \param som cross overlap S_orb,min(k) (nao, nmin, nk)
!> \param iao (nao, nmin, nk)
! **************************************************************************************************
   SUBROUTINE lrlosc_iao_coefficients(kp, smin, som, iao)
      TYPE(lrlosc_kp_type), INTENT(IN)                   :: kp
      COMPLEX(KIND=dp), DIMENSION(:, :, :), INTENT(IN)   :: smin, som
      COMPLEX(KIND=dp), DIMENSION(:, :, :), INTENT(OUT)  :: iao

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: a, ccs1, ccs2, cocc, ctild, g, p12, &
                                                            t1, t2, t3, tmp
      INTEGER                                            :: ik, nao, nmin, nocc
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: w

      nao = kp%nao
      nmin = SIZE(smin, 1)
      nocc = kp%nocc
      IF (nmin < nocc) CALL cp_abort(__LOCATION__, &
         "lrLOSC2: the MIN reference basis is smaller than the occupied space")
      ALLOCATE (a(nao, nmin), ccs1(nao, nao), ccs2(nao, nao), cocc(nao, nocc), ctild(nao, nocc), &
                p12(nao, nmin), t1(nmin, nocc), t2(nao, nmin), t3(nao, nmin), tmp(nao, nao), &
                g(nmin, nmin), w(nmin))
      DO ik = 1, kp%nk
         cocc(:, :) = kp%c(:, 1:nocc, ik)
         ! ctild = S1^-1 S12 S2^-1 S21 C, orthonormalized
         CALL zmm('C', 'N', som(:, :, ik), cocc, t1)
         CALL chol_solve(smin(:, :, ik), t1)
         CALL zmm('N', 'N', som(:, :, ik), t1, ctild)
         CALL chol_solve(kp%s(:, :, ik), ctild)
         CALL vec_lowdin(ctild, kp%s(:, :, ik))
         ! p12 = S1^-1 S12
         p12(:, :) = som(:, :, ik)
         CALL chol_solve(kp%s(:, :, ik), p12)
         ! ccs1 = C C^H S1, ccs2 = ctild ctild^H S1
         CALL zmm('N', 'C', cocc, cocc, tmp)
         CALL zmm('N', 'N', tmp, kp%s(:, :, ik), ccs1)
         CALL zmm('N', 'C', ctild, ctild, tmp)
         CALL zmm('N', 'N', tmp, kp%s(:, :, ik), ccs2)
         ! a = p12 + 2 ccs1 ccs2 p12 - ccs1 p12 - ccs2 p12
         CALL zmm('N', 'N', ccs2, p12, t2)
         CALL zmm('N', 'N', ccs1, p12, t3)
         a(:, :) = p12 - t2 - t3
         CALL zmm('N', 'N', ccs1, t2, a, alpha=(2.0_dp, 0.0_dp), beta=z_one)
         ! rank check and orthonormalization
         CALL zmm('N', 'N', kp%s(:, :, ik), a, t2)
         CALL zmm('C', 'N', a, t2, g)
         CALL herm_eig(g, w)
         IF (w(1) <= 1.0E-10_dp) CALL cp_abort(__LOCATION__, &
            "lrLOSC2: the IAO reference is rank deficient")
         CALL vec_lowdin(a, kp%s(:, :, ik))
         iao(:, :, ik) = a
      END DO
      DEALLOCATE (a, ccs1, ccs2, cocc, ctild, p12, t1, t2, t3, tmp, g, w)
   END SUBROUTINE lrlosc_iao_coefficients

! **************************************************************************************************
!> \brief Build the occupied + VVO active space, optimize and return complete sorted LOs
!> \param kp ...
!> \param ctrl ...
!> \param iao orthonormal IAOs (nao, niao, nk)
!> \param iao_atom atom of each IAO
!> \param lo ...
!> \param unit_nr ...
! **************************************************************************************************
   SUBROUTINE lrlosc_localize(kp, ctrl, iao, iao_atom, lo, unit_nr)
      TYPE(lrlosc_kp_type), INTENT(IN)                   :: kp
      TYPE(lrlosc_control_type), INTENT(IN)              :: ctrl
      COMPLEX(KIND=dp), DIMENSION(:, :, :), INTENT(IN)   :: iao
      INTEGER, DIMENSION(:), INTENT(IN)                  :: iao_atom
      TYPE(lrlosc_lo_type), INTENT(INOUT)                :: lo
      INTEGER, INTENT(IN)                                :: unit_nr

      CHARACTER(len=*), PARAMETER                        :: routineN = 'lrlosc_localize'

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: av, cov, left, sc, tmp
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)  :: b, fr, full, u, w
      INTEGER                                            :: c0, c1, handle, i, iblock, ik, j, nact, &
                                                            nblock, nfroz, niao, nk, nmo, nocc, &
                                                            nvir, nvvo
      INTEGER(KIND=int_8)                                :: seed
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: order
      INTEGER, DIMENSION(2, 2)                           :: blocks
      REAL(KIND=dp)                                      :: obj
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: emean
      TYPE(loc_problem_type)                             :: prob

      CALL timeset(routineN, handle)
      nk = kp%nk
      nmo = kp%nmo
      nocc = kp%nocc
      nvir = nmo - nocc
      niao = SIZE(iao, 2)
      nvvo = niao - nocc
      nact = niao
      nfroz = nmo - nact
      IF (nvvo < 0 .OR. nvvo > nvir) CALL cp_abort(__LOCATION__, &
         "lrLOSC2: IAO dimension must lie between nocc and nmo")

      ! W_k = IAO^H S C (niao, nmo)
      ALLOCATE (w(niao, nmo, nk), sc(kp%nao, nmo))
      DO ik = 1, nk
         CALL zmm('N', 'N', kp%s(:, :, ik), kp%c(:, :, ik), sc)
         CALL zmm('C', 'N', iao(:, :, ik), sc, w(:, :, ik))
      END DO
      DEALLOCATE (sc)

      ! VVO: left singular vectors of C_vir^H S IAO, semicanonical in each subspace
      ALLOCATE (b(nmo, nact, nk), fr(nmo, MAX(nfroz, 1), nk), av(nvir, niao), left(nvir, nvir))
      b = z_zero
      fr = z_zero
      DO ik = 1, nk
         DO i = 1, nocc
            b(i, i, ik) = z_one
         END DO
         av(:, :) = CONJG(TRANSPOSE(w(:, nocc + 1:nmo, ik)))
         CALL svd_left(av, left)
         CALL semicanonical(left(:, 1:nvvo), kp%eps(nocc + 1:nmo, ik))
         IF (nfroz > 0) CALL semicanonical(left(:, nvvo + 1:nvir), kp%eps(nocc + 1:nmo, ik))
         b(nocc + 1:nmo, nocc + 1:nact, ik) = left(:, 1:nvvo)
         IF (nfroz > 0) fr(nocc + 1:nmo, 1:nfroz, ik) = left(:, nvvo + 1:nvir)
      END DO
      DEALLOCATE (av, left)

      ! coverage of the active space by the IAOs
      ALLOCATE (cov(niao, nact), tmp(nact, nact))
      DO ik = 1, nk
         CALL zmm('N', 'N', w(:, :, ik), b(:, :, ik), cov)
         CALL zmm('C', 'N', cov, cov, tmp)
         IF (MAXVAL(ABS(tmp - identity(nact))) > 1.0E-6_dp) &
            CALL cp_abort(__LOCATION__, &
               "lrLOSC2: occupied+VVO orbitals do not span the IAOs (check the MIN basis)")
      END DO
      DEALLOCATE (cov, tmp)

      ! blocks
      IF (ctrl%loc_mode == lrlosc_loc_joint) THEN
         nblock = 1
         blocks(:, 1) = [1, nact]
      ELSE
         nblock = 2
         blocks(:, 1) = [1, nocc]
         blocks(:, 2) = [nocc + 1, nact]
      END IF

      ALLOCATE (full(nmo, nmo, nk))
      full = z_zero
      seed = INT(ctrl%loc_seed, int_8)*2654435761_int_8 + 12345_int_8
      DO iblock = 1, nblock
         c0 = blocks(1, iblock)
         c1 = blocks(2, iblock)
         IF (c1 < c0) CYCLE
         CALL setup_problem(prob, kp, ctrl, w, b(:, c0:c1, :), iao_atom)
         ALLOCATE (u(prob%n, prob%n, nk))
         CALL initial_rotation(u, ctrl%loc_guess, seed)
         CALL optimize(prob, ctrl, u, obj, unit_nr, iblock)
         IF (iblock == 1) THEN
            lo%objective_occ = obj
         ELSE
            lo%objective_vir = obj
         END IF
         DO ik = 1, nk
            CALL zmm('N', 'N', b(:, c0:c1, ik), u(:, :, ik), full(:, c0:c1, ik))
         END DO
         DEALLOCATE (u)
         CALL release_problem(prob)
      END DO
      IF (nfroz > 0) full(:, nact + 1:nmo, :) = fr(:, 1:nfroz, :)

      ! common sorting by the k-averaged parent Fock expectation
      ALLOCATE (emean(nmo), order(nmo))
      emean = 0.0_dp
      DO ik = 1, nk
         DO i = 1, nmo
            emean(i) = emean(i) + SUM(ABS(full(:, i, ik))**2*kp%eps(:, ik))/REAL(nk, dp)
         END DO
      END DO
      CALL stable_argsort(emean, order)

      lo%nlo = nmo
      lo%n_active = nact
      lo%n_occ = nocc
      lo%n_vvo = nvvo
      IF (ALLOCATED(lo%c_lo)) DEALLOCATE (lo%c_lo)
      IF (ALLOCATED(lo%lo2co)) DEALLOCATE (lo%lo2co)
      IF (ALLOCATED(lo%mean_energy)) DEALLOCATE (lo%mean_energy)
      ALLOCATE (lo%c_lo(kp%nao, nmo, nk), lo%lo2co(nmo, nmo, nk), lo%mean_energy(nmo))
      DO ik = 1, nk
         full(:, :, ik) = full(:, order, ik)
         CALL zmm('N', 'N', kp%c(:, :, ik), full(:, :, ik), lo%c_lo(:, :, ik))
         lo%lo2co(:, :, ik) = CONJG(TRANSPOSE(full(:, :, ik)))
      END DO
      lo%mean_energy(:) = emean(order)
      j = 0
      DEALLOCATE (w, b, fr, full, emean, order)
      CALL timestop(handle)
   END SUBROUTINE lrlosc_localize

! **************************************************************************************************
!> \brief Diagonalize diag(eps) in the span of b and fix each column phase by its largest entry
!> \param b ...
!> \param eps ...
! **************************************************************************************************
   SUBROUTINE semicanonical(b, eps)
      COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(INOUT)   :: b
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: eps

      COMPLEX(KIND=dp)                                   :: pivot
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: hb, proj, tmp
      INTEGER                                            :: i, imax, m, n
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: ev

      m = SIZE(b, 1)
      n = SIZE(b, 2)
      IF (n == 0) RETURN
      ALLOCATE (hb(m, n), proj(n, n), tmp(m, n), ev(n))
      DO i = 1, n
         hb(:, i) = eps*b(:, i)
      END DO
      CALL zmm('C', 'N', b, hb, proj)
      CALL herm_eig(proj, ev)
      CALL zmm('N', 'N', b, proj, tmp)
      DO i = 1, n
         imax = MAXLOC(ABS(tmp(:, i)), 1)
         pivot = tmp(imax, i)
         tmp(:, i) = tmp(:, i)*CONJG(pivot)/ABS(pivot)
      END DO
      b(:, :) = tmp
      DEALLOCATE (hb, proj, tmp, ev)
   END SUBROUTINE semicanonical

! **************************************************************************************************
!> \brief ...
!> \param prob ...
!> \param kp ...
!> \param ctrl ...
!> \param w IAO^H S C (niao, nmo, nk)
!> \param bb block coefficients in parent MOs (nmo, n, nk)
!> \param iao_atom ...
! **************************************************************************************************
   SUBROUTINE setup_problem(prob, kp, ctrl, w, bb, iao_atom)
      TYPE(loc_problem_type), INTENT(INOUT)              :: prob
      TYPE(lrlosc_kp_type), INTENT(IN)                   :: kp
      TYPE(lrlosc_control_type), INTENT(IN)              :: ctrl
      COMPLEX(KIND=dp), DIMENSION(:, :, :), INTENT(IN)   :: w, bb
      INTEGER, DIMENSION(:), INTENT(IN)                  :: iao_atom

      COMPLEX(KIND=dp)                                   :: phase
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: amp, hb
      INTEGER                                            :: i, ik, ir, n, niao, nk, nmo
      REAL(KIND=dp)                                      :: shift

      nk = kp%nk
      nmo = kp%nmo
      n = SIZE(bb, 2)
      niao = SIZE(w, 1)
      prob%nk = nk
      prob%n = n
      prob%niao = niao
      prob%nr = nk
      prob%natom = kp%natom
      prob%ce = SQRT(ctrl%loc_gamma)/ctrl%loc_energy_scale**2
      prob%eta = ctrl%loc_eta
      ALLOCATE (prob%f(nk*niao, n, nk), prob%h1(n, n, nk), prob%h2(n, n, nk), prob%iao_atom(niao))
      prob%iao_atom(:) = iao_atom
      ALLOCATE (amp(niao, n), hb(nmo, n))
      DO ik = 1, nk
         CALL zmm('N', 'N', w(:, :, ik), bb(:, :, ik), amp)
         DO ir = 1, nk
            phase = EXP(CMPLX(0.0_dp, twopi*DOT_PRODUCT(kp%xkp(:, ik), REAL(kp%rvec(:, ir), dp)), KIND=dp))
            prob%f((ir - 1)*niao + 1:ir*niao, :, ik) = phase*amp/REAL(nk, dp)
         END DO
         DO i = 1, n
            hb(:, i) = kp%eps(:, ik)*bb(:, i, ik)
         END DO
         CALL zmm('C', 'N', bb(:, :, ik), hb, prob%h1(:, :, ik))
         DO i = 1, n
            hb(:, i) = kp%eps(:, ik)**2*bb(:, i, ik)
         END DO
         CALL zmm('C', 'N', bb(:, :, ik), hb, prob%h2(:, :, ik))
      END DO
      ! centre the moments: h2 <- h2 - 2 s h1 + s^2, h1 <- h1 - s
      shift = 0.0_dp
      DO ik = 1, nk
         DO i = 1, n
            shift = shift + REAL(prob%h1(i, i, ik), dp)
         END DO
      END DO
      shift = shift/REAL(n*nk, dp)
      DO ik = 1, nk
         prob%h2(:, :, ik) = prob%h2(:, :, ik) - 2.0_dp*shift*prob%h1(:, :, ik)
         prob%h1(:, :, ik) = prob%h1(:, :, ik) - shift*identity(n)
         prob%h2(:, :, ik) = prob%h2(:, :, ik) + shift**2*identity(n)
      END DO
      DEALLOCATE (amp, hb)
   END SUBROUTINE setup_problem

! **************************************************************************************************
!> \brief ...
!> \param prob ...
! **************************************************************************************************
   SUBROUTINE release_problem(prob)
      TYPE(loc_problem_type), INTENT(INOUT)              :: prob

      IF (ALLOCATED(prob%f)) DEALLOCATE (prob%f)
      IF (ALLOCATED(prob%h1)) DEALLOCATE (prob%h1)
      IF (ALLOCATED(prob%h2)) DEALLOCATE (prob%h2)
      IF (ALLOCATED(prob%iao_atom)) DEALLOCATE (prob%iao_atom)
   END SUBROUTINE release_problem

! **************************************************************************************************
!> \brief Objective, its parts and the Riemannian (anti-Hermitian) gradient
!> \param prob ...
!> \param u ...
!> \param obj ...
!> \param sbar ...
!> \param ebar ...
!> \param g optional gradient (n, n, nk)
! **************************************************************************************************
   SUBROUTINE evaluate(prob, u, obj, sbar, ebar, g)
      TYPE(loc_problem_type), INTENT(IN)                 :: prob
      COMPLEX(KIND=dp), DIMENSION(:, :, :), INTENT(IN)   :: u
      REAL(KIND=dp), INTENT(OUT)                         :: obj, sbar, ebar
      COMPLEX(KIND=dp), DIMENSION(:, :, :), INTENT(OUT), &
         OPTIONAL                                        :: g

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: gam, hu, wsum, y
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)  :: a, hk, mk
      INTEGER                                            :: i, ia, ik, ir, n, niao, nk, np, p
      REAL(KIND=dp)                                      :: rho
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: d, mu, nu, v, wd, wv
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: q

      n = prob%n
      nk = prob%nk
      niao = prob%niao
      np = prob%nr*niao
      ALLOCATE (a(np, n, nk), wsum(np, n), q(prob%natom, prob%nr, n), d(n), mu(n), nu(n), v(n), &
                hk(n, n, nk), mk(n, n, nk), hu(n, n))
      wsum = z_zero
      DO ik = 1, nk
         CALL zmm('N', 'N', prob%f(:, :, ik), u(:, :, ik), a(:, :, ik))
         wsum = wsum + a(:, :, ik)
      END DO
      q = 0.0_dp
      DO i = 1, n
         DO ir = 1, prob%nr
            DO ia = 1, niao
               p = (ir - 1)*niao + ia
               q(prob%iao_atom(ia), ir, i) = q(prob%iao_atom(ia), ir, i) + ABS(wsum(p, i))**2
            END DO
         END DO
         d(i) = 1.0_dp - SUM(q(:, :, i)**2)
      END DO
      mu = 0.0_dp
      nu = 0.0_dp
      DO ik = 1, nk
         CALL zmm('N', 'N', prob%h1(:, :, ik), u(:, :, ik), hu)
         CALL zmm('C', 'N', u(:, :, ik), hu, hk(:, :, ik))
         CALL zmm('N', 'N', prob%h2(:, :, ik), u(:, :, ik), hu)
         CALL zmm('C', 'N', u(:, :, ik), hu, mk(:, :, ik))
         DO i = 1, n
            mu(i) = mu(i) + REAL(hk(i, i, ik), dp)/REAL(nk, dp)
            nu(i) = nu(i) + REAL(mk(i, i, ik), dp)/REAL(nk, dp)
         END DO
      END DO
      v = nu - mu**2
      sbar = SUM(d)/REAL(n, dp)
      ebar = prob%ce*SUM(v)/REAL(n, dp)
      rho = SQRT(sbar**2 + ebar**2 + prob%eta**2)
      obj = (sbar**2 + ebar**2)/(rho + prob%eta)

      IF (PRESENT(g)) THEN
         ALLOCATE (wd(n), wv(n), y(np, n), gam(n, n))
         wd = sbar/(rho*REAL(n, dp))
         wv = prob%ce*ebar/(rho*REAL(n, dp))
         DO i = 1, n
            DO ir = 1, prob%nr
               DO ia = 1, niao
                  p = (ir - 1)*niao + ia
                  y(p, i) = q(prob%iao_atom(ia), ir, i)*wsum(p, i)
               END DO
            END DO
         END DO
         DO ik = 1, nk
            ! spatial part: -4 (a^H Y) diag(wd)
            CALL zmm('C', 'N', a(:, :, ik), y, gam)
            DO i = 1, n
               gam(:, i) = -4.0_dp*wd(i)*gam(:, i)
            END DO
            ! energy part: (2/Nk) (M - 2 H diag(mu)) diag(wv)
            DO i = 1, n
               gam(:, i) = gam(:, i) + 2.0_dp/REAL(nk, dp)*wv(i)* &
                           (mk(:, i, ik) - 2.0_dp*mu(i)*hk(:, i, ik))
            END DO
            g(:, :, ik) = 0.5_dp*(gam - CONJG(TRANSPOSE(gam)))
         END DO
         DEALLOCATE (wd, wv, y, gam)
      END IF
      DEALLOCATE (a, wsum, q, d, mu, nu, v, hk, mk, hu)
   END SUBROUTINE evaluate

! **************************************************************************************************
!> \brief ...
!> \param u ...
!> \param guess ...
!> \param seed ...
! **************************************************************************************************
   SUBROUTINE initial_rotation(u, guess, seed)
      COMPLEX(KIND=dp), DIMENSION(:, :, :), INTENT(OUT)  :: u
      INTEGER, INTENT(IN)                                :: guess
      INTEGER(KIND=int_8), INTENT(INOUT)                 :: seed

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: x
      INTEGER                                            :: i, ik, j, n

      n = SIZE(u, 1)
      DO ik = 1, SIZE(u, 3)
         u(:, :, ik) = identity(n)
      END DO
      IF (guess /= lrlosc_guess_random) RETURN
      ALLOCATE (x(n, n))
      DO ik = 1, SIZE(u, 3)
         x = z_zero
         DO j = 1, n
            DO i = 1, j - 1
               x(i, j) = CMPLX(gauss(seed), gauss(seed), KIND=dp)/SQRT(2.0_dp)
               x(j, i) = -CONJG(x(i, j))
            END DO
            ! a common diagonal phase is a symmetry of the objective: keep it zero at the first k
            IF (ik > 1) x(j, j) = CMPLX(0.0_dp, gauss(seed), KIND=dp)
         END DO
         CALL expm_antiherm(x, u(:, :, ik))
      END DO
      DEALLOCATE (x)
   END SUBROUTINE initial_rotation

! **************************************************************************************************
!> \brief Riemannian L-BFGS with Armijo backtracking
!> \param prob ...
!> \param ctrl ...
!> \param u ...
!> \param obj ...
!> \param unit_nr ...
!> \param iblock ...
! **************************************************************************************************
   SUBROUTINE optimize(prob, ctrl, u, obj, unit_nr, iblock)
      TYPE(loc_problem_type), INTENT(IN)                 :: prob
      TYPE(lrlosc_control_type), INTENT(IN)              :: ctrl
      COMPLEX(KIND=dp), DIMENSION(:, :, :), INTENT(INOUT) :: u
      REAL(KIND=dp), INTENT(OUT)                         :: obj
      INTEGER, INTENT(IN)                                :: unit_nr, iblock

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: ex
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)  :: g, g_new, pdir, u_new
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :, :) :: s_hist, y_hist
      INTEGER                                            :: ik, iter, j, jj, m, mem, n, nhist, nk, &
                                                            nls
      LOGICAL                                            :: converged
      REAL(KIND=dp)                                      :: ebar, gnorm, gp, obj_new, sbar, step, &
                                                            sy, yy
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: alpha, rho_h

      n = prob%n
      nk = prob%nk
      mem = MAX(1, ctrl%loc_lbfgs_memory)
      ALLOCATE (g(n, n, nk), g_new(n, n, nk), pdir(n, n, nk), u_new(n, n, nk), ex(n, n), &
                s_hist(n, n, nk, mem), y_hist(n, n, nk, mem), alpha(mem), rho_h(mem))
      CALL evaluate(prob, u, obj, sbar, ebar, g)
      nhist = 0
      converged = .FALSE.
      gnorm = SQRT(inner(g, g))
      IF (unit_nr > 0) WRITE (unit_nr, '(T3,A,I2,A,I6,A,ES20.12,A,ES11.3)') &
         "LRLOSC| localization block ", iblock, ": n =", n, "  J0 =", obj, "  |g| =", gnorm
      DO iter = 1, ctrl%loc_max_iter
         gnorm = SQRT(inner(g, g))
         IF (gnorm < ctrl%loc_eps_grad) THEN
            converged = .TRUE.
            EXIT
         END IF
         ! two-loop recursion
         pdir = -g
         DO j = nhist, MAX(1, nhist - mem + 1), -1
            jj = MODULO(j - 1, mem) + 1
            alpha(jj) = rho_h(jj)*inner(s_hist(:, :, :, jj), pdir)
            pdir = pdir - alpha(jj)*y_hist(:, :, :, jj)
         END DO
         IF (nhist > 0) THEN
            jj = MODULO(nhist - 1, mem) + 1
            pdir = pdir*(1.0_dp/(rho_h(jj)*inner(y_hist(:, :, :, jj), y_hist(:, :, :, jj))))
         ELSE
            pdir = pdir*MIN(1.0_dp, 0.1_dp/MAX(gnorm, TINY(1.0_dp)))
         END IF
         DO j = MAX(1, nhist - mem + 1), nhist
            jj = MODULO(j - 1, mem) + 1
            pdir = pdir + s_hist(:, :, :, jj)*(alpha(jj) - rho_h(jj)*inner(y_hist(:, :, :, jj), pdir))
         END DO
         gp = inner(g, pdir)
         IF (gp >= 0.0_dp) THEN
            nhist = 0
            pdir = -g*MIN(1.0_dp, 0.1_dp/MAX(gnorm, TINY(1.0_dp)))
            gp = inner(g, pdir)
         END IF
         ! Armijo backtracking along the geodesic U exp(t p)
         step = 1.0_dp
         DO nls = 1, 60
            DO ik = 1, nk
               CALL expm_antiherm(step*pdir(:, :, ik), ex)
               CALL zmm('N', 'N', u(:, :, ik), ex, u_new(:, :, ik))
            END DO
            CALL evaluate(prob, u_new, obj_new, sbar, ebar)
            IF (obj_new <= obj + 1.0E-4_dp*step*gp) EXIT
            step = 0.5_dp*step
         END DO
         CALL evaluate(prob, u_new, obj_new, sbar, ebar, g_new)
         ! history (no vector transport in the right-trivialized coordinates)
         m = MODULO(nhist, mem) + 1
         s_hist(:, :, :, m) = step*pdir
         y_hist(:, :, :, m) = g_new - g
         sy = inner(s_hist(:, :, :, m), y_hist(:, :, :, m))
         yy = inner(y_hist(:, :, :, m), y_hist(:, :, :, m))
         IF (sy > 1.0E-12_dp*SQRT(yy*inner(s_hist(:, :, :, m), s_hist(:, :, :, m)))) THEN
            rho_h(m) = 1.0_dp/sy
            nhist = nhist + 1
         END IF
         u = u_new
         g = g_new
         obj = obj_new
         IF (unit_nr > 0 .AND. MODULO(iter, 500) == 0) WRITE (unit_nr, '(T3,A,I8,A,ES20.12,A,ES11.3)') &
            "LRLOSC|   iter", iter, "  J =", obj, "  |g| =", SQRT(inner(g, g))
      END DO
      CALL evaluate(prob, u, obj, sbar, ebar, g)
      gnorm = SQRT(inner(g, g))
      IF (unit_nr > 0) THEN
         WRITE (unit_nr, '(T3,A,I2,A,ES20.12,A,ES11.3,A,L2)') "LRLOSC| block ", iblock, &
            " final J =", obj, "  |g| =", gnorm, "  converged:", converged
         WRITE (unit_nr, '(T3,A,ES20.12,A,ES20.12)') "LRLOSC|   mean spatial variance", sbar, &
            "  scaled energy variance", ebar
      END IF
      IF (.NOT. converged) CPWARN("lrLOSC2 localization did not reach EPS_GRAD")
      DEALLOCATE (g, g_new, pdir, u_new, ex, s_hist, y_hist, alpha, rho_h)
   CONTAINS
      FUNCTION inner(x1, x2) RESULT(res)
         COMPLEX(KIND=dp), DIMENSION(:, :, :), INTENT(IN) :: x1, x2
         REAL(KIND=dp)                                   :: res

         res = REAL(SUM(CONJG(x1)*x2), dp)
      END FUNCTION inner
   END SUBROUTINE optimize

! **************************************************************************************************
!> \brief Stable ascending argsort (insertion sort; small n)
!> \param x ...
!> \param order ...
! **************************************************************************************************
   SUBROUTINE stable_argsort(x, order)
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: x
      INTEGER, DIMENSION(:), INTENT(OUT)                 :: order

      INTEGER                                            :: i, j, key

      DO i = 1, SIZE(x)
         order(i) = i
      END DO
      DO i = 2, SIZE(x)
         key = order(i)
         j = i - 1
         DO WHILE (j >= 1)
            IF (x(order(j)) <= x(key)) EXIT
            order(j + 1) = order(j)
            j = j - 1
         END DO
         order(j + 1) = key
      END DO
   END SUBROUTINE stable_argsort

! **************************************************************************************************
!> \brief Standard normal deviate (Box-Muller on a xorshift64* stream)
!> \param state ...
!> \return ...
! **************************************************************************************************
   FUNCTION gauss(state) RESULT(x)
      INTEGER(KIND=int_8), INTENT(INOUT)                 :: state
      REAL(KIND=dp)                                      :: x

      REAL(KIND=dp)                                      :: u1, u2

      u1 = MAX(uniform(state), 1.0E-300_dp)
      u2 = uniform(state)
      x = SQRT(-2.0_dp*LOG(u1))*COS(twopi*u2)
   END FUNCTION gauss

! **************************************************************************************************
!> \brief ...
!> \param state ...
!> \return ...
! **************************************************************************************************
   FUNCTION uniform(state) RESULT(x)
      INTEGER(KIND=int_8), INTENT(INOUT)                 :: state
      REAL(KIND=dp)                                      :: x

      IF (state == 0_int_8) state = 88172645463325252_int_8
      state = IEOR(state, ISHFT(state, 13))
      state = IEOR(state, ISHFT(state, -7))
      state = IEOR(state, ISHFT(state, 17))
      x = REAL(ISHFT(state, -11), dp)/9007199254740992.0_dp
   END FUNCTION uniform

END MODULE lrlosc_localization
