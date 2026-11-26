!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Small dense complex linear-algebra helpers for the periodic lrLOSC2 code.
!>        All matrices are replicated; LAPACK is called directly.
!> \par History
!>       2026.11 created
! **************************************************************************************************
MODULE lrlosc_linalg

   USE kinds,                           ONLY: dp,&
                                              int_8
#include "./base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(len=*), PARAMETER, PRIVATE :: moduleN = 'lrlosc_linalg'

   COMPLEX(KIND=dp), PARAMETER, PUBLIC :: z_one = (1.0_dp, 0.0_dp), z_zero = (0.0_dp, 0.0_dp), &
                                          z_i = (0.0_dp, 1.0_dp)

   PUBLIC :: herm_eig, herm_power, herm_power_adjoint, herm_part, chol_solve, vec_lowdin, expm_antiherm, &
             svd_left, random_unitary, dagger, zmm, trace_inner, identity

CONTAINS

! **************************************************************************************************
!> \brief Conjugate transpose
!> \param a ...
!> \return ...
! **************************************************************************************************
   FUNCTION dagger(a) RESULT(b)
      COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(IN)      :: a
      COMPLEX(KIND=dp), DIMENSION(SIZE(a, 2), SIZE(a, 1)) :: b

      b = CONJG(TRANSPOSE(a))
   END FUNCTION dagger

! **************************************************************************************************
!> \brief Identity matrix
!> \param n ...
!> \return ...
! **************************************************************************************************
   FUNCTION identity(n) RESULT(b)
      INTEGER, INTENT(IN)                                :: n
      COMPLEX(KIND=dp), DIMENSION(n, n)                  :: b

      INTEGER                                            :: i

      b = z_zero
      DO i = 1, n
         b(i, i) = z_one
      END DO
   END FUNCTION identity

! **************************************************************************************************
!> \brief c = op(a) op(b) with zgemm, op = 'N', 'T' or 'C'
!> \param transa ...
!> \param transb ...
!> \param a ...
!> \param b ...
!> \param c ...
!> \param alpha ...
!> \param beta ...
! **************************************************************************************************
   SUBROUTINE zmm(transa, transb, a, b, c, alpha, beta)
      CHARACTER(LEN=1), INTENT(IN)                       :: transa, transb
      COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(IN)      :: a, b
      COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(INOUT)   :: c
      COMPLEX(KIND=dp), INTENT(IN), OPTIONAL             :: alpha, beta

      COMPLEX(KIND=dp)                                   :: my_alpha, my_beta
      INTEGER                                            :: k, m, n

      my_alpha = z_one
      IF (PRESENT(alpha)) my_alpha = alpha
      my_beta = z_zero
      IF (PRESENT(beta)) my_beta = beta
      m = SIZE(c, 1)
      n = SIZE(c, 2)
      IF (transa == 'N' .OR. transa == 'n') THEN
         k = SIZE(a, 2)
      ELSE
         k = SIZE(a, 1)
      END IF
      IF (m == 0 .OR. n == 0) RETURN
      IF (k == 0) THEN
         IF (my_beta == z_zero) THEN
            c = z_zero
         ELSE
            c = my_beta*c
         END IF
         RETURN
      END IF
      CALL zgemm(transa, transb, m, n, k, my_alpha, a, SIZE(a, 1), b, SIZE(b, 1), my_beta, c, SIZE(c, 1))
   END SUBROUTINE zmm

! **************************************************************************************************
!> \brief Re Tr(a^H b)
!> \param a ...
!> \param b ...
!> \return ...
! **************************************************************************************************
   FUNCTION trace_inner(a, b) RESULT(res)
      COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(IN)      :: a, b
      REAL(KIND=dp)                                      :: res

      res = REAL(SUM(CONJG(a)*b), KIND=dp)
   END FUNCTION trace_inner

! **************************************************************************************************
!> \brief Hermitian part (a + a^H)/2 in place
!> \param a ...
! **************************************************************************************************
   SUBROUTINE herm_part(a)
      COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(INOUT)   :: a

      a = 0.5_dp*(a + CONJG(TRANSPOSE(a)))
   END SUBROUTINE herm_part

! **************************************************************************************************
!> \brief Eigen-decomposition of a Hermitian matrix: a is replaced by the eigenvectors
!> \param a ...
!> \param w ascending eigenvalues
! **************************************************************************************************
   SUBROUTINE herm_eig(a, w)
      COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(INOUT)   :: a
      REAL(KIND=dp), DIMENSION(:), INTENT(OUT)           :: w

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:)        :: work
      INTEGER                                            :: info, liwork, lrwork, lwork, n
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: iwork
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: rwork

      n = SIZE(a, 1)
      IF (n == 0) RETURN
      CALL herm_part(a)
      lwork = 2*n + n*n
      lrwork = 1 + 5*n + 2*n*n
      liwork = 3 + 5*n
      ALLOCATE (work(lwork), rwork(lrwork), iwork(liwork))
      CALL zheevd('V', 'U', n, a, n, w, work, lwork, rwork, lrwork, iwork, liwork, info)
      IF (info /= 0) CPABORT("lrLOSC: zheevd failed")
      DEALLOCATE (work, rwork, iwork)
   END SUBROUTINE herm_eig

! **************************************************************************************************
!> \brief a := a^p for a Hermitian positive semidefinite matrix; eigenvalues below
!>        eps*max(eigenvalue) are dropped (projected out) when p < 0
!> \param a ...
!> \param p ...
!> \param eps ...
!> \param ndrop number of dropped eigenvalues
! **************************************************************************************************
   SUBROUTINE herm_power(a, p, eps, ndrop)
      COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(INOUT)   :: a
      REAL(KIND=dp), INTENT(IN)                          :: p, eps
      INTEGER, INTENT(OUT), OPTIONAL                     :: ndrop

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: v, vw
      INTEGER                                            :: i, n, nd
      REAL(KIND=dp)                                      :: thresh
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: w

      n = SIZE(a, 1)
      nd = 0
      IF (n > 0) THEN
         ALLOCATE (v(n, n), vw(n, n), w(n))
         v(:, :) = a
         CALL herm_eig(v, w)
         thresh = eps*MAX(ABS(w(n)), TINY(1.0_dp))
         DO i = 1, n
            IF (w(i) > thresh) THEN
               vw(:, i) = v(:, i)*w(i)**p
            ELSE IF (p >= 0.0_dp .AND. w(i) > 0.0_dp) THEN
               vw(:, i) = v(:, i)*w(i)**p
            ELSE
               vw(:, i) = z_zero
               nd = nd + 1
            END IF
         END DO
         CALL zmm('N', 'C', vw, v, a)
         DEALLOCATE (v, vw, w)
      END IF
      IF (PRESENT(ndrop)) ndrop = nd
   END SUBROUTINE herm_power

! **************************************************************************************************
!> \brief Adjoint of herm_power: for F = f(A) (A Hermitian, f(w) = w^p on the kept eigenvalues and 0 on
!>        the dropped ones) and dK = Re Tr[Fbar^H dF], returns the Hermitian Abar with dK = Re Tr[Abar dA]
!>        (Daleckii-Krein divided differences of f in the eigenbasis of A)
!> \param a A (unchanged)
!> \param p ...
!> \param eps relative threshold of herm_power
!> \param fbar gradient with respect to F
!> \param abar gradient with respect to A, Hermitian
! **************************************************************************************************
   SUBROUTINE herm_power_adjoint(a, p, eps, fbar, abar)
      COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(IN)      :: a
      REAL(KIND=dp), INTENT(IN)                          :: p, eps
      COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(IN)      :: fbar
      COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(OUT)     :: abar

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: t, v
      INTEGER                                            :: i, j, n
      LOGICAL, ALLOCATABLE, DIMENSION(:)                 :: kept
      REAL(KIND=dp)                                      :: d, thresh
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: f, w

      n = SIZE(a, 1)
      abar = z_zero
      IF (n == 0) RETURN
      ALLOCATE (t(n, n), v(n, n), w(n), f(n), kept(n))
      v(:, :) = a
      CALL herm_eig(v, w)
      thresh = eps*MAX(ABS(w(n)), TINY(1.0_dp))
      DO i = 1, n
         kept(i) = w(i) > thresh .OR. (p >= 0.0_dp .AND. w(i) > 0.0_dp)
         f(i) = 0.0_dp
         IF (kept(i)) f(i) = w(i)**p
      END DO
      ! U^H Fbar U, times the divided differences
      CALL zmm('N', 'N', fbar, v, t)
      CALL zmm('C', 'N', v, t, abar)
      DO j = 1, n
         DO i = 1, n
            IF (ABS(w(i) - w(j)) > 1.0E-10_dp*MAX(ABS(w(i)), ABS(w(j)), TINY(1.0_dp))) THEN
               d = (f(i) - f(j))/(w(i) - w(j))
            ELSE IF (kept(i) .AND. kept(j)) THEN
               d = p*(0.5_dp*(w(i) + w(j)))**(p - 1.0_dp)
            ELSE
               d = 0.0_dp
            END IF
            abar(i, j) = abar(i, j)*d
         END DO
      END DO
      CALL zmm('N', 'N', v, abar, t)
      CALL zmm('N', 'C', t, v, abar)
      abar(:, :) = 0.5_dp*(abar + CONJG(TRANSPOSE(abar)))
      DEALLOCATE (t, v, w, f, kept)
   END SUBROUTINE herm_power_adjoint

! **************************************************************************************************
!> \brief b := s^-1 b for a Hermitian positive definite s (Cholesky)
!> \param s ...
!> \param b ...
! **************************************************************************************************
   SUBROUTINE chol_solve(s, b)
      COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(IN)      :: s
      COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(INOUT)   :: b

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: f
      INTEGER                                            :: info, n

      n = SIZE(s, 1)
      IF (n == 0 .OR. SIZE(b, 2) == 0) RETURN
      ALLOCATE (f(n, n))
      f(:, :) = s
      CALL herm_part(f)
      CALL zpotrf('U', n, f, n, info)
      IF (info /= 0) CALL cp_abort(__LOCATION__, &
         "lrLOSC: Cholesky factorization failed (matrix not positive definite)")
      CALL zpotrs('U', n, SIZE(b, 2), f, n, b, n, info)
      IF (info /= 0) CPABORT("lrLOSC: Cholesky solve failed")
      DEALLOCATE (f)
   END SUBROUTINE chol_solve

! **************************************************************************************************
!> \brief c := c (c^H s c)^{-1/2}
!> \param c ...
!> \param s ...
! **************************************************************************************************
   SUBROUTINE vec_lowdin(c, s)
      COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(INOUT)   :: c
      COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(IN)      :: s

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: g, sc, tmp
      INTEGER                                            :: n, nao

      nao = SIZE(c, 1)
      n = SIZE(c, 2)
      IF (n == 0) RETURN
      ALLOCATE (sc(nao, n), g(n, n), tmp(nao, n))
      CALL zmm('N', 'N', s, c, sc)
      CALL zmm('C', 'N', c, sc, g)
      CALL herm_power(g, -0.5_dp, 0.0_dp)
      CALL zmm('N', 'N', c, g, tmp)
      c(:, :) = tmp
      DEALLOCATE (sc, g, tmp)
   END SUBROUTINE vec_lowdin

! **************************************************************************************************
!> \brief u := exp(x) for an anti-Hermitian x
!> \param x ...
!> \param u ...
! **************************************************************************************************
   SUBROUTINE expm_antiherm(x, u)
      COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(IN)      :: x
      COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(OUT)     :: u

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: v, vw
      INTEGER                                            :: i, n
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: w

      n = SIZE(x, 1)
      IF (n == 0) RETURN
      ALLOCATE (v(n, n), vw(n, n), w(n))
      ! h = i x is Hermitian, exp(x) = exp(-i h)
      v(:, :) = z_i*x
      CALL herm_eig(v, w)
      DO i = 1, n
         vw(:, i) = v(:, i)*EXP(-z_i*w(i))
      END DO
      CALL zmm('N', 'C', vw, v, u)
      DEALLOCATE (v, vw, w)
   END SUBROUTINE expm_antiherm

! **************************************************************************************************
!> \brief Full left singular vectors of a (m x n), ordered by descending singular values
!> \param a ...
!> \param u (m x m)
! **************************************************************************************************
   SUBROUTINE svd_left(a, u)
      COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(IN)      :: a
      COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(OUT)     :: u

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:)        :: work
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: acopy
      COMPLEX(KIND=dp), DIMENSION(1, 1)                  :: vt
      INTEGER                                            :: info, lwork, m, n
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: rwork, s

      m = SIZE(a, 1)
      n = SIZE(a, 2)
      IF (m == 0) RETURN
      IF (n == 0) THEN
         u(:, :) = identity(m)
         RETURN
      END IF
      ALLOCATE (acopy(m, n), s(MIN(m, n)), rwork(5*MIN(m, n) + 5))
      acopy(:, :) = a
      lwork = -1
      ALLOCATE (work(1))
      CALL zgesvd('A', 'N', m, n, acopy, m, s, u, m, vt, 1, work, lwork, rwork, info)
      lwork = MAX(1, INT(REAL(work(1), dp)))
      DEALLOCATE (work)
      ALLOCATE (work(lwork))
      CALL zgesvd('A', 'N', m, n, acopy, m, s, u, m, vt, 1, work, lwork, rwork, info)
      IF (info /= 0) CPABORT("lrLOSC: zgesvd failed")
      DEALLOCATE (acopy, s, rwork, work)
   END SUBROUTINE svd_left

! **************************************************************************************************
!> \brief Deterministic random unitary matrix (Gram-Schmidt of a pseudo-random complex matrix)
!> \param u ...
!> \param seed state of a 64-bit xorshift generator, updated on exit
! **************************************************************************************************
   SUBROUTINE random_unitary(u, seed)
      COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(OUT)     :: u
      INTEGER(KIND=int_8), INTENT(INOUT)                 :: seed

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: g, s
      INTEGER                                            :: i, j, n

      n = SIZE(u, 1)
      IF (n == 0) RETURN
      DO j = 1, n
         DO i = 1, n
            u(i, j) = CMPLX(uniform(seed) - 0.5_dp, uniform(seed) - 0.5_dp, KIND=dp)
         END DO
      END DO
      ALLOCATE (g(n, n), s(n, n))
      s(:, :) = identity(n)
      CALL vec_lowdin(u, s)
      DEALLOCATE (g, s)
   END SUBROUTINE random_unitary

! **************************************************************************************************
!> \brief Uniform deviate in [0,1) from a xorshift64* generator
!> \param state ...
!> \return ...
! **************************************************************************************************
   FUNCTION uniform(state) RESULT(x)
      INTEGER(KIND=int_8), INTENT(INOUT)                 :: state
      REAL(KIND=dp)                                      :: x

      INTEGER(KIND=int_8)                                :: r

      IF (state == 0_int_8) state = 88172645463325252_int_8
      state = IEOR(state, ISHFT(state, 13))
      state = IEOR(state, ISHFT(state, -7))
      state = IEOR(state, ISHFT(state, 17))
      r = ISHFT(state, -11)
      x = REAL(r, dp)/9007199254740992.0_dp
   END FUNCTION uniform

END MODULE lrlosc_linalg
