!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Distributed storage of the compressed three-centre projections of periodic lrLOSC2.
!>
!>        For every k pair p = (k, q) (k' = k+q) the response needs
!>          T_p(ia, P) = sum_mu,nu C*(mu,i,k) (P,0|op| phi*_k,mu phi_k',nu) C(nu,nocc+a,k'),   ia = (a-1) nocc + i,
!>          D_p(l, P)  = the same with C_lo(:,l) on both sides (diagonal in l).
!>        With real Gaussians B(-k,-k') = conj B(k,k'). In the time-reversal gauge C(-k) = C(k)^* (real C at
!>        time-reversal invariant k) T_(-k,-q) = T_(k,q)^*: one record per {p, TR(p)} is stored, a real one when
!>        p = TR(p) (every pair of a Gamma-centred 2x2x2 mesh). The reversed transitions of p are the adjoint
!>        of T at rv(p) = (k', -q). Pairs are grouped into classes closed under TR and rv; a class and its
!>        records belong to one rank, which processes all its pairs. Records are kept in memory or, with
!>        STORE_DIR, in one stream file per rank. Later unitary MO rotations C <- C G (block diagonal in
!>        occ/vir) are applied when a record is loaded, so the stored data stay in the reference gauge.
!> \par History
!>       2026.11 created
! **************************************************************************************************
MODULE lrlosc_store

   USE kinds,                           ONLY: default_path_length,&
                                              dp,&
                                              int_8
   USE lrlosc_kp_data,                  ONLY: lrlosc_mesh_index
   USE lrlosc_linalg,                   ONLY: herm_eig,&
                                              z_one,&
                                              z_zero,&
                                              zmm
   USE lrlosc_types,                    ONLY: lrlosc_kp_type
   USE message_passing,                 ONLY: mp_para_env_type
#include "./base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(len=*), PARAMETER, PRIVATE :: moduleN = 'lrlosc_store'

   TYPE, PUBLIC :: lrlosc_store_type
      INTEGER                                            :: nk = 0, nmo = 0, naux = 0, nocc = 0, nvir = 0, &
                                                            ntr = 0, nlo = 0, npair = 0, nrep = 0, &
                                                            nslot_t = 0, nslot_d = 0, mepos = 0
      LOGICAL                                            :: on_disk = .FALSE., tr = .FALSE.
      ! k pair p = ik + (iq - 1) nk: TR partner, stored representative, reversed partner, owner
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: kneg, qneg, trp, rep, rv, owner, &
                                                            rep_index, rep_list, slot_t, slot_d
      LOGICAL, ALLOCATABLE, DIMENSION(:)                 :: is_real, g_id
      ! word (REAL(dp)) offset of every owned record in the pool or file
      INTEGER(KIND=int_8), ALLOCATABLE, DIMENSION(:)     :: off_t
      INTEGER(KIND=int_8)                                :: nword = 0
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: pool
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)  :: dmem, g
      INTEGER                                            :: unit_t = -1
      CHARACTER(LEN=default_path_length)                 :: fname = ""
      REAL(KIND=dp)                                      :: max_imag = 0.0_dp
   END TYPE lrlosc_store_type

   PUBLIC :: lrlosc_tr_gauge, lrlosc_tr_check, lrlosc_store_init, lrlosc_store_release, lrlosc_store_put_t, &
             lrlosc_store_load_t, lrlosc_store_add_gauge, lrlosc_store_reset_gauge, lrlosc_pair

CONTAINS

! **************************************************************************************************
!> \brief Pair index of (ik, iq)
!> \param store ...
!> \param ik ...
!> \param iq ...
!> \return ...
! **************************************************************************************************
   PURE FUNCTION lrlosc_pair(store, ik, iq) RESULT(p)
      TYPE(lrlosc_store_type), INTENT(IN)                :: store
      INTEGER, INTENT(IN)                                :: ik, iq
      INTEGER                                            :: p

      p = ik + (iq - 1)*store%nk
   END FUNCTION lrlosc_pair

! **************************************************************************************************
!> \brief Bring the MOs into the time-reversal gauge C(-k) = C(k)^*: real columns at k = -k (S(k) real
!>        there), conjugate partners otherwise. Degenerate groups (1e-6 Ha) are rotated within themselves;
!>        lo2co = C_lo^H S C follows. Nothing is changed when the reference is not time-reversal symmetric.
!> \param kp ...
!> \param lo2co (nlo, nmo, nk)
!> \param ok the gauge was applied
!> \param dev largest deviation found (unitarity of the change, imaginary residue)
! **************************************************************************************************
   SUBROUTINE lrlosc_tr_gauge(kp, lo2co, ok, dev)
      TYPE(lrlosc_kp_type), INTENT(INOUT)                :: kp
      COMPLEX(KIND=dp), DIMENSION(:, :, :), INTENT(INOUT) :: lo2co
      LOGICAL, INTENT(OUT)                               :: ok
      REAL(KIND=dp), INTENT(OUT)                         :: dev

      CHARACTER(len=*), PARAMETER                        :: routineN = 'lrlosc_tr_gauge'
      REAL(KIND=dp), PARAMETER                           :: deg_tol = 1.0E-6_dp, tol = 1.0E-6_dp

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: gm, sc, sr, sw, wtmp
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)  :: cnew, wall
      INTEGER                                            :: handle, i, ik, imk, n0, n1, nao, nb, nk, nmo
      REAL(KIND=dp)                                      :: gap_kept
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: ev

      CALL timeset(routineN, handle)
      nk = kp%nk
      nao = kp%nao
      nmo = kp%nmo
      ok = .TRUE.
      dev = 0.0_dp
      ALLOCATE (cnew(nao, nmo, nk), sc(nao, nmo))
      cnew(:, :, :) = kp%c
      DO ik = 1, nk
         imk = lrlosc_mesh_index(kp%xkp, -kp%xkp(:, ik))
         IF (imk < 1) THEN
            ok = .FALSE.
            EXIT
         END IF
         IF (imk == ik) THEN
            ! S(k) and H(k) are real: a real S-orthonormal basis of every degenerate group
            dev = MAX(dev, MAXVAL(ABS(AIMAG(kp%s(:, :, ik)))))
            ALLOCATE (sr(nao, nao))
            sr(:, :) = CMPLX(REAL(kp%s(:, :, ik), dp), 0.0_dp, KIND=dp)
            n0 = 1
            DO WHILE (n0 <= nmo)
               n1 = n0
               DO WHILE (n1 < nmo)
                  IF (ABS(kp%eps(n1 + 1, ik) - kp%eps(n0, ik)) > deg_tol) EXIT
                  n1 = n1 + 1
               END DO
               nb = n1 - n0 + 1
               ALLOCATE (gm(2*nb, 2*nb), ev(2*nb), wtmp(nao, 2*nb), sw(nao, 2*nb))
               ! columns Re C, Im C of the group; Gram matrix in the real metric
               wtmp(:, 1:nb) = CMPLX(REAL(kp%c(:, n0:n1, ik), dp), 0.0_dp, KIND=dp)
               wtmp(:, nb + 1:2*nb) = CMPLX(AIMAG(kp%c(:, n0:n1, ik)), 0.0_dp, KIND=dp)
               CALL zmm('N', 'N', sr, wtmp, sw)
               CALL zmm('C', 'N', wtmp, sw, gm)
               gm(:, :) = CMPLX(REAL(gm, dp), 0.0_dp, KIND=dp)
               CALL herm_eig(gm, ev)
               ! the group spans nb real directions: keep the nb largest
               gap_kept = ev(nb + 1)
               IF (nb > 0 .AND. ev(nb) > 1.0E-6_dp*gap_kept) THEN
                  dev = MAX(dev, ev(nb)/gap_kept)
               END IF
               DO i = 1, nb
                  gm(:, nb + i) = gm(:, nb + i)/SQRT(ev(nb + i))
               END DO
               CALL zmm('N', 'N', wtmp, gm(:, nb + 1:2*nb), cnew(:, n0:n1, ik))
               cnew(:, n0:n1, ik) = CMPLX(REAL(cnew(:, n0:n1, ik), dp), 0.0_dp, KIND=dp)
               DEALLOCATE (gm, ev, wtmp, sw)
               n0 = n1 + 1
            END DO
            DEALLOCATE (sr)
         ELSE IF (imk > ik) THEN
            dev = MAX(dev, MAXVAL(ABS(kp%eps(:, imk) - kp%eps(:, ik))))
            cnew(:, :, imk) = CONJG(kp%c(:, :, ik))
         END IF
      END DO
      IF (dev > tol) ok = .FALSE.
      IF (ok) THEN
         ! the change of gauge must stay inside degenerate groups: W = C_old^H S C_new block unitary.
         ! Otherwise (e.g. a density relaxed without exact time reversal) nothing is changed.
         ALLOCATE (wall(nmo, nmo, nk))
         DO ik = 1, nk
            CALL zmm('N', 'N', kp%s(:, :, ik), cnew(:, :, ik), sc)
            CALL zmm('C', 'N', kp%c(:, :, ik), sc, wall(:, :, ik))
            n0 = 1
            DO WHILE (n0 <= nmo)
               n1 = n0
               DO WHILE (n1 < nmo)
                  IF (ABS(kp%eps(n1 + 1, ik) - kp%eps(n0, ik)) > deg_tol) EXIT
                  n1 = n1 + 1
               END DO
               IF (n0 > 1) dev = MAX(dev, MAXVAL(ABS(wall(1:n0 - 1, n0:n1, ik))))
               IF (n1 < nmo) dev = MAX(dev, MAXVAL(ABS(wall(n1 + 1:nmo, n0:n1, ik))))
               n0 = n1 + 1
            END DO
         END DO
         IF (dev > tol) ok = .FALSE.
         IF (ok) THEN
            ALLOCATE (wtmp(MAX(SIZE(lo2co, 1), 1), nmo))
            DO ik = 1, nk
               CALL zmm('N', 'N', lo2co(:, :, ik), wall(:, :, ik), wtmp(1:SIZE(lo2co, 1), :))
               lo2co(:, :, ik) = wtmp(1:SIZE(lo2co, 1), :)
            END DO
            DEALLOCATE (wtmp)
            kp%c(:, :, :) = cnew
         END IF
         DEALLOCATE (wall)
      END IF
      DEALLOCATE (cnew, sc)
      CALL timestop(handle)
   END SUBROUTINE lrlosc_tr_gauge

! **************************************************************************************************
!> \brief Whether the MOs already are in the time-reversal gauge C(-k) = C(k)^* (nothing is changed;
!>        used for frozen coefficients, which must not be re-orthonormalized in a new metric)
!> \param kp ...
!> \param ok ...
! **************************************************************************************************
   SUBROUTINE lrlosc_tr_check(kp, ok)
      TYPE(lrlosc_kp_type), INTENT(IN)                   :: kp
      LOGICAL, INTENT(OUT)                               :: ok

      INTEGER                                            :: ik, imk
      REAL(KIND=dp)                                      :: big, dev

      ok = .TRUE.
      dev = 0.0_dp
      big = MAXVAL(ABS(kp%c))
      DO ik = 1, kp%nk
         imk = lrlosc_mesh_index(kp%xkp, -kp%xkp(:, ik))
         IF (imk < 1) THEN
            ok = .FALSE.
            RETURN
         END IF
         dev = MAX(dev, MAXVAL(ABS(kp%c(:, :, imk) - CONJG(kp%c(:, :, ik)))))
      END DO
      ok = dev <= 1.0E-12_dp*big
   END SUBROUTINE lrlosc_tr_check

! **************************************************************************************************
!> \brief Pair bookkeeping, class ownership and storage of the records owned by this rank
!> \param store ...
!> \param kp ...
!> \param naux ...
!> \param nlo ...
!> \param use_tr store one record per time-reversal pair (needs the TR gauge)
!> \param store_dir empty: memory; otherwise one file per rank in this directory
!> \param para_env ...
!> \param unit_nr ...
! **************************************************************************************************
   SUBROUTINE lrlosc_store_init(store, kp, naux, nlo, use_tr, store_dir, para_env, unit_nr)
      TYPE(lrlosc_store_type), INTENT(INOUT)             :: store
      TYPE(lrlosc_kp_type), INTENT(IN)                   :: kp
      INTEGER, INTENT(IN)                                :: naux, nlo
      LOGICAL, INTENT(IN)                                :: use_tr
      CHARACTER(LEN=*), INTENT(IN)                       :: store_dir
      TYPE(mp_para_env_type), POINTER                    :: para_env
      INTEGER, INTENT(IN)                                :: unit_nr

      INTEGER                                            :: c, i, ik, iq, istat, j, kq, nclass, nk, p, &
                                                            r, root
      INTEGER(KIND=int_8)                                :: nw
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: cls, csize, order, parent
      INTEGER(KIND=int_8), ALLOCATABLE, DIMENSION(:)     :: load
      REAL(KIND=dp)                                      :: gb_rank, gb_total
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: keys

      CALL lrlosc_store_release(store)
      nk = kp%nk
      store%nk = nk
      store%nmo = kp%nmo
      store%naux = naux
      store%nocc = kp%nocc
      store%nvir = kp%nmo - kp%nocc
      store%ntr = store%nocc*store%nvir
      store%nlo = nlo
      store%npair = nk*nk
      store%tr = use_tr
      store%mepos = para_env%mepos
      ALLOCATE (store%kneg(nk), store%qneg(nk), store%trp(nk*nk), store%rep(nk*nk), store%rv(nk*nk), &
                store%owner(nk*nk), store%rep_index(nk*nk), store%slot_t(nk*nk), store%slot_d(nk*nk), &
                store%is_real(nk*nk))
      DO ik = 1, nk
         store%kneg(ik) = lrlosc_mesh_index(kp%xkp, -kp%xkp(:, ik))
         store%qneg(ik) = lrlosc_mesh_index(kp%xq, -kp%xq(:, ik))
      END DO
      IF (ANY(store%kneg < 1) .OR. ANY(store%qneg < 1)) &
         CPABORT("lrLOSC2: the k mesh is not closed under inversion")
      DO iq = 1, nk
         DO ik = 1, nk
            p = lrlosc_pair(store, ik, iq)
            kq = kp%kpq(ik, iq)
            store%trp(p) = lrlosc_pair(store, store%kneg(ik), store%qneg(iq))
            CPASSERT(kp%kpq(store%kneg(ik), store%qneg(iq)) == store%kneg(kq))
            store%rv(p) = lrlosc_pair(store, kq, store%qneg(iq))
            CPASSERT(kp%kpq(kq, store%qneg(iq)) == ik)
            IF (use_tr) THEN
               store%rep(p) = MIN(p, store%trp(p))
            ELSE
               store%rep(p) = p
            END IF
         END DO
      END DO
      store%is_real = .FALSE.
      store%nrep = 0
      store%rep_index = 0
      ALLOCATE (store%rep_list(nk*nk))
      DO p = 1, nk*nk
         IF (store%rep(p) /= p) CYCLE
         store%nrep = store%nrep + 1
         store%rep_index(p) = store%nrep
         store%rep_list(store%nrep) = p
         store%is_real(p) = use_tr .AND. store%trp(p) == p
      END DO

      ! classes closed under TR (if used) and the reversed partner; union-find
      ALLOCATE (parent(nk*nk))
      DO p = 1, nk*nk
         parent(p) = p
      END DO
      DO p = 1, nk*nk
         CALL unite(p, store%rv(p))
         IF (use_tr) CALL unite(p, store%trp(p))
      END DO
      ALLOCATE (cls(nk*nk), csize(nk*nk))
      cls = 0
      csize = 0
      nclass = 0
      DO p = 1, nk*nk
         root = find(p)
         IF (cls(root) == 0) THEN
            nclass = nclass + 1
            cls(root) = nclass
         END IF
         csize(cls(root)) = csize(cls(root)) + 1
      END DO
      ! longest-processing-time assignment of classes (identical on every rank)
      ALLOCATE (keys(nclass), order(nclass), load(0:para_env%num_pe - 1))
      keys(:) = -REAL(csize(1:nclass), dp)
      CALL sort_keys(keys, order)
      load = 0
      DO j = 1, nclass
         c = order(j)
         i = INT(MINLOC(load, 1)) - 1
         load(i) = load(i) + csize(c)
         csize(c) = -1 - i
      END DO
      DO p = 1, nk*nk
         store%owner(p) = -1 - csize(cls(find(p)))
      END DO
      DEALLOCATE (parent, cls, csize, keys, order, load)

      ! owned records and offsets
      store%slot_t = 0
      store%slot_d = 0
      store%nslot_t = 0
      store%nslot_d = 0
      DO p = 1, nk*nk
         IF (store%owner(p) /= para_env%mepos) CYCLE
         store%nslot_d = store%nslot_d + 1
         store%slot_d(p) = store%nslot_d
         IF (store%rep(p) == p) THEN
            store%nslot_t = store%nslot_t + 1
            store%slot_t(p) = store%nslot_t
         END IF
      END DO
      ALLOCATE (store%off_t(MAX(store%nslot_t, 1)))
      nw = 0
      DO p = 1, nk*nk
         r = store%slot_t(p)
         IF (r == 0) CYCLE
         store%off_t(r) = nw
         nw = nw + INT(store%ntr, int_8)*INT(naux, int_8)*MERGE(1_int_8, 2_int_8, store%is_real(p))
      END DO
      store%nword = nw
      ALLOCATE (store%dmem(nlo, naux, MAX(store%nslot_d, 1)))
      store%dmem = z_zero
      store%on_disk = LEN_TRIM(store_dir) > 0
      IF (store%on_disk) THEN
         WRITE (store%fname, '(A,A,I0,A)') TRIM(store_dir), "/lrlosc_3c_rank", para_env%mepos, ".bin"
         OPEN (NEWUNIT=store%unit_t, FILE=TRIM(store%fname), ACCESS="STREAM", FORM="UNFORMATTED", &
               STATUS="REPLACE", ACTION="READWRITE", IOSTAT=istat)
         IF (istat /= 0) CALL cp_abort(__LOCATION__, "lrLOSC2: cannot open the 3c store file "// &
                                       TRIM(store%fname)//" (does STORE_DIR exist?)")
      ELSE
         ALLOCATE (store%pool(MAX(nw, 1_int_8)))
      END IF
      ALLOCATE (store%g(kp%nmo, kp%nmo, nk), store%g_id(nk))
      CALL lrlosc_store_reset_gauge(store)

      gb_rank = 8.0_dp*REAL(nw, dp)/1.0E9_dp
      gb_total = gb_rank
      CALL para_env%max(gb_rank)
      CALL para_env%sum(gb_total)
      IF (unit_nr > 0) THEN
         WRITE (unit_nr, '(T3,A,T60,I7,I7)') "LRLOSC| 3c records stored / k pairs", store%nrep, nk*nk
         WRITE (unit_nr, '(T3,A,T60,I7,L7)') "LRLOSC| 3c pair classes, time-reversal storage", nclass, use_tr
         WRITE (unit_nr, '(T3,A,T60,I7)') "LRLOSC| 3c real records", COUNT(store%is_real)
         WRITE (unit_nr, '(T3,A,T51,F15.3,F15.3)') "LRLOSC| 3c store [GB]: total, largest rank", gb_total, gb_rank
         IF (store%on_disk) THEN
            WRITE (unit_nr, '(T3,A,A)') "LRLOSC| 3c store on disk: ", TRIM(store_dir)
         ELSE
            WRITE (unit_nr, '(T3,A)') "LRLOSC| 3c store in memory"
         END IF
      END IF
   CONTAINS
      RECURSIVE FUNCTION find(x) RESULT(rt)
         INTEGER, INTENT(IN)                             :: x
         INTEGER                                         :: rt

         IF (parent(x) == x) THEN
            rt = x
         ELSE
            rt = find(parent(x))
            parent(x) = rt
         END IF
      END FUNCTION find
      SUBROUTINE unite(a, b)
         INTEGER, INTENT(IN)                             :: a, b

         INTEGER                                         :: ra, rb

         ra = find(a)
         rb = find(b)
         IF (ra /= rb) parent(MAX(ra, rb)) = MIN(ra, rb)
      END SUBROUTINE unite
   END SUBROUTINE lrlosc_store_init

! **************************************************************************************************
!> \brief Stable ascending argsort (insertion sort)
!> \param x ...
!> \param order ...
! **************************************************************************************************
   SUBROUTINE sort_keys(x, order)
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: x
      INTEGER, DIMENSION(:), INTENT(OUT)                 :: order

      INTEGER                                            :: i, j, t

      DO i = 1, SIZE(x)
         order(i) = i
      END DO
      DO i = 2, SIZE(x)
         t = order(i)
         j = i - 1
         DO WHILE (j >= 1)
            IF (x(order(j)) <= x(t)) EXIT
            order(j + 1) = order(j)
            j = j - 1
         END DO
         order(j + 1) = t
      END DO
   END SUBROUTINE sort_keys

! **************************************************************************************************
!> \brief Store auxiliary columns pa..pb of the owned record of representative pair p
!> \param store ...
!> \param p representative pair owned by this rank
!> \param pa ...
!> \param pb ...
!> \param block (ntr, pb-pa+1)
! **************************************************************************************************
   SUBROUTINE lrlosc_store_put_t(store, p, pa, pb, block)
      TYPE(lrlosc_store_type), INTENT(INOUT)             :: store
      INTEGER, INTENT(IN)                                :: p, pa, pb
      COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(IN)      :: block

      INTEGER                                            :: j, n
      INTEGER(KIND=int_8)                                :: off
      REAL(KIND=dp)                                      :: big, im
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: buf

      CPASSERT(store%slot_t(p) > 0)
      n = store%ntr
      IF (store%is_real(p)) THEN
         big = MAXVAL(ABS(REAL(block, dp)))
         im = MAXVAL(ABS(AIMAG(block)))
         IF (big > 0.0_dp) store%max_imag = MAX(store%max_imag, im/big)
         off = store%off_t(store%slot_t(p)) + INT(pa - 1, int_8)*INT(n, int_8)
         ALLOCATE (buf(n))
         DO j = 1, pb - pa + 1
            buf(:) = REAL(block(:, j), dp)
            CALL put_words(store, off + INT(j - 1, int_8)*INT(n, int_8), buf)
         END DO
      ELSE
         off = store%off_t(store%slot_t(p)) + 2_int_8*INT(pa - 1, int_8)*INT(n, int_8)
         ALLOCATE (buf(2*n))
         DO j = 1, pb - pa + 1
            buf(1:2*n - 1:2) = REAL(block(:, j), dp)
            buf(2:2*n:2) = AIMAG(block(:, j))
            CALL put_words(store, off + 2_int_8*INT(j - 1, int_8)*INT(n, int_8), buf)
         END DO
      END IF
      DEALLOCATE (buf)
   END SUBROUTINE lrlosc_store_put_t

! **************************************************************************************************
!> \brief ...
!> \param store ...
!> \param off word offset
!> \param buf ...
! **************************************************************************************************
   SUBROUTINE put_words(store, off, buf)
      TYPE(lrlosc_store_type), INTENT(INOUT)             :: store
      INTEGER(KIND=int_8), INTENT(IN)                    :: off
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: buf

      INTEGER                                            :: istat

      IF (store%on_disk) THEN
         WRITE (store%unit_t, POS=8_int_8*off + 1_int_8, IOSTAT=istat) buf
         IF (istat /= 0) CPABORT("lrLOSC2: writing the 3c store failed (disk full or quota?)")
      ELSE
         store%pool(off + 1:off + SIZE(buf, KIND=int_8)) = buf
      END IF
   END SUBROUTINE put_words

! **************************************************************************************************
!> \brief ...
!> \param store ...
!> \param off ...
!> \param buf ...
! **************************************************************************************************
   SUBROUTINE get_words(store, off, buf)
      TYPE(lrlosc_store_type), INTENT(INOUT)             :: store
      INTEGER(KIND=int_8), INTENT(IN)                    :: off
      REAL(KIND=dp), DIMENSION(:), INTENT(OUT)           :: buf

      INTEGER                                            :: istat

      IF (store%on_disk) THEN
         READ (store%unit_t, POS=8_int_8*off + 1_int_8, IOSTAT=istat) buf
         IF (istat /= 0) CPABORT("lrLOSC2: reading the 3c store failed")
      ELSE
         buf(:) = store%pool(off + 1:off + SIZE(buf, KIND=int_8))
      END IF
   END SUBROUTINE get_words

! **************************************************************************************************
!> \brief T_p in the current MO gauge: T_cur = G_occ(k)^H T_ref G_vir(k+q)
!> \param store ...
!> \param kp ...
!> \param p pair owned by this rank
!> \param tbuf (ntr, naux)
! **************************************************************************************************
   SUBROUTINE lrlosc_store_load_t(store, kp, p, tbuf)
      TYPE(lrlosc_store_type), INTENT(INOUT)             :: store
      TYPE(lrlosc_kp_type), INTENT(IN)                   :: kp
      INTEGER, INTENT(IN)                                :: p
      COMPLEX(KIND=dp), DIMENSION(store%ntr, store%naux), &
         INTENT(OUT)                                     :: tbuf

      CHARACTER(len=*), PARAMETER                        :: routineN = 'lrlosc_store_load_t'

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: tmp
      INTEGER                                            :: handle, ik, ip, iq, jk, n, nocc, nvir, r
      INTEGER(KIND=int_8)                                :: off
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: buf

      CALL timeset(routineN, handle)
      r = store%rep(p)
      CPASSERT(store%owner(p) == store%mepos)
      CPASSERT(store%slot_t(r) > 0)
      n = store%ntr
      off = store%off_t(store%slot_t(r))
      IF (store%is_real(r)) THEN
         ALLOCATE (buf(n))
         DO ip = 1, store%naux
            CALL get_words(store, off + INT(ip - 1, int_8)*INT(n, int_8), buf)
            tbuf(:, ip) = CMPLX(buf, 0.0_dp, KIND=dp)
         END DO
      ELSE
         ALLOCATE (buf(2*n))
         DO ip = 1, store%naux
            CALL get_words(store, off + 2_int_8*INT(ip - 1, int_8)*INT(n, int_8), buf)
            tbuf(:, ip) = CMPLX(buf(1:2*n - 1:2), buf(2:2*n:2), KIND=dp)
         END DO
      END IF
      DEALLOCATE (buf)
      IF (r /= p) tbuf(:, :) = CONJG(tbuf)
      ik = MODULO(p - 1, store%nk) + 1
      iq = (p - 1)/store%nk + 1
      jk = kp%kpq(ik, iq)
      nocc = store%nocc
      nvir = store%nvir
      IF (.NOT. (store%g_id(ik) .AND. store%g_id(jk)) .AND. nvir > 0) THEN
!$OMP PARALLEL DEFAULT(NONE) SHARED(store, tbuf, ik, jk, nocc, nvir) PRIVATE(ip, tmp)
         ALLOCATE (tmp(nocc, nvir))
!$OMP DO SCHEDULE(STATIC)
         DO ip = 1, store%naux
            IF (store%g_id(ik)) THEN
               CALL zcopy(nocc*nvir, tbuf(1, ip), 1, tmp, 1)
            ELSE
               CALL zgemm('C', 'N', nocc, nvir, nocc, z_one, store%g(1, 1, ik), store%nmo, tbuf(1, ip), nocc, &
                          z_zero, tmp, nocc)
            END IF
            IF (store%g_id(jk)) THEN
               CALL zcopy(nocc*nvir, tmp, 1, tbuf(1, ip), 1)
            ELSE
               CALL zgemm('N', 'N', nocc, nvir, nvir, z_one, tmp, nocc, store%g(nocc + 1, nocc + 1, jk), &
                          store%nmo, z_zero, tbuf(1, ip), nocc)
            END IF
         END DO
!$OMP END DO
         DEALLOCATE (tmp)
!$OMP END PARALLEL
      END IF
      CALL timestop(handle)
   END SUBROUTINE lrlosc_store_load_t

! **************************************************************************************************
!> \brief Record a gauge change C(k) <- C(k) U(k) (block diagonal in occ/vir)
!> \param store ...
!> \param umo (nmo, nmo, nk)
! **************************************************************************************************
   SUBROUTINE lrlosc_store_add_gauge(store, umo)
      TYPE(lrlosc_store_type), INTENT(INOUT)             :: store
      COMPLEX(KIND=dp), DIMENSION(:, :, :), INTENT(IN)   :: umo

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: tmp
      INTEGER                                            :: i, ik, nmo, nocc

      nmo = store%nmo
      nocc = store%nocc
      ALLOCATE (tmp(nmo, nmo))
      DO ik = 1, store%nk
         IF (nocc < nmo) THEN
            IF (MAXVAL(ABS(umo(1:nocc, nocc + 1:nmo, ik))) > 1.0E-12_dp .OR. &
                MAXVAL(ABS(umo(nocc + 1:nmo, 1:nocc, ik))) > 1.0E-12_dp) &
               CPABORT("lrLOSC2: MO rotation mixes occupied and virtual orbitals")
         END IF
         CALL zmm('N', 'N', store%g(:, :, ik), umo(:, :, ik), tmp)
         store%g(:, :, ik) = tmp
         tmp(:, :) = store%g(:, :, ik)
         DO i = 1, nmo
            tmp(i, i) = tmp(i, i) - z_one
         END DO
         store%g_id(ik) = MAXVAL(ABS(tmp)) <= 1.0E-14_dp
      END DO
      DEALLOCATE (tmp)
   END SUBROUTINE lrlosc_store_add_gauge

! **************************************************************************************************
!> \brief ...
!> \param store ...
! **************************************************************************************************
   SUBROUTINE lrlosc_store_reset_gauge(store)
      TYPE(lrlosc_store_type), INTENT(INOUT)             :: store

      INTEGER                                            :: i

      store%g = z_zero
      DO i = 1, store%nmo
         store%g(i, i, :) = z_one
      END DO
      store%g_id = .TRUE.
   END SUBROUTINE lrlosc_store_reset_gauge

! **************************************************************************************************
!> \brief Free the store; the disk file is deleted
!> \param store ...
! **************************************************************************************************
   SUBROUTINE lrlosc_store_release(store)
      TYPE(lrlosc_store_type), INTENT(INOUT)             :: store

      ! NEWUNIT numbers are negative: the file is open exactly when the store is on disk
      IF (store%on_disk) THEN
         CLOSE (store%unit_t, STATUS="DELETE")
         store%on_disk = .FALSE.
      END IF
      IF (ALLOCATED(store%kneg)) DEALLOCATE (store%kneg)
      IF (ALLOCATED(store%qneg)) DEALLOCATE (store%qneg)
      IF (ALLOCATED(store%trp)) DEALLOCATE (store%trp)
      IF (ALLOCATED(store%rep)) DEALLOCATE (store%rep)
      IF (ALLOCATED(store%rv)) DEALLOCATE (store%rv)
      IF (ALLOCATED(store%owner)) DEALLOCATE (store%owner)
      IF (ALLOCATED(store%rep_index)) DEALLOCATE (store%rep_index)
      IF (ALLOCATED(store%rep_list)) DEALLOCATE (store%rep_list)
      IF (ALLOCATED(store%slot_t)) DEALLOCATE (store%slot_t)
      IF (ALLOCATED(store%slot_d)) DEALLOCATE (store%slot_d)
      IF (ALLOCATED(store%is_real)) DEALLOCATE (store%is_real)
      IF (ALLOCATED(store%g_id)) DEALLOCATE (store%g_id)
      IF (ALLOCATED(store%off_t)) DEALLOCATE (store%off_t)
      IF (ALLOCATED(store%pool)) DEALLOCATE (store%pool)
      IF (ALLOCATED(store%dmem)) DEALLOCATE (store%dmem)
      IF (ALLOCATED(store%g)) DEALLOCATE (store%g)
      store%max_imag = 0.0_dp
   END SUBROUTINE lrlosc_store_release

END MODULE lrlosc_store
