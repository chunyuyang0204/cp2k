!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Dense k-point integrals for lrLOSC2 built from CP2K primitive integral engines.
!>
!>        Two-centre lattice sums X_ab(k) = sum_T exp(+2 pi i k.T) (a,0|op|b,T) and the
!>        three-centre pair-density projections
!>        B_P,mu,nu(k,k') = sum_{Rj,Rk} exp(-2 pi i k.Rj) exp(+2 pi i k'.Rk) (P,0|op|mu,Rj nu,Rk)
!>        = (P,0|op| phi*_k,mu phi_k',nu) per cell. Atoms are wrapped as in the CP2K neighbor
!>        lists. The real-space integrals use overlap_ab and the libint Coulomb interface.
!> \par History
!>       2026.11 created
! **************************************************************************************************
MODULE lrlosc_integrals

   USE ai_overlap,                      ONLY: overlap_ab
   USE basis_set_types,                 ONLY: get_gto_basis_set,&
                                              gto_basis_set_p_type,&
                                              gto_basis_set_type
   USE coulomb_integral_interface,      ONLY: compute_coulomb_2c,&
                                              compute_coulomb_3c,&
                                              coulomb_integral_cleanup,&
                                              coulomb_integral_context_type,&
                                              coulomb_integral_init,&
                                              coulomb_operator_type
   USE cp_control_types,                ONLY: dft_control_type
   USE gamma,                           ONLY: init_md_ftable
   USE input_constants,                 ONLY: do_potential_id,&
                                              do_potential_short
   USE integral_library_types,          ONLY: library_libint
   USE kinds,                           ONLY: dp,&
                                              int_8
   USE kpoint_coulomb_2c,               ONLY: add_ewald_reciprocal
   USE kpoint_types,                    ONLY: kpoint_create,&
                                              kpoint_release,&
                                              kpoint_type
   USE lrlosc_linalg,                   ONLY: z_one,&
                                              z_zero
   USE lrlosc_types,                    ONLY: lrlosc_kp_type
   USE mathconstants,                   ONLY: twopi
   USE mathlib,                         ONLY: erfc_cutoff
!$ USE OMP_LIB,                       ONLY: omp_destroy_lock,&
!$                                              omp_init_lock,&
!$                                              omp_lock_kind,&
!$                                              omp_set_lock,&
!$                                              omp_unset_lock
   USE util,                            ONLY: sort
   USE message_passing,                 ONLY: mp_para_env_type
   USE orbital_pointers,                ONLY: ncoset
   USE particle_types,                  ONLY: particle_type
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE qs_interactions,                 ONLY: init_interaction_radii_orb_basis
   USE qs_kind_types,                   ONLY: get_qs_kind,&
                                              qs_kind_type
#include "./base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(len=*), PARAMETER, PRIVATE :: moduleN = 'lrlosc_integrals'

   ! **************************************************************************************************
   !> \brief Basis set of one type with global function offsets per atom
   ! **************************************************************************************************
   TYPE, PUBLIC :: lrlosc_basis_type
      CHARACTER(LEN=12)                                    :: basis_type = ""
      INTEGER                                              :: nbf = 0, maxl = 0
      INTEGER, ALLOCATABLE, DIMENSION(:)                   :: first, nsgf, kind_of
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)             :: radius
      TYPE(gto_basis_set_p_type), ALLOCATABLE, DIMENSION(:) :: kinds
   END TYPE lrlosc_basis_type

   ! operator selector for the two-centre lattice sums
   INTEGER, PARAMETER, PUBLIC :: lrlosc_op_overlap = 1, &
                                 lrlosc_op_coulomb = 2, &
                                 lrlosc_op_dx = 11, &
                                 lrlosc_op_dy = 12, &
                                 lrlosc_op_dz = 13

   PUBLIC :: lrlosc_basis_init, lrlosc_basis_release, lrlosc_lattice_2c, lrlosc_build_3c_mo, &
             lrlosc_rotate_3c_mo, &
             lrlosc_coulomb_q, lrlosc_metric_operator

CONTAINS

! **************************************************************************************************
!> \brief Set up a basis of a given type (ORB, MIN, RI_AUX) for every atom
!> \param qs_env ...
!> \param basis_type ...
!> \param bas ...
! **************************************************************************************************
   SUBROUTINE lrlosc_basis_init(qs_env, basis_type, bas)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      CHARACTER(LEN=*), INTENT(IN)                       :: basis_type
      TYPE(lrlosc_basis_type), INTENT(INOUT)             :: bas

      INTEGER                                            :: iat, ikind, maxl, natom, nkind, nsgf
      REAL(KIND=dp)                                      :: kind_radius
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(gto_basis_set_type), POINTER                  :: basis_set
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set

      CALL get_qs_env(qs_env, particle_set=particle_set, qs_kind_set=qs_kind_set, dft_control=dft_control)
      natom = SIZE(particle_set)
      nkind = SIZE(qs_kind_set)
      bas%basis_type = basis_type
      ALLOCATE (bas%kinds(nkind), bas%first(natom), bas%nsgf(natom), bas%kind_of(natom), bas%radius(natom))
      bas%maxl = 0
      DO ikind = 1, nkind
         NULLIFY (basis_set)
         CALL get_qs_kind(qs_kind_set(ikind), basis_set=basis_set, basis_type=basis_type)
         IF (.NOT. ASSOCIATED(basis_set)) &
            CALL cp_abort(__LOCATION__, &
                          "lrLOSC2: every KIND needs a BASIS_SET of type "//TRIM(basis_type))
         IF (basis_type /= "ORB") &
            CALL init_interaction_radii_orb_basis(basis_set, dft_control%qs_control%eps_pgf_orb)
         CALL get_gto_basis_set(basis_set, maxl=maxl)
         bas%maxl = MAX(bas%maxl, maxl)
         bas%kinds(ikind)%gto_basis_set => basis_set
      END DO
      bas%nbf = 0
      DO iat = 1, natom
         ikind = particle_set(iat)%atomic_kind%kind_number
         CALL get_gto_basis_set(bas%kinds(ikind)%gto_basis_set, nsgf=nsgf, kind_radius=kind_radius)
         bas%kind_of(iat) = ikind
         bas%first(iat) = bas%nbf + 1
         bas%nsgf(iat) = nsgf
         bas%radius(iat) = kind_radius
         bas%nbf = bas%nbf + nsgf
      END DO
   END SUBROUTINE lrlosc_basis_init

! **************************************************************************************************
!> \brief ...
!> \param bas ...
! **************************************************************************************************
   SUBROUTINE lrlosc_basis_release(bas)
      TYPE(lrlosc_basis_type), INTENT(INOUT)             :: bas

      IF (ALLOCATED(bas%kinds)) DEALLOCATE (bas%kinds)
      IF (ALLOCATED(bas%first)) DEALLOCATE (bas%first)
      IF (ALLOCATED(bas%nsgf)) DEALLOCATE (bas%nsgf)
      IF (ALLOCATED(bas%kind_of)) DEALLOCATE (bas%kind_of)
      IF (ALLOCATED(bas%radius)) DEALLOCATE (bas%radius)
   END SUBROUTINE lrlosc_basis_release

! **************************************************************************************************
!> \brief RI metric operator erfc(omega r)/r (with its screening range) or the overlap
!> \param overlap ...
!> \param omega ...
!> \param eps ...
!> \param op ...
!> \param op_range ...
! **************************************************************************************************
   SUBROUTINE lrlosc_metric_operator(overlap, omega, eps, op, op_range)
      LOGICAL, INTENT(IN)                                :: overlap
      REAL(KIND=dp), INTENT(IN)                          :: omega, eps
      TYPE(coulomb_operator_type), INTENT(OUT)           :: op
      REAL(KIND=dp), INTENT(OUT)                         :: op_range

      IF (overlap) THEN
         op%potential_type = do_potential_id
         op%omega = 0.0_dp
         op%cutoff_radius = 0.0_dp
         op_range = 0.0_dp
      ELSE
         op%potential_type = do_potential_short
         op%omega = omega
         CALL erfc_cutoff(eps, omega, op%cutoff_radius)
         op_range = op%cutoff_radius
      END IF
      op%filename = ""
   END SUBROUTINE lrlosc_metric_operator

! **************************************************************************************************
!> \brief Contracted two-centre block (a | op | b) between the sets of two atoms
!> \param context ...
!> \param basa ...
!> \param basb ...
!> \param iat ...
!> \param jat ...
!> \param rab vector from a to b
!> \param op_kind ...
!> \param op ...
!> \param block (nsgf_a, nsgf_b)
! **************************************************************************************************
   SUBROUTINE contracted_2c(context, basa, basb, iat, jat, rab, op_kind, op, block)
      TYPE(coulomb_integral_context_type), INTENT(INOUT) :: context
      TYPE(lrlosc_basis_type), INTENT(IN)                :: basa, basb
      INTEGER, INTENT(IN)                                :: iat, jat
      REAL(KIND=dp), DIMENSION(3), INTENT(IN)            :: rab
      INTEGER, INTENT(IN)                                :: op_kind
      TYPE(coulomb_operator_type), INTENT(IN)            :: op
      REAL(KIND=dp), DIMENSION(:, :), INTENT(OUT)        :: block

      INTEGER                                            :: iset, jset, ncoa, ncob, nseta, nsetb, &
                                                            sgfa, sgfb
      INTEGER, DIMENSION(:), POINTER                     :: la_max, la_min, lb_max, lb_min, npgfa, &
                                                            npgfb, nsgfa, nsgfb
      INTEGER, DIMENSION(:, :), POINTER                  :: first_sgfa, first_sgfb
      REAL(KIND=dp)                                      :: dab
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: sab, tmp
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: dsab
      REAL(KIND=dp), DIMENSION(:), POINTER               :: set_radius_a, set_radius_b
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: rpgfa, rpgfb, scon_a, scon_b, sphi_a, &
                                                            sphi_b, zeta, zetb
      TYPE(gto_basis_set_type), POINTER                  :: ba, bb

      ba => basa%kinds(basa%kind_of(iat))%gto_basis_set
      bb => basb%kinds(basb%kind_of(jat))%gto_basis_set
      CALL get_gto_basis_set(ba, lmax=la_max, lmin=la_min, npgf=npgfa, nset=nseta, nsgf_set=nsgfa, &
                             first_sgf=first_sgfa, sphi=sphi_a, scon=scon_a, zet=zeta, pgf_radius=rpgfa, &
                             set_radius=set_radius_a)
      CALL get_gto_basis_set(bb, lmax=lb_max, lmin=lb_min, npgf=npgfb, nset=nsetb, nsgf_set=nsgfb, &
                             first_sgf=first_sgfb, sphi=sphi_b, scon=scon_b, zet=zetb, pgf_radius=rpgfb, &
                             set_radius=set_radius_b)
      dab = NORM2(rab)
      block = 0.0_dp
      DO iset = 1, nseta
         sgfa = first_sgfa(1, iset)
         DO jset = 1, nsetb
            sgfb = first_sgfb(1, jset)
            IF (op_kind == lrlosc_op_overlap .OR. op_kind >= lrlosc_op_dx) THEN
               IF (set_radius_a(iset) + set_radius_b(jset) < dab) CYCLE
               ! overlap_ab uses the compact layout (no l < lmin rows) contracted with scon
               ncoa = npgfa(iset)*(ncoset(la_max(iset)) - ncoset(la_min(iset) - 1))
               ncob = npgfb(jset)*(ncoset(lb_max(jset)) - ncoset(lb_min(jset) - 1))
               ALLOCATE (sab(ncoa, ncob), tmp(nsgfa(iset), ncob))
               sab = 0.0_dp
               IF (op_kind == lrlosc_op_overlap) THEN
                  CALL overlap_ab(la_max(iset), la_min(iset), npgfa(iset), rpgfa(:, iset), zeta(:, iset), &
                                  lb_max(jset), lb_min(jset), npgfb(jset), rpgfb(:, jset), zetb(:, jset), &
                                  rab, sab=sab)
               ELSE
                  ! (a| d/dA_x |b) = (a| d/dx |b): derivative of the overlap with respect to centre a
                  ALLOCATE (dsab(ncoa, ncob, 3))
                  dsab = 0.0_dp
                  CALL overlap_ab(la_max(iset), la_min(iset), npgfa(iset), rpgfa(:, iset), zeta(:, iset), &
                                  lb_max(jset), lb_min(jset), npgfb(jset), rpgfb(:, jset), zetb(:, jset), &
                                  rab, dab=dsab)
                  sab(:, :) = dsab(:, :, op_kind - lrlosc_op_dx + 1)
                  DEALLOCATE (dsab)
               END IF
               tmp = MATMUL(TRANSPOSE(scon_a(1:ncoa, sgfa:sgfa + nsgfa(iset) - 1)), sab)
               block(sgfa:sgfa + nsgfa(iset) - 1, sgfb:sgfb + nsgfb(jset) - 1) = &
                  MATMUL(tmp, scon_b(1:ncob, sgfb:sgfb + nsgfb(jset) - 1))
            ELSE
               ! libint Coulomb integrals use the full layout contracted with sphi
               ncoa = npgfa(iset)*ncoset(la_max(iset))
               ncob = npgfb(jset)*ncoset(lb_max(jset))
               ALLOCATE (sab(ncoa, ncob), tmp(nsgfa(iset), ncob))
               sab = 0.0_dp
               CALL compute_coulomb_2c(context, la_min(iset), la_max(iset), lb_min(jset), lb_max(jset), &
                                       npgfa(iset), npgfb(jset), zeta(:, iset), zetb(:, jset), &
                                       rpgfa(:, iset), rpgfb(:, jset), [0.0_dp, 0.0_dp, 0.0_dp], rab, &
                                       sab, op, dab)
               tmp = MATMUL(TRANSPOSE(sphi_a(1:ncoa, sgfa:sgfa + nsgfa(iset) - 1)), sab)
               block(sgfa:sgfa + nsgfa(iset) - 1, sgfb:sgfb + nsgfb(jset) - 1) = &
                  MATMUL(tmp, sphi_b(1:ncob, sgfb:sgfb + nsgfb(jset) - 1))
            END IF
            DEALLOCATE (sab, tmp)
         END DO
      END DO
   END SUBROUTINE contracted_2c

! **************************************************************************************************
!> \brief Lattice vectors T with |h T| <= rmax, as integer triples
!> \param hmat ...
!> \param rmax ...
!> \param cells (3, ncell) allocated on exit
! **************************************************************************************************
   SUBROUTINE lattice_cells(hmat, rmax, cells)
      REAL(KIND=dp), DIMENSION(3, 3), INTENT(IN)         :: hmat
      REAL(KIND=dp), INTENT(IN)                          :: rmax
      INTEGER, ALLOCATABLE, DIMENSION(:, :)              :: cells

      INTEGER                                            :: i, ix, iy, iz, n
      INTEGER, DIMENSION(3)                              :: nmax
      REAL(KIND=dp)                                      :: deth, width
      REAL(KIND=dp), DIMENSION(3)                        :: a1, a2, a3, cr

      a1 = hmat(:, 1)
      a2 = hmat(:, 2)
      a3 = hmat(:, 3)
      deth = ABS(DOT_PRODUCT(a1, cross(a2, a3)))
      DO i = 1, 3
         SELECT CASE (i)
         CASE (1)
            cr = cross(a2, a3)
         CASE (2)
            cr = cross(a3, a1)
         CASE (3)
            cr = cross(a1, a2)
         END SELECT
         width = deth/NORM2(cr)
         nmax(i) = CEILING(rmax/width) + 1
      END DO
      n = 0
      DO ix = -nmax(1), nmax(1)
         DO iy = -nmax(2), nmax(2)
            DO iz = -nmax(3), nmax(3)
               IF (NORM2(MATMUL(hmat, REAL([ix, iy, iz], dp))) <= rmax) n = n + 1
            END DO
         END DO
      END DO
      ALLOCATE (cells(3, n))
      n = 0
      DO ix = -nmax(1), nmax(1)
         DO iy = -nmax(2), nmax(2)
            DO iz = -nmax(3), nmax(3)
               IF (NORM2(MATMUL(hmat, REAL([ix, iy, iz], dp))) <= rmax) THEN
                  n = n + 1
                  cells(:, n) = [ix, iy, iz]
               END IF
            END DO
         END DO
      END DO
   CONTAINS
      PURE FUNCTION cross(a, b) RESULT(c)
         REAL(KIND=dp), DIMENSION(3), INTENT(IN)         :: a, b
         REAL(KIND=dp), DIMENSION(3)                     :: c

         c = [a(2)*b(3) - a(3)*b(2), a(3)*b(1) - a(1)*b(3), a(1)*b(2) - a(2)*b(1)]
      END FUNCTION cross
   END SUBROUTINE lattice_cells

! **************************************************************************************************
!> \brief X_ab(k) = sum_T exp(+2 pi i k.T) (a,0|op|b,T) for the fractional points xk
!> \param qs_env ...
!> \param kp ...
!> \param basa ...
!> \param basb ...
!> \param op_kind ...
!> \param op ...
!> \param op_range ...
!> \param xk (3, nx)
!> \param x (nbf_a, nbf_b, nx), replicated on exit
! **************************************************************************************************
   SUBROUTINE lrlosc_lattice_2c(qs_env, kp, basa, basb, op_kind, op, op_range, xk, x)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(lrlosc_kp_type), INTENT(IN)                   :: kp
      TYPE(lrlosc_basis_type), INTENT(IN)                :: basa, basb
      INTEGER, INTENT(IN)                                :: op_kind
      TYPE(coulomb_operator_type), INTENT(IN)            :: op
      REAL(KIND=dp), INTENT(IN)                          :: op_range
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: xk
      COMPLEX(KIND=dp), DIMENSION(:, :, :), INTENT(OUT)  :: x

      CHARACTER(len=*), PARAMETER                        :: routineN = 'lrlosc_lattice_2c'

      COMPLEX(KIND=dp)                                   :: phase
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)  :: xloc
      INTEGER                                            :: a0, b0, handle, i, iat, icell, icount, &
                                                            ik, iu, jat, na, natom, nb, ncell, nunit
      INTEGER, ALLOCATABLE, DIMENSION(:, :)              :: cells, units
      REAL(KIND=dp)                                      :: rmax
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: block
      REAL(KIND=dp), DIMENSION(3)                        :: rab
      TYPE(mp_para_env_type), POINTER                    :: para_env

      CALL timeset(routineN, handle)
      CALL get_qs_env(qs_env, para_env=para_env)
      natom = kp%natom
      rmax = MAXVAL(basa%radius) + MAXVAL(basb%radius) + op_range + &
             2.0_dp*MAXVAL([(NORM2(kp%ratom(:, iat)), iat=1, natom)])
      CALL lattice_cells(kp%hmat, rmax, cells)
      ncell = SIZE(cells, 2)
      IF (op_kind == lrlosc_op_coulomb) CALL init_md_ftable(2*(basa%maxl + basb%maxl) + 8)

      ! (a atom, b atom, b cell) units of this rank
      DO i = 1, 2
         nunit = 0
         icount = 0
         DO iat = 1, natom
            DO jat = 1, natom
               DO icell = 1, ncell
                  rab = kp%ratom(:, jat) + MATMUL(kp%hmat, REAL(cells(:, icell), dp)) - kp%ratom(:, iat)
                  IF (NORM2(rab) > basa%radius(iat) + basb%radius(jat) + op_range) CYCLE
                  icount = icount + 1
                  IF (MODULO(icount - 1, para_env%num_pe) /= para_env%mepos) CYCLE
                  nunit = nunit + 1
                  IF (i == 2) units(:, nunit) = [iat, jat, icell]
               END DO
            END DO
         END DO
         IF (i == 1) ALLOCATE (units(3, MAX(nunit, 1)))
      END DO

      x = z_zero
!$OMP PARALLEL DEFAULT(NONE) &
!$OMP SHARED(nunit, units, cells, kp, basa, basb, op_kind, op, xk, x) &
!$OMP PRIVATE(iu, iat, jat, icell, na, nb, a0, b0, rab, ik, phase, block, xloc)
      BLOCK
         ! a BLOCK-local context is default-initialized in every thread
         TYPE(coulomb_integral_context_type)             :: context
      IF (op_kind == lrlosc_op_coulomb) &
         CALL coulomb_integral_init(context, max_am_2c=MAX(basa%maxl, basb%maxl), &
                                    derivative_order=0, library=library_libint)
      ALLOCATE (xloc(SIZE(x, 1), SIZE(x, 2), SIZE(x, 3)))
      xloc = z_zero
!$OMP DO SCHEDULE(DYNAMIC)
      DO iu = 1, nunit
         iat = units(1, iu)
         jat = units(2, iu)
         icell = units(3, iu)
         na = basa%nsgf(iat)
         a0 = basa%first(iat)
         nb = basb%nsgf(jat)
         b0 = basb%first(jat)
         rab = kp%ratom(:, jat) + MATMUL(kp%hmat, REAL(cells(:, icell), dp)) - kp%ratom(:, iat)
         ALLOCATE (block(na, nb))
         CALL contracted_2c(context, basa, basb, iat, jat, rab, op_kind, op, block)
         DO ik = 1, SIZE(xk, 2)
            phase = EXP(CMPLX(0.0_dp, twopi*DOT_PRODUCT(xk(:, ik), REAL(cells(:, icell), dp)), KIND=dp))
            xloc(a0:a0 + na - 1, b0:b0 + nb - 1, ik) = xloc(a0:a0 + na - 1, b0:b0 + nb - 1, ik) + phase*block
         END DO
         DEALLOCATE (block)
      END DO
!$OMP END DO
!$OMP CRITICAL(lrlosc_2c_add)
      x = x + xloc
!$OMP END CRITICAL(lrlosc_2c_add)
      DEALLOCATE (xloc)
      IF (op_kind == lrlosc_op_coulomb) CALL coulomb_integral_cleanup(context)
      END BLOCK
!$OMP END PARALLEL
      CALL para_env%sum(x)
      DEALLOCATE (cells, units)
      CALL timestop(handle)
   END SUBROUTINE lrlosc_lattice_2c

! **************************************************************************************************
!> \brief Three-centre projections compressed to the orbital blocks of the response, for the q points
!>        q_list of one q group (the integrals are distributed over the group):
!>          T(ia, P, k, iq) = sum_mu,nu C*(mu,i,k) (P,0|op| phi*_k,mu phi_k+q,nu) C(nu,nocc+a,k+q),
!>          D(l, P, k, iq)  = the same with C_lo(:,l) on both sides (diagonal in l),
!>        with ia = (a-1) nocc + i. Every work unit (P atom, mu atom, mu cell) is transformed when it is
!>        complete, so no AO array over the k pairs is formed. Only (nu, Rk) >= (mu, Rj) is integrated;
!>        with B(k,k') = Bh(k,k') + Bh(k',k)^H the second half enters as a conjugated term of the
!>        same unit. Units sharing the P atom are accumulated under one lock.
!> \param kp ...
!> \param ri ...
!> \param orb ...
!> \param op ...
!> \param op_range ...
!> \param q_list q points of the group
!> \param para_env communicator of the q group
!> \param c_mo (nao, nmo, nk) MO coefficients in the current gauge
!> \param nlo ...
!> \param c_lo (nao, nlo, nk)
!> \param tov (nocc*nvir, naux, nk, SIZE(q_list)), replicated in the group on exit
!> \param dlo (nlo, naux, nk, SIZE(q_list)), replicated in the group on exit
! **************************************************************************************************
   SUBROUTINE lrlosc_build_3c_mo(kp, ri, orb, op, op_range, q_list, para_env, c_mo, nlo, c_lo, tov, dlo)
      TYPE(lrlosc_kp_type), INTENT(IN)                   :: kp
      TYPE(lrlosc_basis_type), INTENT(IN)                :: ri, orb
      TYPE(coulomb_operator_type), INTENT(IN)            :: op
      REAL(KIND=dp), INTENT(IN)                          :: op_range
      INTEGER, DIMENSION(:), INTENT(IN)                  :: q_list
      TYPE(mp_para_env_type), POINTER                    :: para_env
      COMPLEX(KIND=dp), DIMENSION(kp%nao, kp%nmo, kp%nk), &
         INTENT(IN)                                      :: c_mo
      INTEGER, INTENT(IN)                                :: nlo
      COMPLEX(KIND=dp), DIMENSION(kp%nao, nlo, kp%nk), &
         INTENT(IN)                                      :: c_lo
      COMPLEX(KIND=dp), DIMENSION(kp%nocc*(kp%nmo - kp%nocc), ri%nbf, kp%nk, SIZE(q_list)), &
         INTENT(OUT)                                     :: tov
      COMPLEX(KIND=dp), DIMENSION(nlo, ri%nbf, kp%nk, SIZE(q_list)), &
         INTENT(OUT)                                     :: dlo

      CHARACTER(len=*), PARAMETER                        :: routineN = 'lrlosc_build_3c_mo'

      COMPLEX(KIND=dp)                                   :: pa, pb, s1, s2
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:)        :: phj, phk
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :, :) :: cbuf, yl, yo, yv
      INTEGER :: gj, gk, handle, i, icount, ik, iP, iql, iu, jcell, jk, jmu, jp, kcell, knu, l, m0, &
         mu, mu_n, nall, nao, natom, ncell, nk, nocc, nql, nu0, nu_n, nunit, nvir, P0, P_n
      INTEGER(KIND=int_8)                                :: ntriple
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: order
      INTEGER, ALLOCATABLE, DIMENSION(:, :)              :: cells, uall, units
      REAL(KIND=dp)                                      :: rmax
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: cost, load
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: block, rcell
      REAL(KIND=dp), DIMENSION(3)                        :: rj, rk, rP

!$    INTEGER(KIND=omp_lock_kind), ALLOCATABLE, DIMENSION(:) :: locks

      CALL timeset(routineN, handle)
      natom = kp%natom
      nk = kp%nk
      nao = orb%nbf
      nocc = kp%nocc
      nvir = kp%nmo - nocc
      nql = SIZE(q_list)
      CPASSERT(nao == kp%nao)
      rmax = MAXVAL(ri%radius) + MAXVAL(orb%radius) + op_range + &
             2.0_dp*MAXVAL([(NORM2(kp%ratom(:, i)), i=1, natom)])
      CALL lattice_cells(kp%hmat, rmax, cells)
      ncell = SIZE(cells, 2)
      CALL init_md_ftable(2*(ri%maxl + 2*orb%maxl) + 8)

      ! all work units (P atom, mu atom, mu cell), P in the home cell, with a cost estimate:
      ! the block sizes of the (nu, Rk) partners that pass the screening (and the mu <-> nu order)
      ALLOCATE (rcell(3, natom, ncell))
      DO jcell = 1, ncell
         DO jmu = 1, natom
            rcell(:, jmu, jcell) = kp%ratom(:, jmu) + MATMUL(kp%hmat, REAL(cells(:, jcell), dp))
         END DO
      END DO
      DO i = 1, 2
         nall = 0
         DO iP = 1, natom
            DO jmu = 1, natom
               DO jcell = 1, ncell
                  IF (NORM2(rcell(:, jmu, jcell) - kp%ratom(:, iP)) > ri%radius(iP) + orb%radius(jmu) + op_range) &
                     CYCLE
                  nall = nall + 1
                  IF (i == 2) uall(:, nall) = [iP, jmu, jcell]
               END DO
            END DO
         END DO
         IF (i == 1) ALLOCATE (uall(3, MAX(nall, 1)), cost(MAX(nall, 1)), order(MAX(nall, 1)))
      END DO
!$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(DYNAMIC) &
!$OMP SHARED(nall, uall, cost, rcell, kp, ri, orb, op_range, natom, ncell) &
!$OMP PRIVATE(iu, iP, jmu, jcell, gj, knu, kcell, rj, rk)
      DO iu = 1, nall
         iP = uall(1, iu)
         jmu = uall(2, iu)
         jcell = uall(3, iu)
         rj = rcell(:, jmu, jcell)
         gj = (jmu - 1)*ncell + jcell
         cost(iu) = 0.0_dp
         DO knu = 1, natom
            DO kcell = 1, ncell
               IF ((knu - 1)*ncell + kcell < gj) CYCLE
               rk = rcell(:, knu, kcell)
               IF (NORM2(rk - rj) > orb%radius(jmu) + orb%radius(knu)) CYCLE
               IF (NORM2(rk - kp%ratom(:, iP)) > ri%radius(iP) + orb%radius(knu) + op_range) CYCLE
               cost(iu) = cost(iu) + REAL(orb%nsgf(jmu)*orb%nsgf(knu)*ri%nsgf(iP), dp)
            END DO
         END DO
      END DO
!$OMP END PARALLEL DO
      ! longest-processing-time assignment to the ranks (identical on every rank), units of this
      ! rank kept in descending cost for the dynamic thread schedule
      CALL sort(cost, nall, order)
      ALLOCATE (load(0:para_env%num_pe - 1), units(3, MAX(nall, 1)))
      load = 0.0_dp
      nunit = 0
      DO i = nall, 1, -1
         icount = MINLOC(load, 1) - 1
         load(icount) = load(icount) + cost(i)
         IF (icount == para_env%mepos) THEN
            nunit = nunit + 1
            units(:, nunit) = uall(:, order(i))
         END IF
      END DO
      DEALLOCATE (uall, cost, order, load, rcell)

      tov = z_zero
      dlo = z_zero
      ntriple = 0
!$    ALLOCATE (locks(natom))
!$    DO i = 1, natom
!$       CALL omp_init_lock(locks(i))
!$    END DO
!$OMP PARALLEL DEFAULT(NONE) &
!$OMP SHARED(nunit, units, cells, kp, ri, orb, op, op_range, tov, dlo, nk, nao, natom, ncell, nql, q_list, &
!$OMP        c_mo, c_lo, nocc, nvir, nlo, locks) &
!$OMP PRIVATE(iu, iP, jp, jmu, jcell, knu, kcell, ik, jk, iql, l, mu, m0, mu_n, nu0, nu_n, P0, P_n, gj, gk, &
!$OMP         rP, rj, rk, phj, phk, cbuf, block, yv, yo, yl, pa, pb, s1, s2) &
!$OMP REDUCTION(+:ntriple)
      BLOCK
         ! a BLOCK-local context is default-initialized in every thread
         TYPE(coulomb_integral_context_type)             :: context
      CALL coulomb_integral_init(context, max_am_3c=MAX(ri%maxl, orb%maxl), derivative_order=0, &
                                 library=library_libint)
      ALLOCATE (phj(nk), phk(nk))
!$OMP DO SCHEDULE(DYNAMIC)
      DO iu = 1, nunit
         iP = units(1, iu)
         jmu = units(2, iu)
         jcell = units(3, iu)
         P0 = ri%first(iP)
         P_n = ri%nsgf(iP)
         m0 = orb%first(jmu)
         mu_n = orb%nsgf(jmu)
         rP = kp%ratom(:, iP)
         rj = kp%ratom(:, jmu) + MATMUL(kp%hmat, REAL(cells(:, jcell), dp))
         gj = (jmu - 1)*ncell + jcell
         ! cbuf(mu, nu, P, k') = sum_Rk exp(2 pi i k'.Rk) (P,0|op|mu,Rj nu,Rk), half (nu, Rk) >= (mu, Rj)
         ALLOCATE (cbuf(mu_n, nao, P_n, nk))
         cbuf = z_zero
         DO knu = 1, natom
            nu0 = orb%first(knu)
            nu_n = orb%nsgf(knu)
            DO kcell = 1, ncell
               gk = (knu - 1)*ncell + kcell
               IF (gk < gj) CYCLE
               rk = kp%ratom(:, knu) + MATMUL(kp%hmat, REAL(cells(:, kcell), dp))
               IF (NORM2(rk - rj) > orb%radius(jmu) + orb%radius(knu)) CYCLE
               IF (NORM2(rk - rP) > ri%radius(iP) + orb%radius(knu) + op_range) CYCLE
               ALLOCATE (block(mu_n, nu_n, P_n))
               CALL contracted_3c(context, orb, orb, ri, jmu, knu, iP, rj, rk, rP, op, op_range, block)
               IF (gk == gj) block = 0.5_dp*block
               ntriple = ntriple + 1
               DO jk = 1, nk
                  phk(jk) = EXP(CMPLX(0.0_dp, twopi*DOT_PRODUCT(kp%xkp(:, jk), REAL(cells(:, kcell), dp)), &
                                      KIND=dp))
                  cbuf(:, nu0:nu0 + nu_n - 1, :, jk) = cbuf(:, nu0:nu0 + nu_n - 1, :, jk) + phk(jk)*block
               END DO
               DEALLOCATE (block)
            END DO
         END DO
         DO ik = 1, nk
            phj(ik) = EXP(CMPLX(0.0_dp, -twopi*DOT_PRODUCT(kp%xkp(:, ik), REAL(cells(:, jcell), dp)), KIND=dp))
         END DO
         ! orbital transforms of the unit: y(mu, n, P, k) = sum_nu cbuf(mu, nu, P, k) C(nu, n, k)
         ALLOCATE (yv(mu_n, MAX(nvir, 1), P_n, nk), yo(mu_n, nocc, P_n, nk), yl(mu_n, nlo, P_n, nk))
         DO ik = 1, nk
            DO jp = 1, P_n
               IF (nvir > 0) CALL zgemm('N', 'N', mu_n, nvir, nao, z_one, cbuf(1, 1, jp, ik), mu_n, &
                                        c_mo(1, nocc + 1, ik), nao, z_zero, yv(1, 1, jp, ik), mu_n)
               CALL zgemm('N', 'N', mu_n, nocc, nao, z_one, cbuf(1, 1, jp, ik), mu_n, &
                          c_mo(1, 1, ik), nao, z_zero, yo(1, 1, jp, ik), mu_n)
               CALL zgemm('N', 'N', mu_n, nlo, nao, z_one, cbuf(1, 1, jp, ik), mu_n, &
                          c_lo(1, 1, ik), nao, z_zero, yl(1, 1, jp, ik), mu_n)
            END DO
         END DO
         DEALLOCATE (cbuf)
         ! pair (k, k' = k+q):  Bh(k,k') = phj(k) cbuf(k') and Bh(k',k) = phj(k') cbuf(k) on the unit rows
         !   T += phj(k) C_occ,u(k)^H y_vir(k') + conj(phj(k')) y_occ(k)^H C_vir,u(k')
!$       CALL omp_set_lock(locks(iP))
         DO iql = 1, nql
            DO ik = 1, nk
               jk = kp%kpq(ik, q_list(iql))
               pa = phj(ik)
               pb = CONJG(phj(jk))
               IF (nvir > 0) THEN
                  CALL zgemm('C', 'N', nocc, nvir*P_n, mu_n, pa, c_mo(m0, 1, ik), nao, yv(1, 1, 1, jk), mu_n, &
                             z_one, tov(1, P0, ik, iql), nocc)
                  DO jp = 1, P_n
                     CALL zgemm('C', 'N', nocc, nvir, mu_n, pb, yo(1, 1, jp, ik), mu_n, c_mo(m0, nocc + 1, jk), &
                                nao, z_one, tov(1, P0 + jp - 1, ik, iql), nocc)
                  END DO
               END IF
               DO jp = 1, P_n
                  DO l = 1, nlo
                     s1 = z_zero
                     s2 = z_zero
                     DO mu = 1, mu_n
                        s1 = s1 + CONJG(c_lo(m0 + mu - 1, l, ik))*yl(mu, l, jp, jk)
                        s2 = s2 + c_lo(m0 + mu - 1, l, jk)*CONJG(yl(mu, l, jp, ik))
                     END DO
                     dlo(l, P0 + jp - 1, ik, iql) = dlo(l, P0 + jp - 1, ik, iql) + pa*s1 + pb*s2
                  END DO
               END DO
            END DO
         END DO
!$       CALL omp_unset_lock(locks(iP))
         DEALLOCATE (yv, yo, yl)
      END DO
!$OMP END DO
      CALL coulomb_integral_cleanup(context)
      END BLOCK
      DEALLOCATE (phj, phk)
!$OMP END PARALLEL
!$    DO i = 1, natom
!$       CALL omp_destroy_lock(locks(i))
!$    END DO
!$    DEALLOCATE (locks)

      CALL para_env%sum(ntriple)
      DO iql = 1, nql
         DO ik = 1, nk
            CALL para_env%sum(tov(:, :, ik, iql))
            CALL para_env%sum(dlo(:, :, ik, iql))
         END DO
      END DO
      IF (para_env%is_source()) WRITE (*, '(T3,A,T56,I25)') "LRLOSC| three-centre atom/cell triples", ntriple
      DEALLOCATE (cells, units)
      CALL timestop(handle)
   END SUBROUTINE lrlosc_build_3c_mo

! **************************************************************************************************
!> \brief Follow a unitary change of the MO gauge, C(k) <- C(k) U(k), in the compressed projections:
!>        T(k,q) <- U_occ(k)^H T(k,q) U_vir(k+q) for every auxiliary function. U must not mix the
!>        occupied and virtual blocks (degenerate rotations inside a gapped spectrum).
!> \param kp ...
!> \param umo (nmo, nmo, nk)
!> \param q_list ...
!> \param naux ...
!> \param tov ...
! **************************************************************************************************
   SUBROUTINE lrlosc_rotate_3c_mo(kp, umo, q_list, naux, tov)
      TYPE(lrlosc_kp_type), INTENT(IN)                   :: kp
      COMPLEX(KIND=dp), DIMENSION(kp%nmo, kp%nmo, kp%nk), &
         INTENT(IN)                                      :: umo
      INTEGER, DIMENSION(:), INTENT(IN)                  :: q_list
      INTEGER, INTENT(IN)                                :: naux
      COMPLEX(KIND=dp), DIMENSION(kp%nocc*(kp%nmo - kp%nocc), naux, kp%nk, SIZE(q_list)), &
         INTENT(INOUT)                                   :: tov

      CHARACTER(len=*), PARAMETER                        :: routineN = 'lrlosc_rotate_3c_mo'
      REAL(KIND=dp), PARAMETER                           :: tol = 1.0E-14_dp

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: tmp
      INTEGER                                            :: handle, i, ik, iql, ip, j, jk, nk, nmo, &
                                                            nocc, nvir
      LOGICAL, ALLOCATABLE, DIMENSION(:)                 :: id_occ, id_vir
      REAL(KIND=dp)                                      :: dev_occ, dev_vir

      CALL timeset(routineN, handle)
      nk = kp%nk
      nmo = kp%nmo
      nocc = kp%nocc
      nvir = nmo - nocc
      ALLOCATE (id_occ(nk), id_vir(nk))
      DO ik = 1, nk
         IF (nvir > 0) THEN
            IF (MAXVAL(ABS(umo(1:nocc, nocc + 1:nmo, ik))) > tol .OR. &
                MAXVAL(ABS(umo(nocc + 1:nmo, 1:nocc, ik))) > tol) &
               CPABORT("lrLOSC2: MO rotation mixes occupied and virtual orbitals")
         END IF
         dev_occ = 0.0_dp
         dev_vir = 0.0_dp
         DO j = 1, nmo
            DO i = 1, nmo
               IF (i <= nocc .AND. j <= nocc) THEN
                  dev_occ = MAX(dev_occ, ABS(umo(i, j, ik) - MERGE(1.0_dp, 0.0_dp, i == j)))
               ELSE IF (i > nocc .AND. j > nocc) THEN
                  dev_vir = MAX(dev_vir, ABS(umo(i, j, ik) - MERGE(1.0_dp, 0.0_dp, i == j)))
               END IF
            END DO
         END DO
         id_occ(ik) = dev_occ <= tol
         id_vir(ik) = dev_vir <= tol
      END DO
      IF (nvir > 0 .AND. .NOT. (ALL(id_occ) .AND. ALL(id_vir))) THEN
!$OMP PARALLEL DEFAULT(NONE) SHARED(kp, umo, q_list, tov, id_occ, id_vir, nk, nocc, nvir, nmo, naux) &
!$OMP PRIVATE(iql, ik, jk, ip, tmp)
         ALLOCATE (tmp(nocc, nvir*naux))
!$OMP DO COLLAPSE(2) SCHEDULE(DYNAMIC)
         DO iql = 1, SIZE(q_list)
            DO ik = 1, nk
               jk = kp%kpq(ik, q_list(iql))
               IF (id_occ(ik) .AND. id_vir(jk)) CYCLE
               IF (.NOT. id_occ(ik)) THEN
                  CALL zgemm('C', 'N', nocc, nvir*naux, nocc, z_one, umo(1, 1, ik), nmo, tov(1, 1, ik, iql), &
                             nocc, z_zero, tmp, nocc)
               ELSE
                  tmp(:, :) = RESHAPE(tov(:, :, ik, iql), [nocc, nvir*naux])
               END IF
               IF (.NOT. id_vir(jk)) THEN
                  DO ip = 1, naux
                     CALL zgemm('N', 'N', nocc, nvir, nvir, z_one, tmp(1, (ip - 1)*nvir + 1), nocc, &
                                umo(nocc + 1, nocc + 1, jk), nmo, z_zero, tov(1, ip, ik, iql), nocc)
                  END DO
               ELSE
                  tov(:, :, ik, iql) = RESHAPE(tmp, [nocc*nvir, naux])
               END IF
            END DO
         END DO
!$OMP END DO
         DEALLOCATE (tmp)
!$OMP END PARALLEL
      END IF
      DEALLOCATE (id_occ, id_vir)
      CALL timestop(handle)
   END SUBROUTINE lrlosc_rotate_3c_mo

! **************************************************************************************************
!> \brief Contracted three-centre block (a b | op | c) for three atoms at absolute positions
!> \param context ...
!> \param basa ...
!> \param basb ...
!> \param basc ...
!> \param iat ...
!> \param jat ...
!> \param kat ...
!> \param ra ...
!> \param rb ...
!> \param rc ...
!> \param op ...
!> \param op_range ...
!> \param block (nsgf_a, nsgf_b, nsgf_c)
! **************************************************************************************************
   SUBROUTINE contracted_3c(context, basa, basb, basc, iat, jat, kat, ra, rb, rc, op, op_range, block)
      TYPE(coulomb_integral_context_type), INTENT(INOUT) :: context
      TYPE(lrlosc_basis_type), INTENT(IN)                :: basa, basb, basc
      INTEGER, INTENT(IN)                                :: iat, jat, kat
      REAL(KIND=dp), DIMENSION(3), INTENT(IN)            :: ra, rb, rc
      TYPE(coulomb_operator_type), INTENT(IN)            :: op
      REAL(KIND=dp), INTENT(IN)                          :: op_range
      REAL(KIND=dp), DIMENSION(:, :, :), INTENT(OUT)     :: block

      INTEGER                                            :: ic, iset, jset, kset, ncoa, ncob, ncoc, &
                                                            nseta, nsetb, nsetc, sa, sb, sc
      INTEGER, DIMENSION(:), POINTER                     :: la_max, la_min, lb_max, lb_min, lc_max, &
                                                            lc_min, npgfa, npgfb, npgfc, nsgfa, &
                                                            nsgfb, nsgfc
      INTEGER, DIMENSION(:, :), POINTER                  :: first_sgfa, first_sgfb, first_sgfc
      REAL(KIND=dp)                                      :: dab, dac, dbc
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: tmp2
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: sabc, tmp
      REAL(KIND=dp), DIMENSION(:), POINTER               :: set_radius_a, set_radius_b, set_radius_c
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: rpgfa, rpgfb, rpgfc, sphi_a, sphi_b, &
                                                            sphi_c, zeta, zetb, zetc
      TYPE(gto_basis_set_type), POINTER                  :: ba, bb, bc

      ba => basa%kinds(basa%kind_of(iat))%gto_basis_set
      bb => basb%kinds(basb%kind_of(jat))%gto_basis_set
      bc => basc%kinds(basc%kind_of(kat))%gto_basis_set
      CALL get_gto_basis_set(ba, lmax=la_max, lmin=la_min, npgf=npgfa, nset=nseta, nsgf_set=nsgfa, &
                             first_sgf=first_sgfa, sphi=sphi_a, zet=zeta, pgf_radius=rpgfa, &
                             set_radius=set_radius_a)
      CALL get_gto_basis_set(bb, lmax=lb_max, lmin=lb_min, npgf=npgfb, nset=nsetb, nsgf_set=nsgfb, &
                             first_sgf=first_sgfb, sphi=sphi_b, zet=zetb, pgf_radius=rpgfb, &
                             set_radius=set_radius_b)
      CALL get_gto_basis_set(bc, lmax=lc_max, lmin=lc_min, npgf=npgfc, nset=nsetc, nsgf_set=nsgfc, &
                             first_sgf=first_sgfc, sphi=sphi_c, zet=zetc, pgf_radius=rpgfc, &
                             set_radius=set_radius_c)
      dab = NORM2(rb - ra)
      dac = NORM2(rc - ra)
      dbc = NORM2(rc - rb)
      block = 0.0_dp
      DO iset = 1, nseta
         ncoa = npgfa(iset)*ncoset(la_max(iset))
         sa = first_sgfa(1, iset)
         DO jset = 1, nsetb
            IF (set_radius_a(iset) + set_radius_b(jset) < dab) CYCLE
            ncob = npgfb(jset)*ncoset(lb_max(jset))
            sb = first_sgfb(1, jset)
            DO kset = 1, nsetc
               IF (set_radius_a(iset) + set_radius_c(kset) + op_range < dac) CYCLE
               IF (set_radius_b(jset) + set_radius_c(kset) + op_range < dbc) CYCLE
               ncoc = npgfc(kset)*ncoset(lc_max(kset))
               sc = first_sgfc(1, kset)
               IF (ncoa*ncob*ncoc == 0) CYCLE
               ALLOCATE (sabc(ncoa, ncob, ncoc))
               sabc = 0.0_dp
               CALL compute_coulomb_3c(context, la_min(iset), la_max(iset), lb_min(jset), lb_max(jset), &
                                       lc_min(kset), lc_max(kset), npgfa(iset), npgfb(jset), npgfc(kset), &
                                       zeta(:, iset), zetb(:, jset), zetc(:, kset), rpgfa(:, iset), &
                                       rpgfb(:, jset), rpgfc(:, kset), ra, rb, rc, sabc, op, &
                                       dab=dab, dac=dac, dbc=dbc)
               ! contract c, then a and b
               ALLOCATE (tmp(ncoa, ncob, nsgfc(kset)), tmp2(nsgfa(iset), ncob))
               tmp = 0.0_dp
               DO ic = 1, ncoc
                  CALL add_outer(tmp, sabc(:, :, ic), sphi_c(ic, sc:sc + nsgfc(kset) - 1))
               END DO
               DO ic = 1, nsgfc(kset)
                  tmp2 = MATMUL(TRANSPOSE(sphi_a(1:ncoa, sa:sa + nsgfa(iset) - 1)), tmp(:, :, ic))
                  block(sa:sa + nsgfa(iset) - 1, sb:sb + nsgfb(jset) - 1, sc + ic - 1) = &
                     MATMUL(tmp2, sphi_b(1:ncob, sb:sb + nsgfb(jset) - 1))
               END DO
               DEALLOCATE (sabc, tmp, tmp2)
            END DO
         END DO
      END DO
   CONTAINS
      SUBROUTINE add_outer(t, m, v)
         REAL(KIND=dp), DIMENSION(:, :, :), INTENT(INOUT) :: t
         REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)      :: m
         REAL(KIND=dp), DIMENSION(:), INTENT(IN)         :: v

         INTEGER                                         :: l

         DO l = 1, SIZE(v)
            IF (v(l) /= 0.0_dp) t(:, :, l) = t(:, :, l) + v(l)*m
         END DO
      END SUBROUTINE add_outer
   END SUBROUTINE contracted_3c

! **************************************************************************************************
!> \brief RI metric M(q) and full Coulomb V(q) (q+G=0 excluded, Ewald) on the q mesh.
!>        With the erfc(omega r)/r metric, V(q) = M(q) + reciprocal Ewald part.
!> \param qs_env ...
!> \param kp ...
!> \param ri ...
!> \param overlap_metric ...
!> \param omega ...
!> \param eps ...
!> \param m (naux, naux, nq)
!> \param v (naux, naux, nq)
! **************************************************************************************************
   SUBROUTINE lrlosc_coulomb_q(qs_env, kp, ri, overlap_metric, omega, eps, m, v)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(lrlosc_kp_type), INTENT(IN)                   :: kp
      TYPE(lrlosc_basis_type), INTENT(IN)                :: ri
      LOGICAL, INTENT(IN)                                :: overlap_metric
      REAL(KIND=dp), INTENT(IN)                          :: omega, eps
      COMPLEX(KIND=dp), DIMENSION(:, :, :), INTENT(OUT)  :: m, v

      CHARACTER(len=*), PARAMETER                        :: routineN = 'lrlosc_coulomb_q'

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)  :: v_loc
      INTEGER                                            :: handle, ikp, ikp_local, nloc, nq
      REAL(KIND=dp)                                      :: op_range
      TYPE(coulomb_operator_type)                        :: op
      TYPE(kpoint_type), POINTER                         :: qpoints
      TYPE(mp_para_env_type), POINTER                    :: para_env

      CALL timeset(routineN, handle)
      CALL get_qs_env(qs_env, para_env=para_env)
      nq = kp%nk
      ! Ewald short-range part (also the fitting metric unless the overlap metric is requested)
      CALL lrlosc_metric_operator(.FALSE., omega, eps, op, op_range)
      CALL lrlosc_lattice_2c(qs_env, kp, ri, ri, lrlosc_op_coulomb, op, op_range, kp%xq, v)
      IF (overlap_metric) THEN
         CALL lrlosc_metric_operator(.TRUE., omega, eps, op, op_range)
         CALL lrlosc_lattice_2c(qs_env, kp, ri, ri, lrlosc_op_overlap, op, op_range, kp%xq, m)
      ELSE
         m(:, :, :) = v
      END IF
      ! reciprocal part on the locally owned q points (round robin as in add_ewald_reciprocal)
      NULLIFY (qpoints)
      CALL kpoint_create(qpoints)
      qpoints%nkp = nq
      ALLOCATE (qpoints%xkp(3, nq), qpoints%wkp(nq))
      qpoints%xkp(:, :) = kp%xq
      qpoints%wkp(:) = 1.0_dp/REAL(nq, dp)
      qpoints%nkp_grid = kp%mesh
      nloc = 0
      DO ikp = 1, nq
         IF (MODULO(ikp, para_env%num_pe) == para_env%mepos) nloc = nloc + 1
      END DO
      ALLOCATE (v_loc(ri%nbf, ri%nbf, MAX(nloc, 1)))
      v_loc = z_zero
      DO ikp = 1, nq
         IF (MODULO(ikp, para_env%num_pe) /= para_env%mepos) CYCLE
         CALL local_index(ikp, ikp_local)
         v_loc(:, :, ikp_local) = v(:, :, ikp)
      END DO
      CALL add_ewald_reciprocal(v_loc, qs_env, qpoints, 'RI_AUX', omega, 1, nq)
      v = z_zero
      DO ikp = 1, nq
         IF (MODULO(ikp, para_env%num_pe) /= para_env%mepos) CYCLE
         CALL local_index(ikp, ikp_local)
         v(:, :, ikp) = v_loc(:, :, ikp_local)
      END DO
      CALL para_env%sum(v)
      DEALLOCATE (v_loc)
      CALL kpoint_release(qpoints)
      CALL timestop(handle)
   CONTAINS
      SUBROUTINE local_index(ik, il)
         INTEGER, INTENT(IN)                             :: ik
         INTEGER, INTENT(OUT)                            :: il

         il = (ik - para_env%mepos)/para_env%num_pe + 1
         IF (para_env%mepos == 0) il = ik/para_env%num_pe
      END SUBROUTINE local_index
   END SUBROUTINE lrlosc_coulomb_q

END MODULE lrlosc_integrals
