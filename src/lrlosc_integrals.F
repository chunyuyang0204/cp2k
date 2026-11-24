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
   USE lrlosc_store,                    ONLY: lrlosc_store_put_t,&
                                              lrlosc_store_type
   USE lrlosc_types,                    ONLY: lrlosc_kp_type
   USE mathconstants,                   ONLY: twopi
   USE mathlib,                         ONLY: erfc_cutoff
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

   PUBLIC :: lrlosc_basis_init, lrlosc_basis_release, lrlosc_lattice_2c, lrlosc_store_build, &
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
!> \brief Build the compressed three-centre records of the store (see lrlosc_store):
!>          T_p(ia, P) = sum_mu,nu C*(mu,i,k) (P,0|op| phi*_k,mu phi_k',nu) C(nu,nocc+a,k'),  ia = (a-1) nocc + i,
!>          D_p(l, P)  = the same with C_lo(:,l) on both sides (diagonal in l),
!>        for the stored representatives (T) and all pairs (D). The auxiliary functions are processed in
!>        slabs of whole atoms that fit into max_memory per rank. Work groups (P atom, mu atom) collect all
!>        mu cells Rj with their k phase first,
!>          Z(mu, nu, P, k', k) = sum_Rj exp(-2 pi i k.Rj) sum_Rk exp(2 pi i k'.Rk) (P,0|op|mu,Rj nu,Rk),
!>        i.e. the unit rows of Bh(k,k'), so that the orbital transforms are done once per group as long
!>        products over nu. Only (nu, Rk) >= (mu, Rj) is integrated; with B(k,k') = Bh(k,k') + Bh(k',k)^H
!>        the second half enters as a conjugated term. Groups are spread over the ranks; inside a group the
!>        threads share the partner atoms, the (P, k', k) transforms and the records (no locks).
!>        The slab is reduced onto the owner of every record.
!> \param store ...
!> \param kp ...
!> \param ri ...
!> \param orb ...
!> \param op ...
!> \param op_range ...
!> \param para_env all ranks
!> \param c_mo (nao, nmo, nk) MO coefficients in the reference gauge
!> \param nlo ...
!> \param c_lo (nao, nlo, nk)
!> \param max_memory slab budget per rank [MB]
!> \param unit_nr ...
! **************************************************************************************************
   SUBROUTINE lrlosc_store_build(store, kp, ri, orb, op, op_range, para_env, c_mo, nlo, c_lo, max_memory, unit_nr)
      TYPE(lrlosc_store_type), INTENT(INOUT)             :: store
      TYPE(lrlosc_kp_type), INTENT(IN)                   :: kp
      TYPE(lrlosc_basis_type), INTENT(IN)                :: ri, orb
      TYPE(coulomb_operator_type), INTENT(IN)            :: op
      REAL(KIND=dp), INTENT(IN)                          :: op_range
      TYPE(mp_para_env_type), POINTER                    :: para_env
      COMPLEX(KIND=dp), DIMENSION(kp%nao, kp%nmo, kp%nk), &
         INTENT(IN)                                      :: c_mo
      INTEGER, INTENT(IN)                                :: nlo
      COMPLEX(KIND=dp), DIMENSION(kp%nao, nlo, kp%nk), &
         INTENT(IN)                                      :: c_lo
      REAL(KIND=dp), INTENT(IN)                          :: max_memory
      INTEGER, INTENT(IN)                                :: unit_nr

      CHARACTER(len=*), PARAMETER                        :: routineN = 'lrlosc_store_build'

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:)        :: phj, phk
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: ylo
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)  :: dslab, tslab
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :, :) :: cbuf, d1
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :, :, :) :: yo, yv, zc
      INTEGER :: gj, gk, handle, i, iat0, iat1, ic, icount, ig, ik, iP, ip0, ipair, iq, ir, it, iu, &
         jcell, jk, jmu, jp, kcell, kl, knu, kr, l, m0, mu, mu_n, mumax, nall, nao, natom, ncell, ngrp, &
         nk, nmyg, nocc, npair, nPs, nrep, nslab, nsg, nu0, nu_n, nvir, P0, P_n, Pa_s, Pb_s, pmax
      INTEGER(KIND=int_8)                                :: ntriple
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: grp_first, mygrp, order, slab_grp
      INTEGER, ALLOCATABLE, DIMENSION(:, :)              :: cells, uall
      REAL(KIND=dp)                                      :: bytes_per_p, rmax
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: cost, grp_cost, load, slab_cost
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: block, rcell
      REAL(KIND=dp), DIMENSION(3)                        :: rj, rk, rP

      CALL timeset(routineN, handle)
      natom = kp%natom
      nk = kp%nk
      nao = orb%nbf
      nocc = kp%nocc
      nvir = kp%nmo - nocc
      nrep = store%nrep
      npair = store%npair
      CPASSERT(nao == kp%nao)
      CPASSERT(store%naux == ri%nbf .AND. store%nlo == nlo)
      rmax = MAXVAL(ri%radius) + MAXVAL(orb%radius) + op_range + &
             2.0_dp*MAXVAL([(NORM2(kp%ratom(:, i)), i=1, natom)])
      CALL lattice_cells(kp%hmat, rmax, cells)
      ncell = SIZE(cells, 2)
      CALL init_md_ftable(2*(ri%maxl + 2*orb%maxl) + 8)
      mumax = MAXVAL(orb%nsgf)
      pmax = MAXVAL(ri%nsgf)

      ! all units (P atom, mu atom, mu cell), P in the home cell, ordered by (P atom, mu atom), with the
      ! number of integrals of their (nu, Rk) partners as cost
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
         IF (i == 1) ALLOCATE (uall(3, MAX(nall, 1)), cost(MAX(nall, 1)))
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
      DEALLOCATE (rcell)
      ! groups of units with the same (P atom, mu atom); cost = integrals + orbital transforms
      ALLOCATE (grp_first(nall + 1), grp_cost(MAX(nall, 1)))
      ngrp = 0
      DO iu = 1, nall
         IF (iu > 1) THEN
            IF (ALL(uall(1:2, iu) == uall(1:2, iu - 1))) THEN
               grp_cost(ngrp) = grp_cost(ngrp) + 100.0_dp*cost(iu)
               CYCLE
            END IF
         END IF
         ngrp = ngrp + 1
         grp_first(ngrp) = iu
         grp_cost(ngrp) = 100.0_dp*cost(iu) + 8.0_dp*REAL(orb%nsgf(uall(2, iu)), dp)*REAL(nao, dp)* &
                          REAL(kp%nmo + nlo, dp)*REAL(ri%nsgf(uall(1, iu)), dp)*REAL(nk, dp)**2
      END DO
      grp_first(ngrp + 1) = nall + 1

      bytes_per_p = 16.0_dp*(REAL(store%ntr, dp)*REAL(nrep, dp) + REAL(nlo, dp)*REAL(npair, dp))
      ntriple = 0
      nslab = 0
      store%dmem = z_zero
      store%max_imag = 0.0_dp
      ALLOCATE (zc(mumax, nao, pmax, nk, nk), yv(mumax, MAX(nvir, 1), pmax, nk, nk), yo(mumax, nocc, pmax, nk, nk), &
                d1(nlo, pmax, nk, nk), cbuf(mumax, nao, pmax, nk))
      ALLOCATE (slab_grp(MAX(ngrp, 1)), slab_cost(MAX(ngrp, 1)), order(MAX(ngrp, 1)), mygrp(MAX(ngrp, 1)), &
                load(0:para_env%num_pe - 1))
      iat0 = 1
      DO WHILE (iat0 <= natom)
         ! the largest run of whole atoms whose auxiliary columns fit into the budget
         iat1 = iat0
         DO WHILE (iat1 < natom)
            IF (REAL(ri%first(iat1 + 1) + ri%nsgf(iat1 + 1) - ri%first(iat0), dp)*bytes_per_p > &
                max_memory*1.0E6_dp) EXIT
            iat1 = iat1 + 1
         END DO
         nslab = nslab + 1
         Pa_s = ri%first(iat0)
         Pb_s = ri%first(iat1) + ri%nsgf(iat1) - 1
         nPs = Pb_s - Pa_s + 1
         ALLOCATE (tslab(store%ntr, nPs, MAX(nrep, 1)), dslab(nlo, nPs, npair))
         tslab = z_zero
         dslab = z_zero
         ! groups of the slab, longest-processing-time assignment (identical on every rank)
         nsg = 0
         DO ig = 1, ngrp
            IF (uall(1, grp_first(ig)) < iat0 .OR. uall(1, grp_first(ig)) > iat1) CYCLE
            nsg = nsg + 1
            slab_grp(nsg) = ig
            slab_cost(nsg) = grp_cost(ig)
         END DO
         IF (nsg > 0) CALL sort(slab_cost, nsg, order)
         load = 0.0_dp
         nmyg = 0
         DO i = nsg, 1, -1
            icount = MINLOC(load, 1) - 1
            load(icount) = load(icount) + slab_cost(i)
            IF (icount == para_env%mepos) THEN
               nmyg = nmyg + 1
               mygrp(nmyg) = slab_grp(order(i))
            END IF
         END DO

!$OMP PARALLEL DEFAULT(NONE) &
!$OMP SHARED(nmyg, mygrp, grp_first, uall, cells, kp, ri, orb, op, op_range, tslab, dslab, nk, nao, natom, &
!$OMP        ncell, c_mo, c_lo, nocc, nvir, nlo, store, nrep, npair, Pa_s, zc, yv, yo, d1, cbuf, mumax) &
!$OMP PRIVATE(ig, iu, ic, iP, jmu, jcell, jp, knu, kcell, ik, jk, iq, ir, ipair, it, kl, kr, l, mu, m0, mu_n, &
!$OMP         nu0, nu_n, P0, P_n, ip0, gj, gk, rP, rj, rk, phj, phk, block, ylo) &
!$OMP REDUCTION(+:ntriple)
         BLOCK
            ! a BLOCK-local context is default-initialized in every thread
            TYPE(coulomb_integral_context_type)          :: context
         CALL coulomb_integral_init(context, max_am_3c=MAX(ri%maxl, orb%maxl), derivative_order=0, &
                                    library=library_libint)
         ALLOCATE (phj(nk), phk(nk), ylo(mumax, nlo))
         DO ig = 1, nmyg
            iu = grp_first(mygrp(ig))
            iP = uall(1, iu)
            jmu = uall(2, iu)
            P0 = ri%first(iP)
            P_n = ri%nsgf(iP)
            ip0 = P0 - Pa_s + 1
            m0 = orb%first(jmu)
            mu_n = orb%nsgf(jmu)
            rP = kp%ratom(:, iP)
!$OMP DO
            DO it = 1, nk*nk
               zc(:, :, :, MODULO(it - 1, nk) + 1, (it - 1)/nk + 1) = z_zero
            END DO
!$OMP END DO
            DO ic = iu, grp_first(mygrp(ig) + 1) - 1
               jcell = uall(3, ic)
               rj = kp%ratom(:, jmu) + MATMUL(kp%hmat, REAL(cells(:, jcell), dp))
               gj = (jmu - 1)*ncell + jcell
!$OMP DO
               DO jk = 1, nk
                  cbuf(:, :, :, jk) = z_zero
               END DO
!$OMP END DO
               ! cbuf(mu, nu, P, k') = sum_Rk exp(2 pi i k'.Rk) (P,0|op|mu,Rj nu,Rk), half (nu, Rk) >= (mu, Rj);
               ! the threads own disjoint nu columns (partner atoms)
!$OMP DO SCHEDULE(DYNAMIC)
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
                        cbuf(1:mu_n, nu0:nu0 + nu_n - 1, 1:P_n, jk) = cbuf(1:mu_n, nu0:nu0 + nu_n - 1, 1:P_n, jk) + &
                                                                     phk(jk)*block
                     END DO
                     DEALLOCATE (block)
                  END DO
               END DO
!$OMP END DO
               ! left phase of the mu cell: Z(:, :, :, k', k) += exp(-2 pi i k.Rj) cbuf(:, :, :, k')
               DO ik = 1, nk
                  phj(ik) = EXP(CMPLX(0.0_dp, -twopi*DOT_PRODUCT(kp%xkp(:, ik), REAL(cells(:, jcell), dp)), KIND=dp))
               END DO
!$OMP DO
               DO it = 1, nk*nk
                  kr = MODULO(it - 1, nk) + 1
                  kl = (it - 1)/nk + 1
                  zc(1:mu_n, :, 1:P_n, kr, kl) = zc(1:mu_n, :, 1:P_n, kr, kl) + phj(kl)*cbuf(1:mu_n, :, 1:P_n, kr)
               END DO
!$OMP END DO
            END DO
            ! orbital transforms of the group, per (P, k', k):
            !   yv = Z C_vir(k'), yo = Z C_occ(k'), d1(l) = sum_mu C_lo*(mu,l,k) [Z C_lo(k')](mu,l)
!$OMP DO SCHEDULE(DYNAMIC)
            DO it = 1, P_n*nk*nk
               jp = MODULO(it - 1, P_n) + 1
               kr = MODULO((it - 1)/P_n, nk) + 1
               kl = (it - 1)/(P_n*nk) + 1
               IF (nvir > 0) CALL zgemm('N', 'N', mu_n, nvir, nao, z_one, zc(1, 1, jp, kr, kl), mumax, &
                                        c_mo(1, nocc + 1, kr), nao, z_zero, yv(1, 1, jp, kr, kl), mumax)
               CALL zgemm('N', 'N', mu_n, nocc, nao, z_one, zc(1, 1, jp, kr, kl), mumax, &
                          c_mo(1, 1, kr), nao, z_zero, yo(1, 1, jp, kr, kl), mumax)
               CALL zgemm('N', 'N', mu_n, nlo, nao, z_one, zc(1, 1, jp, kr, kl), mumax, &
                          c_lo(1, 1, kr), nao, z_zero, ylo, mumax)
               DO l = 1, nlo
                  d1(l, jp, kr, kl) = SUM(CONJG(c_lo(m0:m0 + mu_n - 1, l, kl))*ylo(1:mu_n, l))
               END DO
            END DO
!$OMP END DO
            ! records (k, k' = k+q):  T += C_occ,u(k)^H yv(k', k) + [ yo(k, k')^H C_vir,u(k') ]
!$OMP DO SCHEDULE(DYNAMIC)
            DO ir = 1, nrep
               ipair = store%rep_list(ir)
               ik = MODULO(ipair - 1, nk) + 1
               iq = (ipair - 1)/nk + 1
               jk = kp%kpq(ik, iq)
               IF (nvir > 0) THEN
                  CALL zgemm('C', 'N', nocc, nvir*P_n, mu_n, z_one, c_mo(m0, 1, ik), nao, yv(1, 1, 1, jk, ik), mumax, &
                             z_one, tslab(1, ip0, ir), nocc)
                  DO jp = 1, P_n
                     CALL zgemm('C', 'N', nocc, nvir, mu_n, z_one, yo(1, 1, jp, ik, jk), mumax, &
                                c_mo(m0, nocc + 1, jk), nao, z_one, tslab(1, ip0 + jp - 1, ir), nocc)
                  END DO
               END IF
            END DO
!$OMP END DO
!$OMP DO
            DO ipair = 1, npair
               ik = MODULO(ipair - 1, nk) + 1
               iq = (ipair - 1)/nk + 1
               jk = kp%kpq(ik, iq)
               DO jp = 1, P_n
                  dslab(:, ip0 + jp - 1, ipair) = dslab(:, ip0 + jp - 1, ipair) + d1(:, jp, jk, ik) + &
                                                  CONJG(d1(:, jp, ik, jk))
               END DO
            END DO
!$OMP END DO
         END DO
         DEALLOCATE (phj, phk, ylo)
         CALL coulomb_integral_cleanup(context)
         END BLOCK
!$OMP END PARALLEL

         ! reduce every record onto its owner
         DO ir = 1, nrep
            ipair = store%rep_list(ir)
            CALL para_env%sum(tslab(:, :, ir), store%owner(ipair))
            IF (store%owner(ipair) == para_env%mepos) CALL lrlosc_store_put_t(store, ipair, Pa_s, Pb_s, tslab(:, :, ir))
         END DO
         DO ipair = 1, npair
            CALL para_env%sum(dslab(:, :, ipair), store%owner(ipair))
            IF (store%owner(ipair) == para_env%mepos) &
               store%dmem(:, Pa_s:Pb_s, store%slot_d(ipair)) = dslab(:, :, ipair)
         END DO
         DEALLOCATE (tslab, dslab)
         iat0 = iat1 + 1
      END DO
      DEALLOCATE (zc, yv, yo, d1, cbuf)

      CALL para_env%sum(ntriple)
      CALL para_env%max(store%max_imag)
      IF (unit_nr > 0) THEN
         WRITE (unit_nr, '(T3,A,T56,I25)') "LRLOSC| three-centre atom/cell triples", ntriple
         WRITE (unit_nr, '(T3,A,T60,I7,I7)') "LRLOSC| three-centre auxiliary slabs, work groups", nslab, ngrp
         IF (ANY(store%is_real)) WRITE (unit_nr, '(T3,A,T56,ES25.6)') &
            "LRLOSC| max |Im T| / max |T| of real records", store%max_imag
      END IF
      IF (store%max_imag > 1.0E-6_dp) &
         CPWARN("lrLOSC2: real 3c records carry a sizeable imaginary part (time-reversal gauge?)")
      DEALLOCATE (uall, cost, grp_first, grp_cost, slab_grp, slab_cost, order, mygrp, load, cells)
      CALL timestop(handle)
   END SUBROUTINE lrlosc_store_build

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
