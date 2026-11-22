!
!-----------------------------------------------------------------------
!
!Purpose:
! Compute and store the inverses of the cell matrices of the angular
! discontinuous Galerkin (GN) method for one energy group.
!
!Copyright:
! Copyright (C) 2026 Ecole Polytechnique de Montreal
! This library is free software; you can redistribute it and/or
! modify it under the terms of the GNU Lesser General Public
! License as published by the Free Software Foundation; either
! version 2.1 of the License, or (at your option) any later version
!
!Author(s): C. Bienvenue
!
!Parameters: input
! KPSYS   pointer to the assembly LCM object of the group.
! IPTRK   pointer to the tracking LCM object.
! IMPX    print flag (equal to zero for no print).
! NREG    number of regions.
! NBMIX   number of mixtures.
! MAT     mixture index of each region.
! VOL     volume of each region.
!
!Parameters: input/output
! BUDGET  memory (bytes) still available for the inverses. The inverses
!         are not stored and the cell systems are solved by Gaussian
!         elimination if their size exceeds BUDGET.
!
!Records stored in KPSYS:
! 'GN-INVPAR' order of the cell systems, number of configurations and
!             number of patches.
! 'GN-CONF'   configuration index of each region (zero for a void
!             region).
! 'GN-INVTX'  total cross sections used to compute the inverses (used
!             to detect obsolete inverses).
! 'GN-INV'    inverses of the cell matrices (double precision, indices
!             NSYS, NSYS, configuration, patch).
!
!-----------------------------------------------------------------------
!
SUBROUTINE GNASM(KPSYS,IPTRK,IMPX,NREG,NBMIX,MAT,VOL,BUDGET)
  USE GANLIB
  USE GNBAS_MOD, ONLY : GNNQ
  USE GNBTE_MOD, ONLY : GNBTEA
  IMPLICIT NONE
  !----
  !  SUBROUTINE ARGUMENTS
  !----
  TYPE(C_PTR), INTENT(IN) :: KPSYS,IPTRK
  INTEGER, INTENT(IN) :: IMPX,NREG,NBMIX,MAT(NREG)
  REAL, INTENT(IN) :: VOL(NREG)
  DOUBLE PRECISION, INTENT(INOUT) :: BUDGET
  !----
  !  LOCAL VARIABLES
  !----
  INTEGER, PARAMETER :: IUNOUT=6,NSTATE=40,MAXTAB=16777216
  INTEGER :: IPAR(NSTATE),ITYPE,IELEM,NDIM,LX,LY,LZ,LQ,NPATCH,NQ,NM,NSYS,ISPLH,NHEX,NKX,NKY,NKZ,NCONF, &
  & ILONG,ITYLCM,IR,IX,IY,IZ,ILOZ,IBM,IC,KP,IER,IPARC(3)
  INTEGER(KIND=8) :: NTAB,KEY
  LOGICAL :: LHEX
  REAL :: SIDE,DET
  DOUBLE PRECISION :: BYTES,AREA(3)
  INTEGER, ALLOCATABLE, DIMENSION(:) :: KX,KY,KZ,ITAB,ICONF,IREP
  INTEGER, ALLOCATABLE, DIMENSION(:,:) :: ISGN
  INTEGER, ALLOCATABLE, DIMENSION(:,:,:) :: ISGH
  REAL, ALLOCATABLE, DIMENSION(:) :: DELX,DELY,DELZ,WX,CST,SGAR
  DOUBLE PRECISION, ALLOCATABLE, DIMENSION(:,:) :: A
  DOUBLE PRECISION, ALLOCATABLE, DIMENSION(:,:,:) :: DM
  DOUBLE PRECISION, ALLOCATABLE, DIMENSION(:,:,:,:) :: DMAT,NXH,NYH,AINV
  !----
  !  RECOVER THE GN TRACKING PARAMETERS
  !----
  CALL LCMGET(IPTRK,'STATE-VECTOR',IPAR)
  ITYPE=IPAR(6)
  IELEM=IPAR(8)
  NDIM=IPAR(9)
  LX=IPAR(12)
  LY=IPAR(13)
  LZ=IPAR(14)
  ISPLH=IPAR(26)
  LQ=IPAR(37)
  NPATCH=IPAR(39)
  IF(NREG.NE.LX*LY*LZ) CALL XABORT('GNASM: INCONSISTENT NUMBER OF REGIONS.')
  LHEX=(ITYPE.EQ.8).OR.(ITYPE.EQ.9)
  NQ=GNNQ(NDIM,LQ)
  NM=IELEM**NDIM
  NSYS=NM*NQ
  CALL LCMLEN(KPSYS,'DRAGON-TXSC',ILONG,ITYLCM)
  IF(ILONG.NE.NBMIX+1) CALL XABORT('GNASM: INVALID TXSC LENGTH.')
  ALLOCATE(SGAR(0:NBMIX))
  CALL LCMGET(KPSYS,'DRAGON-TXSC',SGAR)
  ALLOCATE(DELX(LX),DELY(LY),DELZ(LZ),KX(LX),KY(LY),KZ(LZ))
  DELX(:)=1.0
  DELY(:)=1.0
  DELZ(:)=1.0
  IF(.NOT.LHEX) THEN
    CALL LCMGET(IPTRK,'DELX',DELX)
    IF(NDIM.GE.2) CALL LCMGET(IPTRK,'DELY',DELY)
  ENDIF
  IF(NDIM.EQ.3) CALL LCMGET(IPTRK,'DELZ',DELZ)
  !----
  !  CONFIGURATION OF EACH REGION: MIXTURE AND DISTINCT WIDTHS (CARTESIAN)
  !  OR MIXTURE, LOZENGE AND DISTINCT HEIGHT (HEXAGONAL)
  !----
  CALL GNADIS(LX,DELX,NKX,KX)
  CALL GNADIS(LY,DELY,NKY,KY)
  CALL GNADIS(LZ,DELZ,NKZ,KZ)
  IF(LHEX) THEN
    NHEX=LX/(3*ISPLH**2)
    NTAB=INT(NBMIX+1,8)*3_8*INT(NKZ,8)
  ELSE
    NHEX=0
    NTAB=INT(NBMIX+1,8)*INT(NKX,8)*INT(NKY,8)*INT(NKZ,8)
  ENDIF
  IF(NTAB.GT.MAXTAB) THEN
    IF(IMPX.GT.0) WRITE(IUNOUT,'(/" GNASM: TOO MANY CELL CONFIGURATIONS. THE CELL MATRICES ARE NOT INVERTED.")')
    CALL GNADEL(KPSYS)
    DEALLOCATE(KZ,KY,KX,DELZ,DELY,DELX,SGAR)
    RETURN
  ENDIF
  ALLOCATE(ITAB(NTAB),ICONF(NREG),IREP(NREG))
  ITAB(:)=0
  ICONF(:)=0
  NCONF=0
  DO IR=1,NREG
    IBM=MAT(IR)
    IF(IBM.EQ.0) CYCLE
    IF(LHEX) THEN
      ILOZ=MOD((IR-1)/ISPLH**2,3)+1
      IZ=(IR-1)/(3*ISPLH**2*NHEX)+1
      KEY=INT(IBM,8)+INT(NBMIX+1,8)*(INT(ILOZ-1,8)+3_8*INT(KZ(IZ)-1,8))+1_8
    ELSE
      IX=MOD(IR-1,LX)+1
      IY=MOD((IR-1)/LX,LY)+1
      IZ=(IR-1)/(LX*LY)+1
      KEY=INT(IBM,8)+INT(NBMIX+1,8)*(INT(KX(IX)-1,8)+INT(NKX,8)*(INT(KY(IY)-1,8)+INT(NKY,8)*INT(KZ(IZ)-1,8)))+1_8
    ENDIF
    IF(ITAB(KEY).EQ.0) THEN
      NCONF=NCONF+1
      ITAB(KEY)=NCONF
      IREP(NCONF)=IR
    ENDIF
    ICONF(IR)=ITAB(KEY)
  ENDDO
  DEALLOCATE(ITAB)
  !----
  !  MEMORY CHECK
  !----
  BYTES=8.0D0*DBLE(NSYS)**2*DBLE(MAX(NCONF,1))*DBLE(NPATCH)
  IF((NCONF.EQ.0).OR.(BYTES.GT.BUDGET)) THEN
    IF(IMPX.GT.0) WRITE(IUNOUT,100) BYTES/1048576.0D0,BUDGET/1048576.0D0
    CALL GNADEL(KPSYS)
    DEALLOCATE(IREP,ICONF,KZ,KY,KX,DELZ,DELY,DELX,SGAR)
    RETURN
  ENDIF
  BUDGET=BUDGET-BYTES
  !----
  !  RECOVER THE STREAMING MATRICES
  !----
  ALLOCATE(ISGN(3,NPATCH),WX(IELEM+1),CST(IELEM),DMAT(NQ,NQ,NPATCH,3))
  CALL LCMGET(IPTRK,'ISGN',ISGN)
  CALL LCMGET(IPTRK,'WX',WX)
  CALL LCMGET(IPTRK,'CST',CST)
  DMAT(:,:,:,:)=0.0D0
  IF(.NOT.LHEX) THEN
    CALL LCMGET(IPTRK,'NX',DMAT(:,:,:,1))
    IF(NDIM.GE.2) CALL LCMGET(IPTRK,'NY',DMAT(:,:,:,2))
  ENDIF
  IF(NDIM.EQ.3) CALL LCMGET(IPTRK,'NZ',DMAT(:,:,:,3))
  DET=0.0
  IF(LHEX) THEN
    ALLOCATE(NXH(NQ,NQ,3,NPATCH),NYH(NQ,NQ,3,NPATCH),ISGH(2,3,NPATCH))
    CALL LCMGET(IPTRK,'SIDE',SIDE)
    CALL LCMGET(IPTRK,'NXH',NXH)
    CALL LCMGET(IPTRK,'NYH',NYH)
    CALL LCMGET(IPTRK,'ISGH',ISGH)
    ! SAME DEFINITION AS IN GNFHD
    DET=SQRT(3.0)*(SIDE**2)/2.0
  ENDIF
  !----
  !  ASSEMBLY AND INVERSION OF THE CELL MATRICES, WITH THE SAME OPERANDS
  !  AS IN THE SWEEPS (GNSWC, GNSWH)
  !----
  ALLOCATE(AINV(NSYS,NSYS,NCONF,NPATCH))
  !$OMP PARALLEL DO SCHEDULE(DYNAMIC) COLLAPSE(2) DEFAULT(SHARED) &
  !$OMP PRIVATE(KP,IC,IR,IBM,IX,IY,IZ,ILOZ,AREA,A,DM,IER)
  DO KP=1,NPATCH
    DO IC=1,NCONF
      ALLOCATE(A(NSYS,NSYS),DM(NQ,NQ,3))
      IR=IREP(IC)
      IBM=MAT(IR)
      IF(LHEX) THEN
        ILOZ=MOD((IR-1)/ISPLH**2,3)+1
        IZ=(IR-1)/(3*ISPLH**2*NHEX)+1
        IF(NDIM.EQ.3) THEN
          AREA(:)=(/ DBLE(DELZ(IZ)), DBLE(DELZ(IZ)), DBLE(DET) /)
        ELSE
          AREA(:)=(/ 1.0D0, 1.0D0, 0.0D0 /)
        ENDIF
        DM(:,:,1)=NXH(:,:,ILOZ,KP)
        DM(:,:,2)=NYH(:,:,ILOZ,KP)
        DM(:,:,3)=DMAT(:,:,KP,3)
        CALL GNBTEA(NDIM,IELEM,NQ,NM,NSYS,DBLE(SGAR(IBM)),DBLE(VOL(IR)),AREA, &
        & (/ ISGH(1,ILOZ,KP), ISGH(2,ILOZ,KP), ISGN(3,KP) /),CST,WX,DM,A)
      ELSE
        IX=MOD(IR-1,LX)+1
        IY=MOD((IR-1)/LX,LY)+1
        IZ=(IR-1)/(LX*LY)+1
        AREA(1)=DBLE(DELY(IY))*DBLE(DELZ(IZ))
        AREA(2)=DBLE(DELX(IX))*DBLE(DELZ(IZ))
        AREA(3)=DBLE(DELX(IX))*DBLE(DELY(IY))
        DM(:,:,1:3)=DMAT(:,:,KP,1:3)
        CALL GNBTEA(NDIM,IELEM,NQ,NM,NSYS,DBLE(SGAR(IBM)),DBLE(VOL(IR)),AREA,ISGN(:,KP),CST,WX,DM,A)
      ENDIF
      CALL ALINVD(NSYS,A,NSYS,IER)
      IF(IER.NE.0) CALL XABORT('GNASM: SINGULAR CELL MATRIX.')
      AINV(:,:,IC,KP)=A(:,:)
      DEALLOCATE(DM,A)
    ENDDO
  ENDDO
  !$OMP END PARALLEL DO
  !----
  !  SAVE THE INVERSES IN THE ASSEMBLY OBJECT
  !----
  IPARC(:)=(/ NSYS, NCONF, NPATCH /)
  CALL LCMPUT(KPSYS,'GN-INVPAR',3,1,IPARC)
  CALL LCMPUT(KPSYS,'GN-CONF',NREG,1,ICONF)
  CALL LCMPUT(KPSYS,'GN-INVTX',NBMIX+1,2,SGAR)
  CALL LCMPUT(KPSYS,'GN-INV',NSYS*NSYS*NCONF*NPATCH,4,AINV)
  IF(IMPX.GT.1) WRITE(IUNOUT,110) NCONF,NPATCH,NSYS,BYTES/1048576.0D0
  IF(LHEX) DEALLOCATE(ISGH,NYH,NXH)
  DEALLOCATE(AINV,DMAT,CST,WX,ISGN,IREP,ICONF,KZ,KY,KX,DELZ,DELY,DELX,SGAR)
  RETURN
  !
100 FORMAT(/" GNASM: THE INVERSES OF THE CELL MATRICES (",F10.2," MB) EXCEED THE AVAILABLE MEMORY (",F10.2, &
  & " MB). THE CELL SYSTEMS ARE SOLVED BY GAUSSIAN ELIMINATION.")
110 FORMAT(/" GNASM: INVERSES OF THE CELL MATRICES FOR",I8," CONFIGURATIONS AND",I6," PATCHES (ORDER",I5, &
  & ",",F10.2," MB).")

CONTAINS

  SUBROUTINE GNADIS(N,DEL,NK,KIND)
    !-----------------------------------------------------------------------
    !
    ! Purpose:
    !   Index of each mesh width in the list of the distinct widths.
    !
    ! Parameters: input
    !   N       number of meshes.
    !   DEL     mesh widths.
    !
    ! Parameters: output
    !   NK      number of distinct widths.
    !   KIND    index of each width in the list of distinct widths.
    !
    !-----------------------------------------------------------------------
    INTEGER, INTENT(IN) :: N
    REAL, INTENT(IN) :: DEL(N)
    INTEGER, INTENT(OUT) :: NK,KIND(N)
    INTEGER :: I,L
    INTEGER, ALLOCATABLE, DIMENSION(:) :: IFIRST
    ALLOCATE(IFIRST(N))
    NK=0
    DO I=1,N
      KIND(I)=0
      DO L=1,NK
        IF(DEL(IFIRST(L)).EQ.DEL(I)) THEN
          KIND(I)=L
          EXIT
        ENDIF
      ENDDO
      IF(KIND(I).EQ.0) THEN
        NK=NK+1
        IFIRST(NK)=I
        KIND(I)=NK
      ENDIF
    ENDDO
    DEALLOCATE(IFIRST)
  END SUBROUTINE GNADIS

  SUBROUTINE GNADEL(KPSYS)
    !-----------------------------------------------------------------------
    !
    ! Purpose:
    !   Remove the inverses of a previous assembly from the assembly
    !   object.
    !
    ! Parameters: input
    !   KPSYS   pointer to the assembly LCM object of the group.
    !
    !-----------------------------------------------------------------------
    TYPE(C_PTR), INTENT(IN) :: KPSYS
    INTEGER :: ILONG,ITYLCM
    CALL LCMLEN(KPSYS,'GN-INVPAR',ILONG,ITYLCM)
    IF(ILONG.EQ.0) RETURN
    CALL LCMDEL(KPSYS,'GN-INVPAR')
    CALL LCMDEL(KPSYS,'GN-CONF')
    CALL LCMDEL(KPSYS,'GN-INVTX')
    CALL LCMDEL(KPSYS,'GN-INV')
  END SUBROUTINE GNADEL

END SUBROUTINE GNASM
