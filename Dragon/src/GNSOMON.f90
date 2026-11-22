!
!-----------------------------------------------------------------------
!
!Purpose:
! Compute the patch-local components of fixed boundary monodirectional
! sources for the angular discontinuous Galerkin (GN) method.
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
! IPTRK   pointer to the tracking LCM object.
! IPGEOM  pointer to the geometry LCM object.
! NREG    number of regions.
! LX      number of meshes along X axis.
! LY      number of meshes along Y axis.
! LZ      number of meshes along Z axis.
! NG      number of energy groups.
! NDIM    geometry dimension.
! NSOUR   number of sources defined.
! ISOUR   intensity of the sources.
! ISISOUR array with 0/1 values to indicate if energy group contain
!         sources.
! XMIN    lower boundaries of the source along X axis.
! XMAX    upper boundaries of the source along X axis.
! YMIN    lower boundaries of the source along Y axis.
! YMAX    upper boundaries of the source along Y axis.
! ZMIN    lower boundaries of the source along Z axis.
! ZMAX    upper boundaries of the source along Z axis.
! XXX     regions boundaries along X axis.
! YYY     regions boundaries along Y axis.
! ZZZ     regions boundaries along Z axis.
! MESHL   number of mesh boundaries along X-, Y- and Z-axis.
! MAXL    number of values needed to fully describe each boundary
!         source (number of face cells times NQ).
! DIR     direction cosines (mu, eta, xi) of the source particles.
! MONOP   value describing the boundary source location (-1 X-, 1 X+,
!         -2 Y-, 2 Y+, -3 Z-, 3 Z+).
! NBST    total number of sources.
!
!Parameters: output
! NORM    normalization factor.
! BS      patch-local components of the sources (NQ components per
!         face cell).
! BSINFO  face index and patch index corresponding to each source.
! NBS     number of sources in each energy group.
!
!-----------------------------------------------------------------------
!
SUBROUTINE GNSOMON(IPTRK,IPGEOM,NREG,LX,LY,LZ,NG,NDIM,NSOUR,ISOUR,ISISOUR,XMIN,XMAX,YMIN,YMAX,ZMIN,ZMAX,XXX,YYY, &
& ZZZ,MESHL,BSINFO,BS,MAXL,NORM,DIR,MONOP,NBST,NBS)
  USE GANLIB
  USE GNBAS_MOD, ONLY : GNNQ, GNLOCB, GNFIND, GNFNDS, GNSYMR
  IMPLICIT NONE
  !----
  !  SUBROUTINE ARGUMENTS
  !----
  TYPE(C_PTR), INTENT(IN) :: IPTRK,IPGEOM
  INTEGER, INTENT(IN) :: NREG,LX,LY,LZ,NG,NDIM,NSOUR,ISISOUR(NG),MESHL(3),MAXL,MONOP,NBST
  REAL, INTENT(IN) :: ISOUR(NG),XMIN(NSOUR),XMAX(NSOUR),YMIN(NSOUR),YMAX(NSOUR),ZMIN(NSOUR),ZMAX(NSOUR), &
  & XXX(MESHL(1)),YYY(MESHL(2)),ZZZ(MESHL(3)),DIR(3)
  INTEGER, INTENT(OUT) :: BSINFO(2,NG,NBST),NBS(NG)
  REAL, INTENT(OUT) :: BS(MAXL,NG,NBST),NORM
  !----
  !  LOCAL VARIABLES
  !----
  INTEGER, PARAMETER :: NSTATE=40
  INTEGER :: ISTATE(NSTATE),NQ,NPATCH,NSCT,MAXL0,IAXIS,MONOP2,K,IG,IND,IX,IY,IZ,IPOS,NS,ISREQ,ITILE
  REAL :: S,FACT
  DOUBLE PRECISION :: OMEGA(3),ALPHA,DNORM
  DOUBLE PRECISION, PARAMETER :: TOL=1.0D-10
  INTEGER, ALLOCATABLE, DIMENSION(:) :: ILQ,IMQ
  INTEGER, ALLOCATABLE, DIMENSION(:,:) :: ISGN
  REAL, ALLOCATABLE, DIMENSION(:) :: X,Y,Z
  DOUBLE PRECISION, ALLOCATABLE, DIMENSION(:) :: BASQ
  DOUBLE PRECISION, ALLOCATABLE, DIMENSION(:,:) :: PMU,PPHI,RNRM
  DOUBLE PRECISION, ALLOCATABLE, DIMENSION(:,:,:) :: PVTX,GSYM
  DOUBLE PRECISION, ALLOCATABLE, DIMENSION(:,:,:) :: MLL
  !----
  !  RECOVER THE GN TRACKING INFORMATION
  !----
  CALL LCMGET(IPTRK,'STATE-VECTOR',ISTATE)
  IF(ISTATE(1).NE.NREG) CALL XABORT('GNSOMON: INVALID NUMBER OF REGIONS.')
  NSCT=ISTATE(7)
  NQ=GNNQ(NDIM,ISTATE(37))
  NPATCH=ISTATE(39)
  ITILE=ISTATE(17)
  IF((ITILE.NE.1).AND.(ITILE.NE.2)) CALL XABORT('GNSOMON: BOUNDARY SOURCES ARE NOT AVAILABLE WITH THE HEXAGONAL TILINGS.')
  IF(MOD(MAXL,NQ).NE.0) CALL XABORT('GNSOMON: INVALID MAXL VALUE.')
  MAXL0=MAXL/NQ
  ALLOCATE(ILQ(NQ),IMQ(NQ),ISGN(3,NPATCH),PMU(2,NPATCH),PPHI(2,NPATCH),RNRM(NQ,NPATCH),MLL(NSCT,NQ,NPATCH),BASQ(NQ))
  CALL LCMGET(IPTRK,'ILQ',ILQ)
  CALL LCMGET(IPTRK,'IMQ',IMQ)
  CALL LCMGET(IPTRK,'ISGN',ISGN)
  CALL LCMGET(IPTRK,'PMU',PMU)
  CALL LCMGET(IPTRK,'PPHI',PPHI)
  CALL LCMGET(IPTRK,'RNRM',RNRM)
  CALL LCMGET(IPTRK,'MLL',MLL)
  IF(ITILE.EQ.2) THEN
    ALLOCATE(PVTX(3,3,NPATCH),GSYM(NQ,NQ,NPATCH))
    CALL LCMGET(IPTRK,'PVTX',PVTX)
    CALL LCMGET(IPTRK,'GSYM',GSYM)
  ENDIF
  !----
  !  CELL CENTER COORDINATES
  !----
  ALLOCATE(X(LX),Y(LY),Z(LZ))
  CALL GNSOCTR(IPGEOM,'SPLITX',MESHL(1),XXX,LX,X)
  IF(NDIM.GE.2) CALL GNSOCTR(IPGEOM,'SPLITY',MESHL(2),YYY,LY,Y)
  IF(NDIM.EQ.3) CALL GNSOCTR(IPGEOM,'SPLITZ',MESHL(3),ZZZ,LZ,Z)
  IAXIS=ABS(MONOP)
  MONOP2=2*IAXIS
  IF(MONOP.LT.0) MONOP2=MONOP2-1
  IF((IAXIS.LT.1).OR.(IAXIS.GT.NDIM)) CALL XABORT('GNSOMON: INVALID BOUNDARY SOURCE LOCATION.')
  !----
  !  PATCH CONTAINING THE SOURCE DIRECTION AND LOCAL COMPONENTS OF THE
  !  DELTA SOURCE. THE COEFFICIENTS OF I*DELTA(OMEGA-OMEGA0) ON THE
  !  ORTHONORMAL LOCAL BASIS ARE I*PSI_Q(OMEGA0). THE FACTOR ALPHA SETS
  !  THE PATCH-INTEGRATED FLUX TO I (TO 2*I IN 2D WHERE, AS IN THE SN
  !  METHOD, THE INTENSITY IS COUNTED ON EACH HALF OF THE UNIT SPHERE).
  !----
  OMEGA(:)=DBLE(DIR(:))
  DNORM=SQRT(SUM(OMEGA(:)**2))
  IF(DNORM.LT.1.0D-10) CALL XABORT('GNSOMON: INVALID SOURCE DIRECTION.')
  OMEGA(:)=OMEGA(:)/DNORM
  ! IN 1D ONLY THE POLAR COSINE IS USED; IN 2D THE PATCHES COVER XI>=0
  IF(NDIM.EQ.1) OMEGA(2:3)=0.0D0
  IF(NDIM.EQ.2) OMEGA(3)=ABS(OMEGA(3))
  IF(ITILE.EQ.2) THEN
    K=GNFNDS(NPATCH,PVTX,OMEGA,TOL)
  ELSE
    K=GNFIND(NDIM,NPATCH,PMU,PPHI,OMEGA,TOL)
  ENDIF
  ISREQ=1
  IF(MONOP.GT.0) ISREQ=-1
  IF(ISGN(IAXIS,K).NE.ISREQ) THEN
    IF(MONOP.LT.0) THEN
      CALL XABORT('GNSOMON: BOUNDARY SOURCE ORIENTED TOWARD THE OUTSIDE OF THE DOMAIN (NEGATIVE FACE).')
    ELSE
      CALL XABORT('GNSOMON: BOUNDARY SOURCE ORIENTED TOWARD THE OUTSIDE OF THE DOMAIN (POSITIVE FACE).')
    ENDIF
  ENDIF
  FACT=1.0
  IF(NDIM.EQ.2) FACT=2.0
  IF(ITILE.EQ.2) THEN
    ! THE FIRST LOCAL FUNCTION OF A TRIANGLE IS NOT CONSTANT: ALL THE
    ! COMPONENTS CONTRIBUTE TO THE PATCH-INTEGRATED FLUX
    CALL GNSYMR(NQ,PVTX(:,:,K),OMEGA,BASQ)
    BASQ(:)=MATMUL(GSYM(:,:,K),BASQ(:))
    ALPHA=DBLE(FACT)/SUM(MLL(1,:,K)*BASQ(:))
  ELSE
    CALL GNLOCB(NDIM,NQ,ILQ,IMQ,ISGN(1,K),PMU(:,K),PPHI(:,K),OMEGA,BASQ)
    BASQ(:)=BASQ(:)*RNRM(:,K)
    ALPHA=DBLE(FACT)/(MLL(1,1,K)*BASQ(1))
  ENDIF
  BASQ(:)=BASQ(:)*ALPHA
  !----
  !  NORMALIZATION FACTOR (SAME DEFINITION AS IN THE SN METHOD)
  !----
  S=0.0
  DO NS=1,NSOUR
    IF(NDIM.EQ.1) THEN
      S=S+1.0
    ELSE IF(NDIM.EQ.2) THEN
      IF(IAXIS.EQ.1) S=S+(YMAX(NS)-YMIN(NS))
      IF(IAXIS.EQ.2) S=S+(XMAX(NS)-XMIN(NS))
    ELSE
      IF(IAXIS.EQ.1) S=S+(YMAX(NS)-YMIN(NS))*(ZMAX(NS)-ZMIN(NS))
      IF(IAXIS.EQ.2) S=S+(XMAX(NS)-XMIN(NS))*(ZMAX(NS)-ZMIN(NS))
      IF(IAXIS.EQ.3) S=S+(XMAX(NS)-XMIN(NS))*(YMAX(NS)-YMIN(NS))
    ENDIF
  ENDDO
  IF(NDIM.EQ.1) S=1.0
  NORM=SUM(ISOUR)*S
  !----
  !  SAVE THE SOURCE INFORMATION
  !----
  BS(:,:,:)=0.0
  BSINFO(:,:,:)=0
  DO IG=1,NG
    IND=0
    IF(ISISOUR(IG).EQ.1) THEN
      IND=1
      BSINFO(1,IG,IND)=MONOP2
      BSINFO(2,IG,IND)=K
      IF(NDIM.EQ.1) THEN
        BS(1:NQ,IG,IND)=ISOUR(IG)*REAL(BASQ(:))
      ELSE IF(NDIM.EQ.2) THEN
        IF(IAXIS.EQ.1) THEN
          DO IY=1,LY
            IF(GNSOIN(Y(IY),YMIN,YMAX,NSOUR)) BS((IY-1)*NQ+1:IY*NQ,IG,IND)=ISOUR(IG)*REAL(BASQ(:))
          ENDDO
        ELSE
          DO IX=1,LX
            IF(GNSOIN(X(IX),XMIN,XMAX,NSOUR)) BS((IX-1)*NQ+1:IX*NQ,IG,IND)=ISOUR(IG)*REAL(BASQ(:))
          ENDDO
        ENDIF
      ELSE
        IF(IAXIS.EQ.1) THEN
          DO IY=1,LY
            DO IZ=1,LZ
              IPOS=(IY-1)*LZ+IZ
              IF(GNSOIN(Y(IY),YMIN,YMAX,NSOUR).AND.GNSOIN(Z(IZ),ZMIN,ZMAX,NSOUR)) THEN
                BS((IPOS-1)*NQ+1:IPOS*NQ,IG,IND)=ISOUR(IG)*REAL(BASQ(:))
              ENDIF
            ENDDO
          ENDDO
        ELSE IF(IAXIS.EQ.2) THEN
          DO IX=1,LX
            DO IZ=1,LZ
              IPOS=(IX-1)*LZ+IZ
              IF(GNSOIN(X(IX),XMIN,XMAX,NSOUR).AND.GNSOIN(Z(IZ),ZMIN,ZMAX,NSOUR)) THEN
                BS((IPOS-1)*NQ+1:IPOS*NQ,IG,IND)=ISOUR(IG)*REAL(BASQ(:))
              ENDIF
            ENDDO
          ENDDO
        ELSE
          DO IX=1,LX
            DO IY=1,LY
              IPOS=(IX-1)*LY+IY
              IF(GNSOIN(X(IX),XMIN,XMAX,NSOUR).AND.GNSOIN(Y(IY),YMIN,YMAX,NSOUR)) THEN
                BS((IPOS-1)*NQ+1:IPOS*NQ,IG,IND)=ISOUR(IG)*REAL(BASQ(:))
              ENDIF
            ENDDO
          ENDDO
        ENDIF
      ENDIF
    ENDIF
    NBS(IG)=IND
  ENDDO
  IF(MAXL0.LT.1) CALL XABORT('GNSOMON: INVALID MAXL VALUE(2).')
  IF(ITILE.EQ.2) DEALLOCATE(GSYM,PVTX)
  DEALLOCATE(Z,Y,X,BASQ,MLL,RNRM,PPHI,PMU,ISGN,IMQ,ILQ)
  RETURN

CONTAINS

  LOGICAL FUNCTION GNSOIN(C,CMIN,CMAX,NS)
    !-----------------------------------------------------------------------
    ! Purpose:
    !   Return .TRUE. if the coordinate C lies inside one of the NS
    !   source intervals [CMIN,CMAX].
    !-----------------------------------------------------------------------
    INTEGER, INTENT(IN) :: NS
    REAL, INTENT(IN) :: C,CMIN(NS),CMAX(NS)
    INTEGER :: I
    GNSOIN=.FALSE.
    DO I=1,NS
      IF((CMIN(I).LE.C).AND.(CMAX(I).GE.C)) THEN
        GNSOIN=.TRUE.
        RETURN
      ENDIF
    ENDDO
  END FUNCTION GNSOIN

  SUBROUTINE GNSOCTR(IPGEOM,HSPLIT,NMESH,XMESH,LXX,XC)
    !-----------------------------------------------------------------------
    ! Purpose:
    !   Compute the cell center coordinates along one axis, taking the
    !   mesh splitting into account (same definition as in PSOMON).
    !-----------------------------------------------------------------------
    TYPE(C_PTR), INTENT(IN) :: IPGEOM
    CHARACTER(LEN=*), INTENT(IN) :: HSPLIT
    INTEGER, INTENT(IN) :: NMESH,LXX
    REAL, INTENT(IN) :: XMESH(NMESH)
    REAL, INTENT(OUT) :: XC(LXX)
    INTEGER :: ILEN,ITYLCM,I,J,IC
    REAL :: STEP
    INTEGER, ALLOCATABLE, DIMENSION(:) :: ISPLT
    CALL LCMLEN(IPGEOM,HSPLIT,ILEN,ITYLCM)
    ALLOCATE(ISPLT(NMESH-1))
    IF(ILEN.EQ.NMESH-1) THEN
      CALL LCMGET(IPGEOM,HSPLIT,ISPLT)
    ELSE
      ISPLT(:)=1
    ENDIF
    IC=0
    DO I=1,NMESH-1
      STEP=(XMESH(I+1)-XMESH(I))/REAL(ISPLT(I))
      DO J=1,ISPLT(I)
        IC=IC+1
        IF(IC.GT.LXX) CALL XABORT('GNSOMON: INCONSISTENT MESH SPLITTING.')
        XC(IC)=XMESH(I)+(REAL(J)-0.5)*STEP
      ENDDO
    ENDDO
    IF(IC.NE.LXX) CALL XABORT('GNSOMON: INCONSISTENT NUMBER OF MESHES.')
    DEALLOCATE(ISPLT)
  END SUBROUTINE GNSOCTR

END SUBROUTINE GNSOMON
