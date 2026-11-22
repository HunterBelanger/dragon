!-----------------------------------------------------------------------
!
! Purpose:
!   Solve the Boltzmann transport equation in a Cartesian cell (1D, 2D
!   or 3D) for an angular patch of the angular discontinuous Galerkin
!   (GN) method, with a high-order diamond differencing (HODD) or
!   discontinuous Galerkin (DG) spatial scheme of arbitrary order.
!
! Copyright:
!  Copyright (C) 2026 Ecole Polytechnique de Montreal
!  This library is free software; you can redistribute it and/or
!  modify it under the terms of the GNU Lesser General Public
!  License as published by the Free Software Foundation; either
!  version 2.1 of the License, or (at your option) any later version
!
! Author(s): C. Bienvenue
!
!-----------------------------------------------------------------------
!
MODULE GNBTE_MOD

  IMPLICIT NONE
  PRIVATE
  PUBLIC :: GNBTE, GNBTEA, GNINVP

  ! POINTER TO THE INVERSES OF THE CELL MATRICES OF A GROUP, STORED IN THE
  ! ASSEMBLY OBJECT (INDICES: NSYS, NSYS, CONFIGURATION, PATCH)
  TYPE GNINVP
    DOUBLE PRECISION, POINTER, DIMENSION(:,:,:,:) :: A => NULL()
  END TYPE GNINVP

CONTAINS

  SUBROUTINE GNBTE(NDIM,IELEM,NQ,NM,NMX,NSYS,SIGMA,V,AREA,ISG,CST,WX,DMAT,QN,LFIXUP,LINV,AINV,XN,PHI,Q2,XOUT)
    !-----------------------------------------------------------------------
    !
    ! Purpose:
    !   Solve the cell linear system of the GN method.
    !
    ! Parameters: input
    !   NDIM    number of spatial dimensions.
    !   IELEM   (order+1) of the spatial approximation polynomial.
    !   NQ      number of local angular functions in the patch.
    !   NM      number of spatial moments in the cell (IELEM**NDIM).
    !   NMX     number of spatial moments on a cell face (IELEM**(NDIM-1)).
    !   NSYS    order of the cell linear system (NM*NQ).
    !   SIGMA   total macroscopic cross section.
    !   V       cell volume.
    !   AREA    face areas normal to each axis.
    !   ISG     sign of the direction cosines in the patch.
    !   CST     Legendre normalization constants.
    !   WX      spatial closure relation weighting factors.
    !   DMAT    streaming matrices of the patch.
    !   QN      patch-local angular moments of the source.
    !   LFIXUP  flag to enable the negative flux fixup (constant spatial
    !           expansion only): the components of a patch whose mean
    !           component is negative are set to zero.
    !   LINV    flag set to use the inverse of the cell matrix.
    !   AINV    inverse of the cell matrix (referenced if LINV only).
    !
    ! Parameters: input/output
    !   XN      incoming (input) and outgoing (output) face fluxes.
    !
    ! Parameters: output
    !   PHI     patch-local angular moments of the cell flux.
    !
    ! Parameters: scratch
    !   Q2      cell linear system.
    !   XOUT    outgoing face fluxes (work array).
    !
    !-----------------------------------------------------------------------
    INTEGER, INTENT(IN) :: NDIM,IELEM,NQ,NM,NMX,NSYS,ISG(3)
    DOUBLE PRECISION, INTENT(IN) :: SIGMA,V,AREA(3),DMAT(NQ,NQ,NDIM),QN(NQ,NM),AINV(:,:)
    REAL, INTENT(IN) :: CST(IELEM),WX(IELEM+1)
    LOGICAL, INTENT(IN) :: LFIXUP,LINV
    DOUBLE PRECISION, INTENT(INOUT) :: XN(NQ,NMX,3)
    DOUBLE PRECISION, INTENT(OUT) :: PHI(NQ,NM),Q2(NSYS,NSYS+1),XOUT(NQ,NMX)
    ! LOCAL VARIABLES
    INTEGER :: II,JJ,ID,JD,D,IER,I0,IFACE,IC(3)
    DOUBLE PRECISION :: FACT,S
    DOUBLE PRECISION, PARAMETER :: RLOG=1.0D-8
    !----
    ! RIGHT-HAND SIDE: VOLUMIC SOURCE AND INCOMING FACE FLUXES
    !----
    DO II=1,NM
      I0=(II-1)*NQ
      Q2(I0+1:I0+NQ,NSYS+1)=V*QN(:,II)
    ENDDO
    DO D=1,NDIM
      S=DBLE(ISG(D))
      DO II=1,NM
        CALL GNCOOR(IELEM,II,IC)
        I0=(II-1)*NQ
        ID=IC(D)
        FACT=DBLE(CST(ID))*AREA(D)*GNSPOW(S,ID)*(DBLE(WX(1))-GNSPOW(-1.0D0,ID-1))
        IF(ABS(FACT).GE.1.0D-12) THEN
          IFACE=GNFACE(IELEM,IC,D)
          DO JD=1,NQ
            Q2(I0+1:I0+NQ,NSYS+1)=Q2(I0+1:I0+NQ,NSYS+1)-FACT*XN(JD,IFACE,D)*DMAT(:,JD,D)
          ENDDO
        ENDIF
      ENDDO
    ENDDO
    !----
    ! SOLUTION OF THE CELL SYSTEM
    !----
    IF(LINV) THEN
      Q2(:NSYS,1)=0.0D0
      DO JJ=1,NSYS
        Q2(:NSYS,1)=Q2(:NSYS,1)+AINV(:NSYS,JJ)*Q2(JJ,NSYS+1)
      ENDDO
      DO II=1,NM
        I0=(II-1)*NQ
        PHI(:,II)=Q2(I0+1:I0+NQ,1)
      ENDDO
    ELSE
      CALL GNBTEA(NDIM,IELEM,NQ,NM,NSYS,SIGMA,V,AREA,ISG,CST,WX,DMAT,Q2)
      CALL ALSBD(NSYS,1,Q2,IER,NSYS)
      IF(IER.NE.0) CALL XABORT('GNBTE: SINGULAR MATRIX.')
      DO II=1,NM
        I0=(II-1)*NQ
        PHI(:,II)=Q2(I0+1:I0+NQ,NSYS+1)
      ENDDO
    ENDIF
    IF(LFIXUP.AND.(IELEM.EQ.1)) THEN
      IF(PHI(1,1).LE.RLOG) PHI(:,1)=0.0D0
    ENDIF
    !----
    ! OUTGOING FACE FLUXES (CLOSURE RELATIONS)
    !----
    DO D=1,NDIM
      S=DBLE(ISG(D))
      XOUT(:,:)=DBLE(WX(1))*XN(:,:,D)
      DO II=1,NM
        CALL GNCOOR(IELEM,II,IC)
        ID=IC(D)
        IFACE=GNFACE(IELEM,IC,D)
        FACT=DBLE(CST(ID)*WX(ID+1))*GNSPOW(S,ID-1)
        XOUT(:,IFACE)=XOUT(:,IFACE)+FACT*PHI(:,II)
      ENDDO
      IF(LFIXUP.AND.(IELEM.EQ.1)) THEN
        IF(XOUT(1,1).LE.RLOG) XOUT(:,1)=0.0D0
      ENDIF
      XN(:,:,D)=XOUT(:,:)
    ENDDO
  END SUBROUTINE GNBTE

  SUBROUTINE GNBTEA(NDIM,IELEM,NQ,NM,NSYS,SIGMA,V,AREA,ISG,CST,WX,DMAT,A)
    !-----------------------------------------------------------------------
    !
    ! Purpose:
    !   Assemble the matrix of the cell linear system of the GN method.
    !
    ! Parameters: input
    !   NDIM    number of spatial dimensions.
    !   IELEM   (order+1) of the spatial approximation polynomial.
    !   NQ      number of local angular functions in the patch.
    !   NM      number of spatial moments in the cell (IELEM**NDIM).
    !   NSYS    order of the cell linear system (NM*NQ).
    !   SIGMA   total macroscopic cross section.
    !   V       cell volume.
    !   AREA    face areas normal to each axis.
    !   ISG     sign of the direction cosines in the patch.
    !   CST     Legendre normalization constants.
    !   WX      spatial closure relation weighting factors.
    !   DMAT    streaming matrices of the patch.
    !
    ! Parameters: output
    !   A       matrix of the cell linear system (the first NSYS columns
    !           are set).
    !
    !-----------------------------------------------------------------------
    INTEGER, INTENT(IN) :: NDIM,IELEM,NQ,NM,NSYS,ISG(3)
    DOUBLE PRECISION, INTENT(IN) :: SIGMA,V,AREA(3),DMAT(NQ,NQ,NDIM)
    REAL, INTENT(IN) :: CST(IELEM),WX(IELEM+1)
    DOUBLE PRECISION, INTENT(INOUT) :: A(:,:)
    ! LOCAL VARIABLES
    INTEGER :: II,JJ,ID,JD,D,I0,J0,IC(3),JC(3)
    DOUBLE PRECISION :: FACT,S
    A(:NSYS,:NSYS)=0.0D0
    DO II=1,NM
      I0=(II-1)*NQ
      DO ID=1,NQ
        A(I0+ID,I0+ID)=SIGMA*V
      ENDDO
    ENDDO
    DO D=1,NDIM
      S=DBLE(ISG(D))
      DO II=1,NM
        CALL GNCOOR(IELEM,II,IC)
        I0=(II-1)*NQ
        ID=IC(D)
        DO JD=1,IELEM
          FACT=DBLE(CST(ID)*CST(JD)*WX(JD+1))*GNSPOW(S,ID+JD-1)
          IF((ID.GE.JD+1).AND.(MOD(ID-JD,2).EQ.1)) FACT=FACT-2.0D0*DBLE(CST(ID)*CST(JD))
          IF(ABS(FACT).LT.1.0D-12) CYCLE
          FACT=FACT*AREA(D)
          JC(:)=IC(:)
          JC(D)=JD
          JJ=IELEM**2*(JC(3)-1)+IELEM*(JC(2)-1)+JC(1)
          J0=(JJ-1)*NQ
          A(I0+1:I0+NQ,J0+1:J0+NQ)=A(I0+1:I0+NQ,J0+1:J0+NQ)+FACT*DMAT(:,:,D)
        ENDDO
      ENDDO
    ENDDO
  END SUBROUTINE GNBTEA

  SUBROUTINE GNCOOR(IELEM,II,IC)
    !-----------------------------------------------------------------------
    !
    ! Purpose:
    !   Return the Legendre orders along each axis of a spatial moment.
    !
    ! Parameters: input
    !   IELEM   (order+1) of the spatial approximation polynomial.
    !   II      spatial moment index.
    !
    ! Parameters: output
    !   IC      Legendre orders (plus one) along axes X, Y and Z.
    !
    !-----------------------------------------------------------------------
    INTEGER, INTENT(IN) :: IELEM,II
    INTEGER, INTENT(OUT) :: IC(3)
    IC(1)=MOD(II-1,IELEM)+1
    IC(2)=MOD((II-1)/IELEM,IELEM)+1
    IC(3)=(II-1)/(IELEM*IELEM)+1
  END SUBROUTINE GNCOOR

  INTEGER FUNCTION GNFACE(IELEM,IC,D)
    !-----------------------------------------------------------------------
    !
    ! Purpose:
    !   Return the index of the face spatial moment associated to a cell
    !   spatial moment, for the face normal to axis D.
    !
    ! Parameters: input
    !   IELEM   (order+1) of the spatial approximation polynomial.
    !   IC      Legendre orders (plus one) along axes X, Y and Z.
    !   D       axis normal to the face.
    !
    !-----------------------------------------------------------------------
    INTEGER, INTENT(IN) :: IELEM,IC(3),D
    SELECT CASE(D)
    CASE(1)
      GNFACE=IELEM*(IC(3)-1)+IC(2)
    CASE(2)
      GNFACE=IELEM*(IC(3)-1)+IC(1)
    CASE DEFAULT
      GNFACE=IELEM*(IC(2)-1)+IC(1)
    END SELECT
  END FUNCTION GNFACE

  DOUBLE PRECISION FUNCTION GNSPOW(S,N)
    !-----------------------------------------------------------------------
    !
    ! Purpose:
    !   Return S**N for a sign S equal to +1 or -1 and a non-negative
    !   integer N.
    !
    ! Parameters: input
    !   S       sign (+1.0 or -1.0).
    !   N       exponent.
    !
    !-----------------------------------------------------------------------
    DOUBLE PRECISION, INTENT(IN) :: S
    INTEGER, INTENT(IN) :: N
    GNSPOW=1.0D0
    IF(MOD(N,2).EQ.1) GNSPOW=S
  END FUNCTION GNSPOW

END MODULE GNBTE_MOD
