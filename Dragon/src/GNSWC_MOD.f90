!-----------------------------------------------------------------------
!
! Purpose:
!   Sweep of an angular patch over a Cartesian (1D, 2D or 3D) spatial
!   domain within the angular discontinuous Galerkin (GN) method.
!   Albedo boundary conditions.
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
MODULE GNSWC_MOD

  USE GNBTE_MOD
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: GNSWC

CONTAINS

  SUBROUTINE GNSWC(NDIM,LX,LY,LZ,IBLK,IELEM,NM,NMX,NQ,NSCT,NMAT,MAT,SIGMA,VOL,DELX,DELY,DELZ,CST,WX,ISG,ZIN,DMAT, &
  & MLLF,MLL,QEXT,LFIXUP,ISBS,MAXLQ,NBST,ISBSM,BS,LINV,ICONF,AINV,FLUX,XNI,XNJ,XNK)
    !-----------------------------------------------------------------------
    !
    ! Purpose:
    !   Sweep an angular patch over a block of the spatial domain (the
    !   whole domain, or a macro-cell of the KBA wavefront sweep). The 1D
    !   and 2D domains are treated as 3D domains with LY=LZ=1 or LZ=1. The
    !   albedos and the boundary sources are applied on the faces of the
    !   block lying on the incoming faces of the domain; the incoming
    !   fluxes on the other faces of the block are the outgoing fluxes of
    !   the upstream blocks.
    !
    ! Parameters: input
    !   NDIM    number of spatial dimensions.
    !   LX      number of elements along the X axis.
    !   LY      number of elements along the Y axis.
    !   LZ      number of elements along the Z axis.
    !   IBLK    first and last element of the block along each axis.
    !   IELEM   (order+1) of the spatial approximation polynomial.
    !   NM      number of spatial moments in a cell.
    !   NMX     number of spatial moments on a cell face.
    !   NQ      number of local angular functions in the patch.
    !   NSCT    number of spherical harmonics moments of the flux.
    !   NMAT    number of mixtures.
    !   MAT     mixture index of each element.
    !   SIGMA   total macroscopic cross sections.
    !   VOL     element volumes.
    !   DELX    element widths along the X axis.
    !   DELY    element widths along the Y axis.
    !   DELZ    element widths along the Z axis.
    !   CST     Legendre normalization constants.
    !   WX      spatial closure relation weighting factors.
    !   ISG     signs of the direction cosines in the patch.
    !   ZIN     albedos of the incoming faces.
    !   DMAT    streaming matrices of the patch.
    !   MLLF    moment-to-patch matrix of the patch.
    !   MLL     patch-to-moment matrix of the patch.
    !   QEXT    spherical harmonics moments of the source.
    !   LFIXUP  flag to enable the negative flux fixup.
    !   ISBS    flag set to 1 if boundary sources are present.
    !   MAXLQ   number of values describing a boundary source (number of
    !           face cells times NQ).
    !   NBST    number of boundary sources.
    !   ISBSM   boundary source index on each face (X-, X+, Y-, Y+, Z-,
    !           Z+) for the patch (=0 if no source).
    !   BS      patch-local components of the boundary sources.
    !   LINV    flag set to use the inverses of the cell matrices.
    !   ICONF   configuration index of each element (if LINV).
    !   AINV    inverses of the cell matrices of the patch for each
    !           configuration (if LINV).
    !
    ! Parameters: input/output
    !   FLUX    spherical harmonics moments of the flux.
    !   XNI     incoming (input) and outgoing (output) X-boundary fluxes.
    !   XNJ     incoming (input) and outgoing (output) Y-boundary fluxes.
    !   XNK     incoming (input) and outgoing (output) Z-boundary fluxes.
    !
    !-----------------------------------------------------------------------
    INTEGER, INTENT(IN) :: NDIM,LX,LY,LZ,IBLK(2,3),IELEM,NM,NMX,NQ,NSCT,NMAT,MAT(LX,LY,LZ),ISG(3),ISBS,MAXLQ,NBST,ISBSM(6)
    LOGICAL, INTENT(IN) :: LFIXUP,LINV
    INTEGER, INTENT(IN) :: ICONF(:,:,:)
    DOUBLE PRECISION, INTENT(IN) :: AINV(:,:,:)
    REAL, INTENT(IN) :: SIGMA(0:NMAT),VOL(LX,LY,LZ),DELX(LX),DELY(LY),DELZ(LZ),CST(IELEM),WX(IELEM+1),ZIN(3), &
    & QEXT(NM,NSCT,LX,LY,LZ),BS(MAXLQ,NBST)
    DOUBLE PRECISION, INTENT(IN) :: DMAT(NQ,NQ,NDIM),MLLF(NSCT,NQ),MLL(NSCT,NQ)
    REAL, INTENT(INOUT) :: FLUX(NM,NSCT,LX,LY,LZ),XNI(NQ,NMX,LY,LZ),XNJ(NQ,NMX,LX,LZ),XNK(NQ,NMX,LX,LY)
    ! LOCAL VARIABLES
    INTEGER :: I,J,K,I0,J0,K0,IBM,II,P,NSYS,IS,IPOS,IC,IX1,IX2,IY1,IY2,IZ1,IZ2
    LOGICAL :: LBX,LBY,LBZ
    DOUBLE PRECISION :: AREA(3),QN(NQ,NM),PHI(NQ,NM),XN(NQ,NMX,3)
    DOUBLE PRECISION, ALLOCATABLE, DIMENSION(:,:) :: Q2
    DOUBLE PRECISION, ALLOCATABLE, DIMENSION(:,:) :: MLLFT,XOUT
    DOUBLE PRECISION, ALLOCATABLE, DIMENSION(:,:,:,:) :: DXNI,DXNJ,DXNK
    IX1=IBLK(1,1)
    IX2=IBLK(2,1)
    IY1=IBLK(1,2)
    IY2=IBLK(2,2)
    IZ1=IBLK(1,3)
    IZ2=IBLK(2,3)
    ! THE BLOCK TOUCHES THE INCOMING FACE OF THE DOMAIN ALONG EACH AXIS
    LBX=((ISG(1).GT.0).AND.(IX1.EQ.1)).OR.((ISG(1).LT.0).AND.(IX2.EQ.LX))
    LBY=((ISG(2).GT.0).AND.(IY1.EQ.1)).OR.((ISG(2).LT.0).AND.(IY2.EQ.LY))
    LBZ=((ISG(3).GT.0).AND.(IZ1.EQ.1)).OR.((ISG(3).LT.0).AND.(IZ2.EQ.LZ))
    ALLOCATE(DXNI(NQ,NMX,IY1:IY2,IZ1:IZ2),DXNJ(NQ,NMX,IX1:IX2,IZ1:IZ2),DXNK(NQ,NMX,IX1:IX2,IY1:IY2))
    DXNI(:,:,:,:)=DBLE(XNI(:,:,IY1:IY2,IZ1:IZ2))
    IF(LBX) DXNI(:,:,:,:)=DXNI(:,:,:,:)*DBLE(ZIN(1))
    DXNJ(:,:,:,:)=0.0D0
    DXNK(:,:,:,:)=0.0D0
    IF(NDIM.GE.2) THEN
      DXNJ(:,:,:,:)=DBLE(XNJ(:,:,IX1:IX2,IZ1:IZ2))
      IF(LBY) DXNJ(:,:,:,:)=DXNJ(:,:,:,:)*DBLE(ZIN(2))
    ENDIF
    IF(NDIM.EQ.3) THEN
      DXNK(:,:,:,:)=DBLE(XNK(:,:,IX1:IX2,IY1:IY2))
      IF(LBZ) DXNK(:,:,:,:)=DXNK(:,:,:,:)*DBLE(ZIN(3))
    ENDIF
    IF(ISBS.EQ.1) THEN
      IS=ISBSM(1)
      IF(ISG(1).LT.0) IS=ISBSM(2)
      IF(LBX.AND.(IS.NE.0)) THEN
        DO K=IZ1,IZ2
          DO J=IY1,IY2
            IPOS=(J-1)*LZ+K
            DXNI(:,1,J,K)=DXNI(:,1,J,K)+DBLE(BS((IPOS-1)*NQ+1:IPOS*NQ,IS))
          ENDDO
        ENDDO
      ENDIF
      IF(NDIM.GE.2) THEN
        IS=ISBSM(3)
        IF(ISG(2).LT.0) IS=ISBSM(4)
        IF(LBY.AND.(IS.NE.0)) THEN
          DO K=IZ1,IZ2
            DO I=IX1,IX2
              IPOS=(I-1)*LZ+K
              DXNJ(:,1,I,K)=DXNJ(:,1,I,K)+DBLE(BS((IPOS-1)*NQ+1:IPOS*NQ,IS))
            ENDDO
          ENDDO
        ENDIF
      ENDIF
      IF(NDIM.EQ.3) THEN
        IS=ISBSM(5)
        IF(ISG(3).LT.0) IS=ISBSM(6)
        IF(LBZ.AND.(IS.NE.0)) THEN
          DO J=IY1,IY2
            DO I=IX1,IX2
              IPOS=(I-1)*LY+J
              DXNK(:,1,I,J)=DXNK(:,1,I,J)+DBLE(BS((IPOS-1)*NQ+1:IPOS*NQ,IS))
            ENDDO
          ENDDO
        ENDIF
      ENDIF
    ENDIF
    NSYS=NM*NQ
    ALLOCATE(Q2(NSYS,NSYS+1),MLLFT(NQ,NSCT),XOUT(NQ,NMX))
    MLLFT(:,:)=TRANSPOSE(MLLF(:,:))
    DO K0=IZ1,IZ2
      K=K0
      IF(ISG(3).LT.0) K=IZ1+IZ2-K0
      DO J0=IY1,IY2
        J=J0
        IF(ISG(2).LT.0) J=IY1+IY2-J0
        DO I0=IX1,IX2
          I=I0
          IF(ISG(1).LT.0) I=IX1+IX2-I0
          IBM=MAT(I,J,K)
          IF(IBM.EQ.0) CYCLE
          ! INCOMING FACE FLUXES
          XN(:,:,1)=DXNI(:,:,J,K)
          XN(:,:,2)=DXNJ(:,:,I,K)
          XN(:,:,3)=DXNK(:,:,I,J)
          AREA(1)=DBLE(DELY(J))*DBLE(DELZ(K))
          AREA(2)=DBLE(DELX(I))*DBLE(DELZ(K))
          AREA(3)=DBLE(DELX(I))*DBLE(DELY(J))
          ! PATCH-LOCAL MOMENTS OF THE SOURCE
          QN(:,:)=0.0D0
          DO P=1,NSCT
            DO II=1,NM
              QN(:,II)=QN(:,II)+DBLE(QEXT(II,P,I,J,K))*MLLFT(:,P)
            ENDDO
          ENDDO
          ! CELL SOLUTION
          IC=1
          IF(LINV) IC=ICONF(I,J,K)
          CALL GNBTE(NDIM,IELEM,NQ,NM,NMX,NSYS,DBLE(SIGMA(IBM)),DBLE(VOL(I,J,K)),AREA,ISG,CST,WX,DMAT,QN,LFIXUP, &
          & LINV,AINV(:,:,IC),XN,PHI,Q2,XOUT)
          ! SPHERICAL HARMONICS MOMENTS OF THE FLUX
          DO P=1,NSCT
            DO II=1,NM
              FLUX(II,P,I,J,K)=FLUX(II,P,I,J,K)+REAL(DOT_PRODUCT(MLL(P,:),PHI(:,II)))
            ENDDO
          ENDDO
          ! OUTGOING FACE FLUXES
          DXNI(:,:,J,K)=XN(:,:,1)
          DXNJ(:,:,I,K)=XN(:,:,2)
          DXNK(:,:,I,J)=XN(:,:,3)
        ENDDO
      ENDDO
    ENDDO
    XNI(:,:,IY1:IY2,IZ1:IZ2)=REAL(DXNI(:,:,:,:))
    IF(NDIM.GE.2) XNJ(:,:,IX1:IX2,IZ1:IZ2)=REAL(DXNJ(:,:,:,:))
    IF(NDIM.EQ.3) XNK(:,:,IX1:IX2,IY1:IY2)=REAL(DXNK(:,:,:,:))
    DEALLOCATE(DXNK,DXNJ,DXNI,XOUT,MLLFT,Q2)
  END SUBROUTINE GNSWC

END MODULE GNSWC_MOD
