!-----------------------------------------------------------------------
!
! Purpose:
!   Angular basis of the angular discontinuous Galerkin (GN) method on
!   each angular patches (polar-anchored or symmetric), based on real 
!   spherical harmonics and patch-local orthonormal bases. The transfer
!   matrices (moments to patches, patches to moments, streaming and 
!   reflection matrices) are also computed. The integrals over the
!   spherical triangles of the symmetric tilings use a rule on the
!   reference triangle: Xiao-Gimbutas rule (GNXG_MOD) or Duffy product
!   rule.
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
MODULE GNBAS_MOD

  USE GNXG_MOD
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: GNNPAT, GNNQ, GNNSCT, GNMOMI, GNPTCH, GNSHD, GNBAS, GNLOCB, GNFIND, GNNORM, GNQPAT, GNGAUS, GNT2P, GNP2T, &
  & GNIPOL, GNCHOL, GNFNDS, GNSYMR, GNRFLH, GNISYM

  ! Number of Gauss-Legendre points per patch coordinate (polar-anchored
  ! tilings, and Duffy product rule of the symmetric tilings)
  INTEGER, PARAMETER :: NGQ=32
  DOUBLE PRECISION, PARAMETER :: PI=3.14159265358979323846264338327950D0
  ! Octant sign tables (polar axis along X)
  INTEGER, PARAMETER :: ISX(8)=(/ 1, 1, 1, 1,-1,-1,-1,-1 /)
  INTEGER, PARAMETER :: ISY(8)=(/ 1, 1,-1,-1, 1, 1,-1,-1 /)
  INTEGER, PARAMETER :: ISZ(8)=(/ 1,-1, 1,-1, 1,-1, 1,-1 /)

CONTAINS

  INTEGER FUNCTION GNNPAT(NDIM,NV,ITILE)
    !-----------------------------------------------------------------------
    !
    ! Purpose:
    !   Return the number of angular patches.
    !
    ! Parameters: input
    !   NDIM    number of spatial dimensions.
    !   NV      number of subdivisions of the tiling.
    !   ITILE   type of tiling (=1 polar-anchored with polar axis X;
    !           =2 symmetric: spherical triangles; =3 hexagonal: polar
    !           axis Z, azimuth aligned on sextants; =4 hexagonal
    !           symmetric: spherical triangles in each sextant).
    !
    !-----------------------------------------------------------------------
    INTEGER, INTENT(IN) :: NDIM,NV,ITILE
    IF(ITILE.EQ.4) THEN
      SELECT CASE(NDIM)
      CASE(2)
        GNNPAT=6*NV*NV
      CASE(3)
        GNNPAT=12*NV*NV
      CASE DEFAULT
        GNNPAT=0
        CALL XABORT('GNNPAT: THE HEXAGONAL TILING REQUIRES 2D OR 3D GEOMETRIES.')
      END SELECT
      RETURN
    ENDIF
    IF(ITILE.EQ.2) THEN
      SELECT CASE(NDIM)
      CASE(2)
        GNNPAT=4*NV*NV
      CASE(3)
        GNNPAT=8*NV*NV
      CASE DEFAULT
        GNNPAT=0
        CALL XABORT('GNNPAT: THE SYMMETRIC TILING REQUIRES 2D OR 3D GEOMETRIES.')
      END SELECT
      RETURN
    ENDIF
    IF(ITILE.EQ.3) THEN
      SELECT CASE(NDIM)
      CASE(2)
        GNNPAT=3*NV*(NV+1)
      CASE(3)
        GNNPAT=6*NV*(NV+1)
      CASE DEFAULT
        GNNPAT=0
        CALL XABORT('GNNPAT: THE HEXAGONAL TILING REQUIRES 2D OR 3D GEOMETRIES.')
      END SELECT
      RETURN
    ENDIF
    SELECT CASE(NDIM)
    CASE(1)
      GNNPAT=2*NV
    CASE(2)
      GNNPAT=2*NV*(NV+1)
    CASE(3)
      GNNPAT=4*NV*(NV+1)
    CASE DEFAULT
      GNNPAT=0
      CALL XABORT('GNNPAT: INVALID NUMBER OF DIMENSIONS.')
    END SELECT
  END FUNCTION GNNPAT

  INTEGER FUNCTION GNNQ(NDIM,LQ)
    !-----------------------------------------------------------------------
    !
    ! Purpose:
    !   Return the number of local basis functions per patch.
    !
    ! Parameters: input
    !   NDIM    number of spatial dimensions.
    !   LQ      order of the patch-local basis.
    !
    !-----------------------------------------------------------------------
    INTEGER, INTENT(IN) :: NDIM,LQ
    IF(NDIM.EQ.1) THEN
      GNNQ=LQ+1
    ELSE
      GNNQ=(LQ+1)**2
    ENDIF
  END FUNCTION GNNQ

  INTEGER FUNCTION GNNSCT(NDIM,ISCAT)
    !-----------------------------------------------------------------------
    !
    ! Purpose:
    !   Return the number of spherical harmonics moments of the flux with
    !   Legendre orders 0 to ISCAT-1 (1D Legendre polynomials, 2D spherical 
    !   harmonics with l+m even, 3D all).
    !
    ! Parameters: input
    !   NDIM    number of spatial dimensions.
    !   ISCAT   number of Legendre orders.
    !
    !-----------------------------------------------------------------------
    INTEGER, INTENT(IN) :: NDIM,ISCAT
    SELECT CASE(NDIM)
    CASE(1)
      GNNSCT=ISCAT
    CASE(2)
      GNNSCT=ISCAT*(ISCAT+1)/2
    CASE DEFAULT
      GNNSCT=ISCAT**2
    END SELECT
  END FUNCTION GNNSCT

  SUBROUTINE GNMOMI(NDIM,ISCAT,NSCT,IL,IM)
    !-----------------------------------------------------------------------
    !
    ! Purpose:
    !   Set the (l,m) indices of the spherical harmonics moments.
    !
    ! Parameters: input
    !   NDIM    number of spatial dimensions.
    !   ISCAT   number of Legendre orders.
    !   NSCT    number of moments.
    !
    ! Parameters: output
    !   IL      Legendre order of each moment.
    !   IM      azimuthal order of each moment.
    !
    !-----------------------------------------------------------------------
    INTEGER, INTENT(IN) :: NDIM,ISCAT,NSCT
    INTEGER, INTENT(OUT) :: IL(NSCT),IM(NSCT)
    INTEGER :: IND,L,M
    IND=0
    DO L=0,ISCAT-1
      IF(NDIM.EQ.1) THEN
        IND=IND+1
        IL(IND)=L
        IM(IND)=0
      ELSE
        DO M=-L,L
          IF((NDIM.EQ.2).AND.(MOD(L+M,2).NE.0)) CYCLE
          IND=IND+1
          IL(IND)=L
          IM(IND)=M
        ENDDO
      ENDIF
    ENDDO
    IF(IND.NE.NSCT) CALL XABORT('GNMOMI: INCONSISTENT NUMBER OF MOMENTS.')
  END SUBROUTINE GNMOMI

  SUBROUTINE GNPTCH(NDIM,NV,ITILE,NPATCH,ISGN,PMU,PPHI)
    !-----------------------------------------------------------------------
    !
    ! Purpose:
    !   Enumerate the angular patches.
    !
    !   1) Cartesian polar-anchored tiling (ITILE=1, polar axis along X):
    !      a) in 3D, the eight octants are tiled; 
    !      b) in 2D, only the four octants with a positive Z-directed cosine
    !        are kept 
    !      c) in 1D, each hemisphere is divided into NV bands of equal
    !        width in mu.
    !      The patches are numbered by octant, polar band and azimuthal 
    !      interval.
    !    
    !   2) Hexagonal polar-anchored tiling (ITILE=3, polar axis along Z): 
    !      a) in 3D, each hemisphere is divided into NV polar bands and each 
    !         band into 6*NW azimuthal intervals aligned on the sextants of
    !         the XY plane, so that every patch lies inside one sextant.
    !      b) in 2D, only the hemisphere with a positive Z-directed cosine 
    !         is kept. 
    !      The patches are numbered by hemisphere, polar band, sextant and 
    !      azimuthal interval.
    !
    ! Parameters: input
    !   NDIM    number of spatial dimensions.
    !   NV      number of subdivisions.
    !   ITILE   type of tiling (=1 polar-anchored; =3 hexagonal).
    !   NPATCH  number of patches.
    !
    ! Parameters: output
    !   ISGN    signs of the direction cosines in each patch (0 if the
    !           sign is not constant over the patch).
    !   PMU     lower and upper bounds in the polar cosine of each patch.
    !   PPHI    lower and upper bounds in azimuth of each patch.
    !
    !-----------------------------------------------------------------------
    INTEGER, INTENT(IN) :: NDIM,NV,ITILE,NPATCH
    INTEGER, INTENT(OUT) :: ISGN(3,NPATCH)
    DOUBLE PRECISION, INTENT(OUT) :: PMU(2,NPATCH),PPHI(2,NPATCH)
    INTEGER :: K,U,V,W,NW,S,IS
    DOUBLE PRECISION :: DENOM,MUA,MUB,DPHI,PHIOFF
    K=0
    IF(ITILE.EQ.3) THEN
      DENOM=DBLE(NV*(NV+1))
      DO U=1,2
        IS=3-2*U ! +1 THEN -1
        IF((NDIM.EQ.2).AND.(IS.LT.0)) CYCLE
        DO V=1,NV
          IF(IS.EQ.1) THEN
            MUA=1.0D0-DBLE((NV+1-V)*(NV+2-V))/DENOM
            MUB=1.0D0-DBLE((NV-V)*(NV+1-V))/DENOM
            NW=NV+1-V
          ELSE
            MUA=-1.0D0+DBLE((V-1)*V)/DENOM
            MUB=-1.0D0+DBLE(V*(V+1))/DENOM
            NW=V
          ENDIF
          DPHI=(PI/3.0D0)/DBLE(NW)
          DO S=1,6
            PHIOFF=DBLE(S-1)*PI/3.0D0
            DO W=1,NW
              K=K+1
              IF(K.GT.NPATCH) CALL XABORT('GNPTCH: NPATCH OVERFLOW.')
              ISGN(:,K)=(/ 0, 0, IS /)
              PMU(1,K)=MUA
              PMU(2,K)=MUB
              PPHI(1,K)=PHIOFF+DBLE(W-1)*DPHI
              PPHI(2,K)=PHIOFF+DBLE(W)*DPHI
            ENDDO
          ENDDO
        ENDDO
      ENDDO
    ELSE IF(NDIM.EQ.1) THEN
      DO V=1,2*NV
        K=K+1
        IF(V.LE.NV) THEN
          PMU(1,K)=-1.0D0+DBLE(V-1)/DBLE(NV)
          PMU(2,K)=-1.0D0+DBLE(V)/DBLE(NV)
          ISGN(:,K)=(/ -1, 1, 1 /)
        ELSE
          PMU(1,K)=DBLE(V-NV-1)/DBLE(NV)
          PMU(2,K)=DBLE(V-NV)/DBLE(NV)
          ISGN(:,K)=(/ 1, 1, 1 /)
        ENDIF
        PPHI(1,K)=0.0D0
        PPHI(2,K)=2.0D0*PI
      ENDDO
    ELSE
      DENOM=DBLE(NV*(NV+1))
      DO U=1,8
        IF((NDIM.EQ.2).AND.(ISZ(U).LT.0)) CYCLE
        PHIOFF=(PI/2.0D0)*(2.0D0+DBLE(ISY(U)+1)/2.0D0-DBLE(ISZ(U)+1)/2.0D0-DBLE((ISY(U)+1)*(ISZ(U)+1))/2.0D0)
        DO V=1,NV
          IF(ISX(U).EQ.1) THEN
            MUA=1.0D0-DBLE((NV+1-V)*(NV+2-V))/DENOM
            MUB=1.0D0-DBLE((NV-V)*(NV+1-V))/DENOM
            NW=NV+1-V
          ELSE
            MUA=-1.0D0+DBLE((V-1)*V)/DENOM
            MUB=-1.0D0+DBLE(V*(V+1))/DENOM
            NW=V
          ENDIF
          DPHI=(PI/2.0D0)/DBLE(NW)
          DO W=1,NW
            K=K+1
            IF(K.GT.NPATCH) CALL XABORT('GNPTCH: NPATCH OVERFLOW.')
            ISGN(1,K)=ISX(U)
            ISGN(2,K)=ISY(U)
            ISGN(3,K)=ISZ(U)
            PMU(1,K)=MUA
            PMU(2,K)=MUB
            PPHI(1,K)=PHIOFF+DBLE(W-1)*DPHI
            PPHI(2,K)=PHIOFF+DBLE(W)*DPHI
          ENDDO
        ENDDO
      ENDDO
    ENDIF
    IF(K.NE.NPATCH) CALL XABORT('GNPTCH: INCONSISTENT NUMBER OF PATCHES.')
  END SUBROUTINE GNPTCH

  FUNCTION GNT2P(ITILE,OT) RESULT(OP)
    !-----------------------------------------------------------------------
    !
    ! Purpose:
    !   Convert a direction from the tiling frame (polar cosine first,
    !   azimuth measured from the second component towards the third one)
    !   to the physical frame (X, Y, Z). The polar axis of the tiling frame
    !   is X for ITILE=1 and Z for ITILE=3 (the symmetric tilings ITILE=2
    !   and 4 are defined in the physical frame).
    !
    ! Parameters: input
    !   ITILE   type of tiling.
    !   OT      direction in the tiling frame.
    !
    !-----------------------------------------------------------------------
    INTEGER, INTENT(IN) :: ITILE
    DOUBLE PRECISION, INTENT(IN) :: OT(3)
    DOUBLE PRECISION :: OP(3)
    IF(ITILE.GE.3) THEN
      OP=(/ OT(2), OT(3), OT(1) /)
    ELSE
      OP=OT
    ENDIF
  END FUNCTION GNT2P

  FUNCTION GNP2T(ITILE,OP) RESULT(OT)
    !-----------------------------------------------------------------------
    !
    ! Purpose:
    !   Convert a direction from the physical frame (X, Y, Z) to the tiling
    !   frame (inverse of GNT2P).
    !
    ! Parameters: input
    !   ITILE   type of tiling.
    !   OP      direction in the physical frame.
    !
    !-----------------------------------------------------------------------
    INTEGER, INTENT(IN) :: ITILE
    DOUBLE PRECISION, INTENT(IN) :: OP(3)
    DOUBLE PRECISION :: OT(3)
    IF(ITILE.GE.3) THEN
      OT=(/ OP(3), OP(1), OP(2) /)
    ELSE
      OT=OP
    ENDIF
  END FUNCTION GNP2T

  INTEGER FUNCTION GNIPOL(ITILE)
    !-----------------------------------------------------------------------
    !
    ! Purpose:
    !   Return the physical axis (1=X, 3=Z) used as polar axis by a tiling
    !   (axis along which the sign of the direction cosine is constant over
    !   every patch for the hexagonal tilings ITILE=3 and 4).
    !
    ! Parameters: input
    !   ITILE   type of tiling.
    !
    !-----------------------------------------------------------------------
    INTEGER, INTENT(IN) :: ITILE
    GNIPOL=1
    IF(ITILE.GE.3) GNIPOL=3
  END FUNCTION GNIPOL

  INTEGER FUNCTION GNNPTQ(NDIM,ITILE,IQTYP,IQORD)
    !-----------------------------------------------------------------------
    !
    ! Purpose:
    !   Return the number of quadrature points over a patch.
    !
    ! Parameters: input
    !   NDIM    number of spatial dimensions.
    !   ITILE   type of tiling.
    !   IQTYP   type of rule on the spherical triangles of the symmetric
    !           tilings (=1 Duffy product rule; =2 Xiao-Gimbutas rule).
    !   IQORD   order of this rule (=1 Duffy: number of Gauss-Legendre
    !           points per coordinate; =2 Xiao-Gimbutas: degree).
    !
    !-----------------------------------------------------------------------
    INTEGER, INTENT(IN) :: NDIM,ITILE,IQTYP,IQORD
    IF(NDIM.EQ.1) THEN
      GNNPTQ=NGQ
    ELSE IF(.NOT.GNISYM(ITILE)) THEN
      GNNPTQ=NGQ*NGQ
    ELSE IF(IQTYP.EQ.1) THEN
      GNNPTQ=IQORD*IQORD
    ELSE IF(IQTYP.EQ.2) THEN
      GNNPTQ=GNXGN(IQORD)
    ELSE
      GNNPTQ=0
      CALL XABORT('GNNPTQ: INVALID TYPE OF TRIANGLE RULE.')
    ENDIF
  END FUNCTION GNNPTQ

  LOGICAL FUNCTION GNISYM(ITILE)
    !-----------------------------------------------------------------------
    !
    ! Purpose:
    !   Return .TRUE. for the tilings made of spherical triangles with a
    !   Löwdin-orthonormalized local basis (symmetric tilings ITILE=2 by
    !   octant and ITILE=4 by sextant).
    !
    ! Parameters: input
    !   ITILE   type of tiling.
    !
    !-----------------------------------------------------------------------
    INTEGER, INTENT(IN) :: ITILE
    GNISYM=(ITILE.EQ.2).OR.(ITILE.EQ.4)
  END FUNCTION GNISYM

  DOUBLE PRECISION FUNCTION GNPLM(L,M,X)
    !-----------------------------------------------------------------------
    !
    ! Purpose:
    !   Associated Legendre function (Ferrer definition, without the
    !   Condon-Shortley phase), as in ALPLGN.
    !
    ! Parameters: input
    !   L       Legendre order.
    !   M       azimuthal order (0 <= M <= L).
    !   X       argument in [-1,1].
    !
    !-----------------------------------------------------------------------
    INTEGER, INTENT(IN) :: L,M
    DOUBLE PRECISION, INTENT(IN) :: X
    INTEGER :: I,LL
    DOUBLE PRECISION :: PMM,PMMP1,PLL,S
    PMM=1.0D0
    IF(M.GT.0) THEN
      S=SQRT(MAX(0.0D0,(1.0D0-X)*(1.0D0+X)))
      DO I=1,M
        PMM=PMM*DBLE(2*I-1)*S
      ENDDO
    ENDIF
    IF(L.EQ.M) THEN
      GNPLM=PMM
    ELSE
      PMMP1=DBLE(2*M+1)*X*PMM
      IF(L.EQ.M+1) THEN
        GNPLM=PMMP1
      ELSE
        PLL=0.0D0
        DO LL=M+2,L
          PLL=(DBLE(2*LL-1)*X*PMMP1-DBLE(LL+M-1)*PMM)/DBLE(LL-M)
          PMM=PMMP1
          PMMP1=PLL
        ENDDO
        GNPLM=PLL
      ENDIF
    ENDIF
  END FUNCTION GNPLM

  DOUBLE PRECISION FUNCTION GNSHD(L,M,X1,X2,X3)
    !-----------------------------------------------------------------------
    !
    ! Purpose:
    !   Real spherical harmonics in double precision, reproducing the
    !   convention of function PNSH: polar axis along X1, azimuth measured
    !   from X2 toward X3.
    !
    ! Parameters: input
    !   L       Legendre order.
    !   M       azimuthal order.
    !   X1      direction cosine along the polar axis.
    !   X2      direction cosine along the azimuthal reference axis.
    !   X3      third direction cosine.
    !
    !-----------------------------------------------------------------------
    INTEGER, INTENT(IN) :: L,M
    DOUBLE PRECISION, INTENT(IN) :: X1,X2,X3
    INTEGER :: I,MA
    DOUBLE PRECISION :: COEF,PHI
    MA=ABS(M)
    IF(MA.GT.L) CALL XABORT('GNSHD: INVALID AZIMUTHAL ORDER.')
    IF(M.EQ.0) THEN
      GNSHD=GNPLM(L,0,X1)
    ELSE
      COEF=2.0D0
      DO I=L-MA+1,L+MA
        COEF=COEF/DBLE(I)
      ENDDO
      COEF=SQRT(COEF)
      IF(X2**2+X3**2.LT.1.0D-30) THEN
        PHI=0.0D0
      ELSE
        PHI=ATAN2(X3,X2)
      ENDIF
      IF(M.GT.0) THEN
        GNSHD=COEF*GNPLM(L,MA,X1)*COS(DBLE(MA)*PHI)
      ELSE
        GNSHD=COEF*GNPLM(L,MA,X1)*SIN(DBLE(MA)*PHI)
      ENDIF
    ENDIF
  END FUNCTION GNSHD

  SUBROUTINE GNGAUS(N,X,W)
    !-----------------------------------------------------------------------
    !
    ! Purpose:
    !   Gauss-Legendre quadrature over [-1,1] in double precision (Newton
    !   iterations on the Legendre polynomial).
    !
    ! Parameters: input
    !   N       number of points.
    !
    ! Parameters: output
    !   X       base points.
    !   W       weights.
    !
    !-----------------------------------------------------------------------
    INTEGER, INTENT(IN) :: N
    DOUBLE PRECISION, INTENT(OUT) :: X(N),W(N)
    INTEGER :: I,J,ITER
    DOUBLE PRECISION :: Z,Z1,P1,P2,P3,PP
    DO I=1,(N+1)/2
      Z=COS(PI*(DBLE(I)-0.25D0)/(DBLE(N)+0.5D0))
      PP=1.0D0
      DO ITER=1,100
        P1=1.0D0
        P2=0.0D0
        DO J=1,N
          P3=P2
          P2=P1
          P1=(DBLE(2*J-1)*Z*P2-DBLE(J-1)*P3)/DBLE(J)
        ENDDO
        PP=DBLE(N)*(Z*P1-P2)/(Z*Z-1.0D0)
        Z1=Z
        Z=Z1-P1/PP
        IF(ABS(Z-Z1).LE.1.0D-15) EXIT
      ENDDO
      X(I)=-Z
      X(N+1-I)=Z
      W(I)=2.0D0/((1.0D0-Z*Z)*PP*PP)
      W(N+1-I)=W(I)
    ENDDO
  END SUBROUTINE GNGAUS

  SUBROUTINE GNLOCB(NDIM,NQ,ILQ,IMQ,SX,PMU,PPHI,OMEGA,BAS)
    !-----------------------------------------------------------------------
    !
    ! Purpose:
    !   Evaluate the (unnormalized) patch-local basis at a direction. The
    !   local basis is a set of spherical harmonics written in the stretched
    !   coordinates of the patch: mu in [-1,1] and phi in [0,2*pi).
    !
    ! Parameters: input
    !   NDIM    number of spatial dimensions.
    !   NQ      number of local basis functions.
    !   ILQ     Legendre order of each local function.
    !   IMQ     azimuthal order of each local function.
    !   SX      sign of the polar cosine in the patch.
    !   PMU     bounds in the polar cosine of the patch.
    !   PPHI    bounds in azimuth of the patch.
    !   OMEGA   direction in the tiling frame (polar cosine first).
    !
    ! Parameters: output
    !   BAS     values of the local basis functions.
    !
    !-----------------------------------------------------------------------
    INTEGER, INTENT(IN) :: NDIM,NQ,ILQ(NQ),IMQ(NQ),SX
    DOUBLE PRECISION, INTENT(IN) :: PMU(2),PPHI(2),OMEGA(3)
    DOUBLE PRECISION, INTENT(OUT) :: BAS(NQ)
    INTEGER :: Q
    DOUBLE PRECISION :: XMU,XPHI,PHI
    XMU=2.0D0*(OMEGA(1)-PMU(1))/(PMU(2)-PMU(1))-1.0D0
    XMU=MAX(-1.0D0,MIN(1.0D0,XMU))
    IF(NDIM.EQ.1) THEN
      DO Q=1,NQ
        BAS(Q)=GNPLM(ILQ(Q),0,XMU)
      ENDDO
    ELSE
      IF(OMEGA(2)**2+OMEGA(3)**2.LT.1.0D-30) THEN
        PHI=0.5D0*(PPHI(1)+PPHI(2))
      ELSE
        PHI=ATAN2(OMEGA(3),OMEGA(2))
      ENDIF
      XPHI=MODULO(PHI-PPHI(1),2.0D0*PI)
      XPHI=2.0D0*PI*XPHI/(PPHI(2)-PPHI(1))
      DO Q=1,NQ
        BAS(Q)=GNPLM(ILQ(Q),ABS(IMQ(Q)),DBLE(SX)*XMU)
        IF(IMQ(Q).GT.0) THEN
          BAS(Q)=BAS(Q)*COS(DBLE(IMQ(Q))*XPHI)
        ELSE IF(IMQ(Q).LT.0) THEN
          BAS(Q)=BAS(Q)*SIN(DBLE(-IMQ(Q))*XPHI)
        ENDIF
      ENDDO
    ENDIF
  END SUBROUTINE GNLOCB

  INTEGER FUNCTION GNFIND(NDIM,NPATCH,PMU,PPHI,OMEGA,TOL)
    !-----------------------------------------------------------------------
    !
    ! Purpose:
    !   Find the patch containing a direction. A direction located on a
    !   patch boundary (within tolerance TOL) is assigned to the first
    !   patch found.
    !
    ! Parameters: input
    !   NDIM    number of spatial dimensions.
    !   NPATCH  number of patches.
    !   PMU     bounds in the polar cosine of each patch.
    !   PPHI    bounds in azimuth of each patch.
    !   OMEGA   direction in the tiling frame (polar cosine first).
    !   TOL     tolerance on the patch bounds.
    !
    !-----------------------------------------------------------------------
    INTEGER, INTENT(IN) :: NDIM,NPATCH
    DOUBLE PRECISION, INTENT(IN) :: PMU(2,NPATCH),PPHI(2,NPATCH),OMEGA(3),TOL
    INTEGER :: K
    DOUBLE PRECISION :: PHI,DPHI
    GNFIND=0
    PHI=ATAN2(OMEGA(3),OMEGA(2))
    DO K=1,NPATCH
      IF((OMEGA(1).LT.PMU(1,K)-TOL).OR.(OMEGA(1).GT.PMU(2,K)+TOL)) CYCLE
      IF(NDIM.GT.1) THEN
        DPHI=MODULO(PHI-PPHI(1,K),2.0D0*PI)
        IF(DPHI.GT.2.0D0*PI-TOL) DPHI=DPHI-2.0D0*PI
        IF(DPHI.GT.(PPHI(2,K)-PPHI(1,K))+TOL) CYCLE
      ENDIF
      GNFIND=K
      RETURN
    ENDDO
    CALL XABORT('GNFIND: UNABLE TO FIND THE PATCH CONTAINING A DIRECTION.')
  END FUNCTION GNFIND

  SUBROUTINE GNBAS(IMPX,NDIM,NV,ITILE,IQTYP,IQORD,NSCT,NQ,NPATCH,IL,IM,ILQ,IMQ,ISGN,PMU,PPHI,PVTX,GSYM,MLL,MLLF,DMAT,MRM,RFL,RNRMK)
    !-----------------------------------------------------------------------
    !
    ! Purpose:
    !   Build the transfer matrices of the GN method, namely the patch to 
    !   moments matrices, the moments to patch matrices, the streaming
    !   matrices and the reflection matrices.
    !
    ! Parameters: input
    !   IMPX    print parameter.
    !   NDIM    number of spatial dimensions.
    !   NV      number of subdivisions.
    !   ITILE   type of tiling (=1 polar-anchored; =2 symmetric;
    !           =3 hexagonal; =4 hexagonal symmetric).
    !   IQTYP   type of rule on the spherical triangles of the symmetric
    !           tilings (=1 Duffy product rule; =2 Xiao-Gimbutas rule).
    !   IQORD   order of this rule (=1 Duffy: number of Gauss-Legendre
    !           points per coordinate; =2 Xiao-Gimbutas: degree).
    !   NSCT    number of spherical harmonics moments.
    !   NQ      number of local basis functions per patch.
    !   NPATCH  number of patches.
    !   IL      Legendre order of each moment.
    !   IM      azimuthal order of each moment.
    !
    ! Parameters: output
    !   ILQ     Legendre order of each local basis function.
    !   IMQ     azimuthal order of each local basis function.
    !   ISGN    signs of the direction cosines in each patch.
    !   PMU     bounds in mu of each patch.
    !   PPHI    bounds in azimuth of each patch.
    !   PVTX    vertices of each patch (symmetric tilings only).
    !   GSYM    orthonormalization matrices (symmetric tilings only).
    !   MLL     patch-to-moment matrices.
    !   MLLF    moment-to-patch matrices.
    !   DMAT    streaming matrices.
    !   MRM     mirror patch indices (0 if not defined).
    !   RFL     reflection matrices.
    !   RNRMK   normalization factors of the local basis of each patch.
    !
    !-----------------------------------------------------------------------
    INTEGER, INTENT(IN) :: IMPX,NDIM,NV,ITILE,IQTYP,IQORD,NSCT,NQ,NPATCH,IL(NSCT),IM(NSCT)
    INTEGER, INTENT(OUT) :: ILQ(NQ),IMQ(NQ),ISGN(3,NPATCH),MRM(NPATCH,NDIM)
    DOUBLE PRECISION, INTENT(OUT) :: PMU(2,NPATCH),PPHI(2,NPATCH),PVTX(3,3,NPATCH),GSYM(NQ,NQ,NPATCH), &
    & MLL(NSCT,NQ,NPATCH),MLLF(NSCT,NQ,NPATCH), &
    & DMAT(NQ,NQ,NPATCH,NDIM),RFL(NQ,NQ,NPATCH,NDIM),RNRMK(NQ,NPATCH)
    ! LOCAL VARIABLES
    INTEGER :: I,K,KP,N,NPT,P,Q,D,IQ,LQ,M,IPOL
    INTEGER, PARAMETER :: IOUT=6
    DOUBLE PRECISION :: XG(NGQ),WG(NGQ),MU,PHI,ST,OMG(3),OMR(3),FAC,ERR1,ERR2,ERR3,ERR4,ERR5,SUMA, &
    & ODIR(3),BASR(NQ)
    REAL, EXTERNAL :: PNSH
    DOUBLE PRECISION, ALLOCATABLE, DIMENSION(:) :: WGT,RNRM
    DOUBLE PRECISION, ALLOCATABLE, DIMENSION(:,:) :: OMQ,OMP,BAS,RSH,GRAM,AUX
    !----
    ! LOCAL BASIS INDICES
    !----
    IF(NDIM.EQ.1) THEN
      DO Q=1,NQ
        ILQ(Q)=Q-1
        IMQ(Q)=0
      ENDDO
    ELSE
      IQ=0
      LQ=NINT(SQRT(DBLE(NQ)))-1
      DO I=0,LQ
        DO M=-I,I
          IQ=IQ+1
          ILQ(IQ)=I
          IMQ(IQ)=M
        ENDDO
      ENDDO
      IF(IQ.NE.NQ) CALL XABORT('GNBAS: INVALID NUMBER OF LOCAL FUNCTIONS.')
    ENDIF
    !----
    ! PATCHES AND QUADRATURE
    !----
    PVTX(:,:,:)=0.0D0
    GSYM(:,:,:)=0.0D0
    IF(ITILE.EQ.2) THEN
      IF(NDIM.EQ.1) CALL XABORT('GNBAS: THE SYMMETRIC TILING REQUIRES 2D OR 3D GEOMETRIES.')
      CALL GNSVTX(NDIM,NV,NPATCH,ISGN,PMU,PPHI,PVTX)
    ELSE IF(ITILE.EQ.4) THEN
      IF(NDIM.EQ.1) CALL XABORT('GNBAS: THE SYMMETRIC TILING REQUIRES 2D OR 3D GEOMETRIES.')
      CALL GNSVTH(NDIM,NV,NPATCH,ISGN,PMU,PPHI,PVTX)
    ELSE
      CALL GNPTCH(NDIM,NV,ITILE,NPATCH,ISGN,PMU,PPHI)
    ENDIF
    IPOL=GNIPOL(ITILE)
    CALL GNGAUS(NGQ,XG,WG)
    NPT=GNNPTQ(NDIM,ITILE,IQTYP,IQORD)
    ALLOCATE(WGT(NPT),OMQ(3,NPT),OMP(3,NPT),BAS(NQ,NPT),RSH(NSCT,NPT),GRAM(NQ,NQ),RNRM(NQ),AUX(NQ,NQ))
    IF(GNISYM(ITILE)) THEN
      ! LOEWDIN ORTHONORMALIZATION OF THE LOCAL BASIS OF EACH TRIANGLE
      DO K=1,NPATCH
        CALL GNQSYM(IQTYP,IQORD,NPT,PVTX(:,:,K),WGT,OMP)
        CALL GNSYMG(NQ,PVTX(:,:,K),NPT,WGT,OMP,GSYM(:,:,K))
      ENDDO
    ENDIF
    FAC=1.0D0
    IF(NDIM.EQ.2) FAC=SQRT(2.0D0)
    ERR1=0.0D0
    ERR2=0.0D0
    ERR3=0.0D0
    ERR4=0.0D0
    SUMA=0.0D0
    DO K=1,NPATCH
      ! ORTHONORMAL LOCAL BASIS AT THE QUADRATURE POINTS (PHYSICAL FRAME)
      CALL GNPATB(NDIM,ITILE,IQTYP,IQORD,NQ,ILQ,IMQ,NGQ,NPT,XG,WG,ISGN(IPOL,K),PMU(:,K),PPHI(:,K),PVTX(:,:,K),GSYM(:,:,K), &
      & WGT,OMP,BAS,RNRM)
      RNRMK(:,K)=RNRM(:)
      DO P=1,NQ
        DO Q=1,NQ
          GRAM(P,Q)=SUM(WGT(:)*BAS(P,:)*BAS(Q,:))
          IF(P.EQ.Q) GRAM(P,Q)=GRAM(P,Q)-1.0D0
        ENDDO
      ENDDO
      ERR1=MAX(ERR1,MAXVAL(ABS(GRAM)))
      ! SPHERICAL HARMONICS AT THE QUADRATURE POINTS
      DO N=1,NPT
        DO P=1,NSCT
          IF(NDIM.EQ.1) THEN
            RSH(P,N)=GNPLM(IL(P),0,OMP(1,N))
          ELSE IF(NDIM.EQ.2) THEN
            RSH(P,N)=GNSHD(IL(P),IM(P),OMP(3,N),OMP(1,N),OMP(2,N))
          ELSE
            RSH(P,N)=GNSHD(IL(P),IM(P),OMP(1,N),OMP(2,N),OMP(3,N))
          ENDIF
        ENDDO
      ENDDO
      ! TRANSFER MATRICES
      DO Q=1,NQ
        DO P=1,NSCT
          MLL(P,Q,K)=FAC*SUM(WGT(:)*RSH(P,:)*BAS(Q,:))
          IF(NDIM.EQ.1) THEN
            MLLF(P,Q,K)=DBLE(2*IL(P)+1)/2.0D0*MLL(P,Q,K)
          ELSE
            MLLF(P,Q,K)=DBLE(2*IL(P)+1)/(4.0D0*PI)*MLL(P,Q,K)
          ENDIF
        ENDDO
        SUMA=SUMA+MLL(1,Q,K)*FAC*SUM(WGT(:)*BAS(Q,:))
      ENDDO
      ! STREAMING MATRICES
      DO D=1,NDIM
        DO P=1,NQ
          DO Q=1,NQ
            DMAT(P,Q,K,D)=SUM(WGT(:)*OMP(D,:)*BAS(P,:)*BAS(Q,:))
          ENDDO
        ENDDO
        ! CHECK THAT THE STREAMING MATRIX IS DEFINITE WITH THE PATCH SIGN
        IF(ISGN(D,K).EQ.0) CYCLE
        AUX(:,:)=DBLE(ISGN(D,K))*DMAT(:,:,K,D)
        CALL GNCHOL(NQ,AUX,I)
        IF(I.NE.0) CALL XABORT('GNBAS: STREAMING MATRIX IS NOT DEFINITE.')
      ENDDO
    ENDDO
    !----
    ! MIRROR PATCHES AND REFLECTION MATRICES
    !----
    DO K=1,NPATCH
      CALL GNPATB(NDIM,ITILE,IQTYP,IQORD,NQ,ILQ,IMQ,NGQ,NPT,XG,WG,ISGN(IPOL,K),PMU(:,K),PPHI(:,K),PVTX(:,:,K),GSYM(:,:,K), &
      & WGT,OMP,BAS,RNRM)
      ! DIRECTION AT THE CENTER OF THE PATCH
      IF(GNISYM(ITILE)) THEN
        ODIR(:)=PVTX(:,1,K)+PVTX(:,2,K)+PVTX(:,3,K)
        ODIR(:)=ODIR(:)/SQRT(SUM(ODIR(:)**2))
      ELSE
        MU=0.5D0*(PMU(1,K)+PMU(2,K))
        PHI=0.5D0*(PPHI(1,K)+PPHI(2,K))
        ST=SQRT(MAX(0.0D0,1.0D0-MU*MU))
        ODIR=GNT2P(ITILE,(/ MU, ST*COS(PHI), ST*SIN(PHI) /))
      ENDIF
      DO D=1,NDIM
        MRM(K,D)=0
        RFL(:,:,K,D)=0.0D0
        IF(ISGN(D,K).EQ.0) CYCLE
        ! MIRROR OF THE PHYSICAL DIRECTION, CONVERTED TO THE TILING FRAME
        OMR(:)=ODIR(:)
        OMR(D)=-OMR(D)
        IF(GNISYM(ITILE)) THEN
          KP=GNFNDS(NPATCH,PVTX,OMR,0.0D0)
        ELSE
          KP=GNFIND(NDIM,NPATCH,PMU,PPHI,GNP2T(ITILE,OMR),0.0D0)
        ENDIF
        MRM(K,D)=KP
        IF(ISGN(D,KP).NE.-ISGN(D,K)) CALL XABORT('GNBAS: INVALID MIRROR PATCH.')
        DO N=1,NPT
          OMG(:)=OMP(:,N)
          OMG(D)=-OMG(D)
          CALL GNPEVB(NDIM,ITILE,NQ,ILQ,IMQ,ISGN(IPOL,KP),PMU(:,KP),PPHI(:,KP),PVTX(:,:,KP),GSYM(:,:,KP), &
          & RNRMK(:,KP),OMG,BASR)
          DO Q=1,NQ
            DO P=1,NQ
              RFL(P,Q,K,D)=RFL(P,Q,K,D)+WGT(N)*BAS(P,N)*BASR(Q)
            ENDDO
          ENDDO
        ENDDO
        ! THE REFLECTION MATRIX MUST BE ORTHOGONAL
        AUX(:,:)=MATMUL(RFL(:,:,K,D),TRANSPOSE(RFL(:,:,K,D)))
        DO P=1,NQ
          AUX(P,P)=AUX(P,P)-1.0D0
        ENDDO
        ERR2=MAX(ERR2,MAXVAL(ABS(AUX)))
      ENDDO
    ENDDO
    DO K=1,NPATCH
      DO D=1,NDIM
        IF(MRM(K,D).EQ.0) CYCLE
        IF(MRM(MRM(K,D),D).NE.K) CALL XABORT('GNBAS: MIRROR MAP IS NOT AN INVOLUTION.')
      ENDDO
    ENDDO
    !----
    ! CONSISTENCY CHECKS
    !----
    IF(NDIM.EQ.1) THEN
      ERR3=ABS(SUMA-2.0D0)
    ELSE
      ERR3=ABS(SUMA-4.0D0*PI)
    ENDIF
    IF(NDIM.GT.1) THEN
      ! COMPARISON WITH PNSH AT A FEW DIRECTIONS
      DO I=1,7
        MU=COS(0.37D0*DBLE(I)+0.11D0)
        PHI=0.91D0*DBLE(I)+0.05D0
        ST=SQRT(1.0D0-MU*MU)
        OMG=(/ MU, ST*COS(PHI), ST*SIN(PHI) /)
        DO P=1,NSCT
          ERR4=MAX(ERR4,ABS(GNSHD(IL(P),IM(P),OMG(1),OMG(2),OMG(3))-DBLE(PNSH(IL(P),IM(P),REAL(OMG(1)), &
          & REAL(OMG(2)),REAL(OMG(3))))))
        ENDDO
      ENDDO
    ENDIF
    IF(IMPX.GE.3) THEN
      WRITE(IOUT,100) NPATCH,NQ,NSCT,ERR1,ERR2,ERR3,ERR4
      IF(GNISYM(ITILE).AND.(IQTYP.EQ.2)) THEN
        WRITE(IOUT,'(8X,"TRIANGLE RULE: XIAO-GIMBUTAS (XG) OF DEGREE",I3," (",I5," POINTS)")') IQORD,NPT
      ELSE IF(GNISYM(ITILE)) THEN
        WRITE(IOUT,'(8X,"TRIANGLE RULE: DUFFY GAUSS-LEGENDRE (DGL) WITH",I3," POINTS PER COORDINATE (",I5," POINTS)")') &
        & IQORD,NPT
      ENDIF
      DO K=1,NPATCH
        WRITE(IOUT,110) K,ISGN(:,K),PMU(:,K),PPHI(:,K),MRM(K,:)
      ENDDO
    ENDIF
    IF(IMPX.GE.5) THEN
      DO K=1,NPATCH
        WRITE(IOUT,'(/" GNBAS: MATRIX MLL PATCH",I6)') K
        DO P=1,NSCT
          WRITE(IOUT,'(1X,2I4,1P,8E14.6/(9X,1P,8E14.6))') IL(P),IM(P),MLL(P,:,K)
        ENDDO
        DO D=1,NDIM
          WRITE(IOUT,'(/" GNBAS: STREAMING AXIS",I2," PATCH",I6)') D,K
          DO P=1,NQ
            WRITE(IOUT,'(1X,1P,8E14.6)') DMAT(P,:,K,D)
          ENDDO
          WRITE(IOUT,'(/" GNBAS: REFLECTION AXIS",I2," PATCH",I6)') D,K
          DO P=1,NQ
            WRITE(IOUT,'(1X,1P,8E14.6)') RFL(P,:,K,D)
          ENDDO
        ENDDO
      ENDDO
    ENDIF
    ERR5=1.0D-8
    IF(ERR1.GT.ERR5) CALL XABORT('GNBAS: LOCAL BASIS IS NOT ORTHONORMAL.')
    IF(ERR2.GT.ERR5) CALL XABORT('GNBAS: REFLECTION MATRICES ARE NOT ORTHOGONAL.')
    IF(ERR3.GT.1.0D-6) CALL XABORT('GNBAS: ISOTROPIC FLUX IS NOT PRESERVED.')
    IF(ERR4.GT.1.0D-4) CALL XABORT('GNBAS: SPHERICAL HARMONICS INCONSISTENT WITH PNSH.')
    DEALLOCATE(AUX,RNRM,GRAM,RSH,BAS,OMP,OMQ,WGT)
    RETURN
    !
100 FORMAT(/" GNBAS: ANGULAR BASIS OF GN METHOD (",I6," PATCHES, ",I4," LOCAL FUNCTIONS/PATCH, ",I4," MOMENTS)."/ &
    & 8X,"ORTHONORMALITY ERROR          =",1P,E10.2/8X,"REFLECTION ORTHOGONALITY ERROR=",E10.2/ &
    & 8X,"ISOTROPIC FLUX ERROR          =",E10.2/8X,"SPHERICAL HARMONICS ERROR     =",E10.2// &
    & 7X,"K",2X,"SIGN",9X,"MU-BOUNDS",15X,"PHI-BOUNDS",10X,"MIRRORS")
110 FORMAT(1X,I7,3I3,1P,4E11.3,3I6)
  END SUBROUTINE GNBAS

  SUBROUTINE GNRFLH(IMPX,NDIM,ITILE,IQTYP,IQORD,NQ,NPATCH,ILQ,IMQ,ISGN,PMU,PPHI,PVTX,GSYM,RNRMK,MRMH,RFLH)
    !-----------------------------------------------------------------------
    !
    ! Purpose:
    !   Mirror patches and reflection matrices of the radial boundary of a
    !   hexagonal geometry. The hexagonal tilings are invariant under these 
    !   mirrors, so that the reflection of a patch is exactly another patch.
    !
    ! Parameters: input
    !   IMPX    print flag.
    !   NDIM    number of spatial dimensions (2 or 3).
    !   ITILE   type of tiling (must be 3 or 4).
    !   IQTYP   type of rule on the spherical triangles of the symmetric
    !           tilings (=1 Duffy product rule; =2 Xiao-Gimbutas rule).
    !   IQORD   order of this rule (=1 Duffy: number of Gauss-Legendre
    !           points per coordinate; =2 Xiao-Gimbutas: degree).
    !   NQ      number of local basis functions.
    !   NPATCH  number of patches.
    !   ILQ     Legendre order of each local function.
    !   IMQ     azimuthal order of each local function.
    !   ISGN    signs of the direction cosines in each patch.
    !   PMU     bounds in the polar cosine of each patch.
    !   PPHI    bounds in azimuth of each patch.
    !   PVTX    vertices of each patch (symmetric tiling).
    !   GSYM    orthonormalization matrices (symmetric tiling).
    !   RNRMK   normalization factors of the local basis of each patch.
    !
    ! Parameters: output
    !   MRMH    mirror patch of each patch for each face family.
    !   RFLH    reflection matrices: the incoming local components of
    !           patch K on a side of family F are RFLH(:,:,K,F) times the
    !           outgoing local components of patch MRMH(K,F).
    !
    !-----------------------------------------------------------------------
    INTEGER, INTENT(IN) :: IMPX,NDIM,ITILE,IQTYP,IQORD,NQ,NPATCH,ILQ(NQ),IMQ(NQ),ISGN(3,NPATCH)
    DOUBLE PRECISION, INTENT(IN) :: PMU(2,NPATCH),PPHI(2,NPATCH),PVTX(3,3,NPATCH),GSYM(NQ,NQ,NPATCH), &
    & RNRMK(NQ,NPATCH)
    INTEGER, INTENT(OUT) :: MRMH(NPATCH,3)
    DOUBLE PRECISION, INTENT(OUT) :: RFLH(NQ,NQ,NPATCH,3)
    ! LOCAL VARIABLES
    INTEGER, PARAMETER :: IOUT=6
    INTEGER :: IFAM,K,KP,N,NPT,P,Q,IPOL
    DOUBLE PRECISION :: XG(NGQ),WG(NGQ),ALPHA,AN(3),MU,PHI,ST,ODIR(3),OMR(3),OMG(3),BASR(NQ),PROJ,PMIN,PMAX, &
    & ERR,ERRD
    DOUBLE PRECISION, ALLOCATABLE, DIMENSION(:) :: WGT,RNRM
    DOUBLE PRECISION, ALLOCATABLE, DIMENSION(:,:) :: OMP,BAS,AUX
    IF((ITILE.NE.3).AND.(ITILE.NE.4)) CALL XABORT('GNRFLH: A HEXAGONAL TILING IS EXPECTED.')
    IF(NDIM.LT.2) CALL XABORT('GNRFLH: 2D OR 3D GEOMETRY EXPECTED.')
    IPOL=GNIPOL(ITILE)
    CALL GNGAUS(NGQ,XG,WG)
    NPT=GNNPTQ(NDIM,ITILE,IQTYP,IQORD)
    ALLOCATE(WGT(NPT),OMP(3,NPT),BAS(NQ,NPT),RNRM(NQ),AUX(NQ,NQ))
    ERR=0.0D0
    ERRD=0.0D0
    MRMH(:,:)=0
    RFLH(:,:,:,:)=0.0D0
    DO K=1,NPATCH
      CALL GNPATB(NDIM,ITILE,IQTYP,IQORD,NQ,ILQ,IMQ,NGQ,NPT,XG,WG,ISGN(IPOL,K),PMU(:,K),PPHI(:,K),PVTX(:,:,K),GSYM(:,:,K), &
      & WGT,OMP,BAS,RNRM)
      ! DIRECTION AT THE CENTER OF THE PATCH
      IF(GNISYM(ITILE)) THEN
        ODIR(:)=PVTX(:,1,K)+PVTX(:,2,K)+PVTX(:,3,K)
        ODIR(:)=ODIR(:)/SQRT(SUM(ODIR(:)**2))
      ELSE
        MU=0.5D0*(PMU(1,K)+PMU(2,K))
        PHI=0.5D0*(PPHI(1,K)+PPHI(2,K))
        ST=SQRT(MAX(0.0D0,1.0D0-MU*MU))
        ODIR=GNT2P(ITILE,(/ MU, ST*COS(PHI), ST*SIN(PHI) /))
      ENDIF
      DO IFAM=1,3
        IF(IFAM.EQ.1) THEN
          ALPHA=PI/3.0D0
        ELSE IF(IFAM.EQ.2) THEN
          ALPHA=0.0D0
        ELSE
          ALPHA=2.0D0*PI/3.0D0
        ENDIF
        AN(:)=(/ -SIN(ALPHA), COS(ALPHA), 0.0D0 /)
        ! THE SIGN OF THE NORMAL COMPONENT MUST BE CONSTANT OVER THE PATCH
        PMIN=MINVAL(MATMUL(AN,OMP))
        PMAX=MAXVAL(MATMUL(AN,OMP))
        IF((PMIN.LT.0.0D0).AND.(PMAX.GT.0.0D0)) CALL XABORT('GNRFLH: A PATCH STRADDLES A SIDE OF THE HEXAGONS.')
        PROJ=DOT_PRODUCT(ODIR,AN)
        OMR(:)=ODIR(:)-2.0D0*PROJ*AN(:)
        IF(GNISYM(ITILE)) THEN
          KP=GNFNDS(NPATCH,PVTX,OMR,0.0D0)
        ELSE
          KP=GNFIND(NDIM,NPATCH,PMU,PPHI,GNP2T(ITILE,OMR),0.0D0)
        ENDIF
        MRMH(K,IFAM)=KP
        DO N=1,NPT
          OMG(:)=OMP(:,N)-2.0D0*DOT_PRODUCT(OMP(:,N),AN)*AN(:)
          CALL GNPEVB(NDIM,ITILE,NQ,ILQ,IMQ,ISGN(IPOL,KP),PMU(:,KP),PPHI(:,KP),PVTX(:,:,KP),GSYM(:,:,KP), &
          & RNRMK(:,KP),OMG,BASR)
          DO Q=1,NQ
            DO P=1,NQ
              RFLH(P,Q,K,IFAM)=RFLH(P,Q,K,IFAM)+WGT(N)*BAS(P,N)*BASR(Q)
            ENDDO
          ENDDO
        ENDDO
        ! THE REFLECTION MATRIX MUST BE ORTHOGONAL (DIAGONAL +/-1 FOR
        ! ITILE=3)
        AUX(:,:)=MATMUL(RFLH(:,:,K,IFAM),TRANSPOSE(RFLH(:,:,K,IFAM)))
        DO P=1,NQ
          AUX(P,P)=AUX(P,P)-1.0D0
        ENDDO
        ERR=MAX(ERR,MAXVAL(ABS(AUX)))
        DO P=1,NQ
          DO Q=1,NQ
            IF(P.NE.Q) ERRD=MAX(ERRD,ABS(RFLH(P,Q,K,IFAM)))
          ENDDO
        ENDDO
      ENDDO
    ENDDO
    DO K=1,NPATCH
      DO IFAM=1,3
        KP=MRMH(K,IFAM)
        IF(MRMH(KP,IFAM).NE.K) CALL XABORT('GNRFLH: MIRROR MAP IS NOT AN INVOLUTION.')
        IF(KP.EQ.K) CALL XABORT('GNRFLH: A PATCH IS ITS OWN MIRROR.')
      ENDDO
    ENDDO
    IF(ERR.GT.1.0D-8) CALL XABORT('GNRFLH: THE REFLECTION MATRICES ARE NOT ORTHOGONAL.')
    IF(IMPX.GT.0) WRITE(IOUT,'(/" GNRFLH: SPECULAR REFLECTION ON THE RADIAL BOUNDARY (EXACT MIRROR PATCHES;", &
    & " ORTHOGONALITY ERROR=",1P,E9.2,"; MAXIMUM OFF-DIAGONAL TERM=",E9.2,").")') ERR,ERRD
    DEALLOCATE(AUX,RNRM,BAS,OMP,WGT)
  END SUBROUTINE GNRFLH

  SUBROUTINE GNSVTX(NDIM,NV,NPATCH,ISGN,PMU,PPHI,PVTX)
    !-----------------------------------------------------------------------
    !
    ! Purpose:
    !   Enumerate the patches of the cartesian symmetric tiling.
    !
    ! Parameters: input
    !   NDIM    number of spatial dimensions.
    !   NV      number of subdivisions.
    !   NPATCH  number of patches.
    !
    ! Parameters: output
    !   ISGN    signs of the direction cosines in each patch.
    !   PMU     bounds of the X-directed cosine over the vertices of each
    !           patch (information only).
    !   PPHI    bounds of the azimuth (from Y toward Z) over the vertices
    !           of each patch (information only).
    !   PVTX    unit vertices (A, B, C) of each spherical triangle.
    !
    !-----------------------------------------------------------------------
    INTEGER, INTENT(IN) :: NDIM,NV,NPATCH
    INTEGER, INTENT(OUT) :: ISGN(3,NPATCH)
    DOUBLE PRECISION, INTENT(OUT) :: PMU(2,NPATCH),PPHI(2,NPATCH),PVTX(3,3,NPATCH)
    INTEGER :: K,U,I,J,KK,L,IV(3,3)
    DOUBLE PRECISION :: PHI(3)
    K=0
    DO U=1,8
      IF((NDIM.EQ.2).AND.(ISZ(U).LT.0)) CYCLE
      DO I=1,NV
        DO J=1,2*I-1
          K=K+1
          IF(K.GT.NPATCH) CALL XABORT('GNSVTX: NPATCH OVERFLOW.')
          IF(MOD(J,2).EQ.1) THEN
            KK=(J+1)/2
            IV(:,1)=(/ NV-I+1, I-KK, KK-1 /)
            IV(:,2)=(/ NV-I, I-KK+1, KK-1 /)
            IV(:,3)=(/ NV-I, I-KK, KK /)
          ELSE
            KK=J/2
            IV(:,1)=(/ NV-I+1, I-KK, KK-1 /)
            IV(:,2)=(/ NV-I+1, I-KK-1, KK /)
            IV(:,3)=(/ NV-I, I-KK, KK /)
          ENDIF
          DO L=1,3
            PVTX(:,L,K)=DBLE(IV(:,L)*(/ ISX(U), ISY(U), ISZ(U) /))/SQRT(DBLE(SUM(IV(:,L)**2)))
            PHI(L)=ATAN2(PVTX(3,L,K),PVTX(2,L,K))
          ENDDO
          ISGN(:,K)=(/ ISX(U), ISY(U), ISZ(U) /)
          PMU(1,K)=MINVAL(PVTX(1,:,K))
          PMU(2,K)=MAXVAL(PVTX(1,:,K))
          PPHI(1,K)=MINVAL(PHI)
          PPHI(2,K)=MAXVAL(PHI)
        ENDDO
      ENDDO
    ENDDO
    IF(K.NE.NPATCH) CALL XABORT('GNSVTX: INCONSISTENT NUMBER OF PATCHES.')
  END SUBROUTINE GNSVTX

  SUBROUTINE GNSVTH(NDIM,NV,NPATCH,ISGN,PMU,PPHI,PVTX)
    !-----------------------------------------------------------------------
    !
    ! Purpose:
    !   Enumerate the patches of the hexagonal symmetric tiling.
    !
    ! Parameters: input
    !   NDIM    number of spatial dimensions.
    !   NV      number of subdivisions.
    !   NPATCH  number of patches.
    !
    ! Parameters: output
    !   ISGN    signs of the direction cosines in each patch (0 if the
    !           sign is not constant over the patch).
    !   PMU     bounds of the Z-directed cosine over the vertices of each
    !           patch (information only).
    !   PPHI    azimuthal bounds (in the XY plane) of the sextant containing
    !           each patch.
    !   PVTX    unit vertices of each spherical triangle.
    !
    !-----------------------------------------------------------------------
    INTEGER, INTENT(IN) :: NDIM,NV,NPATCH
    INTEGER, INTENT(OUT) :: ISGN(3,NPATCH)
    DOUBLE PRECISION, INTENT(OUT) :: PMU(2,NPATCH),PPHI(2,NPATCH),PVTX(3,3,NPATCH)
    INTEGER :: K,U,IS,S,I,J,KK,L,IV(3,3)
    DOUBLE PRECISION :: E(3,3),V(3)
    K=0
    DO U=1,2
      IS=3-2*U ! +1 THEN -1
      IF((NDIM.EQ.2).AND.(IS.LT.0)) CYCLE
      DO S=1,6
        E(:,1)=(/ 0.0D0, 0.0D0, DBLE(IS) /)
        E(:,2)=(/ COS(DBLE(S-1)*PI/3.0D0), SIN(DBLE(S-1)*PI/3.0D0), 0.0D0 /)
        E(:,3)=(/ COS(DBLE(S)*PI/3.0D0), SIN(DBLE(S)*PI/3.0D0), 0.0D0 /)
        DO I=1,NV
          DO J=1,2*I-1
            K=K+1
            IF(K.GT.NPATCH) CALL XABORT('GNSVTH: NPATCH OVERFLOW.')
            IF(MOD(J,2).EQ.1) THEN
              KK=(J+1)/2
              IV(:,1)=(/ NV-I+1, I-KK, KK-1 /)
              IV(:,2)=(/ NV-I, I-KK+1, KK-1 /)
              IV(:,3)=(/ NV-I, I-KK, KK /)
            ELSE
              KK=J/2
              IV(:,1)=(/ NV-I+1, I-KK, KK-1 /)
              IV(:,2)=(/ NV-I+1, I-KK-1, KK /)
              IV(:,3)=(/ NV-I, I-KK, KK /)
            ENDIF
            DO L=1,3
              V(:)=MATMUL(E,DBLE(IV(:,L)))
              PVTX(:,L,K)=V(:)/SQRT(SUM(V(:)**2))
            ENDDO
            ISGN(:,K)=(/ 0, 0, IS /)
            PMU(1,K)=MINVAL(PVTX(3,:,K))
            PMU(2,K)=MAXVAL(PVTX(3,:,K))
            PPHI(1,K)=DBLE(S-1)*PI/3.0D0
            PPHI(2,K)=DBLE(S)*PI/3.0D0
          ENDDO
        ENDDO
      ENDDO
    ENDDO
    IF(K.NE.NPATCH) CALL XABORT('GNSVTH: INCONSISTENT NUMBER OF PATCHES.')
  END SUBROUTINE GNSVTH

  SUBROUTINE GNQSYM(IQTYP,IQORD,NPT,PVTX,WGT,OMQ)
    !-----------------------------------------------------------------------
    !
    ! Purpose:
    !   Quadrature over a spherical triangle of the symmetric tiling. Rule
    !   on the reference triangle (0,0), (1,0), (0,1), central projection
    !   of the planar triangle (A,B,C) on the unit sphere and surface
    !   Jacobian of the projection. The rule on the reference triangle is
    !   either the Duffy map of the square [-1,1]x[-1,1] with a product of
    !   Gauss-Legendre rules, or a Xiao-Gimbutas rule.
    !
    ! Parameters: input
    !   IQTYP   type of rule (=1 Duffy product rule; =2 Xiao-Gimbutas).
    !   IQORD   order of the rule (=1 Duffy: number of Gauss-Legendre
    !           points per coordinate; =2 Xiao-Gimbutas: degree).
    !   NPT     number of quadrature points (IQORD**2 for the Duffy rule
    !           and GNXGN(IQORD) for the Xiao-Gimbutas rule).
    !   PVTX    unit vertices (A, B, C) of the spherical triangle.
    !
    ! Parameters: output
    !   WGT     quadrature weights.
    !   OMQ     quadrature directions (physical frame).
    !
    !-----------------------------------------------------------------------
    INTEGER, INTENT(IN) :: IQTYP,IQORD,NPT
    DOUBLE PRECISION, INTENT(IN) :: PVTX(3,3)
    DOUBLE PRECISION, INTENT(OUT) :: WGT(NPT),OMQ(3,NPT)
    INTEGER :: M,N,K
    DOUBLE PRECISION :: V(3),A(3),B(3),AXB(3),VXA(3),VXB(3),VA,VB,R2,G(3),XI(NPT),ETA(NPT),W(NPT)
    DOUBLE PRECISION, ALLOCATABLE, DIMENSION(:) :: XG,WG
    !----
    ! RULE ON THE REFERENCE TRIANGLE
    !----
    IF(IQTYP.EQ.1) THEN
      IF(NPT.NE.IQORD*IQORD) CALL XABORT('GNQSYM: INCONSISTENT NUMBER OF POINTS.')
      ALLOCATE(XG(IQORD),WG(IQORD))
      CALL GNGAUS(IQORD,XG,WG)
      K=0
      DO M=1,IQORD
        DO N=1,IQORD
          K=K+1
          XI(K)=(XG(N)+1.0D0)/4.0D0*(1.0D0-XG(M))
          ETA(K)=(XG(M)+1.0D0)/2.0D0
          W(K)=WG(N)*WG(M)*(1.0D0-XG(M))/8.0D0
        ENDDO
      ENDDO
      DEALLOCATE(WG,XG)
    ELSE IF(IQTYP.EQ.2) THEN
      CALL GNXGQ(IQORD,NPT,XI,ETA,W)
    ELSE
      CALL XABORT('GNQSYM: INVALID TYPE OF TRIANGLE RULE.')
    ENDIF
    !----
    ! CENTRAL PROJECTION ON THE UNIT SPHERE
    !----
    A(:)=PVTX(:,2)-PVTX(:,1)
    B(:)=PVTX(:,3)-PVTX(:,1)
    AXB(:)=GNCROS(A,B)
    DO K=1,NPT
      V(:)=(1.0D0-XI(K)-ETA(K))*PVTX(:,1)+XI(K)*PVTX(:,2)+ETA(K)*PVTX(:,3)
      R2=SUM(V(:)**2)
      OMQ(:,K)=V(:)/SQRT(R2)
      ! SURFACE JACOBIAN OF THE CENTRAL PROJECTION
      VXA(:)=GNCROS(V,A)
      VXB(:)=GNCROS(V,B)
      VA=DOT_PRODUCT(V,A)
      VB=DOT_PRODUCT(V,B)
      G(:)=R2*R2*AXB(:)+R2*(VB*VXA(:)-VA*VXB(:))
      WGT(K)=W(K)*SQRT(SUM(G(:)**2))/(R2*R2*R2)
    ENDDO
  END SUBROUTINE GNQSYM

  FUNCTION GNCROS(A,B) RESULT(C)
    !-----------------------------------------------------------------------
    !
    ! Purpose:
    !   Cross product of two 3-vectors.
    !
    !-----------------------------------------------------------------------
    DOUBLE PRECISION, INTENT(IN) :: A(3),B(3)
    DOUBLE PRECISION :: C(3)
    C(1)=A(2)*B(3)-A(3)*B(2)
    C(2)=A(3)*B(1)-A(1)*B(3)
    C(3)=A(1)*B(2)-A(2)*B(1)
  END FUNCTION GNCROS

  SUBROUTINE GNSYMR(NQ,PVTX,OMEGA,Y)
    !-----------------------------------------------------------------------
    !
    ! Purpose:
    !   Raw local basis of a spherical triangle of the symmetric tilings.
    !
    ! Parameters: input
    !   NQ      number of basis functions ((LQ+1)**2).
    !   PVTX    unit vertices of the spherical triangle.
    !   OMEGA   direction (physical frame).
    !
    ! Parameters: output
    !   Y       values of the raw basis functions.
    !
    !-----------------------------------------------------------------------
    INTEGER, INTENT(IN) :: NQ
    DOUBLE PRECISION, INTENT(IN) :: PVTX(3,3),OMEGA(3)
    DOUBLE PRECISION, INTENT(OUT) :: Y(NQ)
    INTEGER :: LQ,N,A,Q,L
    DOUBLE PRECISION :: C(3),E1(3),E2(3),H,U,V,W,T
    LQ=NINT(SQRT(DBLE(NQ)))-1
    IF((LQ+1)**2.NE.NQ) CALL XABORT('GNSYMR: INVALID NUMBER OF LOCAL FUNCTIONS.')
    C(:)=PVTX(:,1)+PVTX(:,2)+PVTX(:,3)
    C(:)=C(:)/SQRT(SUM(C(:)**2))
    E1(:)=PVTX(:,1)-DOT_PRODUCT(PVTX(:,1),C)*C(:)
    E1(:)=E1(:)/SQRT(SUM(E1(:)**2))
    E2(:)=GNCROS(C,E1)
    H=0.0D0
    DO L=1,3
      H=MAX(H,SQRT(SUM(GNCROS(C,PVTX(:,L))**2)))
    ENDDO
    U=DOT_PRODUCT(OMEGA,E1)/H
    V=DOT_PRODUCT(OMEGA,E2)/H
    W=DOT_PRODUCT(OMEGA,C)
    IF(W.LE.0.0D0) CALL XABORT('GNSYMR: DIRECTION TOO FAR FROM THE TRIANGLE.')
    T=(U*U+V*V)/(1.0D0+W)
    Q=0
    DO N=0,LQ
      DO A=0,N
        Q=Q+1
        Y(Q)=U**(N-A)*V**A
      ENDDO
    ENDDO
    DO N=0,LQ-1
      DO A=0,N
        Q=Q+1
        Y(Q)=T**(LQ-N)*U**(N-A)*V**A
      ENDDO
    ENDDO
    IF(Q.NE.NQ) CALL XABORT('GNSYMR: INCONSISTENT NUMBER OF LOCAL FUNCTIONS.')
  END SUBROUTINE GNSYMR

  SUBROUTINE GNSYMG(NQ,PVTX,NPT,WGT,OMQ,GSYM)
    !-----------------------------------------------------------------------
    !
    ! Purpose:
    !   Löwdin (symmetric) orthonormalization of the raw local basis over
    !   a spherical triangle.
    !
    ! Parameters: input
    !   NQ      number of basis functions.
    !   PVTX    unit vertices of the spherical triangle.
    !   NPT     number of quadrature points.
    !   WGT     quadrature weights.
    !   OMQ     quadrature directions.
    !
    ! Parameters: output
    !   GSYM    orthonormalization matrix.
    !
    !-----------------------------------------------------------------------
    INTEGER, INTENT(IN) :: NQ,NPT
    DOUBLE PRECISION, INTENT(IN) :: PVTX(3,3),WGT(NPT),OMQ(3,NPT)
    DOUBLE PRECISION, INTENT(OUT) :: GSYM(NQ,NQ)
    INTEGER :: N,P,Q,IPASS
    DOUBLE PRECISION :: Y(NQ),B(NQ),GRAM(NQ,NQ),VEC(NQ,NQ),EIG(NQ),GINV(NQ,NQ)
    DO P=1,NQ
      GSYM(:,P)=0.0D0
      GSYM(P,P)=1.0D0
    ENDDO
    DO IPASS=1,2
      GRAM(:,:)=0.0D0
      DO N=1,NPT
        CALL GNSYMR(NQ,PVTX,OMQ(:,N),Y)
        B(:)=MATMUL(GSYM(:,:),Y(:))
        DO Q=1,NQ
          GRAM(:,Q)=GRAM(:,Q)+WGT(N)*B(:)*B(Q)
        ENDDO
      ENDDO
      GRAM(:,:)=0.5D0*(GRAM(:,:)+TRANSPOSE(GRAM(:,:)))
      CALL GNJACO(NQ,GRAM,VEC,EIG)
      IF(MINVAL(EIG).LE.1.0D-12*MAXVAL(EIG)) CALL XABORT('GNSYMG: ILL-CONDITIONED LOCAL BASIS (DECREASE LQ).')
      DO P=1,NQ
        DO Q=1,NQ
          GINV(P,Q)=SUM(VEC(P,:)*VEC(Q,:)/SQRT(EIG(:)))
        ENDDO
      ENDDO
      GSYM(:,:)=MATMUL(GINV(:,:),GSYM(:,:))
    ENDDO
  END SUBROUTINE GNSYMG

  SUBROUTINE GNJACO(N,A,V,EIG)
    !-----------------------------------------------------------------------
    !
    ! Purpose:
    !   Eigenvalues and eigenvectors of a symmetric matrix by the cyclic
    !   Jacobi method.
    !
    ! Parameters: input
    !   N       order of the matrix.
    !   A       symmetric matrix.
    !
    ! Parameters: output
    !   V       eigenvectors (columns).
    !   EIG     eigenvalues.
    !
    !-----------------------------------------------------------------------
    INTEGER, INTENT(IN) :: N
    DOUBLE PRECISION, INTENT(IN) :: A(N,N)
    DOUBLE PRECISION, INTENT(OUT) :: V(N,N),EIG(N)
    INTEGER :: I,P,Q,ISWEEP
    DOUBLE PRECISION :: B(N,N),OFF,THETA,T,C,S,TAU,BP(N),BQ(N),VP(N),VQ(N),APP,AQQ,APQ
    B(:,:)=A(:,:)
    V(:,:)=0.0D0
    DO I=1,N
      V(I,I)=1.0D0
    ENDDO
    DO ISWEEP=1,100
      OFF=0.0D0
      DO P=1,N-1
        DO Q=P+1,N
          OFF=OFF+B(P,Q)**2
        ENDDO
      ENDDO
      IF(OFF.LE.1.0D-30*SUM((/ (B(I,I)**2, I=1,N) /))) EXIT
      DO P=1,N-1
        DO Q=P+1,N
          APQ=B(P,Q)
          IF(ABS(APQ).LT.1.0D-300) CYCLE
          APP=B(P,P)
          AQQ=B(Q,Q)
          THETA=(AQQ-APP)/(2.0D0*APQ)
          T=SIGN(1.0D0,THETA)/(ABS(THETA)+SQRT(THETA*THETA+1.0D0))
          C=1.0D0/SQRT(T*T+1.0D0)
          S=T*C
          TAU=S/(1.0D0+C)
          BP(:)=B(:,P)
          BQ(:)=B(:,Q)
          B(:,P)=BP(:)-S*(BQ(:)+TAU*BP(:))
          B(:,Q)=BQ(:)+S*(BP(:)-TAU*BQ(:))
          B(P,:)=B(:,P)
          B(Q,:)=B(:,Q)
          B(P,P)=APP-T*APQ
          B(Q,Q)=AQQ+T*APQ
          B(P,Q)=0.0D0
          B(Q,P)=0.0D0
          VP(:)=V(:,P)
          VQ(:)=V(:,Q)
          V(:,P)=VP(:)-S*(VQ(:)+TAU*VP(:))
          V(:,Q)=VQ(:)+S*(VP(:)-TAU*VQ(:))
        ENDDO
      ENDDO
    ENDDO
    DO I=1,N
      EIG(I)=B(I,I)
    ENDDO
  END SUBROUTINE GNJACO

  INTEGER FUNCTION GNFNDS(NPATCH,PVTX,OMEGA,TOL)
    !-----------------------------------------------------------------------
    !
    ! Purpose:
    !   Find the spherical triangle of the symmetric tiling containing a
    !   direction (first patch found for a direction on a patch boundary).
    !
    ! Parameters: input
    !   NPATCH  number of patches.
    !   PVTX    unit vertices of each spherical triangle.
    !   OMEGA   direction (physical frame).
    !   TOL     tolerance.
    !
    !-----------------------------------------------------------------------
    INTEGER, INTENT(IN) :: NPATCH
    DOUBLE PRECISION, INTENT(IN) :: PVTX(3,3,NPATCH),OMEGA(3),TOL
    INTEGER :: K
    DOUBLE PRECISION :: S0,D1,D2,D3
    GNFNDS=0
    DO K=1,NPATCH
      IF(DOT_PRODUCT(OMEGA,PVTX(:,1,K)+PVTX(:,2,K)+PVTX(:,3,K)).LE.0.0D0) CYCLE
      S0=SIGN(1.0D0,DOT_PRODUCT(PVTX(:,1,K),GNCROS(PVTX(:,2,K),PVTX(:,3,K))))
      D1=S0*DOT_PRODUCT(OMEGA,GNCROS(PVTX(:,1,K),PVTX(:,2,K)))
      D2=S0*DOT_PRODUCT(OMEGA,GNCROS(PVTX(:,2,K),PVTX(:,3,K)))
      D3=S0*DOT_PRODUCT(OMEGA,GNCROS(PVTX(:,3,K),PVTX(:,1,K)))
      IF((D1.GE.-TOL).AND.(D2.GE.-TOL).AND.(D3.GE.-TOL)) THEN
        GNFNDS=K
        RETURN
      ENDIF
    ENDDO
    CALL XABORT('GNFNDS: UNABLE TO FIND THE PATCH CONTAINING A DIRECTION.')
  END FUNCTION GNFNDS

  SUBROUTINE GNPATB(NDIM,ITILE,IQTYP,IQORD,NQ,ILQ,IMQ,NG,NPT,XG,WG,SX,PMU,PPHI,PVTX,GSYM,WGT,OMP,BAS,RNRM)
    !-----------------------------------------------------------------------
    !
    ! Purpose:
    !   Quadrature over a patch and values of its orthonormal local basis
    !   at the quadrature points.
    !
    ! Parameters: input
    !   NDIM    number of spatial dimensions.
    !   ITILE   type of tiling.
    !   IQTYP   type of rule on the spherical triangles of the symmetric
    !           tilings (=1 Duffy product rule; =2 Xiao-Gimbutas rule).
    !   IQORD   order of this rule (=1 Duffy: number of Gauss-Legendre
    !           points per coordinate; =2 Xiao-Gimbutas: degree).
    !   NQ      number of local basis functions.
    !   ILQ     Legendre order of each local function.
    !   IMQ     azimuthal order of each local function.
    !   NG      number of Gauss-Legendre points per coordinate.
    !   NPT     number of quadrature points.
    !   XG      Gauss-Legendre base points.
    !   WG      Gauss-Legendre weights.
    !   SX      sign of the polar cosine in the patch.
    !   PMU     bounds in the polar cosine of the patch.
    !   PPHI    bounds in azimuth of the patch.
    !   PVTX    vertices of the patch (symmetric tiling).
    !   GSYM    orthonormalization matrix (symmetric tiling).
    !
    ! Parameters: output
    !   WGT     quadrature weights.
    !   OMP     quadrature directions (physical frame).
    !   BAS     orthonormal local basis at the quadrature points.
    !   RNRM    normalization factors of the stretched local basis (=1 for
    !           the symmetric tilings).
    !
    !-----------------------------------------------------------------------
    INTEGER, INTENT(IN) :: NDIM,ITILE,IQTYP,IQORD,NQ,ILQ(NQ),IMQ(NQ),NG,NPT,SX
    DOUBLE PRECISION, INTENT(IN) :: XG(NG),WG(NG),PMU(2),PPHI(2),PVTX(3,3),GSYM(NQ,NQ)
    DOUBLE PRECISION, INTENT(OUT) :: WGT(NPT),OMP(3,NPT),BAS(NQ,NPT),RNRM(NQ)
    INTEGER :: N,Q
    DOUBLE PRECISION :: Y(NQ),OMQ(3)
    IF(GNISYM(ITILE)) THEN
      CALL GNQSYM(IQTYP,IQORD,NPT,PVTX,WGT,OMP)
      DO N=1,NPT
        CALL GNSYMR(NQ,PVTX,OMP(:,N),Y)
        BAS(:,N)=MATMUL(GSYM(:,:),Y(:))
      ENDDO
      RNRM(:)=1.0D0
    ELSE
      CALL GNQPAT(NDIM,NG,NPT,XG,WG,PMU,PPHI,WGT,OMP)
      DO N=1,NPT
        OMQ(:)=OMP(:,N)
        CALL GNLOCB(NDIM,NQ,ILQ,IMQ,SX,PMU,PPHI,OMQ,BAS(:,N))
        OMP(:,N)=GNT2P(ITILE,OMQ)
      ENDDO
      DO Q=1,NQ
        RNRM(Q)=1.0D0/SQRT(SUM(WGT(:)*BAS(Q,:)**2))
        BAS(Q,:)=BAS(Q,:)*RNRM(Q)
      ENDDO
    ENDIF
  END SUBROUTINE GNPATB

  SUBROUTINE GNPEVB(NDIM,ITILE,NQ,ILQ,IMQ,SX,PMU,PPHI,PVTX,GSYM,RNRM,OMEGA,B)
    !-----------------------------------------------------------------------
    !
    ! Purpose:
    !   Values of the orthonormal local basis of a patch at a direction
    !   given in the physical frame.
    !
    ! Parameters: input
    !   NDIM    number of spatial dimensions.
    !   ITILE   type of tiling.
    !   NQ      number of local basis functions.
    !   ILQ     Legendre order of each local function.
    !   IMQ     azimuthal order of each local function.
    !   SX      sign of the polar cosine in the patch.
    !   PMU     bounds in the polar cosine of the patch.
    !   PPHI    bounds in azimuth of the patch.
    !   PVTX    vertices of the patch (symmetric tilings).
    !   GSYM    orthonormalization matrix (symmetric tilings).
    !   RNRM    normalization factors (other tilings).
    !   OMEGA   direction (physical frame).
    !
    ! Parameters: output
    !   B       values of the orthonormal local basis.
    !
    !-----------------------------------------------------------------------
    INTEGER, INTENT(IN) :: NDIM,ITILE,NQ,ILQ(NQ),IMQ(NQ),SX
    DOUBLE PRECISION, INTENT(IN) :: PMU(2),PPHI(2),PVTX(3,3),GSYM(NQ,NQ),RNRM(NQ),OMEGA(3)
    DOUBLE PRECISION, INTENT(OUT) :: B(NQ)
    DOUBLE PRECISION :: Y(NQ)
    IF(GNISYM(ITILE)) THEN
      CALL GNSYMR(NQ,PVTX,OMEGA,Y)
      B(:)=MATMUL(GSYM(:,:),Y(:))
    ELSE
      CALL GNLOCB(NDIM,NQ,ILQ,IMQ,SX,PMU,PPHI,GNP2T(ITILE,OMEGA),B)
      B(:)=B(:)*RNRM(:)
    ENDIF
  END SUBROUTINE GNPEVB

  SUBROUTINE GNQPAT(NDIM,NG,NPT,XG,WG,PMU,PPHI,WGT,OMQ)
    !-----------------------------------------------------------------------
    !
    ! Purpose:
    !   Product quadrature over a patch.
    !
    ! Parameters: input
    !   NDIM    number of spatial dimensions.
    !   NG      number of Gauss-Legendre points per coordinate.
    !   NPT     number of quadrature points.
    !   XG      Gauss-Legendre base points.
    !   WG      Gauss-Legendre weights.
    !   PMU     bounds in mu of the patch.
    !   PPHI    bounds in azimuth of the patch.
    !
    ! Parameters: output
    !   WGT     quadrature weights.
    !   OMQ     quadrature directions.
    !
    !-----------------------------------------------------------------------
    INTEGER, INTENT(IN) :: NDIM,NG,NPT
    DOUBLE PRECISION, INTENT(IN) :: XG(NG),WG(NG),PMU(2),PPHI(2)
    DOUBLE PRECISION, INTENT(OUT) :: WGT(NPT),OMQ(3,NPT)
    INTEGER :: I,J,N
    DOUBLE PRECISION :: DMU,DPHI,MU,PHI,ST
    DMU=PMU(2)-PMU(1)
    DPHI=PPHI(2)-PPHI(1)
    N=0
    DO I=1,NG
      MU=PMU(1)+0.5D0*DMU*(XG(I)+1.0D0)
      ST=SQRT(MAX(0.0D0,1.0D0-MU*MU))
      IF(NDIM.EQ.1) THEN
        N=N+1
        WGT(N)=0.5D0*DMU*WG(I)
        OMQ(:,N)=(/ MU, ST, 0.0D0 /)
      ELSE
        DO J=1,NG
          N=N+1
          PHI=PPHI(1)+0.5D0*DPHI*(XG(J)+1.0D0)
          WGT(N)=0.25D0*DMU*DPHI*WG(I)*WG(J)
          OMQ(:,N)=(/ MU, ST*COS(PHI), ST*SIN(PHI) /)
        ENDDO
      ENDIF
    ENDDO
    IF(N.NE.NPT) CALL XABORT('GNQPAT: INCONSISTENT NUMBER OF POINTS.')
  END SUBROUTINE GNQPAT

  SUBROUTINE GNNORM(NDIM,NG,NPT,XG,WG,NQ,ILQ,IMQ,SX,PMU,PPHI,RNRM)
    !-----------------------------------------------------------------------
    !
    ! Purpose:
    !   Normalization factors of the local basis over a patch.
    !
    ! Parameters: input
    !   NDIM    number of spatial dimensions.
    !   NG      number of Gauss-Legendre points per coordinate.
    !   NPT     number of quadrature points.
    !   XG      Gauss-Legendre base points.
    !   WG      Gauss-Legendre weights.
    !   NQ      number of local basis functions.
    !   ILQ     Legendre order of each local function.
    !   IMQ     azimuthal order of each local function.
    !   SX      sign of mu in the patch.
    !   PMU     bounds in mu of the patch.
    !   PPHI    bounds in azimuth of the patch.
    !
    ! Parameters: output
    !   RNRM    normalization factors.
    !
    !-----------------------------------------------------------------------
    INTEGER, INTENT(IN) :: NDIM,NG,NPT,NQ,ILQ(NQ),IMQ(NQ),SX
    DOUBLE PRECISION, INTENT(IN) :: XG(NG),WG(NG),PMU(2),PPHI(2)
    DOUBLE PRECISION, INTENT(OUT) :: RNRM(NQ)
    INTEGER :: N
    DOUBLE PRECISION :: WGT(NPT),OMQ(3,NPT),B(NQ)
    CALL GNQPAT(NDIM,NG,NPT,XG,WG,PMU,PPHI,WGT,OMQ)
    RNRM(:)=0.0D0
    DO N=1,NPT
      CALL GNLOCB(NDIM,NQ,ILQ,IMQ,SX,PMU,PPHI,OMQ(:,N),B)
      RNRM(:)=RNRM(:)+WGT(N)*B(:)**2
    ENDDO
    RNRM(:)=1.0D0/SQRT(RNRM(:))
  END SUBROUTINE GNNORM

  SUBROUTINE GNCHOL(N,A,IER)
    !-----------------------------------------------------------------------
    !
    ! Purpose:
    !   Cholesky test of positive definiteness of a symmetric matrix.
    !
    ! Parameters: input
    !   N       order of the matrix.
    !
    ! Parameters: input/output
    !   A       symmetric matrix (destroyed).
    !
    ! Parameters: output
    !   IER     =0 if the matrix is positive definite.
    !
    !-----------------------------------------------------------------------
    INTEGER, INTENT(IN) :: N
    DOUBLE PRECISION, INTENT(INOUT) :: A(N,N)
    INTEGER, INTENT(OUT) :: IER
    INTEGER :: I,J
    IER=0
    DO J=1,N
      A(J,J)=A(J,J)-DOT_PRODUCT(A(J,1:J-1),A(J,1:J-1))
      IF(A(J,J).LE.0.0D0) THEN
        IER=J
        RETURN
      ENDIF
      A(J,J)=SQRT(A(J,J))
      DO I=J+1,N
        A(I,J)=(A(I,J)-DOT_PRODUCT(A(I,1:J-1),A(J,1:J-1)))/A(J,J)
      ENDDO
    ENDDO
  END SUBROUTINE GNCHOL

END MODULE GNBAS_MOD
