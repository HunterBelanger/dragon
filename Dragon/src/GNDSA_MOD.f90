!
!-----------------------------------------------------------------------
!
! Purpose:
!   Diffusion synthetic acceleration (DSA) of the inner iterations of the
!   angular discontinuous Galerkin (GN) method, using a P1 simplified PN
!   correction computed by BIVAC (2D) or TRIVAC (1D, 2D and 3D).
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
MODULE GNDSA_MOD

  USE GANLIB
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: GNDSA

  INTEGER, PARAMETER :: IOUT=6,NSTATE=40

CONTAINS

  SUBROUTINE GNDSA(KPSYS,INCONV,NGIND,IPTRK,IMPX,NGEFF,NREG,NBMIX,NUN,NDIM,LX,LY,LZ,IELEM,NM,NMX,NQ,NSCT, &
  & NPATCH,ISGN,MLLF,MAT,VOL,KEYFLX,CST,ZCODE,FUNOLD,FUNKNO)
    !-----------------------------------------------------------------------
    !
    ! Purpose:
    !   Apply the synthetic acceleration correction to the GN unknown
    !   vector.
    !
    ! Parameters: input
    !   KPSYS   pointer to the assembly matrices.
    !   INCONV  energy group convergence flag (set to .FALSE. if converged).
    !   NGIND   energy group indices assign to the NGEFF set.
    !   IPTRK   pointer to the tracking (L_TRACK signature).
    !   IMPX    print flag (equal to zero for no print).
    !   NGEFF   number of energy groups processed in parallel.
    !   NREG    number of regions.
    !   NBMIX   number of mixtures.
    !   NUN     total number of unknowns in vector FUNKNO.
    !   NDIM    number of dimensions.
    !   LX      number of meshes along the X axis.
    !   LY      number of meshes along the Y axis.
    !   LZ      number of meshes along the Z axis.
    !   IELEM   (order+1) of the spatial approximation polynomial.
    !   NM      number of spatial moments per cell.
    !   NMX     number of spatial moments per cell face.
    !   NQ      number of patch-local angular functions.
    !   NSCT    number of spherical harmonics components of the flux.
    !   NPATCH  number of angular patches.
    !   ISGN    signs of the direction cosines in each patch.
    !   MLLF    moment-to-patch matrices.
    !   MAT     index-number of the mixture type assigned to each volume.
    !   VOL     volumes.
    !   KEYFLX  position of averaged flux elements in FUNKNO vector.
    !   CST     normalization constants of the Legendre polynomials.
    !   ZCODE   albedos.
    !   FUNOLD  GN unknown vector before the last transport sweep.
    !
    ! Parameters: input/output
    !   FUNKNO  GN unknown vector after the last transport sweep (IN) and
    !           with the DSA correction (OUT).
    !
    !-----------------------------------------------------------------------
    INTEGER, INTENT(IN) :: NGEFF,NGIND(NGEFF),IMPX,NREG,NBMIX,NUN,NDIM,LX,LY,LZ,IELEM,NM,NMX,NQ,NSCT,NPATCH, &
    & ISGN(3,NPATCH),MAT(NREG),KEYFLX(NREG)
    TYPE(C_PTR), INTENT(IN) :: KPSYS(NGEFF),IPTRK
    LOGICAL, INTENT(IN) :: INCONV(NGEFF)
    REAL, INTENT(IN) :: VOL(NREG),CST(IELEM),ZCODE(6),FUNOLD(NUN,NGEFF)
    DOUBLE PRECISION, INTENT(IN) :: MLLF(NSCT,NQ,NPATCH)
    REAL, INTENT(INOUT) :: FUNKNO(NUN,NGEFF)
    ! LOCAL VARIABLES
    INTEGER :: IPAR(NSTATE),ITYPE,ISOLVSA,NUNSA,IELEMSA,NLSA,IING,IR,IBM,IEL,IND,JND,ILONG,ITYLCM,LFLX,L1,L2, &
    & IBASE(3),NT(3,2),F,D,IT1,IT2,IFM,IE,K,IC(3),ISIDE,LT1,LT2,IOFF
    REAL :: SG
    DOUBLE PRECISION :: FHLF,FONE,DFLX
    INTEGER, ALLOCATABLE, DIMENSION(:) :: KEYSPN
    REAL, ALLOCATABLE, DIMENSION(:) :: SGAS
    REAL, ALLOCATABLE, DIMENSION(:,:) :: FUNSA,SUNSA,FUNHLF
    !----
    ! RECOVER THE DSA TRACKING INFORMATION
    !----
    CALL LCMGET(IPTRK,'STATE-VECTOR',IPAR)
    ISOLVSA=IPAR(33)
    ALLOCATE(KEYSPN(NREG))
    CALL LCMSIX(IPTRK,'DSA',1)
    CALL LCMGET(IPTRK,'KEYFLX',KEYSPN)
    CALL LCMGET(IPTRK,'STATE-VECTOR',IPAR)
    CALL LCMSIX(IPTRK,' ',2)
    IF(IPAR(1).NE.NREG) CALL XABORT('GNDSA: INVALID NREG (DSA).')
    NUNSA=IPAR(2)
    ITYPE=IPAR(6)
    IF((ITYPE.EQ.7).OR.(ISOLVSA.EQ.2)) THEN
      IELEMSA=IPAR(9)
    ELSE
      IELEMSA=IPAR(8)
    ENDIF
    NLSA=MIN(ABS(IELEMSA),IELEM)**NDIM
    !----
    ! COMPUTE THE SOURCE OF THE DSA EQUATION
    !----
    ALLOCATE(FUNSA(NUNSA,NGEFF),SUNSA(NUNSA,NGEFF),FUNHLF(NUN,NGEFF))
    FUNSA(:,:)=0.0
    SUNSA(:,:)=0.0
    DO IING=1,NGEFF
      IF(.NOT.INCONV(IING)) CYCLE
      IF(IMPX.GT.1) WRITE(IOUT,'(/" GNDSA: PROCESSING GROUP",I5," WITH GN/DSA.")') NGIND(IING)
      CALL LCMLEN(KPSYS(IING),'DRAGON-TXSC',ILONG,ITYLCM)
      IF(ILONG.NE.NBMIX+1) CALL XABORT('GNDSA: INVALID TXSC LENGTH.')
      CALL LCMLEN(KPSYS(IING),'DRAGON-S0XSC',ILONG,ITYLCM)
      ALLOCATE(SGAS(ILONG))
      CALL LCMGET(KPSYS(IING),'DRAGON-S0XSC',SGAS)
      DO IR=1,NREG
        IBM=MAT(IR)
        IF(IBM.LE.0) CYCLE
        DO IEL=1,NLSA
          IND=KEYFLX(IR)+IEL-1
          JND=KEYSPN(IR)+IEL-1
          ! BIVAC AND TRIVAC EXPECT VOLUME-INTEGRATED SOURCES
          SUNSA(JND,IING)=SUNSA(JND,IING)+VOL(IR)*SGAS(IBM+1)*(FUNKNO(IND,IING)-FUNOLD(IND,IING))
        ENDDO
      ENDDO
      DEALLOCATE(SGAS)
    ENDDO
    !----
    ! SOLVE THE SYNTHETIC ACCELERATION EQUATION WITH A P1-SPN METHOD
    !----
    CALL LCMSIX(IPTRK,'DSA',1)
    IF((ITYPE.EQ.7).OR.(ISOLVSA.EQ.2)) THEN
      CALL TRIFLV(KPSYS,INCONV,NGIND,IPTRK,IMPX,1,NGEFF,NREG,NUNSA,KEYSPN,FUNSA,SUNSA)
    ELSE
      CALL PNFLV(KPSYS,INCONV,NGIND,IPTRK,IMPX,1,NGEFF,NREG,NBMIX,NUNSA,MAT,VOL,KEYSPN,FUNSA,SUNSA)
    ENDIF
    CALL LCMSIX(IPTRK,' ',2)
    !----
    ! BOUNDARY FLUX LAYOUT: XNI(NQ,NMX,LY,LZ,NPATCH), XNJ(NQ,NMX,LX,LZ,NPATCH)
    ! AND XNK(NQ,NMX,LX,LY,NPATCH) STORED AFTER THE FLUX MOMENTS
    !----
    LFLX=NM*NSCT*LX*LY*LZ
    L1=NQ*NMX*LY*LZ*NPATCH
    L2=0
    IF(NDIM.GE.2) L2=NQ*NMX*LX*LZ*NPATCH
    IBASE(1)=LFLX
    IBASE(2)=LFLX+L1
    IBASE(3)=LFLX+L1+L2
    ! NUMBER OF CELLS ALONG THE TWO TANGENTIAL AXES OF EACH FACE
    NT(1,1)=LY
    NT(1,2)=LZ
    NT(2,1)=LX
    NT(2,2)=LZ
    NT(3,1)=LX
    NT(3,2)=LY
    DO IING=1,NGEFF
      IF(.NOT.INCONV(IING)) CYCLE
      FUNHLF(:,IING)=FUNKNO(:,IING)
      !----
      ! UPDATE THE FLUX MOMENTS
      !----
      DO IR=1,NREG
        IF(MAT(IR).LE.0) CYCLE
        IND=KEYFLX(IR)
        JND=KEYSPN(IR)
        ! ADDITIVE CORRECTION OF THE SPATIAL MOMENTS OF THE SCALAR FLUX
        DO IEL=1,NLSA
          FUNKNO(IND+IEL-1,IING)=FUNKNO(IND+IEL-1,IING)+FUNSA(JND+IEL-1,IING)
        ENDDO
      ENDDO
      !----
      ! CORRECT THE OUTGOING BOUNDARY FLUXES ON NON-VOID FACES
      !----
      DO F=1,2*NDIM
        IF(ZCODE(F).EQ.0.0) CYCLE
        D=(F+1)/2
        ISIDE=2*MOD(F+1,2)-1 ! -1 FOR THE LOWER FACE, +1 FOR THE UPPER FACE
        SG=REAL(ISIDE)
        LT1=1
        LT2=1
        IF(NDIM.GE.2) LT1=NT(D,1)
        IF(NDIM.EQ.3) LT2=NT(D,2)
        DO IT2=1,LT2
          DO IT1=1,LT1
            ! CELL ADJACENT TO THE FACE
            IR=GNDCEL(NDIM,LX,LY,LZ,D,ISIDE,IT1,IT2)
            IF(MAT(IR).LE.0) CYCLE
            IF(VOL(IR).EQ.0.0) CYCLE
            DO IFM=1,NMX
              ! VALUE OF THE SCALAR FLUX MOMENT ON THE FACE
              FHLF=0.0D0
              FONE=0.0D0
              DO IE=1,IELEM
                CALL GNDMOM(IELEM,D,IE,IFM,IC)
                IEL=IC(1)+IELEM*(IC(2)-1)+IELEM*IELEM*(IC(3)-1)
                IND=KEYFLX(IR)+IEL-1
                FHLF=FHLF+DBLE(SG**(IE-1))*DBLE(CST(IE))*DBLE(FUNHLF(IND,IING))
                FONE=FONE+DBLE(SG**(IE-1))*DBLE(CST(IE))*DBLE(FUNKNO(IND,IING))
              ENDDO
              DFLX=FONE-FHLF
              IF(DFLX.EQ.0.0D0) CYCLE
              ! PATCHES LEAVING THE DOMAIN THROUGH THIS FACE: ADD THE
              ! ISOTROPIC ANGULAR FLUX OF THE SCALAR FLUX CORRECTION
              DO K=1,NPATCH
                IF(ISGN(D,K).NE.ISIDE) CYCLE
                IOFF=IBASE(D)+NQ*((IFM-1)+NMX*((IT1-1)+LT1*((IT2-1)+LT2*(K-1))))
                FUNKNO(IOFF+1:IOFF+NQ,IING)=REAL(DBLE(FUNHLF(IOFF+1:IOFF+NQ,IING))+DFLX*MLLF(1,:,K))
              ENDDO
            ENDDO
          ENDDO
        ENDDO
      ENDDO
    ENDDO
    DEALLOCATE(FUNHLF,SUNSA,FUNSA,KEYSPN)
  END SUBROUTINE GNDSA

  INTEGER FUNCTION GNDCEL(NDIM,LX,LY,LZ,D,ISIDE,IT1,IT2)
    !-----------------------------------------------------------------------
    !
    ! Purpose:
    !   Return the index of the cell adjacent to a boundary face.
    !
    ! Parameters: input
    !   NDIM    number of dimensions.
    !   LX      number of meshes along the X axis.
    !   LY      number of meshes along the Y axis.
    !   LZ      number of meshes along the Z axis.
    !   D       axis normal to the face.
    !   ISIDE   =-1 lower face; =+1 upper face.
    !   IT1     index along the first tangential axis.
    !   IT2     index along the second tangential axis.
    !
    !-----------------------------------------------------------------------
    INTEGER, INTENT(IN) :: NDIM,LX,LY,LZ,D,ISIDE,IT1,IT2
    INTEGER :: I,J,K
    I=1
    J=1
    K=1
    SELECT CASE(D)
    CASE(1)
      IF(ISIDE.GT.0) I=LX
      IF(NDIM.GE.2) J=IT1
      IF(NDIM.EQ.3) K=IT2
    CASE(2)
      IF(ISIDE.GT.0) J=LY
      I=IT1
      IF(NDIM.EQ.3) K=IT2
    CASE DEFAULT
      IF(ISIDE.GT.0) K=LZ
      I=IT1
      J=IT2
    END SELECT
    GNDCEL=I+LX*(J-1)+LX*LY*(K-1)
  END FUNCTION GNDCEL

  SUBROUTINE GNDMOM(IELEM,D,IE,IFM,IC)
    !-----------------------------------------------------------------------
    !
    ! Purpose:
    !   Return the Legendre orders along each axis of the cell moment of
    !   order IE along axis D and of face moment IFM along the tangential
    !   axes.
    !
    ! Parameters: input
    !   IELEM   (order+1) of the spatial approximation polynomial.
    !   D       axis normal to the face.
    !   IE      Legendre order (plus one) along axis D.
    !   IFM     face spatial moment index.
    !
    ! Parameters: output
    !   IC      Legendre orders (plus one) along axes X, Y and Z.
    !
    !-----------------------------------------------------------------------
    INTEGER, INTENT(IN) :: IELEM,D,IE,IFM
    INTEGER, INTENT(OUT) :: IC(3)
    INTEGER :: T1,T2
    T1=MOD(IFM-1,IELEM)+1
    T2=(IFM-1)/IELEM+1
    SELECT CASE(D)
    CASE(1)
      IC(1)=IE
      IC(2)=T1
      IC(3)=T2
    CASE(2)
      IC(1)=T1
      IC(2)=IE
      IC(3)=T2
    CASE DEFAULT
      IC(1)=T1
      IC(2)=T2
      IC(3)=IE
    END SELECT
  END SUBROUTINE GNDMOM

END MODULE GNDSA_MOD
