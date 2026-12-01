!-----------------------------------------------------------------------
!
! Purpose:
!   Recover the geometry and build the tracking information of the
!   angular discontinuous Galerkin (GN) method in 1D slab, 2D/3D Cartesian
!   and 2D/3D hexagonal geometries.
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
MODULE GNTRK_MOD

  USE GANLIB
  USE GNBAS_MOD
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: GNTRK

  INTEGER, PARAMETER :: NSTATE=40,IOUT=6
  ! Maximum order of the cell linear systems
  INTEGER, PARAMETER :: MAXSYS=400

CONTAINS

  SUBROUTINE GNTRK(MAXPTS,IPTRK,IPGEOM,IMPX,ISCHM,IELEM,INSB,LGN,LQ,NV,ISCAT,ITILE,LIVO,ICL1,ICL2,NSTART, &
  & MAXIT,EPSI,LBIHET,LFIXUP,NMPI,NFOU,LDSA,NSDSA,IELEMSA,ISOLVSA,ISPLH,MCACHE,MANDE,MCELL,IQTYP,IQORD)
    !-----------------------------------------------------------------------
    !
    ! Purpose:
    !   Recover the geometry and build the GN tracking information.
    !
    ! Parameters: input
    !   MAXPTS  allocated storage for arrays of dimension NEL.
    !   IPTRK   L_TRACK pointer to the tracking information.
    !   IPGEOM  L_GEOM pointer to the geometry.
    !   IMPX    print flag.
    !   ISCHM   method of spatial discretisation:
    !           =1 High-Order Diamond Differencing (HODD) - default;
    !           =2 Discontinuous Galerkin finite element method (DG).
    !   IELEM   measure of order of the spatial approximation polynomial:
    !           =1 constant - default for HODD;
    !           =2 linear - default for DG;
    !           >3 higher orders.
    !   INSB    group vectorization flag (=0/1 group vectorization off/on).
    !   LGN     order of the global spherical harmonics expansion.
    !   LQ      order of the patch-local angular basis.
    !   NV      number of subdivisions of the angular tiling.
    !   ISCAT   number of Legendre orders of the scattering source.
    !   ITILE   type of tiling (=1 polar-anchored; =2 symmetric; =3 hexagonal;
    !           =4 hexagonal symmetric).
    !   LIVO    flag to enable Livolant acceleration.
    !   ICL1    number of free iterations with Livolant acceleration.
    !   ICL2    number of accelerated iterations with Livolant acceleration.
    !   NSTART  restarts the GMRES method every NSTART iterations.
    !   MAXIT   maximum number of inner iterations.
    !   EPSI    convergence criterion on inner iterations.
    !   LBIHET  double heterogeneity flag.
    !   LFIXUP  flag to enable negative flux fixup.
    !   NMPI    number of MPI processes (information for WYVERN).
    !   NFOU    number of frequencies in the 1D Fourier analysis.
    !   LDSA    flag to enable the diffusion synthetic acceleration.
    !   NSDSA   number of inner iterations without DSA between two DSA
    !           corrections.
    !   IELEMSA (order+1) of the spatial approximation of the DSA.
    !   ISOLVSA solver used for the DSA (=1 BIVAC; =2 TRIVAC).
    !   ISPLH   splitting index of the lozenges (hexagonal geometries).
    !   MCACHE  memory (MB) available for the inverses of the cell matrices
    !           (=0 to solve the cell systems by Gaussian elimination).
    !   MANDE   depth of the Anderson acceleration (=0 if not used).
    !   MCELL   number of elements per axis in a macro-cell of the KBA
    !           wavefront sweep (=0 if not used).
    !   IQTYP   type of rule on the spherical triangles of the symmetric
    !           tilings (=1 Duffy product rule; =2 Xiao-Gimbutas rule).
    !   IQORD   order of this rule (=1 Duffy: number of Gauss-Legendre
    !           points per coordinate; =2 Xiao-Gimbutas: degree).
    !
    !-----------------------------------------------------------------------
    TYPE(C_PTR), INTENT(IN) :: IPTRK,IPGEOM
    INTEGER, INTENT(IN) :: MAXPTS,IMPX,ISCHM,IELEM,INSB,LGN,LQ,NV,ISCAT,ITILE,ICL1,ICL2,NSTART,MAXIT,NMPI,NFOU, &
    & NSDSA,IELEMSA,ISOLVSA,ISPLH,MCACHE,MANDE,MCELL,IQTYP,IQORD
    LOGICAL, INTENT(IN) :: LIVO,LBIHET,LFIXUP,LDSA
    REAL, INTENT(IN) :: EPSI
    ! LOCAL VARIABLES
    CHARACTER(LEN=131) :: HSMG
    LOGICAL :: ILK,LHEX
    INTEGER :: ISTATE(NSTATE),IGP(NSTATE),NCODE(6),ICODE(6),ITYPE,IHEX,IR,LX,LY,LZ,NEL,ISPLTH,ISPLTL,NDIM, &
    & NSCT,NQ,NPATCH,NM,NMX,LL4,NUN,I,J,K,IEL,P,NLIN,IND,IDIAG,IFACE,NHEX,ILOZ,LOZSWP(3,6)
    REAL :: SIDE,ZCODE(6),PX,XLEN,DET
    INTEGER, ALLOCATABLE, DIMENSION(:) :: MAT,IDL,ISPLX,ISPLY,ISPLZ,IL,IM,ILQ,IMQ
    INTEGER, ALLOCATABLE, DIMENSION(:,:) :: ISGN,MRM,COORDMAP,MRMH
    INTEGER, ALLOCATABLE, DIMENSION(:,:,:) :: KEYANI,ISGH
    INTEGER, ALLOCATABLE, DIMENSION(:) :: IHSEC
    REAL, ALLOCATABLE, DIMENSION(:) :: VOL,XXX,YYY,ZZZ,DELX,DELY,DELZ,WX,CST
    DOUBLE PRECISION, ALLOCATABLE, DIMENSION(:,:) :: PMU,PPHI,RNRM
    DOUBLE PRECISION, ALLOCATABLE, DIMENSION(:,:,:) :: PVTX,GSYM
    DOUBLE PRECISION, ALLOCATABLE, DIMENSION(:,:,:) :: MLL,MLLF
    DOUBLE PRECISION, ALLOCATABLE, DIMENSION(:,:,:,:) :: DMAT,RFL,NXH,NYH,RFLH
    LOGICAL :: LRAD
    INTEGER :: NRINGS,NCOLH
    CHARACTER(LEN=4), PARAMETER :: HAXIS(3)=(/ 'X', 'Y', 'Z' /)
    !----
    ! PARAMETER VALIDATION
    !----
    CALL LCMGET(IPGEOM,'STATE-VECTOR',ISTATE)
    ITYPE=ISTATE(1)
    IF(ISTATE(9).NE.0) CALL XABORT('GNTRK: DISCRETIZATION NOT AVAILABLE (SPLIT CELLS).')
    IF((ITYPE.NE.2).AND.(ITYPE.NE.5).AND.(ITYPE.NE.7).AND.(ITYPE.NE.8).AND.(ITYPE.NE.9)) THEN
      CALL XABORT('GNTRK: ONLY 1D SLAB (CAR1D), 2D/3D CARTESIAN (CAR2D, CAR3D) AND 2D/3D HEXAGONAL (HEX, HEXZ) '// &
      & 'GEOMETRIES ARE AVAILABLE.')
    ENDIF
    LHEX=(ITYPE.EQ.8).OR.(ITYPE.EQ.9)
    IF((ISCHM.NE.1).AND.(ISCHM.NE.2)) THEN
      CALL XABORT('GNTRK: ONLY HODD (SCHM 1) AND DG (SCHM 2) SPATIAL SCHEMES ARE AVAILABLE.')
    ENDIF
    IF(IELEM.LT.1) CALL XABORT('GNTRK: INVALID SPATIAL ORDER.')
    IF(LHEX) THEN
      ! EACH PATCH MUST LIE IN A SEXTANT OF THE XY PLANE
      IF((ITILE.NE.3).AND.(ITILE.NE.4)) CALL XABORT('GNTRK: A HEXAGONAL TILING IS REQUIRED IN HEXAGONAL GEOMETRY.')
      IF(ISPLH.LT.1) CALL XABORT('GNTRK: INVALID LOZENGE SPLITTING (SPLITL).')
      IF(LDSA) CALL XABORT('GNTRK: SYNTHETIC ACCELERATION NOT AVAILABLE IN HEXAGONAL GEOMETRY.')
      IF(LBIHET) CALL XABORT('GNTRK: DOUBLE HETEROGENEITY NOT AVAILABLE IN HEXAGONAL GEOMETRY.')
      IF(MCELL.GT.0) CALL XABORT('GNTRK: KBA SWEEP NOT AVAILABLE IN HEXAGONAL GEOMETRY.')
    ELSE
      ! EACH PATCH MUST LIE IN AN OCTANT
      IF((ITILE.NE.1).AND.(ITILE.NE.2)) CALL XABORT('GNTRK: THE HEXAGONAL TILINGS ARE NOT AVAILABLE IN CARTESIAN GEOMETRY.')
    ENDIF
    IF((LGN.LT.0).OR.(LQ.LT.0).OR.(LQ.GT.LGN)) CALL XABORT('GNTRK: INVALID GN ORDERS.')
    IF(NV.LT.1) CALL XABORT('GNTRK: INVALID NUMBER OF SUBDIVISIONS.')
    IF((ISCAT.LT.1).OR.(ISCAT.GT.LGN+1)) CALL XABORT('GNTRK: INVALID SCAT VALUE.')
    IF(LDSA) THEN
      IF((ISOLVSA.NE.1).AND.(ISOLVSA.NE.2)) CALL XABORT('GNTRK: UNDEFINED SOLVER OPTION FOR SYNTHETIC ACCELERATION.')
      IF((ISOLVSA.EQ.1).AND.(ITYPE.EQ.7)) CALL XABORT('GNTRK: SYNTHETIC ACCELERATION WITH BIVAC NOT AVAILABLE IN 3D.')
      IF(IELEMSA.LT.1) CALL XABORT('GNTRK: INVALID SPATIAL ORDER FOR SYNTHETIC ACCELERATION.')
      IF(NSDSA.LT.0) CALL XABORT('GNTRK: NON-NEGATIVE NUMBER OF ITERATIONS EXPECTED FOR SYNTHETIC ACCELERATION.')
    ENDIF
    !----
    ! RECOVER THE GEOMETRY
    !----
    ALLOCATE(MAT(MAXPTS),XXX(MAXPTS+1),YYY(MAXPTS+1),ZZZ(MAXPTS+1))
    ALLOCATE(ISPLX(MAXPTS),ISPLY(MAXPTS),ISPLZ(MAXPTS))
    CALL READ3D(MAXPTS,MAXPTS,MAXPTS,MAXPTS,IPGEOM,IHEX,IR,ILK,SIDE,XXX,YYY,ZZZ,IMPX,LX,LY,LZ,MAT,NEL,NCODE, &
    & ICODE,ZCODE,ISPLX,ISPLY,ISPLZ,ISPLTH,ISPLTL)
    DEALLOCATE(ISPLZ,ISPLY,ISPLX)
    IF(LX*LY*LZ.GT.MAXPTS) THEN
      WRITE(HSMG,'("GNTRK: MAXPTS SHOULD BE INCREASED FROM",I7," TO",I7)') MAXPTS,LX*LY*LZ
      CALL XABORT(HSMG)
    ENDIF
    !----
    ! UNFOLD THE DOMAIN IN DIAGONAL SYMMETRY CASES (SAME AS SNTRK)
    !----
    IDIAG=0
    IF((ITYPE.NE.2).AND.(.NOT.LHEX)) CALL GNDIAG(ITYPE,LX,LY,LZ,NEL,NCODE,ICODE,ZCODE,MAT,IDIAG)
    ! THE BIVAC OR TRIVAC TRACKING OF THE DSA IS BUILT ON THE FOLDED DOMAIN
    IF(LDSA.AND.(IDIAG.EQ.1)) CALL XABORT('GNTRK: SYNTHETIC ACCELERATION NOT AVAILABLE WITH DIAG SYMMETRIES.')
    IF(IMPX.GT.5) THEN
      WRITE(IOUT,'(/" GNTRK: NCODE=",6I4/8X,"ICODE=",6I4)') NCODE(:),ICODE(:)
      WRITE(IOUT,'(/" GNTRK: MAT="/(1X,20I6))') MAT(:LX*LY*LZ)
    ENDIF
    !----
    ! DIMENSIONS
    !----
    SELECT CASE(ITYPE)
    CASE(2)
      NDIM=1
      LY=1
      LZ=1
    CASE(5)
      NDIM=2
      LZ=1
    CASE(8)
      NDIM=2
      LY=1
      LZ=1
    CASE(9)
      NDIM=3
      LY=1
    CASE DEFAULT
      NDIM=3
    END SELECT
    IF((NFOU.GT.0).AND.(NDIM.NE.1)) CALL XABORT('GNTRK: THE FOURIER ANALYSIS (FOUR) IS AVAILABLE IN 1D ONLY.')
    ! THE TRIVAC TRACKING OF A SINGLE CELL HAS NO SYSTEM MATRIX
    IF(LDSA.AND.(ISOLVSA.EQ.2).AND.(LX*LY*LZ.EQ.1)) CALL XABORT('GNTRK: SYNTHETIC ACCELERATION WITH TRIVAC '// &
    & 'NOT AVAILABLE FOR A SINGLE CELL.')
    NHEX=0
    IF(LHEX) THEN
      IF(MOD(LX,3*ISPLH**2).NE.0) CALL XABORT('GNTRK: INVALID NUMBER OF LOZENGES.')
      NHEX=LX/(3*ISPLH**2)
    ENDIF
    NSCT=GNNSCT(NDIM,LGN+1)
    NQ=GNNQ(NDIM,LQ)
    NPATCH=GNNPAT(NDIM,NV,ITILE)
    NM=IELEM**NDIM
    NMX=IELEM**(NDIM-1)
    IF(NM*NQ.GT.MAXSYS) THEN
      WRITE(HSMG,'("GNTRK: ORDER OF THE CELL LINEAR SYSTEMS (=",I6,") IS TOO LARGE (LIMIT IS ",I4,").")') &
      & NM*NQ,MAXSYS
      CALL XABORT(HSMG)
    ENDIF
    !----
    ! BOUNDARY CONDITIONS
    !----
    LRAD=.FALSE.
    IF(LHEX) THEN
      ! THE RADIAL BOUNDARY IS DESCRIBED BY NCODE(1): VOID, ALBE (NCODE(1)=1
      ! WITH THE ALBEDO IN ZCODE(1)) OR REFL (NCODE(1)=2)
      IF((NCODE(1).NE.1).AND.(NCODE(1).NE.2)) CALL XABORT('GNTRK: ONLY VOID, ALBE AND REFL RADIAL BOUNDARY '// &
      & 'CONDITIONS ARE AVAILABLE IN HEXAGONAL GEOMETRY.')
      IF(ICODE(1).NE.0) CALL XABORT('GNTRK: PHYSICAL ALBEDOS ARE NOT AVAILABLE ON THE RADIAL BOUNDARY OF A '// &
      & 'HEXAGONAL GEOMETRY.')
      IF(NCODE(1).EQ.2) ZCODE(1)=1.0
      LRAD=(ZCODE(1).NE.0.0)
    ENDIF
    DO IFACE=1,2*NDIM
      I=IFACE
      ! HEXAGONAL GEOMETRIES: Z FACES ONLY
      IF(LHEX.AND.(IFACE.LE.4)) CYCLE
      SELECT CASE(NCODE(I))
      CASE(1,6)
        ! VACUUM WITH ALBEDO ZCODE(I)
      CASE(2)
        ZCODE(I)=1.0
      CASE(4)
        ZCODE(I)=1.0
      CASE(3)
        CALL XABORT('GNTRK: UNABLE TO UNFOLD A DIAGONAL BOUNDARY CONDITION.')
      CASE DEFAULT
        CALL XABORT('GNTRK: BOUNDARY CONDITION NOT AVAILABLE (SYME OR ZERO).')
      END SELECT
    ENDDO
    DO I=1,NDIM
      IF(LHEX.AND.(I.LT.3)) CYCLE
      IF((NCODE(2*I-1).EQ.4).NEQV.(NCODE(2*I).EQ.4)) CALL XABORT('GNTRK: INVALID TRANSLATION BOUNDARY '// &
      & 'CONDITIONS ALONG AXIS '//HAXIS(I)//'.')
    ENDDO
    !----
    ! ANGULAR BASIS
    !----
    ALLOCATE(IL(NSCT),IM(NSCT),ILQ(NQ),IMQ(NQ),ISGN(3,NPATCH),MRM(NPATCH,NDIM),PMU(2,NPATCH),PPHI(2,NPATCH))
    ALLOCATE(MLL(NSCT,NQ,NPATCH),MLLF(NSCT,NQ,NPATCH),DMAT(NQ,NQ,NPATCH,NDIM),RFL(NQ,NQ,NPATCH,NDIM),RNRM(NQ,NPATCH))
    ALLOCATE(PVTX(3,3,NPATCH),GSYM(NQ,NQ,NPATCH))
    CALL GNMOMI(NDIM,LGN+1,NSCT,IL,IM)
    CALL GNBAS(IMPX,NDIM,NV,ITILE,IQTYP,IQORD,NSCT,NQ,NPATCH,IL,IM,ILQ,IMQ,ISGN,PMU,PPHI,PVTX,GSYM,MLL,MLLF,DMAT,MRM,RFL,RNRM)
    IF(LHEX) THEN
      ALLOCATE(NXH(NQ,NQ,3,NPATCH),NYH(NQ,NQ,3,NPATCH),ISGH(2,3,NPATCH),IHSEC(NPATCH))
      CALL GNTHEX(NDIM,NQ,NPATCH,SIDE,ISGN,PPHI,DMAT,NXH,NYH,ISGH,IHSEC)
    ENDIF
    !----
    ! SPATIAL CLOSURE RELATION (SAME AS SNT1DP)
    !----
    ALLOCATE(WX(IELEM+1),CST(IELEM))
    IF(ISCHM.EQ.1) THEN
      PX=1.0
    ELSE
      PX=0.0
    ENDIF
    IF(MOD(IELEM,2).EQ.1) THEN
      WX(1)=-PX
      WX(2:IELEM+1:2)=1.0+PX
      IF(IELEM.GE.2) WX(3:IELEM+1:2)=1.0-PX
    ELSE
      WX(1)=PX
      WX(2:IELEM+1:2)=1.0-PX
      IF(IELEM.GE.2) WX(3:IELEM+1:2)=1.0+PX
    ENDIF
    DO IEL=1,IELEM
      CST(IEL)=SQRT(2.0*REAL(IEL)-1.0)
    ENDDO
    !----
    ! MESH WIDTHS, VOLUMES AND UNKNOWNS
    !----
    ALLOCATE(DELX(LX),DELY(LY),DELZ(LZ),VOL(LX*LY*LZ),IDL(LX*LY*LZ))
    DELX(:)=1.0
    DELY(:)=1.0
    DELZ(:)=1.0
    IF(LHEX) THEN
      ! LOZENGE AREA (SAME AS SNTT2D AND SNTT3D)
      DET=SQRT(3.0)*(SIDE**2)/2.0
    ELSE
      DET=1.0
      DO I=1,LX
        DELX(I)=XXX(I+1)-XXX(I)
      ENDDO
    ENDIF
    IF((NDIM.GE.2).AND.(.NOT.LHEX)) THEN
      DO J=1,LY
        DELY(J)=YYY(J+1)-YYY(J)
      ENDDO
    ENDIF
    IF(NDIM.EQ.3) THEN
      DO K=1,LZ
        DELZ(K)=ZZZ(K+1)-ZZZ(K)
      ENDDO
    ENDIF
    NEL=LX*LY*LZ
    DO K=1,LZ
      DO J=1,LY
        DO I=1,LX
          IND=(K-1)*LX*LY+(J-1)*LX+I
          VOL(IND)=DET*DELX(I)*DELY(J)*DELZ(K)
          IDL(IND)=(IND-1)*NSCT*NM+1
        ENDDO
      ENDDO
    ENDDO
    LL4=NEL*NSCT*NM
    SELECT CASE(NDIM)
    CASE(1)
      NUN=LL4+NQ*NPATCH
    CASE(2)
      NUN=LL4+(LY*NMX+LX*NMX)*NQ*NPATCH
    CASE DEFAULT
      NUN=LL4+(LY*LZ+LX*LZ+LX*LY)*NMX*NQ*NPATCH
    END SELECT
    ! HEXAGONAL GEOMETRIES: NO RADIAL BOUNDARY UNKNOWNS (VOID BOUNDARY),
    ! Z-BOUNDARY UNKNOWNS IN 3D
    IF(ITYPE.EQ.8) NUN=LL4
    IF(ITYPE.EQ.9) NUN=LL4+LX*NMX*NQ*NPATCH
    ! ALBEDO OR REFLECTION ON THE RADIAL BOUNDARY: OUTGOING FLUXES OF THE
    ! THREE FAMILIES OF LINES OF FACES (NCOLH LINES PER FAMILY) STORED AT
    ! THE END OF THE UNKNOWNS
    IF(LRAD) THEN
      NRINGS=INT((SQRT(REAL((4*NHEX-1)/3))+1.)/2.)
      NCOLH=2*NRINGS-1
      NUN=NUN+3*NQ*NMX*ISPLH*NCOLH*LZ*NPATCH
    ENDIF
    IF(IMPX.GT.0) WRITE(IOUT,'(/" GNTRK: ORDER OF LINEAR SYSTEMS =",I10/8X,"NUMBER OF UNKNOWNS PER ENERGY GROUP =", &
    & I10/8X,"NUMBER OF ANGULAR PATCHES =",I8/8X,"NUMBER OF LOCAL ANGULAR FUNCTIONS PER PATCH =",I6/8X, &
    & "ORDER OF THE CELL LINEAR SYSTEMS =",I6)') LL4,NUN,NPATCH,NQ,NM*NQ
    IF(IMPX.GT.5) THEN
      WRITE(IOUT,'(/" GNTRK: REGION, MIXTURE, POINTER, VOLUME")')
      DO I=1,NEL
        WRITE(IOUT,'(1X,3I10,1P,E14.6)') I,MAT(I),IDL(I),VOL(I)
      ENDDO
    ENDIF
    !----
    ! SYNTHETIC ACCELERATION TRACKING INFORMATION (SAME AS SNTRK)
    !----
    IF(LDSA) CALL GNTDSA(MAXPTS,IPTRK,IPGEOM,IMPX,ITYPE,IELEMSA,ISOLVSA)
    !----
    ! SAVE THE STATE VECTOR
    !----
    IGP(:NSTATE)=0
    IGP(1)=NEL
    IGP(2)=NUN
    IF(ILK) THEN
      IGP(3)=0
    ELSE
      IGP(3)=1
    ENDIF
    IGP(4)=ISTATE(7)
    IGP(5)=1
    IGP(6)=ITYPE
    IGP(7)=NSCT
    IGP(8)=IELEM
    IGP(9)=NDIM
    IGP(10)=ISCHM
    IGP(11)=LL4
    IGP(12)=LX
    IGP(13)=LY
    IGP(14)=LZ
    IGP(15)=LGN
    IGP(16)=ISCAT
    IGP(17)=ITILE
    IF(LFIXUP) IGP(18)=1
    IGP(20)=NSTART
    IF(LDSA) IGP(19)=1
    IGP(21)=NSDSA
    IGP(22)=MAXIT
    IF(LIVO) IGP(23)=1
    IGP(24)=ICL1
    IF(MANDE.GT.0) THEN
      ! ANDERSON ACCELERATION: DEPTH IN IGP(24)
      IGP(23)=2
      IGP(24)=MANDE
    ENDIF
    IGP(25)=ICL2
    IF(LHEX) IGP(26)=ISPLH
    IGP(27)=INSB
    IGP(28)=MCELL
    IGP(29)=MCACHE
    IF(LBIHET) IGP(29)=0
    IGP(30)=IQTYP
    IGP(32)=NMPI
    IGP(33)=ISOLVSA
    IGP(34)=NFOU
    IGP(35)=1
    IGP(36)=IQORD
    IGP(37)=LQ
    IGP(38)=NV
    IGP(39)=NPATCH
    IF(LBIHET) IGP(40)=1
    CALL LCMPUT(IPTRK,'STATE-VECTOR',NSTATE,1,IGP)
    !----
    ! SAVE THE GENERAL TRACKING INFORMATION
    !----
    CALL LCMPUT(IPTRK,'MATCOD',NEL,1,MAT)
    CALL LCMPUT(IPTRK,'VOLUME',NEL,2,VOL)
    CALL LCMPUT(IPTRK,'KEYFLX',NEL,1,IDL)
    CALL LCMPUT(IPTRK,'NCODE',6,1,NCODE)
    CALL LCMPUT(IPTRK,'ICODE',6,1,ICODE)
    CALL LCMPUT(IPTRK,'ZCODE',6,2,ZCODE)
    CALL LCMPUT(IPTRK,'EPSI',1,2,EPSI)
    IF((NFOU.GT.0).AND.(NDIM.EQ.1)) THEN
      ! MESH INFORMATION FOR THE FOURIER ANALYSIS
      XLEN=XXX(LX+1)
      CALL LCMPUT(IPTRK,'XXX',LX+1,2,XXX)
      CALL LCMPUT(IPTRK,'XLEN',1,2,XLEN)
    ENDIF
    NLIN=NM
    ALLOCATE(KEYANI(NEL,NLIN,NSCT))
    DO IR=1,NEL
      DO IEL=1,NLIN
        DO P=1,NSCT
          KEYANI(IR,IEL,P)=IDL(IR)+(P-1)*NLIN+IEL-1
        ENDDO
      ENDDO
    ENDDO
    CALL LCMPUT(IPTRK,'KEYFLX$ANIS',NEL*NLIN*NSCT,1,KEYANI)
    DEALLOCATE(KEYANI)
    !----
    ! SAVE THE GN-SPECIFIC TRACKING INFORMATION
    !----
    CALL LCMPUT(IPTRK,'IL',NSCT,1,IL)
    CALL LCMPUT(IPTRK,'IM',NSCT,1,IM)
    CALL LCMPUT(IPTRK,'ILQ',NQ,1,ILQ)
    CALL LCMPUT(IPTRK,'IMQ',NQ,1,IMQ)
    CALL LCMPUT(IPTRK,'WX',IELEM+1,2,WX)
    CALL LCMPUT(IPTRK,'CST',IELEM,2,CST)
    CALL LCMPUT(IPTRK,'ISGN',3*NPATCH,1,ISGN)
    CALL LCMPUT(IPTRK,'PMU',2*NPATCH,4,PMU)
    CALL LCMPUT(IPTRK,'PPHI',2*NPATCH,4,PPHI)
    CALL LCMPUT(IPTRK,'MLL',NSCT*NQ*NPATCH,4,MLL)
    CALL LCMPUT(IPTRK,'MLLF',NSCT*NQ*NPATCH,4,MLLF)
    CALL LCMPUT(IPTRK,'RNRM',NQ*NPATCH,4,RNRM)
    IF(GNISYM(ITILE)) THEN
      CALL LCMPUT(IPTRK,'PVTX',9*NPATCH,4,PVTX)
      CALL LCMPUT(IPTRK,'GSYM',NQ*NQ*NPATCH,4,GSYM)
    ENDIF
    IF(.NOT.LHEX) CALL LCMPUT(IPTRK,'DELX',LX,2,DELX)
    CALL LCMPUT(IPTRK,'NX',NQ*NQ*NPATCH,4,DMAT(:,:,:,1))
    CALL LCMPUT(IPTRK,'MRMX',NPATCH,1,MRM(:,1))
    CALL LCMPUT(IPTRK,'RFLX',NQ*NQ*NPATCH,4,RFL(:,:,:,1))
    IF(NDIM.GE.2) THEN
      IF(.NOT.LHEX) CALL LCMPUT(IPTRK,'DELY',LY,2,DELY)
      CALL LCMPUT(IPTRK,'NY',NQ*NQ*NPATCH,4,DMAT(:,:,:,2))
      CALL LCMPUT(IPTRK,'MRMY',NPATCH,1,MRM(:,2))
      CALL LCMPUT(IPTRK,'RFLY',NQ*NQ*NPATCH,4,RFL(:,:,:,2))
    ENDIF
    IF(NDIM.EQ.3) THEN
      CALL LCMPUT(IPTRK,'DELZ',LZ,2,DELZ)
      CALL LCMPUT(IPTRK,'NZ',NQ*NQ*NPATCH,4,DMAT(:,:,:,3))
      CALL LCMPUT(IPTRK,'MRMZ',NPATCH,1,MRM(:,3))
      CALL LCMPUT(IPTRK,'RFLZ',NQ*NQ*NPATCH,4,RFL(:,:,:,3))
    ENDIF
    IF(LHEX) THEN
      !----
      ! HEXAGONAL GEOMETRIES: LOZENGE SWEEP ORDER, COORDINATE MAP AND
      ! STREAMING MATRICES OF THE LOZENGES (SAME AS SNTRK)
      !----
      ALLOCATE(COORDMAP(3,NHEX))
      COORDMAP(:,:)=0
      CALL SNTSFH(IMPX,ITYPE,NHEX,LZ,0,ISPLH,MAT,LOZSWP,COORDMAP)
      CALL LCMPUT(IPTRK,'LOZSWP',3*6,1,LOZSWP)
      CALL LCMPUT(IPTRK,'COORDMAP',3*NHEX,1,COORDMAP)
      CALL LCMPUT(IPTRK,'SIDE',1,2,SIDE)
      CALL LCMPUT(IPTRK,'NXH',NQ*NQ*3*NPATCH,4,NXH)
      CALL LCMPUT(IPTRK,'NYH',NQ*NQ*3*NPATCH,4,NYH)
      CALL LCMPUT(IPTRK,'ISGH',2*3*NPATCH,1,ISGH)
      CALL LCMPUT(IPTRK,'IHSEC',NPATCH,1,IHSEC)
      IF(LRAD) THEN
        ! MIRROR PATCHES AND REFLECTION MATRICES OF THE RADIAL BOUNDARY
        ALLOCATE(MRMH(NPATCH,3),RFLH(NQ,NQ,NPATCH,3))
        CALL GNRFLH(IMPX,NDIM,ITILE,IQTYP,IQORD,NQ,NPATCH,ILQ,IMQ,ISGN,PMU,PPHI,PVTX,GSYM,RNRM,MRMH,RFLH)
        CALL LCMPUT(IPTRK,'MRMH',NPATCH*3,1,MRMH)
        CALL LCMPUT(IPTRK,'RFLH',NQ*NQ*NPATCH*3,4,RFLH)
        DEALLOCATE(RFLH,MRMH)
      ENDIF
      IF(IMPX.GT.2) THEN
        WRITE(IOUT,'(/" GNTRK: PATCH, SECTOR, SIGNS OF THE LOZENGE DIRECTION COSINES")')
        DO K=1,NPATCH
          WRITE(IOUT,'(1X,2I6,3(2X,2I3))') K,IHSEC(K),((ISGH(I,ILOZ,K),I=1,2),ILOZ=1,3)
        ENDDO
      ENDIF
      DEALLOCATE(COORDMAP,IHSEC,ISGH,NYH,NXH)
    ENDIF
    !----
    ! SCRATCH STORAGE DEALLOCATION
    !----
    DEALLOCATE(GSYM,PVTX)
    DEALLOCATE(RNRM,RFL,DMAT,MLLF,MLL,PPHI,PMU,MRM,ISGN,IMQ,ILQ,IM,IL)
    DEALLOCATE(IDL,VOL,DELZ,DELY,DELX,CST,WX,ZZZ,YYY,XXX,MAT)
  END SUBROUTINE GNTRK

  SUBROUTINE GNTHEX(NDIM,NQ,NPATCH,SIDE,ISGN,PPHI,DMAT,NXH,NYH,ISGH,IHSEC)
    !-----------------------------------------------------------------------
    !
    ! Purpose:
    !   Build the streaming matrices of the GN method in the reference
    !   frames of the three lozenges of a hexagon.
    !
    ! Parameters: input
    !   NDIM    number of spatial dimensions.
    !   NQ      number of local angular functions per patch.
    !   NPATCH  number of patches.
    !   SIDE    side of the lozenges.
    !   ISGN    signs of the direction cosines in each patch.
    !   PPHI    bounds in azimuth (in the XY plane) of each patch (of
    !           the sextant containing the patch for ITILE=4).
    !   DMAT    streaming matrices along the X, Y (and Z) axes.
    !
    ! Parameters: output
    !   NXH     streaming matrices along the I axis of each lozenge.
    !   NYH     streaming matrices along the J axis of each lozenge.
    !   ISGH    signs of the effective direction cosines.
    !   IHSEC   sweeping sector (sextant in 2D, dodecant in 3D) of each
    !           patch, with the same numbering as in SNFH2D and SNFH3D.
    !
    !-----------------------------------------------------------------------
    INTEGER, INTENT(IN) :: NDIM,NQ,NPATCH,ISGN(3,NPATCH)
    REAL, INTENT(IN) :: SIDE
    DOUBLE PRECISION, INTENT(IN) :: PPHI(2,NPATCH),DMAT(NQ,NQ,NPATCH,NDIM)
    DOUBLE PRECISION, INTENT(OUT) :: NXH(NQ,NQ,3,NPATCH),NYH(NQ,NQ,3,NPATCH)
    INTEGER, INTENT(OUT) :: ISGH(2,3,NPATCH),IHSEC(NPATCH)
    ! LOCAL VARIABLES
    INTEGER :: K,ILOZ,IER
    DOUBLE PRECISION :: JAC(2,2,3),AAA,BBB,CCC,DDD,THETA,CX,CY,AUX(NQ,NQ)
    DOUBLE PRECISION, PARAMETER :: PI=3.141592653589793D0
    JAC=RESHAPE((/ 1.0D0, -SQRT(3.0D0), 1.0D0, SQRT(3.0D0), 2.0D0, 0.0D0, 1.0D0, SQRT(3.0D0), 2.0D0, 0.0D0, &
    & -1.0D0, SQRT(3.0D0) /), SHAPE(JAC))
    JAC=(DBLE(SIDE)/2.0D0)*JAC
    DO K=1,NPATCH
      THETA=0.5D0*(PPHI(1,K)+PPHI(2,K))
      IHSEC(K)=MIN(6,MAX(1,INT(THETA/(PI/3.0D0))+1))
      IF((NDIM.EQ.3).AND.(ISGN(3,K).LT.0)) IHSEC(K)=IHSEC(K)+6
      CX=COS(THETA)
      CY=SIN(THETA)
      DO ILOZ=1,3
        AAA=JAC(1,1,ILOZ)
        BBB=JAC(1,2,ILOZ)
        CCC=JAC(2,1,ILOZ)
        DDD=JAC(2,2,ILOZ)
        NXH(:,:,ILOZ,K)=DDD*DMAT(:,:,K,1)-BBB*DMAT(:,:,K,2)
        NYH(:,:,ILOZ,K)=-CCC*DMAT(:,:,K,1)+AAA*DMAT(:,:,K,2)
        ISGH(1,ILOZ,K)=INT(SIGN(1.0D0,DDD*CX-BBB*CY))
        ISGH(2,ILOZ,K)=INT(SIGN(1.0D0,-CCC*CX+AAA*CY))
        AUX(:,:)=DBLE(ISGH(1,ILOZ,K))*NXH(:,:,ILOZ,K)
        CALL GNCHOL(NQ,AUX,IER)
        IF(IER.NE.0) CALL XABORT('GNTHEX: A PATCH CROSSES A SEXTANT LINE (I AXIS OF A LOZENGE).')
        AUX(:,:)=DBLE(ISGH(2,ILOZ,K))*NYH(:,:,ILOZ,K)
        CALL GNCHOL(NQ,AUX,IER)
        IF(IER.NE.0) CALL XABORT('GNTHEX: A PATCH CROSSES A SEXTANT LINE (J AXIS OF A LOZENGE).')
      ENDDO
    ENDDO
  END SUBROUTINE GNTHEX

  SUBROUTINE GNDIAG(ITYPE,LX,LY,LZ,NEL,NCODE,ICODE,ZCODE,MAT,IDIAG)
    !-----------------------------------------------------------------------
    !
    ! Purpose:
    !   Unfold the domain in diagonal symmetry cases.
    !
    ! Parameters: input
    !   ITYPE   type of geometry.
    !   LX      number of elements along the X axis.
    !   LY      number of elements along the Y axis.
    !   LZ      number of elements along the Z axis.
    !
    ! Parameters: input/output
    !   NEL     number of elements.
    !   NCODE   types of boundary conditions.
    !   ICODE   albedo indices.
    !   ZCODE   albedos.
    !   MAT     mixture index of each element.
    !
    ! Parameters: output
    !   IDIAG   =1 if the domain is unfolded.
    !
    !-----------------------------------------------------------------------
    INTEGER, INTENT(IN) :: ITYPE,LX,LY,LZ
    INTEGER, INTENT(INOUT) :: NEL,NCODE(6),ICODE(6),MAT(*)
    REAL, INTENT(INOUT) :: ZCODE(6)
    INTEGER, INTENT(OUT) :: IDIAG
    INTEGER :: K,IX,IY,IZ,IOFF,NZ
    IDIAG=0
    NZ=1
    IF(ITYPE.EQ.7) NZ=LZ
    IF((NCODE(2).EQ.3).AND.(NCODE(3).EQ.3)) THEN
      IDIAG=1
      NCODE(3)=NCODE(1)
      NCODE(2)=NCODE(4)
      ZCODE(3)=ZCODE(1)
      ZCODE(2)=ZCODE(4)
      ICODE(3)=ICODE(1)
      ICODE(2)=ICODE(4)
      K=NEL
      DO IZ=NZ,1,-1
        IOFF=(IZ-1)*LX*LY
        DO IY=LY,1,-1
          DO IX=LX,IY+1,-1
            MAT(IOFF+(IY-1)*LX+IX)=MAT(IOFF+(IX-1)*LY+IY)
          ENDDO
          DO IX=IY,1,-1
            MAT(IOFF+(IY-1)*LX+IX)=MAT(K)
            K=K-1
          ENDDO
        ENDDO
      ENDDO
      NEL=LX*LY*NZ
      IF(K.NE.0) CALL XABORT('GNDIAG: UNABLE TO UNFOLD THE DOMAIN.')
    ELSE IF((NCODE(1).EQ.3).AND.(NCODE(4).EQ.3)) THEN
      IDIAG=1
      NCODE(1)=NCODE(3)
      NCODE(4)=NCODE(2)
      ZCODE(1)=ZCODE(3)
      ZCODE(4)=ZCODE(2)
      ICODE(1)=ICODE(3)
      ICODE(4)=ICODE(2)
      K=NEL
      DO IZ=NZ,1,-1
        IOFF=(IZ-1)*LX*LY
        DO IY=LY,1,-1
          DO IX=LX,IY,-1
            MAT(IOFF+(IY-1)*LX+IX)=MAT(K)
            K=K-1
          ENDDO
        ENDDO
      ENDDO
      DO IZ=1,NZ
        IOFF=(IZ-1)*LX*LY
        DO IY=1,LY
          DO IX=1,IY-1
            MAT(IOFF+(IY-1)*LX+IX)=MAT(IOFF+(IX-1)*LY+IY)
          ENDDO
        ENDDO
      ENDDO
      NEL=LX*LY*NZ
      IF(K.NE.0) CALL XABORT('GNDIAG: UNABLE TO UNFOLD THE DOMAIN.')
    ENDIF
  END SUBROUTINE GNDIAG

  SUBROUTINE GNTDSA(MAXPTS,IPTRK,IPGEOM,IMPX,ITYPE,IELEMSA,ISOLVSA)
    !-----------------------------------------------------------------------
    !
    ! Purpose:
    !   Build the BIVAC or TRIVAC tracking used by the diffusion synthetic
    !   acceleration (P1-SPN, Gauss-Legendre collocation, Raviart-Thomas
    !   elements, VOID boundary conditions of SN type) in directory 'DSA'.
    !
    ! Parameters: input
    !   MAXPTS  allocated storage for arrays of dimension NEL.
    !   IPTRK   L_TRACK pointer to the tracking information.
    !   IPGEOM  L_GEOM pointer to the geometry.
    !   IMPX    print flag.
    !   ITYPE   type of geometry.
    !   IELEMSA (order+1) of the spatial approximation of the DSA.
    !   ISOLVSA solver used for the DSA (=1 BIVAC; =2 TRIVAC).
    !
    !-----------------------------------------------------------------------
    TYPE(C_PTR), INTENT(IN) :: IPTRK,IPGEOM
    INTEGER, INTENT(IN) :: MAXPTS,IMPX,ITYPE,IELEMSA,ISOLVSA
    ! LOCAL VARIABLES
    INTEGER, PARAMETER :: ICOL=3,NLFSA=2,ISPN=1,ISCSA=1,NVD=1,NADI=2,ICHX=2,ISEG=0,IMPV=0
    IF(IMPX.GT.0) WRITE(IOUT,'(/" GNTRK: SYNTHETIC ACCELERATION INFORMATION FOLLOWS:")')
    CALL LCMSIX(IPTRK,'DSA',1)
    IF((ITYPE.EQ.7).OR.(ISOLVSA.EQ.2)) THEN
      CALL TRITRK(MAXPTS,IPTRK,IPGEOM,IMPX,IELEMSA,ICOL,ICHX,ISEG,IMPV,NLFSA,NVD,ISPN,ISCSA,NADI)
    ELSE
      CALL BIVTRK(MAXPTS,IPTRK,IPGEOM,IMPX,IELEMSA,ICOL,NLFSA,NVD,ISPN,ISCSA)
    ENDIF
    CALL LCMSIX(IPTRK,' ',2)
  END SUBROUTINE GNTDSA

END MODULE GNTRK_MOD
