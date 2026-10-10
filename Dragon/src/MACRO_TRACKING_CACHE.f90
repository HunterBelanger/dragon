!
!-----------------------------------------------------------------------
!
!Purpose:
! Persistent per-macro cache of tracking information used by EXCELP.
!
!Copyright:
! Copyright (C) 2026 Polytechnique Montreal.
!
!Author(s): D. Manzione
!
! In the multicell EXCELL calculation, MUSP repeatedly calls EXCELP for
! the same macro geometries over many energy groups and self-shielding
! iterations. The geometry, tracking header and individual track records
! remain unchanged.
!
! This module stores the complete tracking information for each macro
! after its first read. Subsequent EXCELP calls restore the same data
! from memory instead of rereading the sequential file.
!
! The cache is indexed by IMACRO and is valid only for the tracking file
! associated with the current workflow. The calling workflow must reset
! the cache before using a different tracking file and release it when
! the workflow is complete.
!
! The sequential tracking file requires cache entries to be populated in
! macro order during the first complete workflow traversal. A partially
! populated cache must not be reused with another tracking file.
!
!-----------------------------------------------------------------------
!
MODULE MACRO_TRACKING_CACHE
  USE GANLIB
  IMPLICIT NONE

CONTAINS

  SUBROUTINE MTC_INIT(IPTCH,NMACRO,IFTRAK,NREG_M,IMPX)
    !
    !-----------------------------------------------------------------------
    !
    !Purpose:
    ! Allocate the tracking cache for a workflow containing NMACRO macro
    ! geometries.
    !
    !Parameters: input
    ! IPTCH   pointer to the macro-geometry cache.
    ! NMACRO  number of macro-geometries with the surfacic multicell approximation.
    ! IFTRAK  unit number of the sequential binary tracking file.
    ! NREG_M  number of fluxes in each macro-geometry.
    ! IMPX    print flag
    !
    !-----------------------------------------------------------------------
    !
    !----
    !  Subroutine arguments
    !----
    TYPE(C_PTR), INTENT(IN) :: IPTCH
    INTEGER, INTENT(IN) :: NMACRO,IFTRAK,NREG_M(NMACRO),IMPX
    !----
    !  Local variables
    !----
    INTEGER, PARAMETER :: NSTATE=40
    INTEGER :: NCOMNT,NTRK,IFMT,NDIM,ISPEC,NREG,NSOUT,NALBG,NCOR,NANGL,MXSUB,MXSEG,&
               & IMACRO,NSCRP,IANG,IUN,JUN,ITRAK,IC,NITMA,ISTATE(NSTATE)
    REAL :: ASCRP
    DOUBLE PRECISION :: DANG0,DASCRP
    CHARACTER(LEN=4) :: CTRKT
    CHARACTER(LEN=80) :: COMENT
    CHARACTER(LEN=131) :: HSMG
    TYPE(C_PTR) :: JPTCH,KPTCH
    TYPE(C_PTR) MATALB_PTR,NSUB_PTR,NBSEG_PTR,NCOIL1_PTR
    TYPE(C_PTR) VOLSUR_PTR,WEIGHT_PTR
    TYPE(C_PTR) NUMERO_PTR
    TYPE(C_PTR) LENGTH_PTR
    !----
    !  Pointer arrays
    !----
    INTEGER, POINTER, DIMENSION(:) :: MATALB,NSUB,NBSEG,NCOIL1
    REAL, POINTER, DIMENSION(:) :: VOLSUR
    DOUBLE PRECISION, POINTER, DIMENSION(:) :: WEIGHT
    INTEGER, POINTER, DIMENSION(:,:) :: NUMERO
    DOUBLE PRECISION, POINTER, DIMENSION(:,:) :: LENGTH
    !
    IF(NMACRO.LE.0) RETURN
    IF(IMPX.GT.1) WRITE(6,'(46H MACRO_TRACKING_CACHE: READ THE TRACKING FILE.)')
    !
    JPTCH=LCMLID(IPTCH,'TRACK_CACHE',NMACRO)
    REWIND(IFTRAK)
    DO IMACRO=1,NMACRO
      KPTCH=LCMDIL(JPTCH,IMACRO)
      READ(IFTRAK) CTRKT,NCOMNT,NTRK,IFMT
      IF((CTRKT.NE.'$TRK').OR.(NCOMNT.LT.0).OR.(NTRK.EQ.0)) THEN
        CALL XABORT('MACRO_TRACKING_CACHE: INVALID TRACKING FILE')
      ENDIF
      DO IC=1,NCOMNT
        READ(IFTRAK) COMENT
      ENDDO
      READ(IFTRAK) NDIM,ISPEC,NREG,NSOUT,NALBG,NCOR,NANGL,MXSUB,MXSEG
      IF(NREG.NE.NREG_M(IMACRO)) THEN
        WRITE(HSMG,'(39HMACRO_TRACKING_CACHE: TRACKING FILE HAS,I5,8H ZONES. , &
        & 20HTRACKING OBJECT HAS ,I5,24H ZONES IN MACRO-GEOMETRY,I5,1H.)') NREG, &
        & NREG_M(IMACRO),IMACRO
        CALL XABORT(HSMG)
      ENDIF
      ISTATE(:NSTATE)=0
      ISTATE(1)=NTRK
      ISTATE(2)=IFMT
      ISTATE(3)=NDIM
      ISTATE(4)=ISPEC
      ISTATE(5)=NREG
      ISTATE(6)=NSOUT
      ISTATE(7)=NALBG
      ISTATE(8)=NCOR
      ISTATE(9)=NANGL
      ISTATE(10)=MXSUB
      ISTATE(11)=MXSEG
      CALL LCMPUT(KPTCH,'STATE-VECTOR',NSTATE,1,ISTATE)
      !
      ! Use pinning to avoid unnecessary copies
      VOLSUR_PTR=LCMARA(NREG+NSOUT+1)
      MATALB_PTR=LCMARA(NREG+NSOUT+1)
      NSUB_PTR=LCMARA(NTRK)
      NBSEG_PTR=LCMARA(NTRK)
      NCOIL1_PTR=LCMARA(NTRK)
      WEIGHT_PTR=LCMARA(2*NTRK)
      NUMERO_PTR=LCMARA(MXSEG*NTRK)
      LENGTH_PTR=LCMARA(2*MXSEG*NTRK)
      !
      CALL C_F_POINTER(VOLSUR_PTR,VOLSUR,(/ NREG+NSOUT+1 /))
      CALL C_F_POINTER(MATALB_PTR,MATALB,(/ NREG+NSOUT+1 /))
      CALL C_F_POINTER(NSUB_PTR,NSUB,(/ NTRK /))
      CALL C_F_POINTER(NBSEG_PTR,NBSEG,(/ NTRK /))
      CALL C_F_POINTER(NCOIL1_PTR,NCOIL1,(/ NTRK /))
      CALL C_F_POINTER(WEIGHT_PTR,WEIGHT,(/ NTRK /))
      CALL C_F_POINTER(NUMERO_PTR,NUMERO,(/ MXSEG,NTRK /))
      CALL C_F_POINTER(LENGTH_PTR,LENGTH,(/ MXSEG,NTRK /))
      !
      READ(IFTRAK) VOLSUR(:NREG+NSOUT+1)
      READ(IFTRAK) MATALB(:NREG+NSOUT+1)
      READ(IFTRAK) (NSCRP,JUN=1,NALBG)
      READ(IFTRAK) (ASCRP,JUN=1,NALBG)
      READ(IFTRAK) DANG0,(DASCRP,IUN=2,NDIM),((DASCRP,IUN=1,NDIM),JUN=2,NANGL)
      READ(IFTRAK) (DASCRP,JUN=1,NANGL)
      DO ITRAK=1,NTRK
        READ(IFTRAK) NSUB(ITRAK),NITMA,WEIGHT(ITRAK),IANG,NUMERO(:NITMA,ITRAK), &
        & LENGTH(:NITMA,ITRAK)
        IF(NSUB(ITRAK).NE.1) CALL XABORT('MACRO_TRACKING_CACHE: NSUB.NE.1.')
        NBSEG(ITRAK)=NITMA
        NCOIL1(ITRAK)=1
      ENDDO ! ITRAK
      !
      CALL LCMPUT(KPTCH,'DANG0',1,4,DANG0)
      CALL LCMPPD(KPTCH,'VOLSUR',NREG+NSOUT+1,2,VOLSUR_PTR)
      CALL LCMPPD(KPTCH,'MATALB',NREG+NSOUT+1,1,MATALB_PTR)
      CALL LCMPPD(KPTCH,'NSUB',NTRK,1,NSUB_PTR)
      CALL LCMPPD(KPTCH,'NBSEG',NTRK,1,NBSEG_PTR)
      CALL LCMPPD(KPTCH,'NCOIL1',NTRK,1,NCOIL1_PTR)
      CALL LCMPPD(KPTCH,'WEIGHT',NTRK,4,WEIGHT_PTR)
      CALL LCMPPD(KPTCH,'NUMERO',MXSEG*NTRK,1,NUMERO_PTR)
      CALL LCMPPD(KPTCH,'LENGTH',MXSEG*NTRK,4,LENGTH_PTR)
    ENDDO ! IMACRO
  END SUBROUTINE MTC_INIT
END MODULE MACRO_TRACKING_CACHE
