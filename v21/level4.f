      PROGRAM COMPLY

      IMPLICIT NONE

c ============================================================================
c COMPLY v2.1 - LEVEL 4 RADIONUCLIDE DOSE ASSESSMENT MODEL
c ============================================================================
c This program models atmospheric dispersion and radiological dose 
c calculations for radionuclide emissions from stack sources. It computes 
c air concentrations, environmental transfer, and resulting human doses 
c via multiple pathways (inhalation, immersion, ingestion, surface deposition).
c
c Key features:
c   - Gaussian plume dispersion model with buoyancy/momentum rise corrections
c   - Radioactive decay chain calculations for parent/progeny nuclides
c   - Multiple dose pathways: inhalation, immersion, surface, ingestion
c   - Ingestion via vegetables, milk, and meat
c   - Sector-based wind direction analysis
c ============================================================================

c ============================================================================
c DYNAMIC ARRAY DECLARATIONS - METEOROLOGICAL & STACK PARAMETERS
c ============================================================================
c These arrays store input parameters for each stack source and associated
c meteorological/geographic data

      REAL*8, ALLOCATABLE :: releaseht(:)           !stack height (m)
      REAL*8, ALLOCATABLE :: diameter(:)            !stack diameter (m)
      REAL*8, ALLOCATABLE :: flowrate(:)            !volumetric flow rate (m3/s)
      REAL*8, ALLOCATABLE :: stacktemp(:)           !stack temperature (C)
      REAL*8, ALLOCATABLE :: bldheight(:)           !building height (m)
      REAL*8, ALLOCATABLE :: bldwidth(:)            !building width (m)
      REAL*8, ALLOCATABLE :: distancemei(:)         !distance between source and max exposed individual (m)
      REAL*8, ALLOCATABLE :: distanceveg(:)         !distance between source and garden receptor (m)
      REAL*8, ALLOCATABLE :: distancemilk(:)        !distance between source and cows/milk receptor (m)
      REAL*8, ALLOCATABLE :: distancemeat(:)        !distance between source and cows/meat receptor (m)
      REAL*8, ALLOCATABLE :: latitude(:)            !latitude (decimal degrees)
      REAL*8, ALLOCATABLE :: longitude(:)           !longitude (decimal degrees)

c ============================================================================
c DYNAMIC ARRAY DECLARATIONS - EMISSION & CONCENTRATION DATA
c ============================================================================
c These arrays store radionuclide-specific emission rates and computed
c air/dose concentrations for each stack/radionuclide combination

      REAL*8, ALLOCATABLE :: rademis(:,:)           !radionuclide emissions (Ci/yr) for each stack
      REAL*8, ALLOCATABLE :: maxconc(:,:)              !radionuclide air concentration (Bq/m3)

c ============================================================================
c DYNAMIC ARRAY DECLARATIONS - RADIOACTIVE DECAY CHAIN PARAMETERS
c ============================================================================
c These arrays track source terms, initial amounts, and activities for
c decay chains (parent nuclide + radioactive progeny)

      REAL*8, ALLOCATABLE :: sourceterm(:)          !source term for decay calculation
      REAL*8, ALLOCATABLE :: initialamt(:)          !initial amount of nuclide
      REAL*8, ALLOCATABLE :: activity(:)            !computed activity (Ci/m3)
      REAL*8, ALLOCATABLE :: surfaceactivity(:)     !activity on ground surface
      REAL*8, ALLOCATABLE :: ambientactivity(:)     !activity in air
      REAL*8, ALLOCATABLE :: normsourceactivity(:)  !normalized surface activity

c ============================================================================
c DYNAMIC ARRAY DECLARATIONS - INGESTION PATHWAY TRANSFER FACTORS
c ============================================================================
c These arrays store intermediate calculated activities used in computing
c radionuclide concentrations in vegetables, milk, and meat

      REAL*8, ALLOCATABLE :: aveglf(:)              !vegetable leaf activity (short-term weathering)
      REAL*8, ALLOCATABLE :: avegrt(:)              !vegetable root activity (long-term deposition)
      REAL*8, ALLOCATABLE :: amilklf(:)             !milk forage leaf activity (short-term)
      REAL*8, ALLOCATABLE :: amilkrt(:)             !milk forage root activity (long-term)
      REAL*8, ALLOCATABLE :: ameatlf(:)             !meat forage leaf activity (short-term)
      REAL*8, ALLOCATABLE :: ameatrt(:)             !meat forage root activity (long-term)
      REAL*8, ALLOCATABLE :: cfveg(:)               !concentration factor in vegetables (Ci/kg)
      REAL*8, ALLOCATABLE :: cfmilk(:)              !concentration factor in milk (Ci/L)
      REAL*8, ALLOCATABLE :: cfmeat(:)              !concentration factor in meat (Ci/kg)
      REAL*8, ALLOCATABLE :: dveg(:)                !dose from vegetable ingestion (mrem/yr)
      REAL*8, ALLOCATABLE :: dmilk(:)               !dose from milk ingestion (mrem/yr)
      REAL*8, ALLOCATABLE :: dmeat(:)               !dose from meat ingestion (mrem/yr)
      REAL*8, ALLOCATABLE :: ingdose(:)             !total ingestion dose

c ============================================================================
c DYNAMIC ARRAY DECLARATIONS - DEPOSITION & DECAY FACTORS
c ============================================================================
c These arrays store parameters controlling deposition rates and radioactive
c decay of nuclides and their environmental transfer

      REAL*8, ALLOCATABLE :: kvalue(:)              !decay constant (1/day)
      REAL*8, ALLOCATABLE :: ktot(:)                !total removal constant (decay + deposition)
      REAL*8, ALLOCATABLE :: xbveg(:,:,:)           !root uptake factor for vegetables
      REAL*8, ALLOCATABLE :: xbfor(:,:,:)           !root uptake factor for forage
      REAL*8, ALLOCATABLE :: xfmilk(:,:,:)          !transfer factor to milk
      REAL*8, ALLOCATABLE :: xfmeat(:,:,:)          !transfer factor to meat
      REAL*8, ALLOCATABLE :: ybveg(:)           !root uptake factor for vegetables
      REAL*8, ALLOCATABLE :: ybfor(:)           !root uptake factor for forage
      REAL*8, ALLOCATABLE :: yfmilk(:)          !transfer factor to milk
      REAL*8, ALLOCATABLE :: yfmeat(:)          !transfer factor to meat

c ============================================================================
c DYNAMIC ARRAY DECLARATIONS - RADIONUCLIDE DOSE FACTORS
c ============================================================================
c These arrays store dose conversion factors (DCF) from NCRP/ICRP references
c that convert nuclide activity to effective dose equivalent

      REAL*8, ALLOCATABLE :: radchainlen(:,:)       !decay chain length 
      REAL*8, ALLOCATABLE :: halflife(:,:,:)        !radionuclide half life (years)
      REAL*8, ALLOCATABLE :: xhalflife(:)           !radionuclide half life (years)
      REAL*8, ALLOCATABLE :: inhalationfac(:,:,:)   !inhalation dose factor
      REAL*8, ALLOCATABLE :: immersionfac(:,:,:)    !immersion dose factor
      REAL*8, ALLOCATABLE :: surfacefac(:,:,:)      !surface dose factor
      REAL*8, ALLOCATABLE :: ingestionfac(:,:,:)    !ingestion dose factor
      REAL*8, ALLOCATABLE :: drydepvel(:,:,:)       !dry deposition velocity (m/day)
      REAL*8, ALLOCATABLE :: dosefactor(:)          !temp array for dose factors
      REAL*8, ALLOCATABLE :: xdrydepvel(:)          !dry deposition velocity (m/day)

c ============================================================================
c DYNAMIC ARRAY DECLARATIONS - CUMULATIVE DOSE ARRAYS
c ============================================================================
c These arrays accumulate total doses across decay chains and receptor
c locations for immersion, inhalation, surface deposition, and ingestion

      REAL*8, ALLOCATABLE :: imdose(:)              !immersion dose component
      REAL*8, ALLOCATABLE :: ihdose(:)              !inhalation dose component
      REAL*8, ALLOCATABLE :: surfdose(:)            !surface dose component
      REAL*8, ALLOCATABLE :: totimdose(:,:)         !total immersion dose per stack/radionuclide
      REAL*8, ALLOCATABLE :: totihdose(:,:)         !total inhalation dose per stack/radionuclide
      REAL*8, ALLOCATABLE :: totsurfdose(:,:)       !total surface dose per stack/radionuclide
      REAL*8, ALLOCATABLE :: totingdose(:,:)        !total ingestion dose per stack/radionuclide
      REAL*8, ALLOCATABLE :: sectordose(:,:)        !total dose by sector bin

c ============================================================================
c DYNAMIC ARRAY DECLARATIONS - PATHWAY-SPECIFIC DOSES
c ============================================================================
c These arrays store final calculated doses for specific ingestion pathways
c at specific receptor locations

      REAL*8, ALLOCATABLE :: milkdose(:,:)          !radionuclide dose by milk (mrem/yr)
      REAL*8, ALLOCATABLE :: vegdose(:,:)           !radionuclide dose by vegetables (mrem/yr)
      REAL*8, ALLOCATABLE :: meatdose(:,:)          !radionuclide dose by meat (mrem/yr)

c ============================================================================
c DYNAMIC ARRAY DECLARATIONS - METEOROLOGICAL DATA BY SECTOR
c ============================================================================
c These arrays store wind direction sector information (frequency, speed,
c source-receptor distance) for computing sector-dependent air concentrations

      REAL*8, ALLOCATABLE :: windbinfreq(:,:)       !Sector (wind dir) frequency from that direction
      REAL*8, ALLOCATABLE :: windbinspeed(:,:)      !Sector (wind dir) average speed from that direction (m/s)
      REAL*8, ALLOCATABLE :: windbinsrdist(:,:)     !Sector (wind dir) source-receptor distance (m)
      REAL*8, ALLOCATABLE :: rainfall(:)            !rainfall rate (m/yr)
      REAL*8, ALLOCATABLE :: airtemp(:)             !air temperature (C)
      REAL*8, ALLOCATABLE :: pctcalm(:)             !frequency of calm winds

      INTEGER, ALLOCATABLE :: nwindbins(:)          !number of wind direction bins at each stack

c ============================================================================
c DYNAMIC ARRAY DECLARATIONS - INDEXING & METADATA
c ============================================================================

      INTEGER, ALLOCATABLE :: nrads(:)                  !number of emitted radionucludes at each stack
      INTEGER RECEP(16)

      CHARACTER*8,  ALLOCATABLE :: radname(:,:)         !radionuclide names at each stack
      CHARACTER*3,  ALLOCATABLE :: windbinname(:,:)     !wind direction sector 
      CHARACTER*3,  ALLOCATABLE :: sectorname(:,:)      !sector name for receptors
      CHARACTER*3,  ALLOCATABLE :: vegsector(:)         !Sector (wind dir) location of vegetables
      CHARACTER*3,  ALLOCATABLE :: milksector(:)        !Sector (wind dir) location of cow/milk
      CHARACTER*3,  ALLOCATABLE :: meatsector(:)        !Sector (wind dir) location of meat
      CHARACTER*8,  ALLOCATABLE :: decaychain(:)        !Decay chain list
      CHARACTER*8,  ALLOCATABLE :: decaychainname(:,:,:)!Decay chain radionuclide names
      CHARACTER*8,  ALLOCATABLE :: xdecaychainname(:)   !Decay chain radionuclide names
      CHARACTER*3,  ALLOCATABLE :: verticalmomentum(:)  !vertical momentum (YES or NO)
      CHARACTER*3,  ALLOCATABLE :: maxsector(:)         !maximum downwind sector of max. conc.
      CHARACTER*3,  ALLOCATABLE :: radtype(:,:)         !lung uptake speed for inhalation pathway
 
      CHARACTER*200,  ALLOCATABLE :: windsource(:)      !Source of wind data
      CHARACTER*200,  ALLOCATABLE :: winddates(:)       !Date coverage of wind data
      CHARACTER*200,  ALLOCATABLE :: windloc(:)         !Location of wind data
      CHARACTER*200,  ALLOCATABLE :: winddist(:)        !Distance from wind data to source
 
c ============================================================================
c STATIC VARIABLE DECLARATIONS - DISPERSION CALCULATION TERMS
c ============================================================================
c These variables are used in the Gaussian plume model calculations for
c atmospheric dispersion and effective stack height corrections

      CHARACTER*200 title,company,facility,address,poc,phone !facility metadata

      REAL*8 FACTOR,FACTORC,FACTORD,FACTORE,FACTORF
      REAL*8 FACTORG,FACTORH,FACTORI,FACTORJ,FACTORK,FACTORL,FACTORM,FACTORN
      REAL*8 area,xcrit,SIGMAZ,CAPSIG,pp,alldose,idose,dist,altconc
      REAL*8 tempdose,maxdose,maxdist,totmilkdose,totvegdose,itotvegdose,totmeatdose,itotcowdose
      REAL*8 capp,capn0,outprod,inprod,z1,term1,term2,sum
      REAL*8 transittime                              !transit time of air from emission release to receptor (s)
      REAL*8 wetdepadj                                !wet deposition adjustment factor
      REAL*8 xtime, xremove
      REAL*8 ingestion, immersion, inhalation, surface
      REAL*8 RHOAIR,RHOSTK,STKVEL,R,FM,DELHMO,DELHBU,HEFF,FB,zz,INHFAC,TINIT,T
      REAL*8 xmax, pmax, sectingdose, x, y

c STATIC VARIABLE DECLARATIONS - CONTROL & LOOP INDICES

      INTEGER nstacks                                  !number of unique stacks
      INTEGER receptor, N, M, I, J, K, L, II, JJ, P, Q !loop counters
      INTEGER nchain                                   !number of nuclides in the decay series
      INTEGER maxsect
      INTEGER nrads_max, progeny_max
      INTEGER flag
       
      CHARACTER*300 inline
      CHARACTER*8 NUC
      CHARACTER*3 DIAGFLAG, NUCTYPE, ONBFLAG
      CHARACTER*1 FACTORB
      CHARACTER*3 xsector

      integer date_time(8)                      !for date stamp function
      character*10 b(3)                         !for date stamp function

c ============================================================================
c PARAMETER DEFINITIONS
c ============================================================================

      DOUBLE PRECISION, PARAMETER :: BREATH = 5260.D0 !m3/yr ! breathing rate
      DOUBLE PRECISION, PARAMETER :: DEPTIM = 100.D0  !years ! period of long-term buildup in soil
      DOUBLE PRECISION, PARAMETER :: REMCON = 0.015D0 !1/year! removal constant
      DOUBLE PRECISION, PARAMETER :: TWEATH = 14.3D0   !days  ! weathering half-life
      DOUBLE PRECISION, PARAMETER :: DELVEG = 14.D0   !days  ! delay time harvest to consumption
      DOUBLE PRECISION, PARAMETER :: DELMILK = 2.D0   !days  ! delay time harvest to consumption
      DOUBLE PRECISION, PARAMETER :: DELMEAT = 20.D0  !days  ! delay time harvest to consumption
      DOUBLE PRECISION, PARAMETER :: CONVEG = 76.2D0   !kg/y  ! human vegetable consumption
      DOUBLE PRECISION, PARAMETER :: CONMILK = 53.D0 !kg/y  ! human milk consumption
      DOUBLE PRECISION, PARAMETER :: CONMEAT = 84.D0  !kg/y  ! human meat consumption
      DOUBLE PRECISION, PARAMETER :: TEVEG = 60.0D0   !days  ! period of above ground exposure vegetables
      DOUBLE PRECISION, PARAMETER :: TEMILK = 30.0D0  !days  ! period of above ground exposure milk
      DOUBLE PRECISION, PARAMETER :: TEMEAT = 30.0D0  !days  ! period of above ground exposure meat
      DOUBLE PRECISION, PARAMETER :: FRVEG = 0.2D0    !frac  ! fraction of activity intercepted & retained by vegetables
      DOUBLE PRECISION, PARAMETER :: FRMILK = 0.57D0   !frac  ! fraction of activity intercepted & retained on forage or feed
      DOUBLE PRECISION, PARAMETER :: FRMEAT = 0.57D0   !frac  ! fraction of activity intercepted & retained on for
      DOUBLE PRECISION, PARAMETER :: YVEG = 0.72D0     !kg/m2 ! edible crop
      DOUBLE PRECISION, PARAMETER :: YMILK = 0.28D0    !kg/m2 ! edible crop
      DOUBLE PRECISION, PARAMETER :: YMEAT = 0.28D0    !kg/m2 ! edible crop
      DOUBLE PRECISION, PARAMETER :: PVEG = 215.D0    !kg/m2 ! edible crop
      DOUBLE PRECISION, PARAMETER :: PMILK = 215.D0   !kg/m2 ! edible crop
      DOUBLE PRECISION, PARAMETER :: PMEAT = 215.D0   !kg/m2 ! edible crop
      DOUBLE PRECISION, PARAMETER :: QMILK = 15.6D0    !kg/day! feed or forage consumption rate for dairy
      DOUBLE PRECISION, PARAMETER :: QMEAT = 15.6D0    !kg/day! feed or forate consumption rate for meat
      DOUBLE PRECISION, PARAMETER :: QWMILK = 60.D0   !kg/day! water consumption by dairy cow
      DOUBLE PRECISION, PARAMETER :: QWMEAT = 50.D0   !kg/day! water consumption by beef cattle
      DOUBLE PRECISION, PARAMETER :: FHVEG = 0.1D0    !frac  ! fraction of hydrogen in vegetables
      DOUBLE PRECISION, PARAMETER :: FHMILK = 0.1D0   !frac  ! fraction of hydrogen in milk
      DOUBLE PRECISION, PARAMETER :: FHMEAT = 0.11D0  !frac  ! fraction of hydrogen in meat
      DOUBLE PRECISION, PARAMETER :: FHFEED = 0.07D0  !frac  ! fraction of hydrogen in feed
      DOUBLE PRECISION, PARAMETER :: FCVEG = 0.090    !frac  ! fraction of carbon in vegetables
      DOUBLE PRECISION, PARAMETER :: FCMILK = 0.24D0  !frac  ! fraction of carbon in milk
      DOUBLE PRECISION, PARAMETER :: FCMEAT = 0.07D0  !frac  ! fraction of carbon in meat
      DOUBLE PRECISION, PARAMETER :: CH2O = 0.008D0   !kg/m3 ! concentration of water in air
      DOUBLE PRECISION, PARAMETER :: CCARB = 0.00016D0!kg/m3 ! concentration of carbon in air

c Physical constants

       REAL*8, PARAMETER :: PI = 3.14159265358979d0
c
c Wind and stack parameter limits

       REAL*8, PARAMETER :: WIND_MIN = 0.01d0
       REAL*8, PARAMETER :: FLOWRATE_DEFAULT = 0.3d0

c Wind direction and downwind receptor relationships
!       DATA FROM   / 'N','NNE','NE','ENE','E','ESE','SE','SSE','S','SSW','SW','WSW','W','WNW','NW','NNW' /
!       DATA TOWARD / 'S','SSW','SW','WSW','W','WNW','NW','NNW','N','NNE','NE','ENE','E','ESE','SE','SSE' /
!       DATA WINDS  /   1,    2,   3,    4,  5,    6,   7,    8,  9,   10,  11,   12, 13,   14,  15,  16 /
       DATA RECEP  /    9,   10,  11,   12, 13,   14,  15,   16,  1,    2,   3,    4,  5,    6,   7,   8 /

c ============================================================================
c FILE OPERATIONS - OPEN INPUT AND OUTPUT FILES
c ============================================================================
c Open the necessary input files for model parameters and output files for
c results reporting

      write(*,*)
      write(*,*)'COMPLY v2.1'
      write(*,*)
 
      open(11,file='input.level4.txt',status='old',form='formatted')
      open(12,file='output.level4.txt',status='unknown',form='formatted')

      open(9,file='comply21_input_data.csv',status='old',form='formatted')
      open(10,file='decaychaindata.CAP88_DCFPAK3.csv',status='old',form='formatted')

c ============================================================================
c INPUT PARSING - READ FACILITY IDENTIFICATION AND STACK COUNT
c ============================================================================
c Read project metadata and determine the number of stacks to process

       read(11,'(38x,a)') title
       read(11,'(38x,a)') company
       read(11,'(38x,a)') facility
       read(11,'(38x,a)') address
       read(11,'(38x,a)') poc
       read(11,'(38x,a)') phone
       read(11,'(38x,a3)') inline
       diagflag = trim(inline)
       read(11,'(38x,a)') inline
       read(inline,*) nstacks

       do i = 1, len(diagflag)
        j = iachar(diagflag(i:i))
        if(j.ge.iachar("a").and.j.le.iachar("z")) then
                diagflag(i:i) = achar(iachar(diagflag(i:i))-32)
        else
                diagflag(i:i) = diagflag(i:i)
        endif
       enddo

! ============================================================================
! SECTION 16: MEMORY ALLOCATION - ALLOCATE STACK-LEVEL ARRAYS
! ============================================================================

       allocate(latitude(nstacks))
       allocate(longitude(nstacks))
       allocate(releaseht(nstacks))
       allocate(bldheight(nstacks))
       allocate(bldwidth(nstacks))
       allocate(flowrate(nstacks))
       allocate(diameter(nstacks))
       allocate(stacktemp(nstacks))
       allocate(verticalmomentum(nstacks))
       allocate(distancemei(nstacks))
       allocate(distanceveg(nstacks))
       allocate(distancemilk(nstacks))
       allocate(distancemeat(nstacks))
       allocate(vegsector(nstacks))
       allocate(milksector(nstacks))
       allocate(meatsector(nstacks))
       allocate(nrads(nstacks))
       allocate(maxsector(nstacks))
       allocate(windsource(nstacks))
       allocate(winddates(nstacks))
       allocate(windloc(nstacks))
       allocate(winddist(nstacks))
       allocate(airtemp(nstacks))
       allocate(rainfall(nstacks))
       allocate(nwindbins(nstacks))
       allocate(pctcalm(nstacks))

       nrads_max = 3000 !maximum number of radionuclides possible per stack

       allocate(radname(nstacks,nrads_max))
       allocate(radtype(nstacks,nrads_max))
       allocate(rademis(nstacks,nrads_max))
       allocate(radchainlen(nstacks,nrads_max))
       allocate(maxconc(nstacks,nrads_max))
       allocate(totimdose(nstacks,nrads_max))
       allocate(totihdose(nstacks,nrads_max))
       allocate(totsurfdose(nstacks,nrads_max))
       allocate(totingdose(nstacks,nrads_max))
       allocate(milkdose(nstacks,nrads_max))
       allocate(vegdose(nstacks,nrads_max))
       allocate(meatdose(nstacks,nrads_max))

       progeny_max = 30 !maximum number of progeny for any radionuclide

       allocate(decaychainname(nstacks,nrads_max,progeny_max))
       allocate(halflife(nstacks,nrads_max,progeny_max))
       allocate(immersionfac(nstacks,nrads_max,progeny_max))
       allocate(inhalationfac(nstacks,nrads_max,progeny_max))
       allocate(ingestionfac(nstacks,nrads_max,progeny_max))
       allocate(surfacefac(nstacks,nrads_max,progeny_max))
       allocate(drydepvel(nstacks,nrads_max,progeny_max))
       allocate(xbveg(nstacks,nrads_max,progeny_max))
       allocate(xbfor(nstacks,nrads_max,progeny_max))
       allocate(xfmilk(nstacks,nrads_max,progeny_max))
       allocate(xfmeat(nstacks,nrads_max,progeny_max))

       allocate(decaychain(progeny_max))
       allocate(sourceterm(progeny_max))
       allocate(initialamt(progeny_max))
       allocate(activity(progeny_max))
       allocate(surfaceactivity(progeny_max))
       allocate(ambientactivity(progeny_max))
       allocate(normsourceactivity(progeny_max))
       allocate(kvalue(progeny_max))
       allocate(ktot(progeny_max))
       allocate(imdose(progeny_max))
       allocate(ihdose(progeny_max))
       allocate(surfdose(progeny_max))
       allocate(aveglf(progeny_max))
       allocate(avegrt(progeny_max))
       allocate(amilklf(progeny_max))
       allocate(amilkrt(progeny_max))
       allocate(ameatlf(progeny_max))
       allocate(ameatrt(progeny_max))
       allocate(cfveg(progeny_max))
       allocate(cfmilk(progeny_max))
       allocate(cfmeat(progeny_max))
       allocate(dveg(progeny_max))
       allocate(dmilk(progeny_max))
       allocate(dmeat(progeny_max))
       allocate(ingdose(progeny_max))
       allocate(xhalflife(progeny_max))
       allocate(dosefactor(progeny_max))
       allocate(xdrydepvel(progeny_max))
       allocate(xdecaychainname(progeny_max))
       allocate(ybveg(progeny_max))
       allocate(ybfor(progeny_max))
       allocate(yfmilk(progeny_max))
       allocate(yfmeat(progeny_max))

       allocate(windbinname(nstacks,16))
       allocate(windbinfreq(nstacks,16))
       allocate(windbinspeed(nstacks,16))
       allocate(windbinsrdist(nstacks,16))
       allocate(sectorname(nstacks,16))
       allocate(sectordose(nstacks,16))

!======================================================

       do n = 1, nstacks

       read(11,'(a)') !blank spacer to improve readability of the input file

       read(11,'(38x,a)') windsource(n)
       read(11,'(38x,a)') winddates(n)
       read(11,'(38x,a)') windloc(n)
       read(11,'(38x,a)') winddist(n)
       read(11,'(38x,a)') inline
       read(inline,*) airtemp(n)
       read(11,'(38x,a)') inline
       read(inline,*) rainfall(n)
       read(11,'(38x,a)') inline
       read(inline,*) nwindbins(n)

       sum = 0.0D0
       do m = 1, nwindbins(n)
       read(11,'(38x,a)') inline
       read(inline,*) windbinname(n,m),windbinfreq(n,m),windbinspeed(n,m)
       sum = sum + windbinfreq(n,m)
       enddo !end loop over reading in wind data and source-receptor distances

       airtemp(n) = airtemp(n) * (9.D0/5.D0) + 32.D0 !convert C to F
       rainfall(n) = rainfall(n) / 100.D0 !convert cm to m

       !QA checks on the wind inputs
       if(nwindbins(n).eq.1) then
        windbinfreq(n,1) = 0.25D0
       endif

       if(sum.lt.1.0.and.nwindbins(n).gt.1) then
        pctcalm(n) = 1 - sum
       elseif(sum.gt.1.0.and.nwindbins(n).gt.1) then
        write(*,*)'ERROR! Sum of wind frequencies exceed 1.0'
        stop
       else
        pctcalm(n) = 0.0
       endif
        write(*,*)'Percent calms = ',pctcalm(n)

!        do m = 1, nwindbins
!        write(*,*)windbinname(m),windbinfreq(m),windbinspeed(m),windbinsrdist(m),sectorname(m)
!        enddo

       read(11,'(a)') !blank spacer to improve readability of the input file

       if(nwindbins(n).eq.1) then !simple conservative estimate of winds no wind rose
       read(11,'(38x,a)') inline
       read(inline,*) sectorname(n,1),windbinsrdist(n,1)
       else !full 16 direction wind rose
       do m = 1, nwindbins(n)
       read(11,'(38x,a)') inline
       read(inline,*) sectorname(n,RECEP(m)),windbinsrdist(n,RECEP(m))
       enddo !end loop over reading in wind data and source-receptor distances
       endif

c ============================================================================
c INPUT PARSING LOOP - READ STACK-SPECIFIC PARAMETERS
c ============================================================================
c Main loop to read input parameters for each stack source. Includes
c geometrical parameters, temperatures, distances to receptors, and
c number of emitted radionuclides


       read(11,'(a)') !blank spacer to improve readability of the input file
       read(11,'(38x,a)') inline
       read(inline,*) latitude(n)
       read(11,'(38x,a)') inline
       read(inline,*) longitude(n)
       read(11,'(38x,a)') inline
       read(inline,*) releaseht(n)
       read(11,'(38x,a)') inline
       read(inline,*)  bldheight(n)
       read(11,'(38x,a)') inline
       read(inline,*) bldwidth(n)
       read(11,'(38x,a)') inline
       read(inline,*) flowrate(n)
       read(11,'(38x,a)') inline
       read(inline,*) diameter(n)
       read(11,'(38x,a)') inline
       read(inline,*) stacktemp(n)

       read(11,'(38x,a)') verticalmomentum(n)

       read(11,'(38x,a)') inline
       read(inline,*)  distanceveg(n)
       read(11,'(38x,a)') inline
       read(inline,*)  distancemilk(n)
       read(11,'(38x,a)') inline
       read(inline,*)  distancemeat(n)

       read(11,'(38x,a)') vegsector(n)
       read(11,'(38x,a)') milksector(n)
       read(11,'(38x,a)') meatsector(n)  
  
       read(11,'(38x,a)') inline
       read(inline,*) nrads(n)

       stacktemp(n) = stacktemp(n) * (9.D0/5.D0) + 32.D0 !convert C to F

       if(nwindbins(n).eq.1) then !if simple test make sure all downwind receptor sectors are the same
        vegsector(1) = sectorname(n,1)
        milksector(1) = sectorname(n,1)
        meatsector(1) = sectorname(n,1)
       endif

c ============================================================================
c INPUT PARSING - READ RADIONUCLIDE EMISSION DATA
c ============================================================================
c For each stack, read the list of radionuclides emitted and their
c emission rates (in Ci/s)

       do m = 1, nrads(n)
       read(11,'(38x,a)') inline

       read(inline,*) NUC,rademis(n,m),NUCTYPE
       rademis(n,m) = rademis(n,m) * (1./365.)*(1./24.)*(1./60.)*(1./60.) !year to seconds

       !convert nuclide name to all uppercase
       do i = 1, len(NUC)
        j = iachar(NUC(i:i))
        if(j.ge.iachar("a").and.j.le.iachar("z")) then
                radname(n,m)(i:i) = achar(iachar(NUC(i:i))-32)
        else
                radname(n,m)(i:i) = NUC(i:i)
        endif
       enddo
   
       do i = 1, len(NUCTYPE)
        j = iachar(NUCTYPE(i:i))
        if(j.ge.iachar("a").and.j.le.iachar("z")) then
                radtype(n,m)(i:i) = achar(iachar(NUCTYPE(i:i))-32)
        else
                radtype(n,m)(i:i) = NUCTYPE(i:i)
        endif
       enddo

        radchainlen(n,m) = 1 !This can change to a higher number if a decay chain is found for this nuclide
        !Fill arrays with zeros in case there is no nuclide specific data
        do l = 1, progeny_max
        decaychainname(n,m,1) = "NONE"
        halflife(n,m,1) = 0.0
        inhalationfac(n,m,1) = 0.0
        immersionfac(n,m,1) = 0.0
        surfacefac(n,m,1) = 0.0
        ingestionfac(n,m,1) = 0.0
        xbveg(n,m,1) = 0.0
        xbfor(n,m,1) = 0.0
        xfmilk(n,m,1) = 0.0
        xfmeat(n,m,1) = 0.0
        drydepvel(n,m,1) = 0.0
        enddo
        decaychainname(n,m,1) = radname(n,m)

       rewind(9)
       rewind(10)
       read(9,'(a)') inline

       !Find decay chain and nuclide specific data
        do ii = 1, 1252
         read(10,'(a)') inline
         read(inline,*) NUC,k,(decaychain(l),l=1,k)
         if(NUC.eq.radname(n,m)) then !found decay chain, get nuclide specific inputs

          do jj = 1, 1252
          read(9,'(a)') inline
          read(inline,*) NUC,FACTOR,FACTORB,FACTORC,
     &      FACTORD,FACTORE,FACTORF,FACTORG,FACTORH,FACTORI,FACTORJ,
     &      FACTORK,FACTORL,FACTORM

           do l = 1, k
           if(NUC.eq.decaychain(l)) then
            decaychainname(n,m,l) = NUC
            halflife(n,m,l) = FACTOR*365.D0 !! convert years to days
            immersionfac(n,m,l) = FACTORF
            surfacefac(n,m,l) = FACTORG
            ingestionfac(n,m,l) = FACTORH
            xbveg(n,m,l) = FACTORI
            xbfor(n,m,l) = FACTORJ
            xfmilk(n,m,l) = FACTORK
            xfmeat(n,m,l) = FACTORL
            drydepvel(n,m,l) = FACTORM

            if(radtype(n,m)(1:1).eq.'D') then !use default
             if(FACTORB.eq.'F') then
             inhalationfac(n,m,l) = FACTORC
             elseif(FACTORB.eq.'M') then
             inhalationfac(n,m,l) = FACTORD
             elseif(FACTORB.eq.'S') then
             inhalationfac(n,m,l) = FACTORE
             endif
            elseif(radtype(n,m)(1:1).eq.'F') then
            inhalationfac(n,m,l) = FACTORC
            elseif(radtype(n,m)(1:1).eq.'M') then
            inhalationfac(n,m,l) = FACTORD
            elseif(radtype(n,m)(1:1).eq.'S') then
            inhalationfac(n,m,l) = FACTORE
            endif

           endif
           enddo !loop over decay chain
          enddo !loop over all nuclides on input reference table
          radchainlen(n,m) = k
         endif
         enddo !loop over all nuclides on decay chain input table

       enddo !end loop over reading in radionuclide emissions

       enddo !end loop over reading in stacks


!       do n = 1, nstacks
!       do m = 1, nrads(n)
!       write(*,*)'===================================='
!       write(*,*)'STACK:',n,' NUCLIDE #:',m
!       write(*,*)'NUCLIDE:',radname(n,m)
!       write(*,*)'EMISSIONS:',rademis(n,m)
!       write(*,*)'CHAIN LENGTH:',radchainlen(n,m)
!       do l = 1, radchainlen(n,m)
!       write(*,*)'  ',decaychainname(n,m,l),halflife(n,m,l),inhalationfac(n,m,l),drydepvel(n,m,l)
!       write(*,*)'          ',surfacefac(n,m,l),ingestionfac(n,m,l),xfmeat(n,m,l)
!       enddo
!       enddo
!       enddo

c ============================================================================
c MAIN CALCULATION LOOP - AIR CONCENTRATIONS & DOSES
c ============================================================================
c This is the core calculation loop that computes atmospheric dispersion,
c radioactive decay, and dose calculations for all combinations of:
c   - Stacks (n)
c   - Radionuclides (m)
c   - Wind direction sectors (j)
c ============================================================================


       do n = 1, nstacks

       alldose = 0.0D0
       idose = 0.0D0

       do j = 1, nwindbins(n)
       sectordose(n,j) = 0.0D0
       enddo

c ============================================================================
c SURFACE RELEASE SPECIAL CASE
c ============================================================================
c If the release height is zero (ground-level/area source), clear the
c building dimensions since COMPLY assumes no release shape geometry for
c surface releases

       if(releaseht(n).eq.0.0) then !surface release
       bldwidth(n) = 0.0D0
       bldheight(n) = 0.0D0
       endif

c ============================================================================
c INITIALIZE DISPERSION PARAMETERS
c ============================================================================
c Calculate the critical distance (xcrit) which represents the crossover
c point between near-field (simple) and far-field (Gaussian plume) models

       xcrit = 2.5D0 * sqrt(bldwidth(n) * bldheight(n))
       write(*,*)'Critical distance (m) is ',xcrit

       do m = 1, nrads(n)

c ============================================================================
c INITIALIZE DOSE ACCUMULATORS FOR CURRENT RADIONUCLIDE
c ============================================================================

       maxdose = 0.0D0
       inhalation = 0.0D0
       immersion = 0.0D0
       ingestion = 0.0D0
       surface = 0.0D0
       totmilkdose = 0.0D0
       totvegdose = 0.0D0
       totmeatdose = 0.0D0

c ============================================================================
c WIND SECTOR AND DISTANCE ITERATION LOOPS
c ============================================================================
c Loop over wind direction sectors and receptor distances. For each combination,
c calculate air concentration and dose contributions across all decay pathways


       do j = 1, nwindbins(n)

       do receptor = 1, 4, 1

       if(receptor.eq.4) then
       dist = windbinsrdist(n,j)
       ONBFLAG = verticalmomentum(n)
       elseif(receptor.eq.1) then
       dist = distanceveg(n)
       ONBFLAG = "NO"
       elseif(receptor.eq.2) then
       dist = distancemilk(n)
       ONBFLAG = "NO"
       elseif(receptor.eq.3) then
       dist = distancemeat(n)
       ONBFLAG = "NO"
       else
       endif


       !Air concentration
       CALL calc_air_concentration( dist, pctcalm(n), xcrit, releaseht(n), diameter(n), 
     & flowrate(n), stacktemp(n), bldheight(n), bldwidth(n), ONBFLAG,
     & windbinfreq(n,j), windbinspeed(n,j), rademis(n,m), altconc, airtemp(n), transittime)


       !Wet deposition
       CALL wetdep_calc(dist,pctcalm(n),rainfall(n),windbinfreq(n,j),windbinspeed(n,j),rademis(n,m),altconc,wetdepadj)


c ============================================================================
c DOSE CALCULATIONS
c ============================================================================

         nchain = int(radchainlen(n,m))

         do l = 1, nchain
         imdose(l) = 0.0D0
         ihdose(l) = 0.0D0
         surfdose(l) = 0.0D0
         xdrydepvel(l) = drydepvel(n,m,l)
         xhalflife(l) = halflife(n,m,l)
         xdecaychainname(l) = decaychainname(n,m,l)
         enddo



         !Air immersion
         do l = 1, nchain
         dosefactor(l) = immersionfac(n,m,l)
         enddo


         CALL immersion_calc(progeny_max,xhalflife,dosefactor,altconc,transittime,nchain,imdose,ambientactivity)


         immersion = 0.0D0
         do l = 1, nchain
         immersion = immersion + imdose(l)
         enddo


         !Inhalation
         do l = 1, nchain
         dosefactor(l) = inhalationfac(n,m,l)
         enddo

         CALL inhalation_calc(BREATH,progeny_max,xhalflife,dosefactor,altconc,transittime,nchain,ihdose,ambientactivity)

         inhalation = 0.0D0
         do l = 1, nchain
         inhalation = inhalation + ihdose(l)
         enddo


         !Surface
         do l = 1, nchain 
         dosefactor(l) = surfacefac(n,m,l)
         enddo

         CALL surface_calc(wetdepadj,progeny_max,xdrydepvel,xhalflife,xdecaychainname,
     &        dosefactor,REMCON,DEPTIM,nchain,surfdose,ambientactivity)

         surface = 0.0D0
         do l = 1, nchain
         surface = surface + surfdose(l)
         enddo


         !Ingestion
         do l = 1, nchain
         dosefactor(l) = ingestionfac(n,m,l)
         ybveg(l) = xbveg(n,m,l)
         ybfor(l) = xbfor(n,m,l)
         yfmilk(l) = xfmilk(n,m,l)
         yfmeat(l) = xfmeat(n,m,l)
         enddo

         CALL ingestion_calc(wetdepadj,transittime,progeny_max,xdrydepvel,xhalflife,
     &    xdecaychainname,dosefactor,REMCON,DEPTIM,nchain,altconc,dveg,dmeat,dmilk,
     &    ybveg,ybfor,yfmilk,yfmeat,
     &    TWEATH,TEVEG,TEMILK,TEMEAT,FHVEG,FHFEED,CH2O,QMILK,QMEAT,FHMILK,FHMEAT,FCVEG,FCMILK,
     &    FCMEAT,CCARB,FRVEG,FRMILK,FRMEAT,YVEG,YMILK,YMEAT,PVEG,PMILK,PMEAT,QWMILK,QWMEAT,
     &    DELVEG,DELMILK,DELMEAT,CONVEG,CONMILK,CONMEAT)

          totvegdose = 0.0D0
          totmilkdose = 0.0D0
          totmeatdose = 0.0D0
          do l = 1, nchain
          totvegdose = totvegdose + dveg(l)
          totmilkdose = totmilkdose + dmilk(l)
          totmeatdose = totmeatdose + dmeat(l)
          enddo


c ============================================================================
c REPORT KEY RECEPTOR LOCATIONS
c ============================================================================
c For specific receptor locations defined in input (vegetable garden,
c milk cow, meat animal locations), report the computed doses. Also
c accumulate total dose across all pathways and locations.
c ============================================================================


       if(receptor.eq.1.and.vegsector(n).eq.sectorname(n,j)) then !vegetable receptor
        alldose = alldose + totvegdose
        vegdose(n,m) = totvegdose
        write(*,*)'Vegetable dose:',j,radname(n,m),vegdose(n,m),dist,sectorname(n,j)
        endif
       
       if(receptor.eq.2.and.milksector(n).eq.sectorname(n,j)) then !milk receptor
        alldose = alldose + totmilkdose
        milkdose(n,m) = totmilkdose
        write(*,*)'Milk dose:',j,radname(n,m),milkdose(n,m),dist,sectorname(n,j)
       endif

       if(receptor.eq.3.and.meatsector(n).eq.sectorname(n,j)) then !meat receptor
        alldose = alldose + totmeatdose
        meatdose(n,m) = totmeatdose
        write(*,*)'Meat dose:',j,radname(n,m),meatdose(n,m),dist,sectorname(n,j)
       endif
 
c ============================================================================
c CALCULATE MAXIMUM DOSE RECEPTOR
c ============================================================================
c Find the receptor location (distance and sector) receiving the maximum
c direct exposure dose (immersion + inhalation + surface deposition).
c This is the critical dose location for regulatory comparison.
c ============================================================================


       if(receptor.eq.4) then 
        tempdose = immersion + inhalation + surface
        sectordose(n,j) = sectordose(n,j) + immersion + inhalation + surface
    
            if(tempdose.gt.maxdose) then 
            maxdose = tempdose
            maxsector(n) = sectorname(n,j)
            distancemei(n) = dist
            totsurfdose(n,m) = surface
            totimdose(n,m) = immersion
            totihdose(n,m) = inhalation
            maxconc(n,m) = altconc
        endif
       endif

       enddo !end loop over distances between source and receptor (receptor)

       enddo !end loop over number of wind direction bins (j)

        do j = 1, nwindbins(n) !add ingestion dose to sector totals
         sectordose(n,j) = sectordose(n,j) + meatdose(n,m)+vegdose(n,m)+milkdose(n,m)
        enddo

c ============================================================================
c CONSOLE OUTPUT - SUMMARY OF DOSES FOR CURRENT RADIONUCLIDE
c ============================================================================
c Print dose summaries by pathway (inhalation, immersion, surface, ingestion)
c and total dose at the maximum dose receptor location.
c ============================================================================

 2999  FORMAT(a30,a10,f30.15)
 3100  FORMAT(a,ES9.2)

       if(radname(n,m)(1:2).eq.'I-') then
       idose = idose + totihdose(n,m)+totimdose(n,m)+totsurfdose(n,m)+
     &  meatdose(n,m)+milkdose(n,m)+vegdose(n,m)
       endif

       alldose = alldose + totihdose(n,m)+totimdose(n,m)+totsurfdose(n,m)
       write(*,*)'Max dose (',maxdose,') receptor at ',distancemei(n),maxsector(n)
       write(*,*)
       write(*,2999)'Maximum air concentration:',radname(n,m),maxconc(n,m)
       write(*,2999)'Inhalation dose:',radname(n,m),totihdose(n,m)
       write(*,2999)'Immersion dose:',radname(n,m),totimdose(n,m)
       write(*,2999)'Surface dose:',radname(n,m),totsurfdose(n,m)
       write(*,2999)'Ingestion meat dose:',radname(n,m),meatdose(n,m)
       write(*,2999)'Ingestion milk dose:',radname(n,m),milkdose(n,m)
       write(*,2999)'Ingestion vegetables dose:',radname(n,m),vegdose(n,m)
       write(*,2999)'Total ingestion dose:',radname(n,m),meatdose(n,m)+milkdose(n,m)+vegdose(n,m)
       write(*,2999)'Total dose:',radname(n,m),(totihdose(n,m)+totimdose(n,m)+totsurfdose(n,m)+
     &  meatdose(n,m)+milkdose(n,m)+vegdose(n,m))
       write(*,*)'--------------------------------------------------------------------------' 

       enddo !end loop over radionuclides (m)
       enddo !end loop over stacks (n)

       write(*,*)
       write(*,3100)'Total dose (mrem/yr):',alldose
       write(*,*)'Total dose limit is 10.0 mrem/yr'
       write(*,*)
       write(*,3100)'Iodine total dose (mrem/yr):',idose
       write(*,*)'Iodine limit is 3.0 mrem/yr'
       write(*,*)

c ============================================================================
c SUMMARY OUTPUT
c ============================================================================

 4000 FORMAT('COMPLY version 2.1 level 4 Dose Summary Report')
 2001 FORMAT('------------------------------------------------------------------------------')
 2002 FORMAT(' ')

 1000 FORMAT('          Project:',a)
 1001 FORMAT('          Company:',a)
 1002 FORMAT('         Facility:',a)
 1003 FORMAT('          Address:',a)
 1004 FORMAT(' Point of Contact:',a)
 1005 FORMAT('     Phone Number:',a)

       write(12,2001)
       write(12,2001)
       write(12,4000)
       write(12,2001)
       write(12,2001)
       write(12,2002)
       write(12,1000) trim(title)
       write(12,1001) trim(company)
       write(12,1002) trim(facility)
       write(12,1003) trim(address)
       write(12,1004) trim(poc)
       write(12,1005) trim(phone)
       write(12,2002)
       write(12,2001)

 1102 FORMAT('DOSE ESTIMATES')
 1100 FORMAT('Effective dose equivalent all stacks (mrem/year):',ES9.2)
       write(12,1102)
       write(12,2002)
       write(12,1100) alldose

 1111 FORMAT('Effective dose equivalent all stacks from iodine (mrem/year):',ES9.2)
       write(12,1111) idose

       write(12,2002)

 1101 FORMAT('Maximum dose receptor was located at ',f8.0,' m downwind in sector ',a)

       write(12,2002)
       write(12,2002)

       do n = 1, nstacks 
       write(12,1006) n
       write(12,1101) distancemei(n),trim(maxsector(n))
       write(12,2002)
       write(12,1997)
       write(12,1998)
       do m = 1, nrads(n)

 1997 FORMAT('          ..........................Dose reported in mrem/year..............................    (Ci/yr)   (pCi/m3)')
 1998 FORMAT('Nuclide , Total Dose, Inhalation,  Immersion,    Surface,       Meat,       Milk,  Vegetable, Emissions ,  Concen')
 1999 FORMAT(a,9(',',ES11.3))

       write(12,1999) radname(n,m),
     &    (totimdose(n,m)+totihdose(n,m)+totsurfdose(n,m)+meatdose(n,m)+milkdose(n,m)+vegdose(n,m)),
     &    totihdose(n,m),totimdose(n,m),totsurfdose(n,m),meatdose(n,m),milkdose(n,m),vegdose(n,m),
     &    rademis(n,m)*60.*60.*24.*365.,
     &    1.0E12*maxconc(n,m)

       enddo
       write(12,2002)
       enddo
       
       
 1030 FORMAT('STACK INFORMATION')
 1006 FORMAT('Stack number                   :',i3)
 1007 FORMAT('Stack latitude (degrees)       :',f10.5)
 1008 FORMAT('Stack longitude (degrees)      :',f10.5)
 1009 FORMAT('Release height (m)             :',f10.2)
 1010 FORMAT('Stack diameter (m)             :',f10.2)
 1011 FORMAT('Flow rate (m3/s)               :',f10.2)
 1012 FORMAT('Stack temperature (F)          :',f10.2)
 1014 FORMAT('Vertical momentum (YES/NO)     :',a)
 1015 FORMAT('Building height (m)            :',f10.1)
 1016 FORMAT('Building width (m)             :',f10.1)
 1019 FORMAT('Number of radionuclides        :',I5)
 1033 FORMAT('Veg distance(m),downwind sector:',f10.1,1x,a3)
 1034 FORMAT('Milk dist(m),downwind sector   :',f10.1,1x,a3)
 1035 FORMAT('Meat dist(m),downwind sector   :',f10.1,1x,a3)

       write(12,2001)
       write(12,1030) 
       write(12,2002)

       do n = 1,nstacks
       write(12,1006) n
       write(12,1007) latitude(n)
       write(12,1008) longitude(n)
       write(12,1009) releaseht(n)
       write(12,1010) diameter(n)
       write(12,1011) flowrate(n)
       write(12,1012) stacktemp(n)
       write(12,1015) bldheight(n)
       write(12,1016) bldwidth(n)
       write(12,1019) nrads(n)
       write(12,1033) distanceveg(n),vegsector(n)
       write(12,1034) distancemilk(n),milksector(n)
       write(12,1035) distancemeat(n),meatsector(n)
       write(12,2002)
       enddo


 1025 FORMAT('METEOROLOGY')
 1018 FORMAT('Rainfall rate (m/yr)         :',f10.1)
 1013 FORMAT('Air temperature (F)          :',f10.1)
 1022 FORMAT('Calm winds (fraction)        :',f10.3)
 1023 FORMAT('Sector winds from,frequency(fraction),speed(m/s)')
 1024 FORMAT(a3,14x,',',4x,f10.3,5x,',',f10.3)
 1026 FORMAT('Sector winds to  ,downwind receptor(m),sector total dose(mrem/yr)')
 1027 FORMAT(a3,14x,',',5x,f10.3,5x,',',ES10.3)

       write(12,2002)
       write(12,2001)
       write(12,1025)
       write(12,2002)

       do n = 1, nstacks
       write(12,2002)
       write(12,1006) n
       write(12,1018) rainfall(n)
       write(12,1013) airtemp(n)
       write(12,1022) pctcalm(n)
       write(12,2002)
       write(12,1023)

        do m = 1, nwindbins(n)
        write(12,1024)windbinname(n,m),windbinfreq(n,m),windbinspeed(n,m)
        enddo

        write(12,2002)
        write(12,1026)

        do m = 1, nwindbins(n)
        write(12,1027)sectorname(n,m),windbinsrdist(n,m),sectordose(n,m)
        enddo
       enddo

        flag = 1
        if (flag.eq.1) then !output decay chain information to output file

 1130 FORMAT('RADIONUCLIDE AND DECAY CHAIN DATA')
 1131 FORMAT('Nuclide and chain length:',a10,1x,f3.0)
 1132 FORMAT(a10,6(1x,ES9.2))
 1133 FORMAT(10x,1x,f10.2,1x,f10.2,1x,f10.2)
 1134 FORMAT('  Nuclide   Halflife  DryDepVel  Inhalat.  Immers.   Surface  Ingestion')
 1135 FORMAT('Halflife expressed in days and dry deposition in m/day')
 1136 FORMAT('Immersion dose coefficients expressed as mrem/year per Ci/m3')
 1137 FORMAT('Surface dose coefficients expressed as mrem/year per Ci/m2')
 1138 FORMAT('Inhalation and ingestion dose coefficients expressed as mrem/Ci')

      write(12,2001)
      write(12,1130)
      write(12,2002)
      write(12,1135)
      write(12,1136)
      write(12,1137)
      write(12,1138)
      write(12,2002)

       do n = 1, nstacks
       write(12,2002)
       do m = 1, nrads(n)
        write(12,1131) radname(n,m),radchainlen(n,m)
        write(12,1134)
       do l = 1, radchainlen(n,m)
        write(12,1132) decaychainname(n,m,l),halflife(n,m,l),drydepvel(n,m,l),
     &    inhalationfac(n,m,l),immersionfac(n,m,l),surfacefac(n,m,l),ingestionfac(n,m,l)
       enddo
       write(12,2002)
       enddo
       enddo

       endif !condition on whether to output decay chain info to output file

c ============================================================================
c EXECUTION TIMESTAMP
c ============================================================================
c Capture and write execution date and time for traceability and
c regulatory documentation purposes
c ============================================================================

       call date_and_time(b(1), b(2), b(3), date_time)

 2100 FORMAT('Date/Time (LST) stamp of code execution (MM/DD/YYYY HH:MM) --> ',i2.2,'/',i2.2,'/',i4,' ',i2.2,':',i2.2)

       write(12,2001)
       write(12,2002)
       write(12,2100) date_time(2),date_time(3),date_time(1),
     &           date_time(5),date_time(6)

       write(*,2002)
       write(*,2100) date_time(2),date_time(3),date_time(1),
     &           date_time(5),date_time(6)


c ============================================================================
c DIAGNOSTIC OUTPUT
c ============================================================================
c Write comma-separated values to diagnostic file for all distance/sector
c combinations, including concentrations and all dose components
c
c Concentration in pCi/m3 and dose in mrem/year
c ============================================================================

       if(diagflag.eq.'YES'.or.diagflag.eq.'TRUE'.or.
     &    diagflag.eq.'BOTH') then

       open(13,file='diag.level4.txt',status='unknown',form='formatted')
       write(13,3002) !write units to header
       write(13,3001) !write header to file

       do n = 1, nstacks

       xcrit = 2.5 * sqrt(bldwidth(n) * bldheight(n))
       if(releaseht(n).eq.0.0) then !surface release
       bldwidth(n) = 0.0D0 !odd that comply assumes no release shape geometry for a surface (area) release
       bldheight(n) = 0.0D0
       endif

       do m = 1, nrads(n)


       do j = 1, nwindbins(n)
       do receptor = 25, 50000, 25
       dist = float(receptor)

       !Air concentration
       CALL calc_air_concentration( dist, pctcalm(n), xcrit, releaseht(n), diameter(n),
     & flowrate(n), stacktemp(n), bldheight(n), bldwidth(n), verticalmomentum(n),
     & windbinfreq(n,j), windbinspeed(n,j), rademis(n,m), altconc, airtemp(n), transittime)


       !Wet deposition
       CALL wetdep_calc(dist,pctcalm(n),rainfall(n),windbinfreq(n,j),windbinspeed(n,j),rademis(n,m),altconc,wetdepadj)

         nchain = int(radchainlen(n,m))

         do l = 1, nchain
         imdose(l) = 0.0D0
         ihdose(l) = 0.0D0
         surfdose(l) = 0.0D0
         xdrydepvel(l) = drydepvel(n,m,l)
         xhalflife(l) = halflife(n,m,l)
         xdecaychainname(l) = decaychainname(n,m,l)
         enddo

         !Air immersion
         do l = 1, nchain
         dosefactor(l) = immersionfac(n,m,l)
         enddo

         CALL immersion_calc(progeny_max,xhalflife,dosefactor,altconc,transittime,nchain,imdose,ambientactivity)

         immersion = 0.0D0
         do l = 1, nchain
         immersion = immersion + imdose(l)
         enddo


         !Inhalation
         do l = 1, nchain
         dosefactor(l) = inhalationfac(n,m,l)
         enddo

         CALL inhalation_calc(BREATH,progeny_max,xhalflife,dosefactor,altconc,transittime,nchain,ihdose,ambientactivity)

         inhalation = 0.0D0
         do l = 1, nchain
         inhalation = inhalation + ihdose(l)
         enddo

         !Surface
         do l = 1, nchain
         dosefactor(l) = surfacefac(n,m,l)
         enddo


         CALL surface_calc(wetdepadj,progeny_max,xdrydepvel,xhalflife,xdecaychainname,
     &        dosefactor,REMCON,DEPTIM,nchain,surfdose,ambientactivity)

         surface = 0.0D0
         do l = 1, nchain
         surface = surface + surfdose(l)
         enddo

         !Ingestion
         do l = 1, nchain
         dosefactor(l) = ingestionfac(n,m,l)
         ybveg(l) = xbveg(n,m,l)
         ybfor(l) = xbfor(n,m,l)
         yfmilk(l) = xfmilk(n,m,l)
         yfmeat(l) = xfmeat(n,m,l)
         enddo

         CALL ingestion_calc(wetdepadj,transittime,progeny_max,xdrydepvel,xhalflife,
     &    xdecaychainname,dosefactor,REMCON,DEPTIM,nchain,altconc,dveg,dmeat,dmilk,
     &    ybveg,ybfor,yfmilk,yfmeat,
     &    TWEATH,TEVEG,TEMILK,TEMEAT,FHVEG,FHFEED,CH2O,QMILK,QMEAT,FHMILK,FHMEAT,FCVEG,FCMILK,
     &    FCMEAT,CCARB,FRVEG,FRMILK,FRMEAT,YVEG,YMILK,YMEAT,PVEG,PMILK,PMEAT,QWMILK,QWMEAT,
     &    DELVEG,DELMILK,DELMEAT,CONVEG,CONMILK,CONMEAT)

          totvegdose = 0.0D0
          totmilkdose = 0.0D0
          totmeatdose = 0.0D0
          do l = 1, nchain
          totvegdose = totvegdose + dveg(l)
          totmilkdose = totmilkdose + dmilk(l)
          totmeatdose = totmeatdose + dmeat(l)
          enddo

       write(13,3000) n,radname(n,m),sectorname(n,j),dist,
     &     altconc,
     &     (immersion+inhalation+surface+totmeatdose+totmilkdose+totvegdose),
     &     immersion,inhalation,surface,totmeatdose,totmilkdose,totvegdose

        enddo !receptors
        enddo !wind bins
        enddo !nuclides
        enddo !stacks

        endif !end condition for writing out diagnostic output

 3000  FORMAT(i2,',',a,',',a,',',f9.1,',',ES10.3,7(',',ES10.3))
 3001  FORMAT('STACK,NUCLIDE,SECTOR,DISTANCE,CONC,TOTALDOSE,IMMERSION,INHALATION,SURFACE,MEAT,MILK,VEG')
 3002  FORMAT('# Distance as m; Concentration as Ci/m3; all dose units are mrem/year')

c ============================================================================
c Gridded diagnostic output
c ============================================================================


       if(diagflag(1:3).eq.'GRID'.or.diagflag(1:3).eq.'ALL'.or.
     &    diagflag(1:3).eq.'BOTH') then

       open(17,file='diag_grid.level4.txt',status='unknown',form='formatted')
       write(17,3012) !write units to header
       write(17,3011) !write header to file

       do n = 1, nstacks

       xcrit = 2.5 * sqrt(bldwidth(n) * bldheight(n))
       if(releaseht(n).eq.0.0) then !surface release
       bldwidth(n) = 0.0D0 !odd that comply assumes no release shape geometry for a surface (area) release
       bldheight(n) = 0.0D0
       endif

       do m = 1, nrads(n)

        do x = -5000,5000, 10
        do y = -5000,5000, 10

        call getdir(x,y,j,dist,xsector)

       !Air concentration
       CALL calc_air_concentration( dist, pctcalm(n), xcrit, releaseht(n), diameter(n),
     & flowrate(n), stacktemp(n), bldheight(n), bldwidth(n), verticalmomentum(n),
     & windbinfreq(n,j), windbinspeed(n,j), rademis(n,m), altconc, airtemp(n), transittime)


       !Wet deposition
       CALL wetdep_calc(dist,pctcalm(n),rainfall(n),windbinfreq(n,j),windbinspeed(n,j),rademis(n,m),altconc,wetdepadj)

         nchain = int(radchainlen(n,m))

         do l = 1, nchain
         imdose(l) = 0.0D0
         ihdose(l) = 0.0D0
         surfdose(l) = 0.0D0
         xdrydepvel(l) = drydepvel(n,m,l)
         xhalflife(l) = halflife(n,m,l)
         xdecaychainname(l) = decaychainname(n,m,l)
         enddo

         !Air immersion
         do l = 1, nchain
         dosefactor(l) = immersionfac(n,m,l)
         enddo

         CALL immersion_calc(progeny_max,xhalflife,dosefactor,altconc,transittime,nchain,imdose,ambientactivity)

         immersion = 0.0D0
         do l = 1, nchain
         immersion = immersion + imdose(l)
         enddo

         !Inhalation
         do l = 1, nchain
         dosefactor(l) = inhalationfac(n,m,l)
         enddo

         CALL inhalation_calc(BREATH,progeny_max,xhalflife,dosefactor,altconc,transittime,nchain,ihdose,ambientactivity)

         inhalation = 0.0D0
         do l = 1, nchain
         inhalation = inhalation + ihdose(l)
         enddo

         !Surface
         do l = 1, nchain
         dosefactor(l) = surfacefac(n,m,l)
         enddo


         CALL surface_calc(wetdepadj,progeny_max,xdrydepvel,xhalflife,xdecaychainname,
     &        dosefactor,REMCON,DEPTIM,nchain,surfdose,ambientactivity)

         surface = 0.0D0
         do l = 1, nchain
         surface = surface + surfdose(l)
         enddo

         !Ingestion
         do l = 1, nchain
         dosefactor(l) = ingestionfac(n,m,l)
         ybveg(l) = xbveg(n,m,l)
         ybfor(l) = xbfor(n,m,l)
         yfmilk(l) = xfmilk(n,m,l)
         yfmeat(l) = xfmeat(n,m,l)
         enddo

         CALL ingestion_calc(wetdepadj,transittime,progeny_max,xdrydepvel,xhalflife,
     &    xdecaychainname,dosefactor,REMCON,DEPTIM,nchain,altconc,dveg,dmeat,dmilk,
     &    ybveg,ybfor,yfmilk,yfmeat,
     &    TWEATH,TEVEG,TEMILK,TEMEAT,FHVEG,FHFEED,CH2O,QMILK,QMEAT,FHMILK,FHMEAT,FCVEG,FCMILK,
     &    FCMEAT,CCARB,FRVEG,FRMILK,FRMEAT,YVEG,YMILK,YMEAT,PVEG,PMILK,PMEAT,QWMILK,QWMEAT,
     &    DELVEG,DELMILK,DELMEAT,CONVEG,CONMILK,CONMEAT)

          totvegdose = 0.0D0
          totmilkdose = 0.0D0
          totmeatdose = 0.0D0
          do l = 1, nchain
          totvegdose = totvegdose + dveg(l)
          totmilkdose = totmilkdose + dmilk(l)
          totmeatdose = totmeatdose + dmeat(l)
          enddo

       write(17,3010) n,x,y,radname(n,m),sectorname(n,RECEP(j)),dist,
     &     altconc,
     &     (immersion+inhalation+surface+totmeatdose+totmilkdose+totvegdose),
     &     immersion,inhalation,surface,totmeatdose,totmilkdose,totvegdose

        enddo !i
        enddo !j
        enddo !nuclides
        enddo !stacks

        endif !end condition for writing out diagnostic output

 3010  FORMAT(i2,',',f8.1,',',f8.1,',',a,',',a,',',f9.1,',',ES10.3,7(',',ES10.3))
 3011  FORMAT('STACK,NUCLIDE,SECTOR,DISTANCE,CONC,TOTALDOSE,IMMERSION,INHALATION,SURFACE,MEAT,MILK,VEG')
 3012  FORMAT('# Distance as m; Concentration as Ci/m3; all dose units are mrem/year')

       END PROGRAM

c ============================================================================
c START OF SUBROUTINES
c ============================================================================

       SUBROUTINE calc_air_concentration(dist, xpctcalm, xcrit, 
     & xreleaseht, xdiameter, xflowrate, xstacktemp, xbldheight, xbldwidth, xverticalmomentum, 
     & xwindbinfreq, xwindbinspeed, xrademis, xconc, xairtemp, transittime)

       IMPLICIT NONE

       REAL*8  :: dist, xpctcalm, xcrit, xairtemp
       REAL*8  :: xreleaseht, xdiameter, xflowrate, xstacktemp
       REAL*8  :: xbldheight, xbldwidth, xwindbinfreq, xwindbinspeed
       REAL*8  :: xrademis
       CHARACTER*3 :: xverticalmomentum

       REAL*8 :: xconc, cmax
       REAL*8 :: HEFF, SIGMAZ, CAPSIG, transittime, pp

       ! Local variables
       REAL*8 :: RHOAIR, RHOSTK, STKVEL, R, FM, DELHMO, DELHBU
       REAL*8 :: FB, AREA, zz, TERM1, TERM2
       REAL*8 :: xmax, pmax
        
       REAL*8, PARAMETER :: PI = 3.14159265358979d0


       IF (xflowrate .le. 0.0) xflowrate = 0.3D0 !default flow rate

       ! ------------------------------------------------------------
       ! Plume rise
       ! ------------------------------------------------------------

       HEFF = xreleaseht

       IF (xreleaseht .GT. 2.5D0 * xbldheight .or. xreleaseht.eq. 0.0D0) THEN

       ! Temperature and density
       RHOAIR = 0.0735D0 * (80.0D0 + 460.0D0) / (xairtemp + 460.0D0)
       RHOAIR = RHOAIR * 454.0D0 / (0.3048D0 ** 3)
       RHOSTK = RHOAIR * (xairtemp + 460.0D0) / (xstacktemp + 460.0D0)

       ! Momentum rise
       AREA   = PI * (xdiameter ** 2.0D0) / 4.0D0
       STKVEL = xflowrate / AREA
       R      = STKVEL / xwindbinspeed
       FM     = (RHOSTK / RHOAIR) * STKVEL * xflowrate / PI

!       IF (xverticalmomentum .EQ. 'YES') THEN
         TERM1  = (75.0D0 * FM / (((1.0D0 + 3.0D0 / R) * xwindbinspeed) ** 2.0D0))
         TERM2  = (xreleaseht + 7.79D0 * SQRT(FM) / ((1.0D0 + 3.0D0 / R) * xwindbinspeed))

        DELHMO = 0.93D0 * (TERM1) ** (3.0D0 / 7.0D0) * 
     &                    (TERM2) ** (1.0D0 / 7.0D0)
!       ELSE
!        DELHMO = 0.0D0
!       END IF

       ! Buoyancy rise
       FB = 9.81D0 * (RHOAIR - RHOSTK) * xflowrate / (PI * RHOAIR)
       DELHBU = 23.67D0 * ((FB / (xwindbinspeed ** 3.0D0)) ** 0.6D0) * 
     &        (xreleaseht + 195.1D0 * FB / (xwindbinspeed ** 3.0D0)) ** 0.4D0

       ! Use larger of buoyancy or momentum rise
       IF (DELHMO .GT. DELHBU) THEN
         HEFF = xreleaseht + DELHMO
       ELSE
         HEFF = xreleaseht + DELHBU
       END IF

       ! ------------------------------------------------------------
       ! Gaussian plume concentration term
       ! ------------------------------------------------------------
       !pp = P = PP(dist,HEFF,0.0) for tall stack or stack = 0 (surface release)

        xmax = 0.0D0
        if (HEFF.gt.0) then
         call MAXP(HEFF,pmax,xmax)
        endif

        if (dist.lt.xmax) then !dist = xmax
         SIGMAZ = (0.06D0 * xmax) / SQRT(1.0D0 + 0.0015D0 * xmax)
         CAPSIG = SQRT(SIGMAZ**2 + (0.0/ PI))
         zz = 0.5D0 * ((HEFF / CAPSIG) ** 2.0D0)
         IF (zz .GT. 0.001D0 ) THEN
         pp = 2.032D0 * EXP(-zz) / (xmax * CAPSIG)
         ELSE
         pp = 2.032D0 / (xmax * CAPSIG)
         END IF
        else
         SIGMAZ = (0.06D0 * dist) / SQRT(1.0D0 + 0.0015D0 * dist)
         CAPSIG = SQRT(SIGMAZ**2 + (0.0/ PI))
         zz = 0.5D0 * ((HEFF / CAPSIG) ** 2.0D0)
         IF (zz .GT. 0.001D0 ) THEN
         pp = 2.032D0 * EXP(-zz) / (dist * CAPSIG)
         ELSE
         pp = 2.032D0 / (dist * CAPSIG)
         END IF
        endif

        xconc = ((xwindbinfreq / (1.0D0 - xpctcalm)) * xrademis * pp) / xwindbinspeed

       ELSE !pp = B = PP(dist,0.0,AG) for other situations
        SIGMAZ = (0.06D0 * dist) / SQRT(1.0D0 + 0.0015D0 * dist)
        CAPSIG = SQRT(SIGMAZ**2 + ((xbldheight*xbldwidth) / PI))
        zz = 0.5D0 * ((0.0 / CAPSIG) ** 2.0D0)
        IF (zz .GT. 0.001D0) then
        pp = 2.032D0 * EXP(-zz) / (dist * CAPSIG)
        ELSE
        pp = 2.032D0 / (dist * CAPSIG)
        ENDIF

       ! ------------------------------------------------------------
       ! Near-field / far-field concentration
       ! ------------------------------------------------------------

       IF (dist .LE. 0.0) THEN
        xconc = 0.0
       ELSE
       IF (dist .LE. xcrit) THEN
       IF (xbldwidth .LE. xbldheight) THEN
         xconc = (0.25 * xrademis) / 
     &                 (PI * xwindbinspeed * 1.0D0 * xbldwidth)
       ELSE
         xconc = (0.25 * xrademis) /   
     &                 (PI * xwindbinspeed * 1.0D0 * xbldheight)
       END IF !condition where building width le building height
       ELSE
       xconc = ((xwindbinfreq / (1.0D0 - xpctcalm)) * xrademis * pp) / xwindbinspeed
       END IF !condition where dist lt xcrit
       END IF !condition where dist le 0.0 

       ENDIF !end all conditions

       IF (xverticalmomentum(1:3).EQ. 'ONB') THEN ! receptor on building
        if (dist.le.3.0D0*xdiameter) then
         xconc = (1.0D0 * xrademis) / xflowrate
        else
         xconc = (30.0D0 * xrademis) / (xwindbinspeed * ( dist ** 2))
         cmax = (0.1D0 * xrademis ) * ( 1.0D0 / xflowrate)
         if(xconc.gt.cmax) xconc = cmax
        endif
       ENDIF

       IF (xconc .LT. 1.0D-32) xconc = 1.0D-32


       ! Transit time from source to receptor (days)
       transittime = (dist / xwindbinspeed) * (1.0D0 / 3600.0D0) * (1.0D0 / 24.0D0)


       END SUBROUTINE calc_air_concentration

!=================================================================================================

       SUBROUTINE wetdep_calc(dist, xpctcalm, xrainfall,
     & xwindbinfreq, xwindbinspeed, xrademis, xconc, wetdepadj)

c ============================================================================
c WET DEPOSITION ADJUSTMENT FACTOR
c ============================================================================
c Account for removal of radioactive material via precipitation (wet
c deposition) combined with dry deposition velocity. This adjusts the
c ground-level deposition for rainfall conditions.
c
c Rainfall rate is in m/yr, emissions in Ci/s, concentration in Ci/m3
c ============================================================================

       IMPLICIT NONE

       REAL*8  :: dist, xpctcalm, wetdepadj
       REAL*8  :: xwindbinfreq, xwindbinspeed
       REAL*8  :: xrademis, xconc, xrainfall, fdux

       REAL*8, PARAMETER :: PI = 3.14159265358979d0

       fdux = (xwindbinfreq/(1.0D0-xpctcalm)) / (xwindbinspeed * dist)
     
     
!       wetdepadj = (8.0 * fdux * xrainfall * 1.0E-05 * xrademis * 3600. * 24.) / (3.1416*xconc/xrademis*3600.*24.)
       wetdepadj = (8.0D0 * fdux * xrainfall * 1.0D-05 * xrademis * 3600.D0 * 24.D0) / (PI*xconc)

           !FDUX     = 0.25 / ( U * X )
           ! VWET = 8.0 * FDUX * RAINRATE * Cr * Q * SecPerDay / ( Pi * C )

       END SUBROUTINE wetdep_calc

!=================================================================================================

       SUBROUTINE immersion_calc(progeny_max,xhalflife,dosefactor,xconc,transittime,nchain,imdose,ambientactivity)

       IMPLICIT NONE

       INTEGER progeny_max

       REAL*8 xhalflife(progeny_max)              !radionuclide half life (years)
       REAL*8 imdose(progeny_max)                 !immersion dose
       REAL*8 sourceterm(progeny_max)             !source term for decay calculation
       REAL*8 initialamt(progeny_max)             !initial amount of nuclide
       REAL*8 activity(progeny_max)               !computed activity (Ci/m3)
       REAL*8 ambientactivity(progeny_max)        !activity in air
       REAL*8 dosefactor(progeny_max)             !dose factors 

       REAL*8 :: transittime,xconc
       REAL*8 :: xtime, xremove
       INTEGER :: nchain,l


         do l = 1, progeny_max !nchain !loop over radionuclide and progeny
         sourceterm(l) = 0.0D0
         initialamt(l) = 0.0D0
         activity(l) = 0.0D0
         ambientactivity(l) = 0.0D0
         imdose(l) = 0.0D0
         enddo

         initialamt(1) = xconc
         xremove = 0.0D0
         xtime = transittime

      CALL skrable(progeny_max,activity,sourceterm,xtime,nchain,xremove,xhalflife,initialamt)

         do l = 1, nchain
         ambientactivity(l) = activity(l)
         imdose(l) = activity(l) * dosefactor(l)
         enddo

         END SUBROUTINE immersion_calc

!=======================================================================================

       SUBROUTINE inhalation_calc(breath,progeny_max,xhalflife,dosefactor,xconc,transittime,nchain,ihdose,ambientactivity)

       IMPLICIT NONE

       INTEGER progeny_max

       REAL*8 xhalflife(progeny_max)              !radionuclide half life (years)
       REAL*8 ihdose(progeny_max)                 !inhalation dose
       REAL*8 sourceterm(progeny_max)             !source term for decay calculation
       REAL*8 initialamt(progeny_max)             !initial amount of nuclide
       REAL*8 activity(progeny_max)               !computed activity (Ci/m3)
       REAL*8 ambientactivity(progeny_max)        !activity in air
       REAL*8 dosefactor(progeny_max)             !dose factors
 
       DOUBLE PRECISION breath

       REAL*8 :: transittime,xconc
       REAL*8 :: xtime, xremove
       INTEGER :: nchain,l


         do l = 1, progeny_max !nchain !loop over radionuclide and progeny
         sourceterm(l) = 0.0D0
         initialamt(l) = 0.0D0
         activity(l) = 0.0D0
         ambientactivity(l) = 0.0D0
         ihdose(l) = 0.0D0
         enddo

         initialamt(1) = xconc
         xremove = 0.0D0
         xtime = transittime

      CALL skrable(progeny_max,activity,sourceterm,xtime,nchain,xremove,xhalflife,initialamt)

         do l = 1, nchain
         ambientactivity(l) = activity(l)
         ihdose(l) = activity(l) * dosefactor(l) * breath
         enddo

         END SUBROUTINE inhalation_calc

!=============================================================================================
       SUBROUTINE surface_calc(wetdepadj,progeny_max,xdrydepvel,xhalflife,xdecaychainname,
     &    dosefactor,REMCON,DEPTIM,nchain,surfdose,ambientactivity)

c ============================================================================
c SURFACE DEPOSITION DOSE CALCULATION
c ============================================================================
c Calculate doses from external radiation exposure to radionuclides
c deposited on the ground surface. Accounts for:
c   - Dry deposition (particle settling)
c   - Wet deposition (rain removal)
c   - Noble gases (no deposition): HE, NE, AR, KR, XE, RN
c ============================================================================


       IMPLICIT NONE

       INTEGER progeny_max

       REAL*8 xhalflife(progeny_max)              !radionuclide half life (years)
       REAL*8 surfdose(progeny_max)               !surface dose
       REAL*8 sourceterm(progeny_max)             !source term for decay calculation
       REAL*8 initialamt(progeny_max)             !initial amount of nuclide
       REAL*8 activity(progeny_max)               !computed activity (Ci/m3)
       REAL*8 ambientactivity(progeny_max)        !activity in air
       REAL*8 dosefactor(progeny_max)             !dose factors
       REAL*8 xdrydepvel(progeny_max)             !dry deposition velocities

       REAL*8 :: REMCON,DEPTIM
       REAL*8 :: xtime, xremove, wetdepadj
       INTEGER :: nchain,l

       CHARACTER*8 xdecaychainname(progeny_max)


         do l = 1, progeny_max !nchain !loop over radionuclide and progeny
         sourceterm(l) = ambientactivity(l)
         initialamt(l) = 0.0D0
         activity(l) = 0.0D0
         surfdose(l) = 0.0D0
         enddo

         xremove = REMCON / 365.D0 !from original comply
         xtime = DEPTIM * 365.D0  !100 days is the dry dep time from original comply

      CALL skrable(progeny_max,activity,sourceterm,xtime,nchain,xremove,xhalflife,initialamt)

         do l = 1, nchain
          if(xdecaychainname(l)(1:2).eq.'HE'.or.
     &       xdecaychainname(l)(1:2).eq.'NE'.or.
     &       xdecaychainname(l)(1:2).eq.'AR'.or.
     &       xdecaychainname(l)(1:2).eq.'KR'.or.
     &       xdecaychainname(l)(1:2).eq.'XE'.or.
     &       xdecaychainname(l)(1:2).eq.'RN') then
          surfdose(l) = activity(l) * dosefactor(l) * xdrydepvel(l)
          else
          surfdose(l) = activity(l) * dosefactor(l) * (xdrydepvel(l)+wetdepadj)
          endif
         enddo

         END SUBROUTINE surface_calc

!=======================================================================================

         SUBROUTINE ingestion_calc(wetdepadj,transittime,progeny_max,xdrydepvel,xhalflife,
     &    xdecaychainname,dosefactor,REMCON,DEPTIM,nchain,xconc,dveg,dmeat,dmilk,
     &    ybveg,ybfor,yfmilk,yfmeat,
     &    TWEATH,TEVEG,TEMILK,TEMEAT,FHVEG,FHFEED,CH2O,QMILK,QMEAT,FHMILK,FHMEAT,FCVEG,FCMILK,
     &    FCMEAT,CCARB,FRVEG,FRMILK,FRMEAT,YVEG,YMILK,YMEAT,PVEG,PMILK,PMEAT,QWMILK,QWMEAT,
     &    DELVEG,DELMILK,DELMEAT,CONVEG,CONMILK,CONMEAT)

       IMPLICIT NONE

       INTEGER progeny_max

       REAL*8 xhalflife(progeny_max)              !radionuclide half life (years)
       REAL*8 ingdose(progeny_max)                !ingestion dose
       REAL*8 sourceterm(progeny_max)             !source term for decay calculation
       REAL*8 initialamt(progeny_max)             !initial amount of nuclide
       REAL*8 activity(progeny_max)               !computed activity (Ci/m3)
       REAL*8 ambientactivity(progeny_max)        !activity in air
       REAL*8 dosefactor(progeny_max)             !dose factors
       REAL*8 xdrydepvel(progeny_max)             !dry deposition velocities
       REAL*8 normsourceactivity(progeny_max)
       REAL*8 aveglf(progeny_max)
       REAL*8 avegrt(progeny_max)
       REAL*8 amilklf(progeny_max)
       REAL*8 amilkrt(progeny_max)
       REAL*8 ameatlf(progeny_max)
       REAL*8 ameatrt(progeny_max)
       REAL*8 cfveg(progeny_max)
       REAL*8 cfmilk(progeny_max)
       REAL*8 cfmeat(progeny_max)
       REAL*8 ybveg(progeny_max)
       REAL*8 ybfor(progeny_max)
       REAL*8 yfmilk(progeny_max)
       REAL*8 yfmeat(progeny_max)
       REAL*8 dveg(progeny_max)
       REAL*8 dmilk(progeny_max)
       REAL*8 dmeat(progeny_max)

       REAL*8 :: REMCON,DEPTIM,TWEATH,TEVEG,TEMILK,TEMEAT,PMILK,PMEAT,QWMILK,QWMEAT,DELVEG
       REAL*8 :: FHVEG,FHFEED,CH2O,QMILK,QMEAT,FHMILK,FCVEG,FCMILK,FHMEAT,CONVEG,DELMEAT
       REAL*8 :: FCMEAT,CCARB,FRVEG,FRMILK,FRMEAT,YVEG,YMILK,YMEAT,PVEG,CONMILK,CONMEAT,DELMILK
       REAL*8 :: xtime, xremove, wetdepadj, transittime,xconc
       INTEGER :: nchain,l

       CHARACTER*8 xdecaychainname(progeny_max)

c ============================================================================
c INGESTION PATHWAY NORMALIZED ACTIVITY CALCULATION
c ============================================================================
c Calculate normalized surface activity (for unit initial concentration)
c to use as basis for ingestion pathway calculations. This is then
c multiplied by sector-dependent transfer factors to get pathway doses.
c ============================================================================

         do l = 1, nchain !nchain !loop over radionuclide and progeny
         sourceterm(l) = 0.0D0
         initialamt(l) = 0.0D0
         activity(l) = 0.0D0
         enddo

         initialamt(1) = 1.0D0
         xremove = 0.0D0
         xtime = transittime


      CALL skrable(progeny_max,activity,sourceterm,xtime,nchain,xremove,xhalflife,initialamt)

         do l = 1, nchain
          if(xdecaychainname(l)(1:2).eq.'HE'.or.
     &       xdecaychainname(l)(1:2).eq.'NE'.or.
     &       xdecaychainname(l)(1:2).eq.'AR'.or.
     &       xdecaychainname(l)(1:2).eq.'KR'.or.
     &       xdecaychainname(l)(1:2).eq.'XE'.or.
     &       xdecaychainname(l)(1:2).eq.'RN') then
          normsourceactivity(l) = activity(l) * xdrydepvel(l)
          else
          normsourceactivity(l) = activity(l) * (xdrydepvel(l)+wetdepadj)
          endif
         enddo

c ============================================================================
c VEGETABLE INGESTION PATHWAY
c ============================================================================
c Calculate activity in vegetables via:
c   - Leaf deposition and weathering (short-term, TWEATH=0.693/12 day-1)
c   - Root uptake from soil (long-term, residence time ~100 years)
c Equations follow NCRP Commentary 3 recommendations.
c ============================================================================

         do l = 1, nchain !loop over radionuclide and progeny
         sourceterm(l) = normsourceactivity(l)
         initialamt(l) = 0.0D0
         activity(l) = 0.0D0
         enddo

         xremove = 0.693D0 / TWEATH
         xtime = TEVEG

      CALL skrable(progeny_max,activity,sourceterm,xtime,nchain,xremove,xhalflife,initialamt)

         do l = 1, nchain
         aveglf(l) = activity(l)
         enddo

         do l = 1, nchain
         sourceterm(l) = normsourceactivity(l)
         initialamt(l) = 0.0D0
         activity(l) = 0.0D0
         enddo

         xremove = REMCON / 365.D0  ! REMCON variable convert 1/yr to 1/day
         xtime = DEPTIM * 365.D0 ! DEPTIM variable convert yr to day

      CALL skrable(progeny_max,activity,sourceterm,xtime,nchain,xremove,xhalflife,initialamt)

         do l = 1, nchain
         avegrt(l) = activity(l)
         enddo

c ============================================================================
c MILK INGESTION PATHWAY (VIA FORAGE)
c ============================================================================
c Calculate activity in milk via:
c   - Forage leaf deposition and weathering (short-term)
c   - Forage root uptake from soil (long-term)
c   - Transfer to milk via cow consumption and biological transfer factor
c ============================================================================

         do l = 1, nchain !loop over radionuclide and progeny
         sourceterm(l) = normsourceactivity(l)
         initialamt(l) = 0.0D0
         activity(l) = 0.0D0
         enddo

         xremove = 0.693D0 / TWEATH
         xtime = TEMILK

      CALL skrable(progeny_max,activity,sourceterm,xtime,nchain,xremove,xhalflife,initialamt)

         do l = 1, nchain
         amilklf(l) = activity(l)
         enddo

         do l = 1, nchain
         sourceterm(l) = normsourceactivity(l)
         initialamt(l) = 0.0D0
         activity(l) = 0.0D0
         enddo

         xremove = REMCON / 365.D0 ! REMCON variable
         xtime = DEPTIM * 365.D0 ! DEPTIM variable

      CALL skrable(progeny_max,activity,sourceterm,xtime,nchain,xremove,xhalflife,initialamt)

         do l = 1, nchain
         amilkrt(l) = activity(l)
         enddo


c ============================================================================
c MEAT INGESTION PATHWAY (VIA FORAGE)
c ============================================================================
c Calculate activity in meat via:
c   - Forage leaf deposition and weathering (short-term)
c   - Forage root uptake from soil (long-term)
c   - Transfer to meat via animal consumption and biological transfer factor
c ============================================================================

         do l = 1, nchain !loop over radionuclide and progeny
         sourceterm(l) = normsourceactivity(l)
         initialamt(l) = 0.0D0
         activity(l) = 0.0D0
         enddo

         xremove = 0.693D0 / TWEATH
         xtime = TEMEAT

      CALL skrable(progeny_max,activity,sourceterm,xtime,nchain,xremove,xhalflife,initialamt)

         do l = 1, nchain
         ameatlf(l) = activity(l)
         enddo

         do l = 1, nchain
         sourceterm(l) = normsourceactivity(l)
         initialamt(l) = 0.0D0
         activity(l) = 0.0D0
         enddo

         xremove = REMCON / 365.D0  ! REMCON variable
         xtime = DEPTIM * 365.D0 ! DEPTIM variable

      CALL skrable(progeny_max,activity,sourceterm,xtime,nchain,xremove,xhalflife,initialamt)

         do l = 1, nchain
         ameatrt(l) = activity(l)
         enddo

c ============================================================================
c FOOD TRANSFER FACTOR CALCULATIONS
c ============================================================================
c Calculate nuclide concentration in food media (vegetables, milk, meat)
c using element-specific transfer models:
c   - Tritium (H-3): water-based model (high transfer to biota)
c   - Carbon-14: carbon cycle model (high transfer to biota)
c   - Other nuclides: NCRP Commentary 3 Equation B2 model
c ============================================================================

         do l = 1, nchain

          if(xdecaychainname(l)(1:2).eq.'H-') then !H-3 (tritium) -  D. A. Baker, et al, EPA 600/9-76-016, July 1976.
          cfveg(l) = (xconc*9.0D0*FHVEG/CH2O)
          cfmilk(l) = (xconc*9.0D0*FHFEED/CH2O)*QMILK*FHMILK/(FHFEED*QMILK + QWMILK/9.0D0)
          cfmeat(l) = (xconc*9.0D0*FHFEED/CH2O)*QMEAT*FHMEAT/(FHFEED*QMEAT + QWMEAT/9.0D0)

          elseif(xdecaychainname(l)(1:2).eq.'C-') then !C14 - D. A. Baker, et al, EPA 600/9-76-016, July 1976.
          cfveg(l) = xconc*(FCVEG/CCARB)
          cfmilk(l) = xconc*(FCMILK/CCARB)
          cfmeat(l) = xconc*(FCMEAT/CCARB)

          else !Equation B2 of NCRP Commentary 3
          cfveg(l) =  xconc * ((FRVEG/YVEG)*aveglf(l)+(ybveg(l)/PVEG)*avegrt(l))
          cfmilk(l) = xconc * ((FRMILK/YMILK)*amilklf(l)+(ybfor(l)/PMILK)*amilkrt(l))*yfmilk(l)*QMILK
          cfmeat(l) = xconc * ((FRMEAT/YMEAT)*ameatlf(l)+(ybfor(l)/PMEAT)*ameatrt(l))*yfmeat(l)*QMEAT
           endif

        enddo


c ============================================================================
c INGESTION DOSE CALCULATIONS - VEGETABLES, MILK, MEAT
c ============================================================================
c For each food pathway:
c   - Decay concentration in food from harvest to consumption
c   - Apply ingestion dose conversion factor
c   - Multiply by consumption rate (ingestion factor)
c ============================================================================

           do l = 1, nchain !loop over radionuclide and progeny
           sourceterm(l) = 0.0D0
           initialamt(l) = cfveg(l)
           activity(l) = 0.0D0
           enddo

           xremove = 0.0D0
           xtime = DELVEG

           CALL skrable(progeny_max,activity,sourceterm,xtime,nchain,xremove,xhalflife,initialamt)

            do l = 1, nchain
            dveg(l) = activity(l) * dosefactor(l) * CONVEG
            enddo



           do l = 1, nchain !loop over radionuclide and progeny
           sourceterm(l) = 0.0D0
           initialamt(l) = cfmilk(l)
           activity(l) = 0.0D0
           enddo

           xremove = 0.0D0
           xtime = DELMILK

           CALL skrable(progeny_max,activity,sourceterm,xtime,nchain,xremove,xhalflife,initialamt)

            do l = 1, nchain
            dmilk(l) = activity(l) * dosefactor(l) * CONMILK
            enddo


           do l = 1, nchain !loop over radionuclide and progeny
           sourceterm(l) = 0.0D0
           initialamt(l) = cfmeat(l)
           activity(l) = 0.0D0
           enddo

           xremove = 0.0D0
           xtime = DELMEAT

           CALL skrable(progeny_max,activity,sourceterm,xtime,nchain,xremove,xhalflife,initialamt)

            do l = 1, nchain
            dmeat(l) = activity(l) * dosefactor(l) * CONMEAT
            enddo


       END SUBROUTINE ingestion_calc

!=========================================================================================


      SUBROUTINE GETDIR(X, Y, IDX, DIST, SECTOR)
!     ------------------------------------------------------------------
!     PURPOSE: COMPUTE 16-POINT COMPASS SECTOR FROM (X, Y) COORDINATES
!     INPUTS:  X      - REAL, EAST-WEST DISTANCE FROM ORIGIN (+E / -W)
!              Y      - REAL, NORTH-SOUTH DISTANCE FROM ORIGIN (+N / -S)
!     OUTPUT:  SECTOR - CHARACTER*4, COMPASS LABEL OR 'NONE' AT ORIGIN
!     ------------------------------------------------------------------

      IMPLICIT NONE

      REAL*8 X, Y, DIST
      CHARACTER*4 SECTOR

      REAL*8 DEG, BEARNG
      INTEGER IDX
      CHARACTER*3 DIRS(16)

      REAL*8, PARAMETER :: PI = 3.14159265358979d0

      DATA DIRS / 'N  ', 'NNE', 'NE ', 'ENE',
     +            'E  ', 'ESE', 'SE ', 'SSE',
     +            'S  ', 'SSW', 'SW ', 'WSW',
     +            'W  ', 'WNW', 'NW ', 'NNW' /

      IF (X .EQ. 0.0 .AND. Y .EQ. 0.0) THEN
         SECTOR = 'NONE'
         DIST = 10.0D0
         IDX = 1 !arbitrarily use north when at the source itself
      ELSE
         DEG = ATAN2(Y, X) * (180.D0 / PI)
         BEARNG = 90.D0 - DEG
         IF (BEARNG .LT. 0.0D0) BEARNG = BEARNG + 360.0D0
         IDX = MOD(INT((BEARNG + 11.25D0) / 22.5D0), 16) + 1
         SECTOR = DIRS(IDX)
         DIST = DSQRT(X**2 + Y**2)
      END IF

      RETURN

      END SUBROUTINE GETDIR

!=========================================================================================


      SUBROUTINE MAXP( H, PMAX, XMAX )

C**********************************************************************
C*  FIND XMAX WHERE PP(X,H,0) IS MAXIMUM                              *
C**********************************************************************

      REAL*8 H, PMAX, XMAX
      REAL*8 XLOW, XUP, XMID
      REAL*8 PLOW, PMID, PUP
      REAL*8 DELX
      REAL*8 HH(129), XX(129)
      INTEGER I

C     --- Table: H -> X at maximum P ---
      DATA HH /
     &   1.0D0,   2.0D0,   3.0D0,   4.0D0,   5.0D0,
     &   6.0D0,   7.0D0,   8.0D0,   9.0D0,  10.0D0,
     &  11.0D0,  12.0D0,  13.0D0,  14.0D0,  15.0D0,
     &  16.0D0,  17.0D0,  18.0D0,  19.0D0,  20.0D0,
     &  21.0D0,  22.0D0,  23.0D0,  24.0D0,  25.0D0,
     &  26.0D0,  27.0D0,  28.0D0,  29.0D0,  30.0D0,
     &  31.0D0,  32.0D0,  33.0D0,  34.0D0,  35.0D0,
     &  36.0D0,  37.0D0,  38.0D0,  39.0D0,  40.0D0,
     &  41.0D0,  42.0D0,  43.0D0,  44.0D0,  45.0D0,
     &  46.0D0,  47.0D0,  48.0D0,  49.0D0,  50.0D0,
     &  51.0D0,  52.0D0,  53.0D0,  54.0D0,  55.0D0,
     &  56.0D0,  57.0D0,  58.0D0,  59.0D0,  60.0D0,
     &  61.0D0,  62.0D0,  63.0D0,  64.0D0,  65.0D0,
     &  66.0D0,  67.0D0,  68.0D0,  69.0D0,  70.0D0,
     &  71.0D0,  72.0D0,  73.0D0,  74.0D0,  75.0D0,
     &  76.0D0,  77.0D0,  78.0D0,  79.0D0,  80.0D0,
     &  81.0D0,  82.0D0,  83.0D0,  84.0D0,  85.0D0,
     &  86.0D0,  87.0D0,  88.0D0,  89.0D0,  90.0D0,
     &  91.0D0,  92.0D0,  93.0D0,  94.0D0,  95.0D0,
     &  96.0D0,  97.0D0,  98.0D0,  99.0D0, 100.0D0,
     & 110.0D0, 120.0D0, 130.0D0, 140.0D0, 150.0D0,
     & 160.0D0, 170.0D0, 180.0D0, 190.0D0, 200.0D0,
     & 220.0D0, 240.0D0, 260.0D0, 280.0D0, 300.0D0,
     & 350.0D0, 400.0D0, 450.0D0, 500.0D0, 550.0D0,
     & 600.0D0, 650.0D0, 700.0D0, 750.0D0, 800.0D0,
     & 850.0D0, 900.0D0, 950.0D0,1000.0D0 /

      DATA XX /
     &   8.76750374D0,  18.52621080D0,  30.23082350D0,
     &  42.14927290D0,  53.96775820D0,  69.07896420D0,
     &  80.74008180D0,  96.74093630D0, 113.46733100D0,
     & 124.42367600D0, 141.56265300D0, 151.58261100D0,
     & 160.57955900D0, 177.52858000D0, 194.91195700D0,
     & 212.71072400D0, 230.90789800D0, 237.51951600D0,
     & 242.86346400D0, 260.33010900D0, 278.10879500D0,
     & 296.18981900D0, 314.56417800D0, 333.22366300D0,
     & 352.16043100D0, 371.36731000D0, 390.83758500D0,
     & 410.56481900D0, 415.99679600D0, 420.83245800D0,
     & 426.34710700D0, 445.07446300D0, 464.01013200D0,
     & 483.15008500D0, 502.49038700D0, 522.02722200D0,
     & 541.75720200D0, 561.67688000D0, 581.78308100D0,
     & 602.07257100D0, 622.54241900D0, 643.18981900D0,
     & 664.01196300D0, 685.00622600D0, 706.17010500D0,
     & 727.50109900D0, 748.99700900D0, 770.65533400D0,
     & 792.47406000D0, 814.45105000D0, 836.58410600D0,
     & 858.87133800D0, 881.31079100D0, 903.90075700D0,
     & 926.63916000D0, 949.52453600D0, 972.55493200D0,
     & 995.72876000D0,1019.04468000D0,1042.50073000D0,
     &1066.09570000D0,1089.82788000D0,1113.69604000D0,
     &1137.69873000D0,1161.83447000D0,1186.10205000D0,
     &1210.50024000D0,1235.02759000D0,1259.68286000D0,
     &1284.46521000D0,1309.37305000D0,1334.40540000D0,
     &1359.56116000D0,1384.83911000D0,1410.23840000D0,
     &1435.75781000D0,1461.39636000D0,1487.15308000D0,
     &1513.02686000D0,1539.01709000D0,1565.12231000D0,
     &1591.34204000D0,1617.67529000D0,1644.12085000D0,
     &1670.67822000D0,1697.34644000D0,1724.12463000D0,
     &1751.01196000D0,1778.00781000D0,1805.11108000D0,
     &1832.32129000D0,1859.63745000D0,1887.05908000D0,
     &1914.58521000D0,1942.21521000D0,1969.94849000D0,
     &1997.78394000D0,2025.72119000D0,2053.75977000D0,
     &2081.89868000D0,2368.67383000D0,2664.83911000D0,
     &3282.53271000D0,3629.00122000D0,3984.34863000D0,
     &4348.18701000D0,4720.16992000D0,5366.60059000D0,
     &6065.17432000D0,6501.37939000D0,7396.92480000D0,
     &9198.33008000D0,10251.25200000D0,11920.05860000D0,
     &13087.25590000D0,16997.97270000D0,21517.41020000D0,
     &25237.74220000D0,30820.03710000D0,37208.56640000D0,
     &41860.91410000D0,49608.53520000D0,54844.67190000D0,
     &64161.60160000D0,70020.64060000D0,78852.00000000D0,
     &87683.97660000D0,94343.85160000D0,108178.82800000D0 /


C     Find bracketing interval with binary search.
      IF ( H .LE. HH(1) ) THEN
         XLOW = XX(1)
         XUP  = XX(2)
      ELSE IF ( H .GE. HH(129) ) THEN
         XLOW = XX(128)
         XUP  = XX(129)
      ELSE
         I = 1
   10    CONTINUE
         IF ( H .LT. HH(I+1) ) THEN
            XLOW = XX(I)
            XUP  = XX(I+1)
         ELSE
            I = I + 1
            GOTO 10
         ENDIF
      ENDIF

C     One-dimensional ternary-style shrinking around the peak.
C     Because PP is smooth and unimodal in this range, this is faster
C     and simpler than the old heuristic.
   20 CONTINUE

      DELX = 0.5D0 * ( XUP - XLOW )
      IF ( DELX .LE. 1.0D-12 ) THEN
         XMAX = 0.5D0 * ( XLOW + XUP )
         PMAX = PP( XMAX, H, 0.0D0 )
         RETURN
      ENDIF

      XMID = 0.5D0 * ( XLOW + XUP )

      PLOW = PP( XLOW, H, 0.0D0 )
      PMID = PP( XMID, H, 0.0D0 )
      PUP  = PP( XUP,  H, 0.0D0 )

      IF ( PMID .GE. PLOW .AND. PMID .GE. PUP ) THEN
         IF ( PUP .GT. PLOW ) THEN
            XLOW = XMID
         ELSE
            XUP = XMID
         ENDIF
      ELSE IF ( PLOW .GT. PUP ) THEN
         XUP = XMID
      ELSE
         XLOW = XMID
      ENDIF

      IF ( DABS( XUP - XLOW ) / ( DABS( XUP ) + 1.0D0 ) .GT. 1.0D-6 ) THEN
         GOTO 20
      ENDIF

      XMAX = 0.5D0 * ( XLOW + XUP )
      PMAX = PP( XMAX, H, 0.0D0 )

      END SUBROUTINE MAXP

!=============================================================================

      REAL*8 FUNCTION PP( X, H, AG )

      REAL*8 X, H, AG
      REAL*8 SIGMAZ, CAPSIG, ZZ

      SIGMAZ = 0.06D0 * X / DSQRT( 1.0D0 + 0.0015D0 * X )
      CAPSIG = DSQRT( SIGMAZ * SIGMAZ + AG / 3.14D0 )
      ZZ = 0.5D0 * ( H / CAPSIG )**2

      IF ( ZZ .GT. 0.001D0 ) THEN
         PP = 2.032D0 * DEXP( -ZZ ) / ( X * CAPSIG )
      ELSE
         PP = 2.032D0 / ( X * CAPSIG )
      ENDIF

      END FUNCTION PP

