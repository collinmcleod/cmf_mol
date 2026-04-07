!
! Read in number of energy levels.
!
	  IOS=0
          L1=0
	  DO WHILE(L1 .EQ. 0 .AND. IOS .EQ. 0)
	    READ(LUIN,'(A)',IOSTAT=IOS)STRING
	    L1=INDEX(STRING,'!Number of energy levels')
	  END DO
	  IF(IOS .NE. 0)THEN
	    WRITE(LUER,*)'Error in RDPHOT_GEN_V1: ',DESC
	    WRITE(LUER,*)'Number of energy levels string not found'
	    STOP
	  ELSE
	    READ(STRING,*,IOSTAT=IOS)NTERMS(PHOT_ID)
	    IF(IOS .NE. 0)THEN
	      WRITE(LUER,*)' Error reading NTERMS in RDPHOT_GEN_V1: ',DESC
	      WRITE(LUER,*)'PHOT_ID=',PHOT_ID
	      STOP
	    END IF
	  END IF
!
! Read in number of data pairs.
!
	  L1=0
	  IOS=0
	  DO WHILE(L1 .EQ. 0 .AND. IOS .EQ. 0)
	    READ(LUIN,'(A)',IOSTAT=IOS)STRING
	    L1=INDEX(STRING,'!Total number of data pairs')
	  END DO
	  IF(IOS .NE. 0)THEN
	    WRITE(LUER,*)'Error in RDPHOT_GEN_V1: ',DESC
	    WRITE(LUER,*)'Total number of data pairs not found'
	    STOP
	  ELSE
	    READ(STRING,*,IOSTAT=IOS)N_DP(PHOT_ID)
	    IF(IOS .NE. 0)THEN
	      WRITE(LUER,*)' Error reading number of data ',
	1                      ' pairs in RDPHOT_GEN_V1: ',DESC
	      WRITE(LUER,*)'PHOT_ID=',PHOT_ID
	      STOP
	    END IF
	  END IF
