C Written by Karol Langner, 2005
C Compiled with f2py and used in pycamm
C --------------------------------------------------------
C This code calculates interactions between two sets of
C  CAMM expanions in an exponent-truncated scheme, using
C  nontraceless, unnormalized moments.
C Relavant publications:
C  1. W.A. Sokalski and A. Sawaryn, A., J. Chem. Phys., 87(1), 1987 (pp. 526-534)
C  2. J. Cipriani, B. Silvi, Mol. Phys., 45(2), 1982 (pp. 259-272)
C --------------------------------------------------------
C Subroutines found below
C --------------------------------------------------------
C energy   - interaction (scalar)
C energy1D - interactions for levels 0-L (vector)
C energy2D - interactions between multipoles l1+l2=L (array)
C energy3D - interaction levels for all pairs of centers
C energy4D - all interactions for all pairs of centers
C --------------------------------------------------------
C Variable names used
C --------------------------------------------------------
C r1, r2       - coordinates of expansion centers
C MAP          - index -> coordinate exponents map
C CAMM1, CAMM2 - CAMMs in the order given by MAP
C                 unnormalized for their occurance in multipoles
C L            - interaction level considered
C                 CAMMs must have moments up to order L
C NF           - flag if energy expansion should truncated
C                based on exponents (NF=0) or moments (NF.NE.0)
C --------------------------------------------------------
C Auxillary array names used
C --------------------------------------------------------
C F(n)    - n!
C Fdn(n)  - F(2*n) / F(n)
C Pm1(n)  - (-1.0)**n
C P2(n)   - (2.0)**n
C NMIN(n) - lowest index for moment of order L
C NMIN(n) - lowest index for moment of order L
C --------------------------------------------------------
C
C
C
C --------------------------------------------------------
      subroutine potential(r1,r2,MAP,CAMM1,L,NF,N1,NM,E)
C --------------------------------------------------------
      implicit double precision (A-H,O-Z)
C --------------------------------------------------------
      dimension r1(N1,3), r2(3)
      dimension MAP(NM,3), CAMM1(N1,NM)
C --------------------------------------------------------
Cf2py intent(in,copy) r1, r2, CAMM1, MAP, L, NF
Cf2py integer intent(hide),depend(r1) :: N1=shape(r1,0)
Cf2py integer intent(hide),depend(MAP) :: NM=shape(MAP,0)
Cf2py intent(hide,out) :: E
C --------------------------------------------------------
      dimension NMIN(0:16),NMAX(0:16)
      DIMENSION PM1(0:24),P2(0:24),F(0:16),FDN(0:16)
      data NMIN /1,2, 5,11,21,36,57, 85,121,166,221,
     *           287,365,456,561,681,817/
      data NMAX /1,4,10,20,35,56,84,120,165,220,286,
     *           364,455,560,680,816,969/
      data Pm1 /1.,-1.,1.,-1.,1.,-1.,1.,-1.,1.,-1.,1.,-1.,1.,
     *             -1.,1.,-1.,1.,-1.,1.,-1.,1.,-1.,1.,-1.,1./
      data P2 /1, 2, 4, 8, 16, 32, 64, 128, 256, 512, 1024,
     * 2048, 4096, 8192, 16384, 32768, 65536, 131072, 262144,
     * 524288, 1048576, 2097152, 4194304, 8388608, 16777216/
      DATA F /1, 1, 2, 6, 24, 120, 720, 5040,
     * 4032D+01,     36288D+01,        36288D+02,
     * 399168D+02,    4790016D+02,     62270208D+02,
     * 871782912D+02, 13076743680D+02, 209227898880D+02/
      data Fdn /1, 2, 12, 120, 1680, 30240, 665280,
     * 1729728D+01,          5189184D+02,
     * 176432256D+02,        6704425728D+02,
     * 281585880576D+02,     12952950506496D+02,
     * 6476475253248D+04,    349729663675392D+04,
     * 20284320493172736D+04,1257627870576709632D+04/
      PARAMETER (ZERO=0.0D+00,ONE=1.0D+00)
C --------------------------------------------------------
C Normlize moments to their occurance in multipoles
      do m = 1,NMAX(L)
        x = ONE / (F(MAP(m,1))*F(MAP(m,2))*F(MAP(m,3)))
        do i = 1,N1
          CAMM1(i,m) = x * CAMM1(i,m)
        enddo
      enddo
C --------------------------------------------------------
C Loop over pairs of atoms
      do in1 = 1,N1
      dx = r1(in1,1) - r2(1)
      dy = r1(in1,2) - r2(2)
      dz = r1(in1,3) - r2(3)
      r = sqrt(dx*dx + dy*dy + dz*dz)
      ri = ONE / r
      rx = dx * ri
      ry = dy * ri
      rz = dz * ri
C --------------------------------------------------------
C Loop over levels of expansions
      do l1 = 0,L
      LL = L-l1
      if (NF.ne.0) LL = L
      l2=0
      n = l1+l2
      rf = Pm1(n) * ri**(n+1) / P2(n)
C --------------------------------------------------------
C Loop over moments on given level
      do m1 = NMIN(l1),NMAX(l1)
      i1 = MAP(m1,1)
      j1 = MAP(m1,2)
      k1 = MAP(m1,3)
      m2=0
      i2 = MAP(m2,1)
      j2 = MAP(m2,2)
      k2 = MAP(m2,3)
C --------------------------------------------------------
C Evaluate value of interaction tensor
      i = i1+i2
      j = j1+j2
      k = k1+k2
      T = ZERO
      do ii = 0,i/2
      iii = i-2*ii
      do jj = 0,j/2
      jjj = j-2*jj
      do kk = 0,k/2
      kkk = k-2*kk
      nn = ii+jj+kk
      T = T
     *  + Pm1(nn) * Fdn(n-nn)
     *  * rx**iii * ry**jjj * rz**kkk
     *  / (F(ii)*F(jj)*F(kk) * F(iii)*F(jjj)*F(kkk))
      enddo
      enddo
      enddo
      T = T * F(i) * F(j) * F(k) * rf
C --------------------------------------------------------
C Sum the contribution into E
      x = Pm1(l2) * CAMM1(in1,m1) * T 
c      write(*,'(8I4,2F10.6)') in1,in2,i1,i2,j1,j2,k1,k2, r,x
      E = E + x
C --------------------------------------------------------
C End loop over moments on given level
      enddo
   
C --------------------------------------------------------
C End loop over levels of expansions
      enddo
C --------------------------------------------------------
C End loop over pairs of atoms
      enddo
C --------------------------------------------------------
      end subroutine potential
C --------------------------------------------------------
C
C
C        
C --------------------------------------------------------
C --------------------------------------------------------
      subroutine field(r1,r2,MAP,CAMM1,L,NF,N1,NM,E)
C --------------------------------------------------------
      implicit double precision (A-H,O-Z)
C --------------------------------------------------------
      dimension r1(N1,3), r2(3),E(3)
      dimension MAP(NM,3), CAMM1(N1,NM)
C --------------------------------------------------------
Cf2py intent(in,copy) r1, r2, CAMM1, MAP, L, NF
Cf2py integer intent(hide),depend(r1) :: N1=shape(r1,0)
Cf2py integer intent(hide),depend(MAP) :: NM=shape(MAP,0)
Cf2py intent(hide,out) :: E
C --------------------------------------------------------
      dimension NMIN(0:16),NMAX(0:16)
      DIMENSION PM1(0:24),P2(0:24),F(0:16),FDN(0:16)
      data NMIN /1,2, 5,11,21,36,57, 85,121,166,221,
     *           287,365,456,561,681,817/
      data NMAX /1,4,10,20,35,56,84,120,165,220,286,
     *           364,455,560,680,816,969/
      data Pm1 /1.,-1.,1.,-1.,1.,-1.,1.,-1.,1.,-1.,1.,-1.,1.,
     *             -1.,1.,-1.,1.,-1.,1.,-1.,1.,-1.,1.,-1.,1./
      data P2 /1, 2, 4, 8, 16, 32, 64, 128, 256, 512, 1024,
     * 2048, 4096, 8192, 16384, 32768, 65536, 131072, 262144,
     * 524288, 1048576, 2097152, 4194304, 8388608, 16777216/
      DATA F /1, 1, 2, 6, 24, 120, 720, 5040,
     * 4032D+01,     36288D+01,        36288D+02,
     * 399168D+02,    4790016D+02,     62270208D+02,
     * 871782912D+02, 13076743680D+02, 209227898880D+02/
      data Fdn /1, 2, 12, 120, 1680, 30240, 665280,
     * 1729728D+01,          5189184D+02,
     * 176432256D+02,        6704425728D+02,
     * 281585880576D+02,     12952950506496D+02,
     * 6476475253248D+04,    349729663675392D+04,
     * 20284320493172736D+04,1257627870576709632D+04/
      PARAMETER (ZERO=0.0D+00,ONE=1.0D+00)
C --------------------------------------------------------
C Normlize moments to their occurance in multipoles
      do m = 1,NMAX(L)
        x = ONE / (F(MAP(m,1))*F(MAP(m,2))*F(MAP(m,3)))
        do i = 1,N1
          CAMM1(i,m) = x * CAMM1(i,m)
        enddo
      enddo
C initialisation
C       do i=1,3
C        E(i)=ZERO
C       enddo
      
C --------------------------------------------------------
C Loop over pairs of atoms
      do in1 = 1,N1
      dx = r1(in1,1) - r2(1)
      dy = r1(in1,2) - r2(2)
      dz = r1(in1,3) - r2(3)
      r = sqrt(dx*dx + dy*dy + dz*dz)
      ri = ONE / r
      rx = dx * ri
      ry = dy * ri
      rz = dz * ri
C --------------------------------------------------------
C Loop over levels of expansions
      do l1 = 0,L-1
      LL = L-l1
      if (NF.ne.0) LL = L
      l2=1
      n = l1+l2
      rf = Pm1(n) * ri**(n+1) / P2(n)
C --------------------------------------------------------
C Loop over moments on given level
      do m1 = NMIN(l1),NMAX(l1)
      i1 = MAP(m1,1)
      j1 = MAP(m1,2)
      k1 = MAP(m1,3)
      do m2 = NMIN(l2),NMAX(l2)
C      m2=2
      i2 = MAP(m2,1)
      j2 = MAP(m2,2)
      k2 = MAP(m2,3)
C --------------------------------------------------------
C Evaluate value of interaction tensor
      i = i1+i2
      j = j1+j2
      k = k1+k2
      T = ZERO
      do ii = 0,i/2
      iii = i-2*ii
      do jj = 0,j/2
      jjj = j-2*jj
      do kk = 0,k/2
      kkk = k-2*kk
      nn = ii+jj+kk
      T = T
     *  + Pm1(nn) * Fdn(n-nn)
     *  * rx**iii * ry**jjj * rz**kkk
     *  / (F(ii)*F(jj)*F(kk) * F(iii)*F(jjj)*F(kkk))
      enddo
      enddo
      enddo
      T = T * F(i) * F(j) * F(k) * rf
C --------------------------------------------------------
C Sum the contribution into E
      x = Pm1(l2) * CAMM1(in1,m1) * T 
c      write(*,'(8I4,2F10.6)') in1,in2,i1,i2,j1,j2,k1,k2, r,x
      E(m2-1) = E(m2-1) - x
C --------------------------------------------------------
C End loop over moments on given level
      enddo
      enddo
C --------------------------------------------------------
C End loop over levels of expansions
      enddo
C --------------------------------------------------------
C End loop over pairs of atoms
      enddo
C --------------------------------------------------------
      end subroutine field
C --------------------------------------------------------
C
C
C        
C --------------------------------------------------------
