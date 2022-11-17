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
      subroutine energy(r1, r2, MAP, CAMM1, CAMM2, L, N1, N2, NM, E)
C --------------------------------------------------------
      implicit double precision (A-H,O-Z)
C --------------------------------------------------------
      dimension r1(N1,3), r2(N2,3)
      dimension MAP(NM,3), CAMM1(N1,NM), CAMM2(N2,NM)
C --------------------------------------------------------
Cf2py intent(in,copy) r1, r2, CAMM1, CAMM2, MAP, L
Cf2py integer intent(hide),depend(r1) :: N1=shape(r1,0)
Cf2py integer intent(hide),depend(r2) :: N2=shape(r2,0)
Cf2py integer intent(hide),depend(MAP) :: NM=shape(MAP,0)
Cf2py intent(hide,out) :: E
C --------------------------------------------------------
      dimension F(0:20),Fdn(0:10)
      dimension Pm1(0:10), P2(0:10)
      dimension NMIN(0:10), NMAX(0:10)
      data F /1.,
     * 1.0000000D+00, 2.0000000D+00, 6.0000000D+00, 2.4000000D+01,
     * 1.2000000D+02, 7.2000000D+02, 5.0400000D+03, 4.0320000D+04,
     * 3.6288000D+05, 3.6288000D+06, 3.9916800D+07, 4.7900160D+08,
     * 6.2270208D+09, 8.7178291D+10, 1.3076743D+11, 2.0922789D+13,
     * 3.5568742D+14, 6.4023737D+15, 1.2164510D+17, 2.4329020D+18/
      data Fdn /1.,2.,12.,120.,1680.,30240.,
     * 665280.0, 17297280., 518918400., 1.7643225D+10, 6.7044257D+11/
      data Pm1 /1.,-1.,1.,-1.,1.,-1.,1.,-1.,1.,-1.,1./
      data P2 /1.,2.,4.,8.,16.,32.,64.,128.,256.,512.,1024./
      data NMIN /1,2, 5,11,21,36,57, 85,121,166,221/
      data NMAX /1,4,10,20,35,56,84,120,165,220,286/
C --------------------------------------------------------
C Normlize moments to their occurance in multipoles
      do m = 1,NMAX(L)
        x = 1.0 / (F(MAP(m,1))*F(MAP(m,2))*F(MAP(m,3)))
        do i = 1,N1
          CAMM1(i,m) = x * CAMM1(i,m)
        enddo
        do j = 1,N2
          CAMM2(j,m) = x * CAMM2(j,m)
        enddo
      enddo
C --------------------------------------------------------
C Loop over pairs of atoms
      do in1 = 1,N1
      do in2 = 1,N2
      dx = r1(in1,1) - r2(in2,1)
      dy = r1(in1,2) - r2(in2,2)
      dz = r1(in1,3) - r2(in2,3)
      r = sqrt(dx*dx + dy*dy + dz*dz)
      ri = 1.0 / r
      rx = dx * ri
      ry = dy * ri
      rz = dz * ri
C --------------------------------------------------------
C Loop over levels of expansions
      do l1 = 0,L
      do l2 = 0,L-l1
      n = l1+l2
      rf = Pm1(n) * ri**(n+1) / P2(n)
C --------------------------------------------------------
C Loop over moments on given level
      do m1 = NMIN(l1),NMAX(l1)
      i1 = MAP(m1,1)
      j1 = MAP(m1,2)
      k1 = MAP(m1,3)
      do m2 = NMIN(l2),NMAX(l2)
      i2 = MAP(m2,1)
      j2 = MAP(m2,2)
      k2 = MAP(m2,3)
C --------------------------------------------------------
C Evaluate value of interaction tensor
      i = i1+i2
      j = j1+j2
      k = k1+k2
      T = 0.0
      do ii = 0,i/2
      iii = i-2*ii
      do jj = 0,j/2
      jjj = j-2*jj
      do kk = 0,k/2
      kkk = k-2*kk
      nn = ii+jj+kk
      T = T
     *  + Pm1(nn) * Fdn(n-nn)
     *  * (rx)**(iii) * (ry)**(jjj) * (rz)**(kkk)
     *  / (F(ii)*F(jj)*F(kk) * F(iii)*F(jjj)*F(kkk))
      enddo
      enddo
      enddo
      T = T * F(i) * F(j) * F(k) * rf
C --------------------------------------------------------
C Sum the contribution into E
      E = E + Pm1(l2) * CAMM1(in1,m1) * T * CAMM2(in2,m2)
C --------------------------------------------------------
C End loop over moments on given level
      enddo
      enddo
C --------------------------------------------------------
C End loop over levels of expansions
      enddo
      enddo
C --------------------------------------------------------
C End loop over pairs of atoms
      enddo
      enddo
C --------------------------------------------------------
      end subroutine energy
C --------------------------------------------------------
C
C
C        
C --------------------------------------------------------
      subroutine energy1D(r1, r2, MAP, CAMM1, CAMM2, L, N1, N2, NM, E)
C --------------------------------------------------------
      implicit double precision (A-H,O-Z)
C --------------------------------------------------------
      dimension r1(N1,3), r2(N2,3)
      dimension MAP(NM,3), CAMM1(N1,NM), CAMM2(N2,NM)
C --------------------------------------------------------
C This is the target output array
      dimension E(0:L)
C --------------------------------------------------------
Cf2py intent(in,copy) r1, r2, CAMM1, CAMM2, MAP, L
Cf2py integer intent(hide),depend(r1) :: N1=shape(r1,0)
Cf2py integer intent(hide),depend(r2) :: N2=shape(r2,0)
Cf2py integer intent(hide),depend(MAP) :: NM=shape(MAP,0)
Cf2py intent(hide,out) :: E
C --------------------------------------------------------
      dimension F(0:20),Fdn(0:10)
      dimension Pm1(0:10), P2(0:10)
      dimension NMIN(0:10), NMAX(0:10)
      data F /1.,
     * 1.0000000D+00, 2.0000000D+00, 6.0000000D+00, 2.4000000D+01,
     * 1.2000000D+02, 7.2000000D+02, 5.0400000D+03, 4.0320000D+04,
     * 3.6288000D+05, 3.6288000D+06, 3.9916800D+07, 4.7900160D+08,
     * 6.2270208D+09, 8.7178291D+10, 1.3076743D+11, 2.0922789D+13,
     * 3.5568742D+14, 6.4023737D+15, 1.2164510D+17, 2.4329020D+18/
      data Fdn /1.,2.,12.,120.,1680.,30240.,
     * 665280.0, 17297280., 518918400., 1.7643225D+10, 6.7044257D+11/
      data Pm1 /1.,-1.,1.,-1.,1.,-1.,1.,-1.,1.,-1.,1./
      data P2 /1.,2.,4.,8.,16.,32.,64.,128.,256.,512.,1024./
      data NMIN /1,2, 5,11,21,36,57, 85,121,166,221/
      data NMAX /1,4,10,20,35,56,84,120,165,220,286/
C --------------------------------------------------------
C Normlize moments to their occurance in multipoles
      do m = 1,NMAX(L)
        x = 1.0 / (F(MAP(m,1))*F(MAP(m,2))*F(MAP(m,3)))
        do i = 1,N1
          CAMM1(i,m) = x * CAMM1(i,m)
        enddo
        do j = 1,N2
          CAMM2(j,m) = x * CAMM2(j,m)
        enddo
      enddo
C --------------------------------------------------------
C Loop over pairs of atoms
      do in1 = 1,N1
      do in2 = 1,N2
C --------------------------------------------------------
      dx = r1(in1,1) - r2(in2,1)
      dy = r1(in1,2) - r2(in2,2)
      dz = r1(in1,3) - r2(in2,3)
      r = sqrt(dx*dx + dy*dy + dz*dz)
      ri = 1.0 / r
      rx = dx * ri
      ry = dy * ri
      rz = dz * ri
C --------------------------------------------------------
C Loop over levels of expansions
      do l1 = 0,L
      do l2 = 0,L-l1
      n = l1+l2
      rf = Pm1(n) * ri**(n+1) / P2(n)
C --------------------------------------------------------
C Loop over moments on given level
      do m1 = NMIN(l1),NMAX(l1)
      i1 = MAP(m1,1)
      j1 = MAP(m1,2)
      k1 = MAP(m1,3)
      do m2 = NMIN(l2),NMAX(l2)
      i2 = MAP(m2,1)
      j2 = MAP(m2,2)
      k2 = MAP(m2,3)
C --------------------------------------------------------
C Evaluate value of interaction tensor
      i = i1+i2
      j = j1+j2
      k = k1+k2
      T = 0.0
      do ii = 0,i/2
      iii = i-2*ii
      do jj = 0,j/2
      jjj = j-2*jj
      do kk = 0,k/2
      kkk = k-2*kk
      nn = ii+jj+kk
      T = T
     *  + Pm1(nn) * Fdn(n-nn)
     *  * (rx)**(iii) * (ry)**(jjj) * (rz)**(kkk)
     *  / (F(ii)*F(jj)*F(kk) * F(iii)*F(jjj)*F(kkk))
      enddo
      enddo
      enddo
      T = T * F(i) * F(j) * F(k) * rf
C --------------------------------------------------------
C Sum the contribution into the appropriate element of E
      E(n) = E(n) + Pm1(l2) * CAMM1(in1,m1) * T * CAMM2(in2,m2)
C --------------------------------------------------------
C End loop over moments on given level
      enddo
      enddo
C --------------------------------------------------------
C End loop over levels of expansions
      enddo
      enddo
C --------------------------------------------------------
C End loop over pairs of atoms
      enddo
      enddo
C --------------------------------------------------------
      end subroutine energy1D
C --------------------------------------------------------
C        
C        
C        
C --------------------------------------------------------
      subroutine energy2D(r1, r2, MAP, CAMM1, CAMM2, L, N1, N2, NM, E)
C --------------------------------------------------------
      implicit double precision (A-H,O-Z)
C --------------------------------------------------------
      dimension r1(N1,3), r2(N2,3)
      dimension MAP(NM,3), CAMM1(N1,NM), CAMM2(N2,NM)
C --------------------------------------------------------
C This is the target output array
      dimension E(0:L,0:L)
C --------------------------------------------------------
Cf2py intent(in,copy) r1, r2, CAMM1, CAMM2, MAP, L
Cf2py integer intent(hide),depend(r1) :: N1=shape(r1,0)
Cf2py integer intent(hide),depend(r2) :: N2=shape(r2,0)
Cf2py integer intent(hide),depend(MAP) :: NM=shape(MAP,0)
Cf2py intent(hide,out) :: E
C --------------------------------------------------------
      dimension F(0:20),Fdn(0:10)
      dimension Pm1(0:10), P2(0:10)
      dimension NMIN(0:10), NMAX(0:10)
      data F /1.,
     * 1.0000000D+00, 2.0000000D+00, 6.0000000D+00, 2.4000000D+01,
     * 1.2000000D+02, 7.2000000D+02, 5.0400000D+03, 4.0320000D+04,
     * 3.6288000D+05, 3.6288000D+06, 3.9916800D+07, 4.7900160D+08,
     * 6.2270208D+09, 8.7178291D+10, 1.3076743D+11, 2.0922789D+13,
     * 3.5568742D+14, 6.4023737D+15, 1.2164510D+17, 2.4329020D+18/
      data Fdn /1.,2.,12.,120.,1680.,30240.,
     * 665280.0, 17297280., 518918400., 1.7643225D+10, 6.7044257D+11/
      data Pm1 /1.,-1.,1.,-1.,1.,-1.,1.,-1.,1.,-1.,1./
      data P2 /1.,2.,4.,8.,16.,32.,64.,128.,256.,512.,1024./
      data NMIN /1,2, 5,11,21,36,57, 85,121,166,221/
      data NMAX /1,4,10,20,35,56,84,120,165,220,286/
C --------------------------------------------------------
C Normlize moments to their occurance in multipoles
      do m = 1,NMAX(L)
        x = 1.0 / (F(MAP(m,1))*F(MAP(m,2))*F(MAP(m,3)))
        do i = 1,N1
          CAMM1(i,m) = x * CAMM1(i,m)
        enddo
        do j = 1,N2
          CAMM2(j,m) = x * CAMM2(j,m)
        enddo
      enddo
C --------------------------------------------------------
C Loop over pairs of atoms
      do in1 = 1,N1
      do in2 = 1,N2
C --------------------------------------------------------
      dx = r1(in1,1) - r2(in2,1)
      dy = r1(in1,2) - r2(in2,2)
      dz = r1(in1,3) - r2(in2,3)
      r = sqrt(dx*dx + dy*dy + dz*dz)
      ri = 1.0 / r
      rx = dx * ri
      ry = dy * ri
      rz = dz * ri
C --------------------------------------------------------
C Loop over levels of expansions
      do l1 = 0,L
      do l2 = 0,L-l1
      n = l1+l2
      rf = Pm1(n) * ri**(n+1) / P2(n)
C --------------------------------------------------------
C Loop over moments on given level
      do m1 = NMIN(l1),NMAX(l1)
      i1 = MAP(m1,1)
      j1 = MAP(m1,2)
      k1 = MAP(m1,3)
      do m2 = NMIN(l2),NMAX(l2)
      i2 = MAP(m2,1)
      j2 = MAP(m2,2)
      k2 = MAP(m2,3)
C --------------------------------------------------------
C Evaluate value of interaction tensor
      i = i1+i2
      j = j1+j2
      k = k1+k2
      T = 0.0
      do ii = 0,i/2
      iii = i-2*ii
      do jj = 0,j/2
      jjj = j-2*jj
      do kk = 0,k/2
      kkk = k-2*kk
      nn = ii+jj+kk
      T = T
     *  + Pm1(nn) * Fdn(n-nn)
     *  * (rx)**(iii) * (ry)**(jjj) * (rz)**(kkk)
     *  / (F(ii)*F(jj)*F(kk) * F(iii)*F(jjj)*F(kkk))
      enddo
      enddo
      enddo
      T = T * F(i) * F(j) * F(k) * rf
C --------------------------------------------------------
C Sum the contribution into the appropriate element of E
      E(l1,l2) = E(l1,l2) + Pm1(l2) * CAMM1(in1,m1) * T * CAMM2(in2,m2)
C --------------------------------------------------------
C End loop over moments on given level
      enddo
      enddo
C --------------------------------------------------------
C End loop over levels of expansions
      enddo
      enddo
C --------------------------------------------------------
C End loop over pairs of atoms
      enddo
      enddo
C --------------------------------------------------------
      end subroutine energy2D
C --------------------------------------------------------
C        
C        
C        
C --------------------------------------------------------
      subroutine energy3D(r1, r2, MAP, CAMM1, CAMM2, L, N1, N2, NM, E)
C --------------------------------------------------------
      implicit double precision (A-H,O-Z)
C --------------------------------------------------------
      dimension r1(N1,3), r2(N2,3)
      dimension MAP(NM,3), CAMM1(N1,NM), CAMM2(N2,NM)
C --------------------------------------------------------
C This is the target output array
      dimension E(N1,N2,0:L)
C --------------------------------------------------------
Cf2py intent(in,copy) r1, r2, CAMM1, CAMM2, MAP, L
Cf2py integer intent(hide),depend(r1) :: N1=shape(r1,0)
Cf2py integer intent(hide),depend(r2) :: N2=shape(r2,0)
Cf2py integer intent(hide),depend(MAP) :: NM=shape(MAP,0)
Cf2py intent(hide,out) :: E
C --------------------------------------------------------
      dimension F(0:20),Fdn(0:10)
      dimension Pm1(0:10), P2(0:10)
      dimension NMIN(0:10), NMAX(0:10)
      data F /1.,
     * 1.0000000D+00, 2.0000000D+00, 6.0000000D+00, 2.4000000D+01,
     * 1.2000000D+02, 7.2000000D+02, 5.0400000D+03, 4.0320000D+04,
     * 3.6288000D+05, 3.6288000D+06, 3.9916800D+07, 4.7900160D+08,
     * 6.2270208D+09, 8.7178291D+10, 1.3076743D+11, 2.0922789D+13,
     * 3.5568742D+14, 6.4023737D+15, 1.2164510D+17, 2.4329020D+18/
      data Fdn /1.,2.,12.,120.,1680.,30240.,
     * 665280.0, 17297280., 518918400., 1.7643225D+10, 6.7044257D+11/
      data Pm1 /1.,-1.,1.,-1.,1.,-1.,1.,-1.,1.,-1.,1./
      data P2 /1.,2.,4.,8.,16.,32.,64.,128.,256.,512.,1024./
      data NMIN /1,2, 5,11,21,36,57, 85,121,166,221/
      data NMAX /1,4,10,20,35,56,84,120,165,220,286/
C --------------------------------------------------------
C Normlize moments to their occurance in multipoles
      do m = 1,NMAX(L)
        x = 1.0 / (F(MAP(m,1))*F(MAP(m,2))*F(MAP(m,3)))
        do i = 1,N1
          CAMM1(i,m) = x * CAMM1(i,m)
        enddo
        do j = 1,N2
          CAMM2(j,m) = x * CAMM2(j,m)
        enddo
      enddo
C --------------------------------------------------------
C Loop over pairs of atoms
      do in1 = 1,N1
      do in2 = 1,N2
C --------------------------------------------------------
      dx = r1(in1,1) - r2(in2,1)
      dy = r1(in1,2) - r2(in2,2)
      dz = r1(in1,3) - r2(in2,3)
      r = sqrt(dx*dx + dy*dy + dz*dz)
      ri = 1.0 / r
      rx = dx * ri
      ry = dy * ri
      rz = dz * ri
C --------------------------------------------------------
C Loop over levels of expansions
      do l1 = 0,L
      do l2 = 0,L-l1
      n = l1+l2
      rf = Pm1(n) * ri**(n+1) / P2(n)
C --------------------------------------------------------
C Loop over moments on given level
      do m1 = NMIN(l1),NMAX(l1)
      i1 = MAP(m1,1)
      j1 = MAP(m1,2)
      k1 = MAP(m1,3)
      do m2 = NMIN(l2),NMAX(l2)
      i2 = MAP(m2,1)
      j2 = MAP(m2,2)
      k2 = MAP(m2,3)
C --------------------------------------------------------
C Evaluate value of interaction tensor
      i = i1+i2
      j = j1+j2
      k = k1+k2
      T = 0.0
      do ii = 0,i/2
      iii = i-2*ii
      do jj = 0,j/2
      jjj = j-2*jj
      do kk = 0,k/2
      kkk = k-2*kk
      nn = ii+jj+kk
      T = T
     *  + Pm1(nn) * Fdn(n-nn)
     *  * (rx)**(iii) * (ry)**(jjj) * (rz)**(kkk)
     *  / (F(ii)*F(jj)*F(kk) * F(iii)*F(jjj)*F(kkk))
      enddo
      enddo
      enddo
      T = T * F(i) * F(j) * F(k) * rf
C --------------------------------------------------------
C Sum the contribution into the appropriate element of E
      dE = Pm1(l2) * CAMM1(in1,m1) * T * CAMM2(in2,m2)
      E(in1,in2,n) = E(in1,in2,n) + dE 
C --------------------------------------------------------
C End loop over moments on given level
      enddo
      enddo
C --------------------------------------------------------
C End loop over levels of expansions
      enddo
      enddo
C --------------------------------------------------------
C End loop over pairs of atoms
      enddo
      enddo
C --------------------------------------------------------
      end subroutine energy3D
C --------------------------------------------------------C        
C        
C        
C --------------------------------------------------------
      subroutine energy4D(r1, r2, MAP, CAMM1, CAMM2, L, N1, N2, NM, E)
C --------------------------------------------------------
      implicit double precision (A-H,O-Z)
C --------------------------------------------------------
      dimension r1(N1,3), r2(N2,3)
      dimension MAP(NM,3), CAMM1(N1,NM), CAMM2(N2,NM)
C --------------------------------------------------------
C This is the target output array
      dimension E(N1,N2,0:L,0:L)
C --------------------------------------------------------
Cf2py intent(in,copy) r1, r2, CAMM1, CAMM2, MAP, L
Cf2py integer intent(hide),depend(r1) :: N1=shape(r1,0)
Cf2py integer intent(hide),depend(r2) :: N2=shape(r2,0)
Cf2py integer intent(hide),depend(MAP) :: NM=shape(MAP,0)
Cf2py intent(hide,out) :: E
C --------------------------------------------------------
      dimension F(0:20),Fdn(0:10)
      dimension Pm1(0:10), P2(0:10)
      dimension NMIN(0:10), NMAX(0:10)
      data F /1.,
     * 1.0000000D+00, 2.0000000D+00, 6.0000000D+00, 2.4000000D+01,
     * 1.2000000D+02, 7.2000000D+02, 5.0400000D+03, 4.0320000D+04,
     * 3.6288000D+05, 3.6288000D+06, 3.9916800D+07, 4.7900160D+08,
     * 6.2270208D+09, 8.7178291D+10, 1.3076743D+11, 2.0922789D+13,
     * 3.5568742D+14, 6.4023737D+15, 1.2164510D+17, 2.4329020D+18/
      data Fdn /1.,2.,12.,120.,1680.,30240.,
     * 665280.0, 17297280., 518918400., 1.7643225D+10, 6.7044257D+11/
      data Pm1 /1.,-1.,1.,-1.,1.,-1.,1.,-1.,1.,-1.,1./
      data P2 /1.,2.,4.,8.,16.,32.,64.,128.,256.,512.,1024./
      data NMIN /1,2, 5,11,21,36,57, 85,121,166,221/
      data NMAX /1,4,10,20,35,56,84,120,165,220,286/
C --------------------------------------------------------
C Normlize moments to their occurance in multipoles
      do m = 1,NMAX(L)
        x = 1.0 / (F(MAP(m,1))*F(MAP(m,2))*F(MAP(m,3)))
        do i = 1,N1
          CAMM1(i,m) = x * CAMM1(i,m)
        enddo
        do j = 1,N2
          CAMM2(j,m) = x * CAMM2(j,m)
        enddo
      enddo
C --------------------------------------------------------
C Loop over pairs of atoms
      do in1 = 1,N1
      do in2 = 1,N2
C --------------------------------------------------------
      dx = r1(in1,1) - r2(in2,1)
      dy = r1(in1,2) - r2(in2,2)
      dz = r1(in1,3) - r2(in2,3)
      r = sqrt(dx*dx + dy*dy + dz*dz)
      ri = 1.0 / r
      rx = dx * ri
      ry = dy * ri
      rz = dz * ri
C --------------------------------------------------------
C Loop over levels of expansions
      do l1 = 0,L
      do l2 = 0,L-l1
      n = l1+l2
      rf = Pm1(n) * ri**(n+1) / P2(n)
C --------------------------------------------------------
C Loop over moments on given level
      do m1 = NMIN(l1),NMAX(l1)
      i1 = MAP(m1,1)
      j1 = MAP(m1,2)
      k1 = MAP(m1,3)
      do m2 = NMIN(l2),NMAX(l2)
      i2 = MAP(m2,1)
      j2 = MAP(m2,2)
      k2 = MAP(m2,3)
C --------------------------------------------------------
C Evaluate value of interaction tensor
      i = i1+i2
      j = j1+j2
      k = k1+k2
      T = 0.0
      do ii = 0,i/2
      iii = i-2*ii
      do jj = 0,j/2
      jjj = j-2*jj
      do kk = 0,k/2
      kkk = k-2*kk
      nn = ii+jj+kk
      T = T
     *  + Pm1(nn) * Fdn(n-nn)
     *  * (rx)**(iii) * (ry)**(jjj) * (rz)**(kkk)
     *  / (F(ii)*F(jj)*F(kk) * F(iii)*F(jjj)*F(kkk))
      enddo
      enddo
      enddo
      T = T * F(i) * F(j) * F(k) * rf
C --------------------------------------------------------
C Sum the contribution into the appropriate element of E
      dE = Pm1(l2) * CAMM1(in1,m1) * T * CAMM2(in2,m2)
      E(in1,in2,l1,l2) = E(in1,in2,l1,l2) + dE 
C --------------------------------------------------------
C End loop over moments on given level
      enddo
      enddo
C --------------------------------------------------------
C End loop over levels of expansions
      enddo
      enddo
C --------------------------------------------------------
C End loop over pairs of atoms
      enddo
      enddo
C --------------------------------------------------------
      end subroutine energy4D
C --------------------------------------------------------
