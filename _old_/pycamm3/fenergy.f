      subroutine energy0(coor1, coor2, q1, q2, N1, N2, E)
      real *8 coor1(N1,3), coor2(N2,3), q1(N1), q2(N2)
      integer N1, N2
      real *8 E
      real *8 dx, dy, dz
Cf2py intent(in,copy) coor1, coor2, q1, q2
Cf2py integer intent(hide),depend(coor1) :: N1=shape(coor1,0)
Cf2py integer intent(hide),depend(coor2) :: N2=shape(coor2,0)
Cf2py intent(hide,out) :: E = 0.0
      do i = 1,N1
        do j = 1,N2
          dx = coor2(j,1) - coor1(i,1)
          dy = coor2(j,2) - coor1(i,2)
          dz = coor2(j,3) - coor1(i,3)
C ------- charge-charge interaction energy          
          E = E + q1(i)*q2(j)/sqrt(dx*dx+dy*dy+dz*dz)
C ------- --------------------------------          
        enddo
      enddo
      end subroutine energy0
      
      subroutine energy1(coor1, coor2, q1, q2, dip1, dip2, N1, N2, E)
      real *8 coor1(N1,3), coor2(N2,3), q1(N1), q2(N2)
      real *8 dip1(N1,3), dip2(N2,3)
      integer N1, N2
      real *8 E
      real *8 dx, dy, dz, r, r3
      real *8 sdr1, sdr2
Cf2py intent(in,copy) coor1, coor2, q1, q2
Cf2py intent(in,copy) dip1, dip2
Cf2py integer intent(hide),depend(coor1) :: N1=shape(coor1,0)
Cf2py integer intent(hide),depend(coor2) :: N2=shape(coor2,0)
Cf2py intent(hide,out) :: E = 0.0
      do i = 1,N1
        do j = 1,N2
          dx = coor2(j,1) - coor1(i,1)
          dy = coor2(j,2) - coor1(i,2)
          dz = coor2(j,3) - coor1(i,3)
          r = sqrt(dx*dx + dy*dy + dz*dz)
          r3 = r*r*r
          sdr1 = dx*dip1(i,1) + dy*dip1(i,2) + dz*dip1(i,3)
          sdr2 = dx*dip2(j,1) + dy*dip2(j,2) + dz*dip2(j,3)
C ------- charge-charge interaction energy          
          E = E + q1(i)*q2(j)/r
C ------- charge-dipole interaction energy          
          E = E + (q2(j)*sdr1 - q1(i)*sdr2)/r3
        enddo
      enddo
      end subroutine energy1

      subroutine energy2(coor1, coor2, q1, q2, dip1, dip2,
     *                   quad1, quad2, N1, N2, E)
      real *8 coor1(N1,3), coor2(N2,3), q1(N1), q2(N2)
      real *8 dip1(N1,3), dip2(N2,3), quad1(N1,6), quad2(N2,6)
      integer N1, N2
      real *8 E
      real *8 dx, dy, dz, r, r3, r5
      real *8 sdr1, sdr2, sddr, sqr1, sqr2
Cf2py intent(in,copy) coor1, coor2, q1, q2
Cf2py intent(in,copy) dip1, dip2, quad1, quad2
Cf2py integer intent(hide),depend(coor1) :: N1=shape(coor1,0)
Cf2py integer intent(hide),depend(coor2) :: N2=shape(coor2,0)
Cf2py intent(hide,out) :: E = 0.0
      do i = 1,N1
        do j = 1,N2
          dx = coor2(j,1) - coor1(i,1)
          dy = coor2(j,2) - coor1(i,2)
          dz = coor2(j,3) - coor1(i,3)
          r = sqrt(dx*dx + dy*dy + dz*dz)
          r3 = r*r*r
          r5 = r3*r*r
          sdr1 = dx*dip1(i,1) + dy*dip1(i,2) + dz*dip1(i,3)
          sdr2 = dx*dip2(j,1) + dy*dip2(j,2) + dz*dip2(j,3)
          sddr = dip1(i,1)*dip2(j,1)
          sddr = sddr + dip1(i,2)*dip2(j,2)
          sddr = sddr + dip1(i,3)*dip2(j,3)
          sqr1 =      (dx*quad1(i,1)+dy*quad1(i,4)+dz*quad1(i,5))*dx
          sqr1 = sqr1+(dx*quad1(i,4)+dy*quad1(i,2)+dz*quad1(i,6))*dy
          sqr1 = sqr1+(dx*quad1(i,5)+dy*quad1(i,6)+dz*quad1(i,3))*dz
          sqr2 =      (dx*quad2(j,1)+dy*quad2(j,4)+dz*quad2(j,5))*dx
          sqr2 = sqr2+(dx*quad2(j,4)+dy*quad2(j,2)+dz*quad2(j,6))*dy
          sqr2 = sqr2+(dx*quad2(j,5)+dy*quad2(j,6)+dz*quad2(j,3))*dz
C ------- charge-charge interaction energy          
          E = E + q1(i)*q2(j)/r
C ------- charge-dipole interaction energy          
          E = E + (q2(j)*sdr1 - q1(i)*sdr2)/r3
C ------- dipole-dipole interaction energy          
          E  = E + sddr/r3 - (3.0*sdr1*sdr2)/r5
C ------- charge-quadrupole interaction energy
          E = E + q1(i)*sqr2/r5 + q2(j)*sqr1/r5
          enddo
      enddo
      end subroutine energy2            

      subroutine energy3(coor1, coor2, q1, q2, dip1, dip2,
     *                   quad1, quad2, octup1, octup2, N1, N2, E)
      real *8 coor1(N1,3), coor2(N2,3), q1(N1), q2(N2)
      real *8 dip1(N1,3), dip2(N2,3), quad1(N1,6), quad2(N2,6)
      real *8 octup1(N1,10), octup2(N2,10)
      integer N1, N2
      real *8 E
      real *8 dx, dy, dz, r, r3, r5, r7
      real *8 sdr1, sdr2, sddr, sqr1, sqr2, sqad1, sqad2
      real *8 sor11, sor12, sor13, sor21, sor22, sor23
Cf2py intent(in,copy) coor1, coor2, q1, q2
Cf2py intent(in,copy) dip1, dip2, quad1, quad2
Cf2py intent(in,copy) octup1, octup2
Cf2py integer intent(hide),depend(coor1) :: N1=shape(coor1,0)
Cf2py integer intent(hide),depend(coor2) :: N2=shape(coor2,0)
Cf2py intent(hide,out) :: E = 0.0
      do i = 1,N1
       do j = 1,N2
        dx = coor2(j,1) - coor1(i,1)
        dy = coor2(j,2) - coor1(i,2)
        dz = coor2(j,3) - coor1(i,3)
        r = sqrt(dx*dx + dy*dy + dz*dz)
        r3 = r*r*r
        r5 = r3*r*r
        r7 = r5*r*r
        sdr1 = dx*dip1(i,1) + dy*dip1(i,2) + dz*dip1(i,3)
        sdr2 = dx*dip2(j,1) + dy*dip2(j,2) + dz*dip2(j,3)
        sddr = dip1(i,1)*dip2(j,1)
        sddr = sddr + dip1(i,2)*dip2(j,2)
        sddr = sddr + dip1(i,3)*dip2(j,3)
        sqr1 =      (dx*quad1(i,1)+dy*quad1(i,4)+dz*quad1(i,5))*dx
        sqr1 = sqr1+(dx*quad1(i,4)+dy*quad1(i,2)+dz*quad1(i,6))*dy
        sqr1 = sqr1+(dx*quad1(i,5)+dy*quad1(i,6)+dz*quad1(i,3))*dz
        sqr2 =      (dx*quad2(j,1)+dy*quad2(j,4)+dz*quad2(j,5))*dx
        sqr2 = sqr2+(dx*quad2(j,4)+dy*quad2(j,2)+dz*quad2(j,6))*dy
        sqr2 = sqr2+(dx*quad2(j,5)+dy*quad2(j,6)+dz*quad2(j,3))*dz
        sqad1 = (quad1(i,1)*dip2(j,1) + quad1(i,4)*dip2(j,2)
     *          +quad1(i,5)*dip2(j,3))*dx
     *        + (quad1(i,4)*dip2(j,1) + quad1(i,2)*dip2(j,2)
     *          +quad1(i,6)*dip2(j,3))*dy
     *        + (quad1(i,5)*dip2(j,1) + quad1(i,6)*dip2(j,2)
     *          +quad1(i,3)*dip2(j,3))*dz
        sqad2 = (quad2(j,1)*dip1(i,1) + quad2(j,4)*dip1(i,2)
     *          +quad2(j,5)*dip1(i,3))*dx
     *        + (quad2(j,4)*dip1(i,1) + quad2(j,2)*dip1(i,2)
     *          +quad2(j,6)*dip1(i,3))*dy
     *        + (quad2(j,5)*dip1(i,1) + quad2(j,6)*dip1(i,2)
     *          +quad2(j,3)*dip1(i,3))*dz
        sor11 = (octup1(i,1)*dx+octup1(i,5)*dy+octup1(i,6)*dz)*dx
     *        + (octup1(i,5)*dx+ octup1(i,4)*dy+ octup1(i,10)*dz)*dy
     *        + (octup1(i,6)*dx+ octup1(i,10)*dy+octup1(i,7)*dz)*dz
        sor12 = (octup1(i,5)*dx+ octup1(i,4)*dy+ octup1(i,10)*dz)*dx
     *        + (octup1(i,4)*dx+ octup1(i,2)*dy+ octup1(i,9)*dz)*dy
     *        + (octup1(i,10)*dx+octup1(i,9)*dy+ octup1(i,8)*dz)*dz
        sor13 = (octup1(i,6)*dx+ octup1(i,10)*dy+octup1(i,7)*dz)*dx
     *        + (octup1(i,10)*dx+octup1(i,9)*dy+ octup1(i,8)*dz)*dy
     *        + (octup1(i,7)*dx+ octup1(i,8)*dy+ octup1(i,3)*dz)*dz
        sor21 = (octup2(j,1)*dx+ octup2(j,5)*dy+ octup2(j,6)*dz)*dx
     *        + (octup2(j,5)*dx+ octup2(j,4)*dy+ octup2(j,10)*dz)*dy
     *        + (octup2(j,6)*dx+ octup2(j,10)*dy+octup2(j,7)*dz)*dz
        sor22 = (octup2(j,5)*dx+ octup2(j,4)*dy+ octup2(j,10)*dz)*dx
     *        + (octup2(j,4)*dx+ octup2(j,2)*dy+ octup2(j,9)*dz)*dy
     *        + (octup2(j,10)*dx+octup2(j,9)*dy+ octup2(j,8)*dz)*dz
        sor23 = (octup2(j,6)*dx+ octup2(j,10)*dy+octup2(j,7)*dz)*dx
     *        + (octup2(j,10)*dx+octup2(j,9)*dy+ octup2(j,8)*dz)*dy
     *        + (octup2(j,7)*dx+ octup2(j,8)*dy+ octup2(j,3)*dz)*dz
c ----- charge-charge interaction energy          
        E = E + q1(i)*q2(j)/r
C ----- charge-dipole interaction energy          
        E = E + (q2(j)*sdr1 - q1(i)*sdr2)/r3
C ----- dipole-dipole interaction energy          
        E  = E + sddr/r3 - (3.0*sdr1*sdr2)/r5
C ----- charge-quadrupole interaction energy
        E = E + q1(i)*sqr2/r5 + q2(j)*sqr1/r5
C ----- dipole-quadrupole interaction energy
        E = E + 2.0*sqad1/r5 - 2.0*sqad2/r5
        E = E + 5.0*sdr1*sqr2/r7 - 5.0*sdr2*sqr1/r7
C ----- charge-octupole interaction energy
        E = E - q1(i)*(sor21*dx + sor22*dy + sor23*dz)/r7          
        E = E + q2(j)*(sor11*dx + sor12*dy + sor13*dz)/r7          
       enddo
      enddo
      end subroutine energy3      