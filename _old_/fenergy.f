      function dotrr(r1,r2)
      implicit real *8 (A-H,O-Z)
      dimension r1(3), r2(3)
      dotrr = 0.0
      do i = 1,3
        dotrr = dotrr + r1(i)*r2(i)
      enddo            
      end function dotrr
      
      function dotr1(r,a,Na,Ia)
      implicit real *8 (A-H,O-Z)
      dimension r(3), a(Na,3)
      dotr1 = 0.0
      do i = 1,3
        dotr1 = dotr1 + r(i)*a(Ia,i)
      enddo
      end function dotr1

      function dot11(a,b,Na,Nb,Ia,Ib)
      implicit real *8 (A-H,O-Z)
      dimension a(Na,3), b(Nb,3)
      dot11 = 0.0
      do i = 1,3
        dot11 = dot11 + a(Ia,i)*b(Ib,i)
      enddo
      end function dot11

      subroutine dotr2(x,r,a,Na,Ia)
      implicit real *8 (A-H,O-Z)
      dimension r(3), a(Na,3,3), x(3)
      do i = 1,3
        x(i) = 0.0
        do j = 1,3
          x(i) = x(i) + r(j)*a(Ia,i,j)
        enddo
      enddo
      end subroutine dotr2
                  
      subroutine dotr3(x,r,a,Na,Ia)
      implicit real *8 (A-H,O-Z)
      dimension r(3), a(Na,3,3,3), x(3,3)
      do i = 1,3
        do j = 1,3
          x(i,j) = 0.0
          do k = 1,3
            x(i,j) = x(i,j) + r(k)*a(Ia,i,j,k)
          enddo
        enddo
      enddo
      end subroutine dotr3

      subroutine dotr4(x,r,a,Na,Ia)
      implicit real *8 (A-H,O-Z)
      dimension r(3), a(Na,3,3,3,3), x(3,3,3)
      do i = 1,3
        do j = 1,3
          do k = 1,3
            x(i,j,k) = 0.0
            do l = 1,3
              x(i,j,k) = x(i,j,k) + r(l)*a(Ia,i,j,k,l)
            enddo
          enddo
        enddo
      enddo
      end subroutine dotr4
              
      subroutine dotsr(x,s,r)
      implicit real *8 (A-H,O-Z)
      dimension s(3,3), r(3), x(3)
      do i = 1,3
        x(i) = 0.0
        do j= 1,3
          x(i) = x(i) + s(i,j)*r(j)
        enddo
      enddo
      end subroutine dotsr

      subroutine dottr(x,t,r)
      implicit real *8 (A-H,O-Z)
      dimension t(3,3,3), r(3), x(3,3)
      do i = 1,3
        do j = 1,3
          x(i,j) = 0.0
          do k = 1,3
            x(i,j) = x(i,j) + t(i,j,k)*r(k)
          enddo
        enddo
      enddo
      end subroutine dottr
      
      function dot22(a,b,Na,Nb,Ia,Ib)
      implicit real *8 (A-H,O-Z)
      dimension a(Na,3,3), b(Nb,3,3)
      dot22 = 0.0
      do i = 1,3
        do j = 1,3
          dot22 = dot22 + a(Ia,i,j)*b(Ib,j,i)
        enddo
      enddo
      end function dot22      
            
      subroutine dot32(x,a,b,Na,Nb,Ia,Ib)
      implicit real *8 (A-H,O-Z)
      dimension a(Na,3,3,3), b(Nb,3,3), x(3)
      do i = 1,3
        x(i) = 0.0
        do j = 1,3
          do k = 1,3
            x(i) = x(i) + a(Ia,i,j,k)*b(Ib,j,k)
          enddo
        enddo
      enddo
      end subroutine dot32      
      
      subroutine e00(coor1, coor2, q1, q2, N1, N2, E)
      implicit real *8 (A-H,O-Z)
      dimension coor1(N1,3), coor2(N2,3), q1(N1), q2(N2)
      dimension dr(3)
Cf2py intent(in,copy) coor1, coor2, q1, q2
Cf2py integer intent(hide),depend(coor1) :: N1=shape(coor1,0)
Cf2py integer intent(hide),depend(coor2) :: N2=shape(coor2,0)
Cf2py intent(hide,out) :: E = 0.0
      do i = 1,N1
        do j = 1,N2
          do k = 1,3
            dr(k) = coor2(j,k) - coor1(i,k)
          enddo
          r = sqrt(dotrr(dr,dr))
          E = E + q1(i)*q2(j)/r
        enddo
      enddo
      end subroutine e00

      subroutine e10(coor1, coor2, dip1, q2, N1, N2, E)
      implicit real *8 (A-H,O-Z)
      dimension coor1(N1,3), coor2(N2,3), q2(N2), dip1(N1,3)
      dimension dr(3)
Cf2py intent(in,copy) coor1, coor2, dip1, q2
Cf2py integer intent(hide),depend(coor1) :: N1=shape(coor1,0)
Cf2py integer intent(hide),depend(coor2) :: N2=shape(coor2,0)
Cf2py intent(hide,out) :: E = 0.0
      do i = 1,N1
        do j = 1,N2
          do k = 1,3
            dr(k) = coor2(j,k) - coor1(i,k)
          enddo
          r3 = sqrt(dotrr(dr,dr))**3
          x = dotr1(dr,dip1,N1,i)
          E = E + x*q2(j)/r3
        enddo
      enddo
      end subroutine e10
                  
      subroutine e11(coor1, coor2, dip1, dip2, N1, N2, E)
      implicit real *8 (A-H,O-Z)
      dimension coor1(N1,3), coor2(N2,3), dip1(N1,3), dip2(N2,3)
      dimension dr(3)
Cf2py intent(in,copy) coor1, coor2, dip1, dip2
Cf2py integer intent(hide),depend(coor1) :: N1=shape(coor1,0)
Cf2py integer intent(hide),depend(coor2) :: N2=shape(coor2,0)
Cf2py intent(hide,out) :: E = 0.0
      do i = 1,N1
        do j = 1,N2
          do k = 1,3
            dr(k) = coor2(j,k) - coor1(i,k)
          enddo
          r = sqrt(dotrr(dr,dr))
          r3 = r*r*r
          r5 = r3*r*r
          x = dot11(dip1,dip2,N1,N2,i,j)
          y1 = dotr1(dr,dip1,N1,i)
          y2 = dotr1(dr,dip2,N2,j)
          E = E + x/r3 - 3.0*y1*y2/r5
        enddo
      enddo
      end subroutine e11
      
      subroutine e20(coor1, coor2, quad1, q2, N1, N2, E)
      implicit real *8 (A-H,O-Z)
      dimension coor1(N1,3), coor2(N2,3), quad1(N1,3,3), q2(N2)
      dimension dr(3), x(3)
Cf2py intent(in,copy) coor1, coor2, quad1, q2
Cf2py integer intent(hide),depend(coor1) :: N1=shape(coor1,0)
Cf2py integer intent(hide),depend(coor2) :: N2=shape(coor2,0)
Cf2py intent(hide,out) :: E = 0.0
      do i = 1,N1
        do j = 1,N2
          do k = 1,3
            dr(k) = coor2(j,k) - coor1(i,k)
          enddo
          r = sqrt(dotrr(dr,dr))
          r5 = r*r*r*r*r
          call dotr2(x,dr,quad1,N1,i)
          y = dr(1)*x(1) + dr(2)*x(2) + dr(3)*x(3)
          E = E + y*q2(j)/r5
        enddo
      enddo
      end subroutine e20
      
      subroutine e21(coor1, coor2, quad1, dip2, N1, N2, E)
      implicit real *8 (A-H,O-Z)
      dimension coor1(N1,3), coor2(N2,3), quad1(N1,3,3), dip2(N2,3)
      dimension dr(3), x(3)
Cf2py intent(in,copy) coor1, coor2, quad1, dip2
Cf2py integer intent(hide),depend(coor1) :: N1=shape(coor1,0)
Cf2py integer intent(hide),depend(coor2) :: N2=shape(coor2,0)
Cf2py intent(hide,out) :: E = 0.0
      do i = 1,N1
        do j = 1,N2
          do k = 1,3
            dr(k) = coor2(j,k) - coor1(i,k)
          enddo
          r = sqrt(dotrr(dr,dr))
          r5 = r*r*r*r*r
          r7 = r5*r*r
          call dotr2(x,dr,quad1,N1,i)
          x1 = dotr1(x,dip2,N2,j)
          y1 = dotr1(dr,dip2,N2,j)
          y2 = dr(1)*x(1) + dr(2)*x(2) + dr(3)*x(3)
          E = E + 2.0*x1/r5 - 5.0*y1*y2/r7
        enddo
      enddo
      end subroutine e21

      subroutine e30(coor1, coor2, octup1, q2, N1, N2, E)
      implicit real *8 (A-H,O-Z)
      dimension coor1(N1,3), coor2(N2,3), octup1(N1,3,3,3), q2(N2)
      dimension dr(3), x(3,3), xx(3)
Cf2py intent(in,copy) coor1, coor2, octup1, q2
Cf2py integer intent(hide),depend(coor1) :: N1=shape(coor1,0)
Cf2py integer intent(hide),depend(coor2) :: N2=shape(coor2,0)
Cf2py intent(hide,out) :: E = 0.0
      do i = 1,N1
        do j = 1,N2
          do k = 1,3
            dr(k) = coor2(j,k) - coor1(i,k)
          enddo
          r = sqrt(dotrr(dr,dr))
          r7 = r*r*r*r*r*r*r
          call dotr3(x,dr,octup1,N1,i)
          call dotsr(xx,x,dr)
          x1 = dotrr(dr,xx)
          E = E + x1*q2(j)/r7
        enddo
      enddo
      end subroutine e30
      
      subroutine e22(coor1, coor2, quad1, quad2, N1, N2, E)
      implicit real *8 (A-H,O-Z)
      dimension coor1(N1,3), coor2(N2,3), quad1(N1,3,3), quad2(N2,3,3)
      dimension dr(3), y1(3), y2(3)
Cf2py intent(in,copy) coor1, coor2, quad1, dip2
Cf2py integer intent(hide),depend(coor1) :: N1=shape(coor1,0)
Cf2py integer intent(hide),depend(coor2) :: N2=shape(coor2,0)
Cf2py intent(hide,out) :: E = 0.0
      do i = 1,N1
        do j = 1,N2
          do k = 1,3
            dr(k) = coor2(j,k) - coor1(i,k)
          enddo
          r = sqrt(dotrr(dr,dr))
          r5 = r*r*r*r*r
          r7 = r5*r*r
          r9 = r7*r*r
          x = dot22(quad1,quad2,N1,N2,i,j)
          call dotr2(y1,dr,quad1,N1,i)
          call dotr2(y2,dr,quad2,N2,j)
          y = dotrr(y1,y2)
          z = dotrr(dr,y1)*dotrr(dr,y2)
          E = E + (2.0/3.0)*x/r5 - (20.0/3.0)*y/r7 + (35.0/3.0)*z/r9
        enddo
      enddo
      end subroutine e22

      subroutine e31(coor1, coor2, octup1, dip2, N1, N2, E)
      implicit real *8 (A-H,O-Z)
      dimension coor1(N1,3), coor2(N2,3), octup1(N1,3,3,3), dip2(N2,3)
      dimension dr(3), x1(3,3), x2(3)
Cf2py intent(in,copy) coor1, coor2, quad1, dip2
Cf2py integer intent(hide),depend(coor1) :: N1=shape(coor1,0)
Cf2py integer intent(hide),depend(coor2) :: N2=shape(coor2,0)
Cf2py intent(hide,out) :: E = 0.0
      do i = 1,N1
        do j = 1,N2
          do k = 1,3
            dr(k) = coor2(j,k) - coor1(i,k)
          enddo
          r = sqrt(dotrr(dr,dr))
          r7 = r**7
          r9 = r7*r*r
          call dotr3(x1,dr,octup1,N1,i)
          call dotsr(x2,x1,dr)
          x = dotr1(x2,dip2,N2,j)
          y = dotr1(dr,dip2,N2,j)*dotrr(dr,x2)
          E = E + 3.0*x/r7 - 7.0*y/r9
        enddo
      enddo
      end subroutine e31
      
      subroutine e40(coor1, coor2, hexdec1, q2, N1, N2, E)
      implicit real *8 (A-H,O-Z)
      dimension coor1(N1,3), coor2(N2,3), hexdec1(N1,3,3,3,3), q2(N2)
      dimension dr(3), x1(3,3,3), x2(3,3), x3(3)
Cf2py intent(in,copy) coor1, coor2, quad1, dip2
Cf2py integer intent(hide),depend(coor1) :: N1=shape(coor1,0)
Cf2py integer intent(hide),depend(coor2) :: N2=shape(coor2,0)
Cf2py intent(hide,out) :: E = 0.0
      do i = 1,N1
        do j = 1,N2
          do k = 1,3
            dr(k) = coor2(j,k) - coor1(i,k)
          enddo
          r = sqrt(dotrr(dr,dr))
          r9 = r**9
          call dotr4(x1,dr,hexdec1,N1,i)
          call dottr(x2,x1,dr)
          call dotsr(x3,x2,dr)
          x = dotrr(x3,dr)
          E = E + x*q2(j)/r9
        enddo
      enddo
      end subroutine e40
      
      subroutine e32(coor1, coor2, octup1, quad2, N1, N2, E)
      implicit real *8 (A-H,O-Z)
      dimension coor1(N1,3), coor2(N2,3)
      dimension octup1(N1,3,3,3), quad2(N2,3,3)
      dimension dr(3), x1(3), y1(3), y2(3,3), y3(3)
Cf2py intent(in,copy) coor1, coor2, quad1, dip2
Cf2py integer intent(hide),depend(coor1) :: N1=shape(coor1,0)
Cf2py integer intent(hide),depend(coor2) :: N2=shape(coor2,0)
Cf2py intent(hide,out) :: E = 0.0
      do i = 1,N1
        do j = 1,N2
          do k = 1,3
            dr(k) = coor2(j,k) - coor1(i,k)
          enddo
          r = sqrt(dotrr(dr,dr))
          r7 = r**7
          r9 = r7*r*r
          r11 = r9*r*r
          call dot32(x1,octup1,quad2,N1,N2,i,j)
          x = dotrr(x1,dr)
          call dotr2(y1,dr,quad2,N2,j)
          call dotr3(y2,dr,octup1,N1,i)
          call dotsr(y3,y2,dr)
          y = dotrr(y1,y3)
          z = dotrr(y1,dr)*dotrr(y3,dr)
          E = E + 2.0*x/r7 - 14.0*y/r9 + 21.0*z/r11
        enddo
      enddo
      end subroutine e32
            
      subroutine e41(coor1, coor2, hexdec1, dip2, N1, N2, E)
      implicit real *8 (A-H,O-Z)
      dimension coor1(N1,3), coor2(N2,3)
      dimension hexdec1(N1,3,3,3,3), dip2(N2,3)
      dimension dr(3), x1(3,3,3), x2(3,3), x3(3)
Cf2py intent(in,copy) coor1, coor2, quad1, dip2
Cf2py integer intent(hide),depend(coor1) :: N1=shape(coor1,0)
Cf2py integer intent(hide),depend(coor2) :: N2=shape(coor2,0)
Cf2py intent(hide,out) :: E = 0.0
      do i = 1,N1
        do j = 1,N2
          do k = 1,3
            dr(k) = coor2(j,k) - coor1(i,k)
          enddo
          r = sqrt(dotrr(dr,dr))
          r9 = r**9
          r11 = r9*r*r
          call dotr4(x1,dr,hexdec1,N1,i)
          call dottr(x2,x1,dr)
          call dotsr(x3,x2,dr)
          x = dotr1(x3,dip2,N2,j)
          y = dotr1(dr,dip2,N2,j)*dotrr(dr,x3)
          E = E + 4.0*x/r9 - 9.0*y/r11
        enddo
      enddo
      end subroutine e41
      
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
