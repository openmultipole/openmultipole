      subroutine rotation(Ax, Ay, Az, A)
      real *8 Ax, Ay, Az
      real *8 A(3,3)
      real *8 sinAx, sinAy, sinAz, cosAx, cosAy, cosAz
Cf2py intent(in) Ax, Ay, Az
Cf2py intent(hide,out) A
      sinAx = sin(Ax)
      sinAy = sin(Ay)
      sinAz = sin(Az)
      cosAx = cos(Ax)
      cosAy = cos(Ay)
      cosAz = cos(Az)
      A(1,1) = cosAy*cosAz
      A(1,2) = cosAy*sinAz
      A(1,3) = -sinAy
      A(2,1) = sinAx*sinAy*cosAz - cosAx*sinAz
      A(2,2) = sinAx*sinAy*sinAz + cosAx*cosAz
      A(2,3) = sinAx*cosAy
      A(3,1) = cosAx*sinAy*cosAz + sinAx*sinAz
      A(3,2) = cosAx*sinAy*sinAz - sinAx*cosAz
      A(3,3) = cosAx*cosAy
      end subroutine rotation

      subroutine rotate(coor, A, N)
      real *8 coor(N,3)
      real *8 A(3,3)
      integer N
      real *8 x,y,z
Cf2py intent(in,out,copy) coor
Cf2py intent(in) A
Cf2py integer intent(hide),depend(coor) :: N=shape(coor,0)
      do i = 1,N
        x = coor(i,1)*A(1,1) + coor(i,2)*A(2,1) + coor(i,3)*A(3,1)
        y = coor(i,1)*A(1,2) + coor(i,2)*A(2,2) + coor(i,3)*A(3,2)
        z = coor(i,1)*A(1,3) + coor(i,2)*A(2,3) + coor(i,3)*A(3,3)
        coor(i,1) = x
        coor(i,2) = y
        coor(i,3) = z
      enddo
      end subroutine rotate
      
      subroutine rms(coor1, coor2, N, x)
      implicit double precision (A-H,O-Z)
      real *8 coor1(N,3), coor2(N,3)
      integer N
      real *8 x
      real *8 dr
      PARAMETER (ONE=1.0D+0)
Cf2py intent(in,copy) coor1, coor2
Cf2py integer intent(hide),depend(coor1) :: N=shape(coor1,0)      
Cf2py intent(hide,out) :: x=0.0
      do i=1,N
        do j=1,3
          dr = coor2(i,j) - coor1(i,j)
          x = x + dr*dr
        enddo
      enddo
      x = sqrt(x / (ONE*N))
      end subroutine rms