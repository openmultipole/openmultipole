      subroutine contact(coor1, coor2, r1, r2, N1, N2, iscontact)
		real *8 coor1(N1,3), coor2(N2,3)
		real *8 r1(N1), r2(N2)
		integer N1, N2
		integer iscontact
		integer found
		real *8 dx,dy,dz,dr,dTol
Cf2py intent(in,copy) coor1
Cf2py intent(in,copy) coor2
Cf2py intent(in,copy) r1
Cf2py intent(in,copy) r2
Cf2py integer intent(hide),depend(coor1) :: N1=shape(coor1,0)
Cf2py integer intent(hide),depend(coor2) :: N2=shape(coor2,0)
Cf2py integer intent(hide,out) :: iscontact=0
      found = 0
		do i=1,N1
		  do j=1,N2
		    dx = coor1(i,1)-coor2(j,1)
		    dy = coor1(i,2)-coor2(j,2)
		    dz = coor1(i,3)-coor2(j,3)
			 dr = dx*dx + dy*dy + dz*dz
			 dTol = r1(i) + r2(j)
			 dTol = dTol*dTol
			 if (dr.lt.dTol) iscontact = 1
		  enddo
		enddo
		end subroutine contact
