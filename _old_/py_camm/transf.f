C-------------------------------------------------------------------------
C The subroutines below apply the spatial transformation (as defined by
C translation vector Tr and rotation matrix Rot) to the coordinates and
C multipole moments.
C Expected ordering of multipole moments: X, Y, Z for dipoles,
C XX,YY,ZZ,XY,XZ,YZ for octupoles and XXX,YYY,ZZZ,XYY,XXY,XXZ,XZZ,YZZ,
C YYZ,XYZ for octupoles.
C-------------------------------------------------------------------------
C Transformation of coordinates only
C-------------------------------------------------------------------------
      SUBROUTINE TROT(atm, nat, Rot,Tr)
      implicit none
      INTEGER nat
      DOUBLEPRECISION atm(nat,3)
      DOUBLEPRECISION Rot(3,3),Tr(3)
      DOUBLEPRECISION x,y,z
      INTEGER a
C-----------------
      DO 100 a=1, nat
C-----------------
C Transform coordinates
        x = atm(a,1)
        y = atm(a,2)
        z = atm(a,3)
        atm(a,1) = Rot(1,1)*x + Rot(1,2)*y + Rot(1,3)*z + Tr(1)
        atm(a,2) = Rot(2,1)*x + Rot(2,2)*y + Rot(2,3)*z + Tr(2)
        atm(a,3) = Rot(3,1)*x + Rot(3,2)*y + Rot(3,3)*z + Tr(3)
  100 CONTINUE
      RETURN
      END
C-------------------------------------------------------------------------
C Transformation of coordinates and dipole moments
C-------------------------------------------------------------------------
      SUBROUTINE TROT_D(atm,dip, nat, Rot,Tr)
      implicit none
      INTEGER nat
      DOUBLEPRECISION atm(nat,3), dip(nat,3)
      DOUBLEPRECISION Rot(3,3),Tr(3)
      DOUBLEPRECISION x,y,z,dipx,dipy,dipz
      INTEGER a
C-----------------
      DO 100 a=1, nat
C-----------------
C Transform coordinates
        x = atm(a,1)
        y = atm(a,2)
        z = atm(a,3)
        atm(a,1) = Rot(1,1)*x + Rot(1,2)*y + Rot(1,3)*z + Tr(1)
        atm(a,2) = Rot(2,1)*x + Rot(2,2)*y + Rot(2,3)*z + Tr(2)
        atm(a,3) = Rot(3,1)*x + Rot(3,2)*y + Rot(3,3)*z + Tr(3)
C-----------------
C Transform dipoles
        dipx = dip(a,1)
        dipy = dip(a,2)
        dipz = dip(a,3)
        dip(a,1) = Rot(1,1)*dipx + Rot(1,2)*dipy + Rot(1,3)*dipz
        dip(a,2) = Rot(2,1)*dipx + Rot(2,2)*dipy + Rot(2,3)*dipz
        dip(a,3) = Rot(3,1)*dipx + Rot(3,2)*dipy + Rot(3,3)*dipz
  100 CONTINUE
      RETURN
      END
C-------------------------------------------------------------------------
C Transformation of coordinates, dipole and quadrupole moments
C-------------------------------------------------------------------------
      SUBROUTINE TROT_Q(atm,dip,qa, nat, Rot,Tr)
      implicit none
      INTEGER nat
      DOUBLEPRECISION atm(nat,3), dip(nat,3), qa(nat,6)
      DOUBLEPRECISION Rot(3,3),Tr(3)
      DOUBLEPRECISION x,y,z,dipx,dipy,dipz,qa1,qa2,qa3,qa4,qa5,qa6
      DOUBLEPRECISION t11,t12,t13,t21,t22,t23,t31,t32,t33
      INTEGER a
C-----------------
      DO 100 a=1, nat
C-----------------
C Transform coordinates
        x = atm(a,1)
        y = atm(a,2)
        z = atm(a,3)
        atm(a,1) = Rot(1,1)*x + Rot(1,2)*y + Rot(1,3)*z + Tr(1)
        atm(a,2) = Rot(2,1)*x + Rot(2,2)*y + Rot(2,3)*z + Tr(2)
        atm(a,3) = Rot(3,1)*x + Rot(3,2)*y + Rot(3,3)*z + Tr(3)
C-----------------
C Transform dipoles
        dipx = dip(a,1)
        dipy = dip(a,2)
        dipz = dip(a,3)
        dip(a,1) = Rot(1,1)*dipx + Rot(1,2)*dipy + Rot(1,3)*dipz
        dip(a,2) = Rot(2,1)*dipx + Rot(2,2)*dipy + Rot(2,3)*dipz
        dip(a,3) = Rot(3,1)*dipx + Rot(3,2)*dipy + Rot(3,3)*dipz
C-----------------
C Transform quadrupoles
        qa1 = qa(a,1)
        qa2 = qa(a,2)
        qa3 = qa(a,3)
        qa4 = qa(a,4)
        qa5 = qa(a,5)
        qa6 = qa(a,6)
        t11 = qa1*Rot(1,1) + qa4*Rot(1,2) + qa5*Rot(1,3)
        t12 = qa1*Rot(2,1) + qa4*Rot(2,2) + qa5*Rot(2,3)
        t13 = qa1*Rot(3,1) + qa4*Rot(3,2) + qa5*Rot(3,3)
        t21 = qa4*Rot(1,1) + qa2*Rot(1,2) + qa6*Rot(1,3)
        t22 = qa4*Rot(2,1) + qa2*Rot(2,2) + qa6*Rot(2,3)
        t23 = qa4*Rot(3,1) + qa2*Rot(3,2) + qa6*Rot(3,3)
        t31 = qa5*Rot(1,1) + qa6*Rot(1,2) + qa3*Rot(1,3)
        t32 = qa5*Rot(2,1) + qa6*Rot(2,2) + qa3*Rot(2,3)
        t33 = qa5*Rot(3,1) + qa6*Rot(3,2) + qa3*Rot(3,3)
        qa(a,1) = Rot(1,1)*t11 + Rot(1,2)*t21 + Rot(1,3)*t31
        qa(a,2) = Rot(2,1)*t12 + Rot(2,2)*t22 + Rot(2,3)*t32
        qa(a,3) = Rot(3,1)*t13 + Rot(3,2)*t23 + Rot(3,3)*t33
        qa(a,4) = Rot(1,1)*t12 + Rot(1,2)*t22 + Rot(1,3)*t32
        qa(a,5) = Rot(1,1)*t13 + Rot(1,2)*t23 + Rot(1,3)*t33
        qa(a,6) = Rot(2,1)*t13 + Rot(2,2)*t23 + Rot(2,3)*t33
  100 CONTINUE
      RETURN
      END
C-------------------------------------------------------------------------
C Transformation of all moments up to octupoles
C-------------------------------------------------------------------------
      SUBROUTINE TROT_O(atm,dip,qa,oct, nat, Rot,Tr)
      implicit none
      INTEGER nat
      DOUBLEPRECISION atm(nat,3), dip(nat,3), qa(nat,6), oct(nat,10)
      DOUBLEPRECISION Rot(3,3),Tr(3), OA(3,3,3),OB(3,3,3)
      DOUBLEPRECISION x,y,z,dipx,dipy,dipz,qa1,qa2,qa3,qa4,qa5,qa6
      DOUBLEPRECISION t11,t12,t13,t21,t22,t23,t31,t32,t33
      INTEGER a,i1,i2,i3,i4
C-----------------
      DO 100 a=1, nat
C-----------------
C Transform coordinates
        x = atm(a,1)
        y = atm(a,2)
        z = atm(a,3)
        atm(a,1) = Rot(1,1)*x + Rot(1,2)*y + Rot(1,3)*z + Tr(1)
        atm(a,2) = Rot(2,1)*x + Rot(2,2)*y + Rot(2,3)*z + Tr(2)
        atm(a,3) = Rot(3,1)*x + Rot(3,2)*y + Rot(3,3)*z + Tr(3)
C-----------------
C Transform dipoles
        dipx = dip(a,1)
        dipy = dip(a,2)
        dipz = dip(a,3)
        dip(a,1) = Rot(1,1)*dipx + Rot(1,2)*dipy + Rot(1,3)*dipz
        dip(a,2) = Rot(2,1)*dipx + Rot(2,2)*dipy + Rot(2,3)*dipz
        dip(a,3) = Rot(3,1)*dipx + Rot(3,2)*dipy + Rot(3,3)*dipz
C-----------------
C Transform quadrupoles
        qa1 = qa(a,1)
        qa2 = qa(a,2)
        qa3 = qa(a,3)
        qa4 = qa(a,4)
        qa5 = qa(a,5)
        qa6 = qa(a,6)
        t11 = qa1*Rot(1,1) + qa4*Rot(1,2) + qa5*Rot(1,3)
        t12 = qa1*Rot(2,1) + qa4*Rot(2,2) + qa5*Rot(2,3)
        t13 = qa1*Rot(3,1) + qa4*Rot(3,2) + qa5*Rot(3,3)
        t21 = qa4*Rot(1,1) + qa2*Rot(1,2) + qa6*Rot(1,3)
        t22 = qa4*Rot(2,1) + qa2*Rot(2,2) + qa6*Rot(2,3)
        t23 = qa4*Rot(3,1) + qa2*Rot(3,2) + qa6*Rot(3,3)
        t31 = qa5*Rot(1,1) + qa6*Rot(1,2) + qa3*Rot(1,3)
        t32 = qa5*Rot(2,1) + qa6*Rot(2,2) + qa3*Rot(2,3)
        t33 = qa5*Rot(3,1) + qa6*Rot(3,2) + qa3*Rot(3,3)
        qa(a,1) = Rot(1,1)*t11 + Rot(1,2)*t21 + Rot(1,3)*t31
        qa(a,2) = Rot(2,1)*t12 + Rot(2,2)*t22 + Rot(2,3)*t32
        qa(a,3) = Rot(3,1)*t13 + Rot(3,2)*t23 + Rot(3,3)*t33
        qa(a,4) = Rot(1,1)*t12 + Rot(1,2)*t22 + Rot(1,3)*t32
        qa(a,5) = Rot(1,1)*t13 + Rot(1,2)*t23 + Rot(1,3)*t33
        qa(a,6) = Rot(2,1)*t13 + Rot(2,2)*t23 + Rot(2,3)*t33
C-----------------
C Transform octupoles
        OA(1,1,1) = oct(a,1)
        OA(2,2,2) = oct(a,2)
        OA(3,3,3) = oct(a,3)
        OA(1,2,2) = oct(a,4)
        OA(2,1,2) = oct(a,4)
        OA(2,2,1) = oct(a,4)
        OA(1,1,2) = oct(a,5)
        OA(1,2,1) = oct(a,5)
        OA(2,1,1) = oct(a,5)
        OA(1,1,3) = oct(a,6)
        OA(1,3,1) = oct(a,6)
        OA(3,1,1) = oct(a,6)
        OA(1,3,3) = oct(a,7)
        OA(3,1,3) = oct(a,7)
        OA(3,3,1) = oct(a,7)
        OA(2,3,3) = oct(a,8)
        OA(3,2,3) = oct(a,8)
        OA(3,3,2) = oct(a,8)
        OA(2,2,3) = oct(a,9)
        OA(2,3,2) = oct(a,9)
        OA(3,2,2) = oct(a,9)
        OA(1,2,3) = oct(a,10)
        OA(1,3,2) = oct(a,10)
        OA(2,1,3) = oct(a,10)
        OA(2,3,1) = oct(a,10)
        OA(3,1,2) = oct(a,10)
        OA(3,2,1) = oct(a,10)
C
C First step: Rot * Oct
        DO 10 i1=1,3
          DO 10 i2=1,3
            DO 10 i3=1,3
              OB(i2,i3,i1) = 0.0000000
              DO 10 i4=1,3
  10    OB(i2,i3,i1) = OB(i2,i3,i1) + OA(i2,i3,i4)*Rot(i1,i4)
C
C Second step: Rot * Rot * Oct
        DO 20 i1=1,3
          DO 20 i2=1,3
            DO 20 i3=1,3
              OA(i1,i2,i3) = 0.0000000
              DO 20 i4=1,3
  20    OA(i1,i2,i3) = OA(i1,i2,i3) + OB(i1,i4,i3)*Rot(i2,i4)
C
C Third step: Rot * Rot * Rot * Oct
        DO 30 i1=1,3
          DO 30 i2=1,3
            DO 30 i3=1,3
              OB(i1,i2,i3) = 0.0000000
              DO 30 i4=1,3
  30    OB(i1,i2,i3) = OB(i1,i2,i3) + OA(i4,i2,i3)*Rot(i1,i4)
C
C Copying the results
        oct(a,1) = OB(1,1,1)
        oct(a,2) = OB(2,2,2)
        oct(a,3) = OB(3,3,3)
        oct(a,4) = OB(1,2,2)
        oct(a,5) = OB(1,1,2)
        oct(a,6) = OB(1,1,3)
        oct(a,7) = OB(1,3,3)
        oct(a,8) = OB(2,3,3)
        oct(a,9) = OB(2,2,3)
        oct(a,10)= OB(1,2,3)
  100 CONTINUE
      RETURN
      END

C-------------------------------------------------------------------------
C
C    BELOW ARE SOME INTERNAL ("PRIVATE ACCESS") SUBROUTINES AND DATA
C
C-------------------------------------------------------------------------
      BLOCK DATA
      implicit none
      DOUBLEPRECISION  a2b, b2a
      COMMON /factors/ a2b, b2a
      DATA             a2b, b2a  /1.88973, 0.529177/
      END

C-------------------------------------------------------------------------
C Inverse rotation
C Gauss-Jordan inversion of square 3x3 matrix
C-------------------------------------------------------------------------
      SUBROUTINE INVROT(rot)
      implicit none
      INTEGER i, j, k, n, nn
      PARAMETER(n=3,nn=2*n)
      DOUBLEPRECISION rot(n,n), tmp(n,nn)
      DOUBLEPRECISION x, s, EPS
      
      EPS = 1.0D-15
C-----------------
C Generate n x 2n array with identity appended on the right
C-----------------
      DO 200 i=1, n
        DO 100 j=1, n
  100     tmp(i,j) = rot(i,j)
        DO 200 j=n+1, nn
          IF (i.EQ.(j-n)) THEN
            tmp(i,j) = 1.0
          ELSE
            tmp(i,j) = 0.0
          ENDIF
  200 CONTINUE
C-----------------
C Convert the left-side half of the array to identity (Gauss-Jordan)
C-----------------
C Loop over columns
      DO 700 j=1, n
C and over rows
        DO 400 i=j, n
C find non-zero element in j-th column. If it isn't j-th row, switch rows
          IF(DABS(tmp(i,j)).GT.EPS) THEN
            IF(i.NE.j) THEN
              DO 300 k=1, nn
                x = tmp(i,k)
                tmp(i,k) = tmp(j,k)
 300            tmp(j,k) = x
            ENDIF
            GOTO 410
          ENDIF
 400    CONTINUE
C scale the j-th row to make tmp(j,j).eq.1
 410    x = tmp(j,j)
        DO 500 k=1, nn
 500    tmp(j,k) = tmp(j,k) / x
C subtract appropriately scaled j-th row from all others, to leave zeros
C in column j in all rows except j-th
        DO 700 i=1, n
          IF(i.NE.j) THEN
            s = tmp(i,j)
            DO 600 k=1, nn
 600          tmp(i,k) = tmp(i,k) - tmp(j,k)*s
          ENDIF
 700  CONTINUE
C-----------------
C Collect the inverse matrix from the right halve
C-----------------
      DO 800 i=1, n
        DO 800 j=1, n
 800      rot(i,j) = tmp(i,n+j)
      RETURN
      END
      
C-------------------------------------------------------------------------
C SCALE AN ARRAY OF SCALARS (1D)
C-------------------------------------------------------------------------
      SUBROUTINE SSCALE(array, len, scale)
      implicit none
      INTEGER i, len
      DOUBLEPRECISION array(len), scale
C-----------------
      DO 100 i=1, len
  100 array(i) = array(i)*scale
      RETURN
      END

C-------------------------------------------------------------------------
C SCALE AN ARRAY OF VECTORS (3D)
C-------------------------------------------------------------------------
      SUBROUTINE VSCALE(array, len, scale)
      implicit none
      INTEGER i, j, len
      DOUBLEPRECISION array(len,3), scale
C-----------------
      DO 100 i=1, len
        DO 100 j=1, 3
  100   array(i,j) = array(i,j)*scale
      RETURN
      END

C-------------------------------------------------------------------------
