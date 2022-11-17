C000000001111111111222222222233333333334444444444555555555566666666667777777777
C-------------------------------------------------------------------------
C Electrostatic interactions between two molecules.
C ENERG calculates the energy of interactions inside a double loop over
C all pairs of atoms.
C FIXME: the code which scales and rotates the coords and CAMM should be
C   moved to separate "wrapper" subroutines (compiled, too) since it is
C   only relevant for VMD context. As it is now, it confuses the reader of
C   this code and prevents its general application.
C   Ideally, there should be just one wrapper subroutine for calculation
C   of potential, one for field and one for energy. The desired accuracy
C   shall be choosen according to the level of CAMM provided or
C   requested by a separate parameter.
C
C-----------------
C CAUTION: All values are expected to be in ATOMIC UNITS. However,
C          the received (from VMD) translation vectors are in angstroms
C          and they need to be scaled to a.u.
C The received coordinates are treated as ORIGINAL coordinate frames;
C the actual coordinates are obtained by transformation using provided
C translation and rotation matrices.
C-------------------------------------------------------------------------

C-------------------------------------------------------------------------
C 0. Interaction energy of 0-th order (charge-charge)
C-----------------
      FUNCTION ENERG0(mol1, mol2, nat1, nat2, chg1, chg2,
     *                rot1,rot2,tr1,tr2)
      implicit none
      DOUBLEPRECISION ENERG0
      INTEGER nat1, nat2
      DOUBLEPRECISION mol1(nat1,3), mol2(nat2,3), chg1(nat1), chg2(nat2)
      DOUBLEPRECISION rot1(3,3), tr1(3), rot2(3,3), tr2(3)
C------  Ancillary 
      INTEGER i1,i2
      DOUBLEPRECISION q1, q2, dx, dy, dz, r, EQQ, Etot
C-----------------
      DOUBLEPRECISION a2b, b2a
      COMMON/factors/ a2b, b2a
C-----------------
      CALL SSCALE(tr1, 3, a2b)
      CALL SSCALE(tr2, 3, a2b)
      CALL TROT(mol1,nat1,rot1,tr1)
      CALL TROT(mol2,nat2,rot2,tr2)
      Etot = 0.0
C-----------------
C LOOPS OVER THE ATOMS OF mol1 AND mol2
      DO 100 i1 = 1, nat1
        q1    = chg1(i1)
        DO 100 i2 = 1, nat2
          q2    = chg2(i2)
          dx = mol2(i2,1) - mol1(i1,1)
          dy = mol2(i2,2) - mol1(i1,2)
          dz = mol2(i2,3) - mol1(i1,3)
          r  = sqrt(dx*dx + dy*dy + dz*dz)
C-----------------
C CALCULATION OF EQQ
          EQQ  = (q1*q2)/r
C-----------------
C SUM OF THE COMPONENTS
          Etot = Etot + EQQ
  100 CONTINUE
      ENERG0 = Etot
      RETURN
      END

C-------------------------------------------------------------------------
C 1. Interaction energy of first order (including dipole-charge terms)
C-----------------
      FUNCTION ENERG1(mol1, mol2, nat1, nat2, chg1, chg2, dip1, dip2,
     *                rot1,rot2,tr1,tr2)
      implicit none
      DOUBLEPRECISION ENERG1
      INTEGER nat1, nat2
      DOUBLEPRECISION mol1(nat1,3), mol2(nat2,3), chg1(nat1), chg2(nat2)
      DOUBLEPRECISION dip1(nat1,3), dip2(nat2,3)
      DOUBLEPRECISION rot1(3,3), tr1(3), rot2(3,3), tr2(3)
C------  Ancillary 
      INTEGER i1,i2
      DOUBLEPRECISION q1,q2,dx,dy,dz,r,r3
      DOUBLEPRECISION dipX1,dipY1,dipZ1,dipX2,dipY2,dipZ2
      DOUBLEPRECISION sdr1,sdr2
      DOUBLEPRECISION EQQ,EDQ,EQD,Etot,E1
C-----------------
      DOUBLEPRECISION a2b, b2a
      COMMON/factors/ a2b, b2a
C-----------------
      CALL SSCALE(tr1, 3, a2b)
      CALL SSCALE(tr2, 3, a2b)
      CALL TROT_D(mol1,dip1,nat1,rot1,tr1)
      CALL TROT_D(mol2,dip2,nat2,rot2,tr2)
      Etot = 0.0
C-----------------
C LOOPS OVER THE ATOMS OF mol1 AND mol2
      DO 100 i1 = 1, nat1
        q1    = chg1(i1)
        dipX1 = dip1(i1,1)
        dipY1 = dip1(i1,2)
        dipZ1 = dip1(i1,3)
        DO 100 i2 = 1, nat2
          q2    = chg2(i2)
          dipX2 = dip2(i2,1)
          dipY2 = dip2(i2,2)
          dipZ2 = dip2(i2,3)
          dx = mol2(i2,1) - mol1(i1,1)
          dy = mol2(i2,2) - mol1(i1,2)
          dz = mol2(i2,3) - mol1(i1,3)
          r  = sqrt(dx*dx + dy*dy + dz*dz)
          r3 = r*r*r
C-----------------
C CALCULATION OF EQQ
          EQQ  = (q1*q2)/r
C-----------------
C CALCULATION OF EDQ;EQD
          sdr1 = dx*dipX1 + dy*dipY1 + dz*dipZ1
          sdr2 = dx*dipX2 + dy*dipY2 + dz*dipZ2
          EDQ  =  (q2*sdr1) / r3
          EQD  = -(q1*sdr2) / r3
C-----------------
C SUM OF THE COMPONENTS
          E1 = EQQ + EDQ + EQD
          Etot = Etot + E1
  100 CONTINUE
      ENERG1 = Etot
      RETURN
      END

C-------------------------------------------------------------------------
C 2. Interaction energy up to 2-nd order (including dipole-dipole and
C    quadrupole-charge terms)
C-----------------
      FUNCTION ENERG2(mol1, mol2, nat1, nat2, chg1, chg2, dip1, dip2,
     *                qad1, qad2, rot1, rot2, tr1, tr2)
      implicit none
      DOUBLEPRECISION ENERG2
      INTEGER nat1, nat2
      DOUBLEPRECISION mol1(nat1,3), mol2(nat2,3), chg1(nat1), chg2(nat2)
      DOUBLEPRECISION dip1(nat1,3), dip2(nat2,3), qad1(nat1,6)
      DOUBLEPRECISION qad2(nat2,6)
      DOUBLEPRECISION rot1(3,3), tr1(3), rot2(3,3), tr2(3)
C------  Ancillary 
      INTEGER i1,i2
      DOUBLEPRECISION q1,q2,dx,dy,dz,r,r3,r5
      DOUBLEPRECISION dipX1,dipY1,dipZ1,dipX2,dipY2,dipZ2
      DOUBLEPRECISION sdr1,sdr2,sddr,sqar1,sqar2
      DOUBLEPRECISION EQQ,EDQ,EQD,EDD,EQAQ,EQQA,Etot,E1,E2
      DOUBLEPRECISION qaXX1, qaYY1, qaZZ1, qaXY1, qaXZ1, qaYZ1
      DOUBLEPRECISION qaXX2, qaYY2, qaZZ2, qaXY2, qaXZ2, qaYZ2
C-----------------
      DOUBLEPRECISION a2b, b2a
      COMMON/factors/ a2b, b2a
C-----------------
      CALL SSCALE(tr1, 3, a2b)
      CALL SSCALE(tr2, 3, a2b)
      CALL TROT_Q(mol1,dip1,qad1,nat1,rot1,tr1)
      CALL TROT_Q(mol2,dip2,qad2,nat2,rot2,tr2)
      Etot = 0.0
C-----------------
C LOOPS OVER THE ATOMS OF mol1 AND mol2
      DO 100 i1 = 1, nat1
        q1    = chg1(i1)
        dipX1 = dip1(i1,1)
        dipY1 = dip1(i1,2)
        dipZ1 = dip1(i1,3)
        qaXX1 = qad1(i1,1)
        qaYY1 = qad1(i1,2)
        qaZZ1 = qad1(i1,3)
        qaXY1 = qad1(i1,4)
        qaXZ1 = qad1(i1,5)
        qaYZ1 = qad1(i1,6)
        DO 100 i2 = 1, nat2
          q2    = chg2(i2)
          dipX2 = dip2(i2,1)
          dipY2 = dip2(i2,2)
          dipZ2 = dip2(i2,3)
          qaXX2 = qad2(i2,1)
          qaYY2 = qad2(i2,2)
          qaZZ2 = qad2(i2,3)
          qaXY2 = qad2(i2,4)
          qaXZ2 = qad2(i2,5)
          qaYZ2 = qad2(i2,6)
          dx = mol2(i2,1) - mol1(i1,1)
          dy = mol2(i2,2) - mol1(i1,2)
          dz = mol2(i2,3) - mol1(i1,3)
          r  = sqrt(dx*dx + dy*dy + dz*dz)
          r3 = r*r*r
          r5 = r3*r*r
C-----------------
C CALCULATION OF EQQ
          EQQ  = (q1*q2)/r
C-----------------
C CALCULATION OF EDQ;EQD
          sdr1 = dx*dipX1 + dy*dipY1 + dz*dipZ1
          sdr2 = dx*dipX2 + dy*dipY2 + dz*dipZ2
          EDQ  =  (q2*sdr1) / r3
          EQD  = -(q1*sdr2) / r3
C-----------------
C CALCULATION OF EDD
          sddr = dipX1*dipX2 + dipY1*dipY2 + dipZ1*dipZ2
          EDD  = sddr/r3 - (3.0*sdr1*sdr2)/r5
C-----------------
C CALCULATION OF EQAQ;EQQA
          sqar1=        (qaXX1*dx + qaXY1*dy + qaXZ1*dz) * dx
          sqar1= sqar1+ (qaXY1*dx + qaYY1*dy + qaYZ1*dz) * dy
          sqar1= sqar1+ (qaXZ1*dx + qaYZ1*dy + qaZZ1*dz) * dz
          EQAQ = (q2*sqar1) / r5
          sqar2=        (qaXX2*dx + qaXY2*dy + qaXZ2*dz) * dx
          sqar2= sqar2+ (qaXY2*dx + qaYY2*dy + qaYZ2*dz) * dy
          sqar2= sqar2+ (qaXZ2*dx + qaYZ2*dy + qaZZ2*dz) * dz
          EQQA = (q1*sqar2) / r5
C-----------------
C SUM OF THE COMPONENTS
          E1 = EQQ + EDQ + EQD
          E2 = E1 + EDD + EQAQ + EQQA
          Etot = Etot + E2
  100 CONTINUE
      ENERG2 = Etot
      RETURN
      END

C-------------------------------------------------------------------------
C 3. Interaction energy up to 3-rd order (including quadrupol-dipol and
C    octupol-charge terms)
C-----------------
      FUNCTION ENERG3(mol1, mol2, nat1, nat2, chg1, chg2, dip1, dip2,
     *                qad1, qad2, oct1, oct2, rot1,rot2,tr1,tr2)
      implicit none
      DOUBLEPRECISION ENERG3
      INTEGER nat1, nat2
      DOUBLEPRECISION mol1(nat1,3), mol2(nat2,3), chg1(nat1), chg2(nat2)
      DOUBLEPRECISION dip1(nat1,3), dip2(nat2,3), qad1(nat1,6)
      DOUBLEPRECISION qad2(nat2,6), oct1(nat1,10), oct2(nat2,10)
      DOUBLEPRECISION rot1(3,3), tr1(3), rot2(3,3), tr2(3)
C------  Ancillary 
      INTEGER i1,i2
      DOUBLEPRECISION q1,q2,dx,dy,dz,r,r3,r5,r7
      DOUBLEPRECISION dipX1,dipY1,dipZ1,dipX2,dipY2,dipZ2
      DOUBLEPRECISION sdr1,sdr2,sddr,sqar1,sqar2,sqad,sor1,sor2,sor3
      DOUBLEPRECISION EQQ,EDQ,EQD,EDD,EQAQ,EQQA,EQAD,EDQA,EQO,EOQ
      DOUBLEPRECISION Etot,E1,E2,E3
      DOUBLEPRECISION qaXX1, qaYY1, qaZZ1, qaXY1, qaXZ1, qaYZ1
      DOUBLEPRECISION qaXX2, qaYY2, qaZZ2, qaXY2, qaXZ2, qaYZ2
      DOUBLEPRECISION oXXX1,oYYY1,oZZZ1,oXYY1,oXXY1,oXXZ1,oXZZ1
      DOUBLEPRECISION oYZZ1,oYYZ1,oXYZ1,oXXX2,oYYY2,oZZZ2
      DOUBLEPRECISION oXYY2,oXXY2,oXXZ2,oXZZ2,oYZZ2,oYYZ2,oXYZ2
C-----------------
      DOUBLEPRECISION a2b, b2a
      COMMON/factors/ a2b, b2a
C-----------------
      CALL SSCALE(tr1, 3, a2b)
      CALL SSCALE(tr2, 3, a2b)
      CALL TROT_O(mol1,dip1,qad1,oct1,nat1,rot1,tr1)
      CALL TROT_O(mol2,dip2,qad2,oct2,nat2,rot2,tr2)
      Etot = 0.0
C-----------------
C LOOPS OVER THE ATOMS OF mol1 AND mol2
      DO 100 i1 = 1, nat1
        q1    = chg1(i1)
        dipX1 = dip1(i1,1)
        dipY1 = dip1(i1,2)
        dipZ1 = dip1(i1,3)
        qaXX1 = qad1(i1,1)
        qaYY1 = qad1(i1,2)
        qaZZ1 = qad1(i1,3)
        qaXY1 = qad1(i1,4)
        qaXZ1 = qad1(i1,5)
        qaYZ1 = qad1(i1,6)
        oXXX1 = oct1(i1,1)
        oYYY1 = oct1(i1,2)
        oZZZ1 = oct1(i1,3)
        oXYY1 = oct1(i1,4)
        oXXY1 = oct1(i1,5)
        oXXZ1 = oct1(i1,6)
        oXZZ1 = oct1(i1,7)
        oYZZ1 = oct1(i1,8)
        oYYZ1 = oct1(i1,9)
        oXYZ1 = oct1(i1,10)
        DO 100 i2 = 1, nat2
          q2    = chg2(i2)
          dipX2 = dip2(i2,1)
          dipY2 = dip2(i2,2)
          dipZ2 = dip2(i2,3)
          qaXX2 = qad2(i2,1)
          qaYY2 = qad2(i2,2)
          qaZZ2 = qad2(i2,3)
          qaXY2 = qad2(i2,4)
          qaXZ2 = qad2(i2,5)
          qaYZ2 = qad2(i2,6)
          oXXX2 = oct2(i2,1)
          oYYY2 = oct2(i2,2)
          oZZZ2 = oct2(i2,3)
          oXYY2 = oct2(i2,4)
          oXXY2 = oct2(i2,5)
          oXXZ2 = oct2(i2,6)
          oXZZ2 = oct2(i2,7)
          oYZZ2 = oct2(i2,8)
          oYYZ2 = oct2(i2,9)
          oXYZ2 = oct2(i2,10)
          dx = mol2(i2,1) - mol1(i1,1)
          dy = mol2(i2,2) - mol1(i1,2)
          dz = mol2(i2,3) - mol1(i1,3)
          r  = sqrt(dx*dx + dy*dy + dz*dz)
          r3 = r*r*r
          r5 = r3*r*r
          r7 = r3*r3*r
C-----------------
C CALCULATION OF EQQ
          EQQ  = (q1*q2)/r
C-----------------
C CALCULATION OF EDQ;EQD
          sdr1 = dx*dipX1 + dy*dipY1 + dz*dipZ1
          sdr2 = dx*dipX2 + dy*dipY2 + dz*dipZ2
          EDQ  =  (q2*sdr1) / r3
          EQD  = -(q1*sdr2) / r3
C-----------------
C CALCULATION OF EDD
          sddr = dipX1*dipX2 + dipY1*dipY2 + dipZ1*dipZ2
          EDD  = sddr/r3 - (3.0*sdr1*sdr2)/r5                      Z2*dz) * dz
C-----------------
C CALCULATION OF EQAQ;EQQA
          sqar1=        (qaXX1*dx + qaXY1*dy + qaXZ1*dz) * dx
          sqar1= sqar1+ (qaXY1*dx + qaYY1*dy + qaYZ1*dz) * dy
          sqar1= sqar1+ (qaXZ1*dx + qaYZ1*dy + qaZZ1*dz) * dz
          EQAQ = (q2*sqar1) / r5
          sqar2=        (qaXX2*dx + qaXY2*dy + qaXZ2*dz) * dx
          sqar2= sqar2+ (qaXY2*dx + qaYY2*dy + qaYZ2*dz) * dy
          sqar2= sqar2+ (qaXZ2*dx + qaYZ2*dy + qaZZ2*dz) * dz
          EQQA = (q1*sqar2) / r5
C-----------------
C CALCULATION OF EQAD;EDQA
          sqad = (qaXX1*dipX2 + qaXY1*dipY2 + qaXZ1*dipZ2) * dx
     *         + (qaXY1*dipX2 + qaYY1*dipY2 + qaYZ1*dipZ2) * dy
     *         + (qaXZ1*dipX2 + qaYZ1*dipY2 + qaZZ1*dipZ2) * dz
          EQAD =  (2.0*sqad)/r5 - (5.0*sdr2*sqar1)/r7
          sqad = (qaXX2*dipX1 + qaXY2*dipY1 + qaXZ2*dipZ1) * dx
     *         + (qaXY2*dipX1 + qaYY2*dipY1 + qaYZ2*dipZ1) * dy
     *         + (qaXZ2*dipX1 + qaYZ2*dipY1 + qaZZ2*dipZ1) * dz
          EDQA = -(2.0*sqad)/r5 + (5.0*sdr1*sqar2)/r7
C-----------------
C CALCULATION OF EQO;EOQ
          sor1 =        (oXXX2*dx + oXXY2*dy + oXXZ2*dz) * dx
          sor1 = sor1 + (oXXY2*dx + oXYY2*dy + oXYZ2*dz) * dy
          sor1 = sor1 + (oXXZ2*dx + oXYZ2*dy + oXZZ2*dz) * dz
          sor2 =        (oXXY2*dx + oXYY2*dy + oXYZ2*dz) * dx
          sor2 = sor2 + (oXYY2*dx + oYYY2*dy + oYYZ2*dz) * dy
          sor2 = sor2 + (oXYZ2*dx + oYYZ2*dy + oYZZ2*dz) * dz
          sor3 =        (oXXZ2*dx + oXYZ2*dy + oXZZ2*dz) * dx
          sor3 = sor3 + (oXYZ2*dx + oYYZ2*dy + oYZZ2*dz) * dy
          sor3 = sor3 + (oXZZ2*dx + oYZZ2*dy + oZZZ2*dz) * dz
          EQO  = -(q1 * (sor1*dx + sor2*dy + sor3*dz)) / r7
          sor1 =        (oXXX1*dx + oXXY1*dy + oXXZ1*dz) * dx
          sor1 = sor1 + (oXXY1*dx + oXYY1*dy + oXYZ1*dz) * dy
          sor1 = sor1 + (oXXZ1*dx + oXYZ1*dy + oXZZ1*dz) * dz
          sor2 =        (oXXY1*dx + oXYY1*dy + oXYZ1*dz) * dx
          sor2 = sor2 + (oXYY1*dx + oYYY1*dy + oYYZ1*dz) * dy
          sor2 = sor2 + (oXYZ1*dx + oYYZ1*dy + oYZZ1*dz) * dz
          sor3 =        (oXXZ1*dx + oXYZ1*dy + oXZZ1*dz) * dx
          sor3 = sor3 + (oXYZ1*dx + oYYZ1*dy + oYZZ1*dz) * dy
          sor3 = sor3 + (oXZZ1*dx + oYZZ1*dy + oZZZ1*dz) * dz
          EOQ  =  (q2 * (sor1*dx + sor2*dy + sor3*dz)) / r7
C-----------------
C SUM OF THE COMPONENTS
          E1 = EQQ + EDQ + EQD
          E2 = E1 + EDD + EQAQ + EQQA
          E3 = E2 + EQAD + EDQA + EQO + EOQ
          Etot = Etot + E3
  100 CONTINUE
      ENERG3 = Etot
      RETURN
      END
