! Third-order antidiffusive velocity of one face, cff1, from hA, hX (the
! face's own direction) and hB, hY, hC, hZ (the two others, in the order of
! Rutgers mpdata_adiff for that face). Included into the face loops of
! adiff_velocities (tracer_adv_schemes_mod) so that it is inlined and the
! loops vectorize. With MPDATA_HOT_VFACE defined: Rutgers' v-face form,
! whose sig_b and sig_c terms multiply X*YY and XX*Y (own and second
! direction swapped relative to its u and w faces); kept as in Rutgers.
          AA = hA*hA; BB = hB*hB; CC = hC*hC; AB = hA*hB; AC = hA*hC
          XX = hX*hX; YY = hY*hY; ZZ = hZ*hZ; XY = hX*hY; XZ = hX*hZ
          sig_alfa = 1._8/(1._8-abs(hA)+eps)
          sig_beta = -hA/((1._8-abs(hA))*(1._8-AA)+eps)
          sig_gama = 2._8*abs(AA*hA)/((1._8-abs(hA))*(1._8-AA)*(1._8-abs(AA*hA))+eps)
          sig_a = -hB/((1._8-abs(hA))*(1._8-abs(AB))+eps)
          sig_b = AB/((1._8-abs(hA))*(1._8-AA*abs(hB))+eps)&
          &*(abs(hB)/(1._8-abs(AB)+eps)+2._8*hA/(1._8-AA+eps))
          sig_c = abs(hA)*BB/((1._8-abs(hA))*(1._8-BB*abs(hA))*(1._8-abs(AB))+eps)
          sig_d = -hC/((1._8-abs(hA))*(1._8-abs(AC))+eps)
          sig_e = AC/((1._8-abs(hA))*(1._8-AA*abs(hC))+eps)&
          &*(abs(hC)/(1._8-abs(AC)+eps)+2._8*hA/(1._8-AA+eps))
          sig_f = abs(hA)*CC/((1._8-abs(hA))*(1._8-CC*abs(hA))*(1._8-abs(AC))+eps)
#ifdef MPDATA_HOT_VFACE
          cff1 = sig_alfa*hX+sig_beta*XX+sig_gama*XX*hX+sig_a*XY+sig_b*hX*YY+sig_c*XX*hY&
          &+sig_d*XZ+sig_e*XX*hZ+sig_f*hX*ZZ
#else
          cff1 = sig_alfa*hX+sig_beta*XX+sig_gama*XX*hX+sig_a*XY+sig_b*XX*hY+sig_c*hX*YY&
          &+sig_d*XZ+sig_e*XX*hZ+sig_f*hX*ZZ
#endif
