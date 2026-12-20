// Gaseous optical depths of RRTMG's longwave bands (taugb1..16 of module_ra_rrtmg_lw.F).
// Member functions of Longwave, included inside the struct. For column c and every
// layer they set, for the g-points ig = 1..ng of the band only, the optical
// depth taug(c, lay, ig) and the Planck fraction fracs(c, lay, ig).

  KOKKOS_FUNCTION void taugb1(int c) const {
    const int laytrop = ntrop(c);
    const auto& fracrefa = kg01.fracrefa;
    const auto& fracrefb = kg01.fracrefb;
    const auto& absa = kg01.absa;
    const auto& absb = kg01.absb;
    const auto& ka_mn2 = kg01.ka_mn2;
    const auto& kb_mn2 = kg01.kb_mn2;
    const auto& selfref = kg01.selfref;
    const auto& forref = kg01.forref;
    int lay, ind0, ind1, inds, indf, indm, ig;
    Real pp, corradj, scalen2, tauself, taufor, taun2;
    for (lay = 1; lay <= laytrop; ++lay) {
      ind0 = ((jp(c, lay) - 1) * 5 + (jt(c, lay) - 1)) * nspa(1) + 1;
      ind1 = (jp(c, lay) * 5 + (jt1(c, lay) - 1)) * nspa(1) + 1;
      inds = indself(c, lay);
      indf = indfor(c, lay);
      indm = indminor(c, lay);
      pp = pavel(c, lay);
      corradj = 1.0_r;
      if (pp < 250.0_r) {
        corradj = 1.0_r - 0.15_r * (250.0_r - pp) / 154.4_r;
      }
      scalen2 = colbrd(c, lay) * scaleminorn2(c, lay);
      for (ig = 1; ig <= ng1; ++ig) {
        tauself = selffac(c, lay) * (selfref(inds, ig) + selffrac(c, lay)
            * (selfref(inds + 1, ig) - selfref(inds, ig)));
        taufor = forfac(c, lay) * (forref(indf, ig) + forfrac(c, lay) * (forref(indf + 1, ig) - forref(indf, ig)));
        taun2 = scalen2 * (ka_mn2(indm, ig) + minorfrac(c, lay) * (ka_mn2(indm + 1, ig) - ka_mn2(indm, ig)));
        taug(c, lay, ig) = corradj * (colh2o(c, lay) * (fac00(c, lay) * absa(ind0, ig) + fac10(c, lay)
            * absa(ind0 + 1, ig) + fac01(c, lay) * absa(ind1, ig) + fac11(c, lay) * absa(ind1 + 1, ig)) + tauself
            + taufor + taun2);
        fracs(c, lay, ig) = fracrefa(ig);
      }
    }
    for (lay = laytrop + 1; lay <= nlayers; ++lay) {
      ind0 = ((jp(c, lay) - 13) * 5 + (jt(c, lay) - 1)) * nspb(1) + 1;
      ind1 = ((jp(c, lay) - 12) * 5 + (jt1(c, lay) - 1)) * nspb(1) + 1;
      indf = indfor(c, lay);
      indm = indminor(c, lay);
      pp = pavel(c, lay);
      corradj = 1.0_r - 0.15_r * (pp / 95.6_r);
      scalen2 = colbrd(c, lay) * scaleminorn2(c, lay);
      for (ig = 1; ig <= ng1; ++ig) {
        taufor = forfac(c, lay) * (forref(indf, ig) + forfrac(c, lay) * (forref(indf + 1, ig) - forref(indf, ig)));
        taun2 = scalen2 * (kb_mn2(indm, ig) + minorfrac(c, lay) * (kb_mn2(indm + 1, ig) - kb_mn2(indm, ig)));
        taug(c, lay, ig) = corradj * (colh2o(c, lay) * (fac00(c, lay) * absb(ind0, ig) + fac10(c, lay)
            * absb(ind0 + 1, ig) + fac01(c, lay) * absb(ind1, ig) + fac11(c, lay) * absb(ind1 + 1, ig)) + taufor
            + taun2);
        fracs(c, lay, ig) = fracrefb(ig);
      }
    }
  }

  KOKKOS_FUNCTION void taugb2(int c) const {
    const int laytrop = ntrop(c);
    const auto& fracrefa = kg02.fracrefa;
    const auto& fracrefb = kg02.fracrefb;
    const auto& absa = kg02.absa;
    const auto& absb = kg02.absb;
    const auto& selfref = kg02.selfref;
    const auto& forref = kg02.forref;
    int lay, ind0, ind1, inds, indf, ig;
    Real pp, corradj, tauself, taufor;
    for (lay = 1; lay <= laytrop; ++lay) {
      ind0 = ((jp(c, lay) - 1) * 5 + (jt(c, lay) - 1)) * nspa(2) + 1;
      ind1 = (jp(c, lay) * 5 + (jt1(c, lay) - 1)) * nspa(2) + 1;
      inds = indself(c, lay);
      indf = indfor(c, lay);
      pp = pavel(c, lay);
      corradj = 1.0_r - 0.05_r * (pp - 100.0_r) / 900.0_r;
      for (ig = 1; ig <= ng2; ++ig) {
        tauself = selffac(c, lay) * (selfref(inds, ig) + selffrac(c, lay)
            * (selfref(inds + 1, ig) - selfref(inds, ig)));
        taufor = forfac(c, lay) * (forref(indf, ig) + forfrac(c, lay) * (forref(indf + 1, ig) - forref(indf, ig)));
        taug(c, lay, ig) = corradj * (colh2o(c, lay) * (fac00(c, lay) * absa(ind0, ig) + fac10(c, lay)
            * absa(ind0 + 1, ig) + fac01(c, lay) * absa(ind1, ig) + fac11(c, lay) * absa(ind1 + 1, ig)) + tauself
            + taufor);
        fracs(c, lay, ig) = fracrefa(ig);
      }
    }
    for (lay = laytrop + 1; lay <= nlayers; ++lay) {
      ind0 = ((jp(c, lay) - 13) * 5 + (jt(c, lay) - 1)) * nspb(2) + 1;
      ind1 = ((jp(c, lay) - 12) * 5 + (jt1(c, lay) - 1)) * nspb(2) + 1;
      indf = indfor(c, lay);
      for (ig = 1; ig <= ng2; ++ig) {
        taufor = forfac(c, lay) * (forref(indf, ig) + forfrac(c, lay) * (forref(indf + 1, ig) - forref(indf, ig)));
        taug(c, lay, ig) = colh2o(c, lay) * (fac00(c, lay) * absb(ind0, ig) + fac10(c, lay) * absb(ind0 + 1, ig)
            + fac01(c, lay) * absb(ind1, ig) + fac11(c, lay) * absb(ind1 + 1, ig)) + taufor;
        fracs(c, lay, ig) = fracrefb(ig);
      }
    }
  }

  KOKKOS_FUNCTION void taugb3(int c) const {
    const int laytrop = ntrop(c);
    const auto& fracrefa = kg03.fracrefa;
    const auto& fracrefb = kg03.fracrefb;
    const auto& absa = kg03.absa;
    const auto& absb = kg03.absb;
    const auto& ka_mn2o = kg03.ka_mn2o;
    const auto& kb_mn2o = kg03.kb_mn2o;
    const auto& selfref = kg03.selfref;
    const auto& forref = kg03.forref;
    int lay, ind0, ind1, inds, indf, indm, ig, js, js1, jmn2o, jpl;
    Real speccomb, specparm, specmult, fs, speccomb1, specparm1, specmult1, fs1, speccomb_mn2o, specparm_mn2o,
        specmult_mn2o, fmn2o, fmn2omf, chi_n2o, ratn2o, adjfac, adjcoln2o, speccomb_planck, specparm_planck,
        specmult_planck, fpl, p, p4, fk0, fk1, fk2, fac000, fac100, fac200, fac010, fac110, fac210, fac001, fac101,
        fac201, fac011, fac111, fac211, tauself, taufor, n2om1, n2om2, absn2o, refrat_planck_a, refrat_planck_b,
        refrat_m_a, refrat_m_b, tau_major, tau_major1;
    refrat_planck_a = chi_mls(1, 9) / chi_mls(2, 9);
    refrat_planck_b = chi_mls(1, 13) / chi_mls(2, 13);
    refrat_m_a = chi_mls(1, 3) / chi_mls(2, 3);
    refrat_m_b = chi_mls(1, 13) / chi_mls(2, 13);
    for (lay = 1; lay <= laytrop; ++lay) {
      speccomb = colh2o(c, lay) + rat_h2oco2(c, lay) * colco2(c, lay);
      specparm = colh2o(c, lay) / speccomb;
      if (specparm >= oneminus) specparm = oneminus;
      specmult = 8.0_r * (specparm);
      js = 1 + int(specmult);
      fs = frac(specmult);
      speccomb1 = colh2o(c, lay) + rat_h2oco2_1(c, lay) * colco2(c, lay);
      specparm1 = colh2o(c, lay) / speccomb1;
      if (specparm1 >= oneminus) specparm1 = oneminus;
      specmult1 = 8.0_r * (specparm1);
      js1 = 1 + int(specmult1);
      fs1 = frac(specmult1);
      speccomb_mn2o = colh2o(c, lay) + refrat_m_a * colco2(c, lay);
      specparm_mn2o = colh2o(c, lay) / speccomb_mn2o;
      if (specparm_mn2o >= oneminus) specparm_mn2o = oneminus;
      specmult_mn2o = 8.0_r * specparm_mn2o;
      jmn2o = 1 + int(specmult_mn2o);
      fmn2o = frac(specmult_mn2o);
      fmn2omf = minorfrac(c, lay) * fmn2o;
      chi_n2o = coln2o(c, lay) / coldry(c, lay);
      ratn2o = 1.0e20_r * chi_n2o / chi_mls(4, jp(c, lay) + 1);
      if (ratn2o > 1.5_r) {
        adjfac = 0.5_r + libm::pow((ratn2o - 0.5_r), 0.65_r);
        adjcoln2o = adjfac * chi_mls(4, jp(c, lay) + 1) * coldry(c, lay) * 1.0e-20_r;
      } else {
        adjcoln2o = coln2o(c, lay);
      }
      speccomb_planck = colh2o(c, lay) + refrat_planck_a * colco2(c, lay);
      specparm_planck = colh2o(c, lay) / speccomb_planck;
      if (specparm_planck >= oneminus) specparm_planck = oneminus;
      specmult_planck = 8.0_r * specparm_planck;
      jpl = 1 + int(specmult_planck);
      fpl = frac(specmult_planck);
      ind0 = ((jp(c, lay) - 1) * 5 + (jt(c, lay) - 1)) * nspa(3) + js;
      ind1 = (jp(c, lay) * 5 + (jt1(c, lay) - 1)) * nspa(3) + js1;
      inds = indself(c, lay);
      indf = indfor(c, lay);
      indm = indminor(c, lay);
      if (specparm < 0.125_r) {
        p = fs - 1;
        p4 = POWI<4>(p);
        fk0 = p4;
        fk1 = 1 - p - 2.0_r * p4;
        fk2 = p + p4;
        fac000 = fk0 * fac00(c, lay);
        fac100 = fk1 * fac00(c, lay);
        fac200 = fk2 * fac00(c, lay);
        fac010 = fk0 * fac10(c, lay);
        fac110 = fk1 * fac10(c, lay);
        fac210 = fk2 * fac10(c, lay);
      } else if (specparm > 0.875_r) {
        p = -fs;
        p4 = POWI<4>(p);
        fk0 = p4;
        fk1 = 1 - p - 2.0_r * p4;
        fk2 = p + p4;
        fac000 = fk0 * fac00(c, lay);
        fac100 = fk1 * fac00(c, lay);
        fac200 = fk2 * fac00(c, lay);
        fac010 = fk0 * fac10(c, lay);
        fac110 = fk1 * fac10(c, lay);
        fac210 = fk2 * fac10(c, lay);
      } else {
        fac000 = (1.0_r - fs) * fac00(c, lay);
        fac010 = (1.0_r - fs) * fac10(c, lay);
        fac100 = fs * fac00(c, lay);
        fac110 = fs * fac10(c, lay);
      }
      if (specparm1 < 0.125_r) {
        p = fs1 - 1;
        p4 = POWI<4>(p);
        fk0 = p4;
        fk1 = 1 - p - 2.0_r * p4;
        fk2 = p + p4;
        fac001 = fk0 * fac01(c, lay);
        fac101 = fk1 * fac01(c, lay);
        fac201 = fk2 * fac01(c, lay);
        fac011 = fk0 * fac11(c, lay);
        fac111 = fk1 * fac11(c, lay);
        fac211 = fk2 * fac11(c, lay);
      } else if (specparm1 > 0.875_r) {
        p = -fs1;
        p4 = POWI<4>(p);
        fk0 = p4;
        fk1 = 1 - p - 2.0_r * p4;
        fk2 = p + p4;
        fac001 = fk0 * fac01(c, lay);
        fac101 = fk1 * fac01(c, lay);
        fac201 = fk2 * fac01(c, lay);
        fac011 = fk0 * fac11(c, lay);
        fac111 = fk1 * fac11(c, lay);
        fac211 = fk2 * fac11(c, lay);
      } else {
        fac001 = (1.0_r - fs1) * fac01(c, lay);
        fac011 = (1.0_r - fs1) * fac11(c, lay);
        fac101 = fs1 * fac01(c, lay);
        fac111 = fs1 * fac11(c, lay);
      }
      for (ig = 1; ig <= ng3; ++ig) {
        tauself = selffac(c, lay) * (selfref(inds, ig) + selffrac(c, lay)
            * (selfref(inds + 1, ig) - selfref(inds, ig)));
        taufor = forfac(c, lay) * (forref(indf, ig) + forfrac(c, lay) * (forref(indf + 1, ig) - forref(indf, ig)));
        n2om1 = ka_mn2o(jmn2o, indm, ig) + fmn2o * (ka_mn2o(jmn2o + 1, indm, ig) - ka_mn2o(jmn2o, indm, ig));
        n2om2 = ka_mn2o(jmn2o, indm + 1, ig) + fmn2o * (ka_mn2o(jmn2o + 1, indm + 1, ig)
            - ka_mn2o(jmn2o, indm + 1, ig));
        absn2o = n2om1 + minorfrac(c, lay) * (n2om2 - n2om1);
        if (specparm < 0.125_r) {
          tau_major = speccomb * (fac000 * absa(ind0, ig) + fac100 * absa(ind0 + 1, ig) + fac200 * absa(ind0 + 2, ig)
              + fac010 * absa(ind0 + 9, ig) + fac110 * absa(ind0 + 10, ig) + fac210 * absa(ind0 + 11, ig));
        } else if (specparm > 0.875_r) {
          tau_major = speccomb * (fac200 * absa(ind0 - 1, ig) + fac100 * absa(ind0, ig) + fac000 * absa(ind0 + 1, ig)
              + fac210 * absa(ind0 + 8, ig) + fac110 * absa(ind0 + 9, ig) + fac010 * absa(ind0 + 10, ig));
        } else {
          tau_major = speccomb * (fac000 * absa(ind0, ig) + fac100 * absa(ind0 + 1, ig) + fac010 * absa(ind0 + 9, ig)
              + fac110 * absa(ind0 + 10, ig));
        }
        if (specparm1 < 0.125_r) {
          tau_major1 = speccomb1 * (fac001 * absa(ind1, ig) + fac101 * absa(ind1 + 1, ig) + fac201
              * absa(ind1 + 2, ig) + fac011 * absa(ind1 + 9, ig) + fac111 * absa(ind1 + 10, ig) + fac211
              * absa(ind1 + 11, ig));
        } else if (specparm1 > 0.875_r) {
          tau_major1 = speccomb1 * (fac201 * absa(ind1 - 1, ig) + fac101 * absa(ind1, ig) + fac001
              * absa(ind1 + 1, ig) + fac211 * absa(ind1 + 8, ig) + fac111 * absa(ind1 + 9, ig) + fac011
              * absa(ind1 + 10, ig));
        } else {
          tau_major1 = speccomb1 * (fac001 * absa(ind1, ig) + fac101 * absa(ind1 + 1, ig) + fac011
              * absa(ind1 + 9, ig) + fac111 * absa(ind1 + 10, ig));
        }
        taug(c, lay, ig) = tau_major + tau_major1 + tauself + taufor + adjcoln2o * absn2o;
        fracs(c, lay, ig) = fracrefa(ig, jpl) + fpl * (fracrefa(ig, jpl + 1) - fracrefa(ig, jpl));
      }
    }
    for (lay = laytrop + 1; lay <= nlayers; ++lay) {
      speccomb = colh2o(c, lay) + rat_h2oco2(c, lay) * colco2(c, lay);
      specparm = colh2o(c, lay) / speccomb;
      if (specparm >= oneminus) specparm = oneminus;
      specmult = 4.0_r * (specparm);
      js = 1 + int(specmult);
      fs = frac(specmult);
      speccomb1 = colh2o(c, lay) + rat_h2oco2_1(c, lay) * colco2(c, lay);
      specparm1 = colh2o(c, lay) / speccomb1;
      if (specparm1 >= oneminus) specparm1 = oneminus;
      specmult1 = 4.0_r * (specparm1);
      js1 = 1 + int(specmult1);
      fs1 = frac(specmult1);
      fac000 = (1.0_r - fs) * fac00(c, lay);
      fac010 = (1.0_r - fs) * fac10(c, lay);
      fac100 = fs * fac00(c, lay);
      fac110 = fs * fac10(c, lay);
      fac001 = (1.0_r - fs1) * fac01(c, lay);
      fac011 = (1.0_r - fs1) * fac11(c, lay);
      fac101 = fs1 * fac01(c, lay);
      fac111 = fs1 * fac11(c, lay);
      speccomb_mn2o = colh2o(c, lay) + refrat_m_b * colco2(c, lay);
      specparm_mn2o = colh2o(c, lay) / speccomb_mn2o;
      if (specparm_mn2o >= oneminus) specparm_mn2o = oneminus;
      specmult_mn2o = 4.0_r * specparm_mn2o;
      jmn2o = 1 + int(specmult_mn2o);
      fmn2o = frac(specmult_mn2o);
      fmn2omf = minorfrac(c, lay) * fmn2o;
      chi_n2o = coln2o(c, lay) / coldry(c, lay);
      ratn2o = 1.0e20_r * chi_n2o / chi_mls(4, jp(c, lay) + 1);
      if (ratn2o > 1.5_r) {
        adjfac = 0.5_r + libm::pow((ratn2o - 0.5_r), 0.65_r);
        adjcoln2o = adjfac * chi_mls(4, jp(c, lay) + 1) * coldry(c, lay) * 1.0e-20_r;
      } else {
        adjcoln2o = coln2o(c, lay);
      }
      speccomb_planck = colh2o(c, lay) + refrat_planck_b * colco2(c, lay);
      specparm_planck = colh2o(c, lay) / speccomb_planck;
      if (specparm_planck >= oneminus) specparm_planck = oneminus;
      specmult_planck = 4.0_r * specparm_planck;
      jpl = 1 + int(specmult_planck);
      fpl = frac(specmult_planck);
      ind0 = ((jp(c, lay) - 13) * 5 + (jt(c, lay) - 1)) * nspb(3) + js;
      ind1 = ((jp(c, lay) - 12) * 5 + (jt1(c, lay) - 1)) * nspb(3) + js1;
      indf = indfor(c, lay);
      indm = indminor(c, lay);
      for (ig = 1; ig <= ng3; ++ig) {
        taufor = forfac(c, lay) * (forref(indf, ig) + forfrac(c, lay) * (forref(indf + 1, ig) - forref(indf, ig)));
        n2om1 = kb_mn2o(jmn2o, indm, ig) + fmn2o * (kb_mn2o(jmn2o + 1, indm, ig) - kb_mn2o(jmn2o, indm, ig));
        n2om2 = kb_mn2o(jmn2o, indm + 1, ig) + fmn2o * (kb_mn2o(jmn2o + 1, indm + 1, ig)
            - kb_mn2o(jmn2o, indm + 1, ig));
        absn2o = n2om1 + minorfrac(c, lay) * (n2om2 - n2om1);
        taug(c, lay, ig) = speccomb * (fac000 * absb(ind0, ig) + fac100 * absb(ind0 + 1, ig) + fac010
            * absb(ind0 + 5, ig) + fac110 * absb(ind0 + 6, ig)) + speccomb1
            * (fac001 * absb(ind1, ig) + fac101 * absb(ind1 + 1, ig) + fac011 * absb(ind1 + 5, ig) + fac111
            * absb(ind1 + 6, ig)) + taufor + adjcoln2o * absn2o;
        fracs(c, lay, ig) = fracrefb(ig, jpl) + fpl * (fracrefb(ig, jpl + 1) - fracrefb(ig, jpl));
      }
    }
  }

  KOKKOS_FUNCTION void taugb4(int c) const {
    const int laytrop = ntrop(c);
    const auto& fracrefa = kg04.fracrefa;
    const auto& fracrefb = kg04.fracrefb;
    const auto& absa = kg04.absa;
    const auto& absb = kg04.absb;
    const auto& selfref = kg04.selfref;
    const auto& forref = kg04.forref;
    int lay, ind0, ind1, inds, indf, ig, js, js1, jpl;
    Real speccomb, specparm, specmult, fs, speccomb1, specparm1, specmult1, fs1, speccomb_planck, specparm_planck,
        specmult_planck, fpl, p, p4, fk0, fk1, fk2, fac000, fac100, fac200, fac010, fac110, fac210, fac001, fac101,
        fac201, fac011, fac111, fac211, tauself, taufor, refrat_planck_a, refrat_planck_b, tau_major, tau_major1;
    refrat_planck_a = chi_mls(1, 11) / chi_mls(2, 11);
    refrat_planck_b = chi_mls(3, 13) / chi_mls(2, 13);
    for (lay = 1; lay <= laytrop; ++lay) {
      speccomb = colh2o(c, lay) + rat_h2oco2(c, lay) * colco2(c, lay);
      specparm = colh2o(c, lay) / speccomb;
      if (specparm >= oneminus) specparm = oneminus;
      specmult = 8.0_r * (specparm);
      js = 1 + int(specmult);
      fs = frac(specmult);
      speccomb1 = colh2o(c, lay) + rat_h2oco2_1(c, lay) * colco2(c, lay);
      specparm1 = colh2o(c, lay) / speccomb1;
      if (specparm1 >= oneminus) specparm1 = oneminus;
      specmult1 = 8.0_r * (specparm1);
      js1 = 1 + int(specmult1);
      fs1 = frac(specmult1);
      speccomb_planck = colh2o(c, lay) + refrat_planck_a * colco2(c, lay);
      specparm_planck = colh2o(c, lay) / speccomb_planck;
      if (specparm_planck >= oneminus) specparm_planck = oneminus;
      specmult_planck = 8.0_r * specparm_planck;
      jpl = 1 + int(specmult_planck);
      fpl = frac(specmult_planck);
      ind0 = ((jp(c, lay) - 1) * 5 + (jt(c, lay) - 1)) * nspa(4) + js;
      ind1 = (jp(c, lay) * 5 + (jt1(c, lay) - 1)) * nspa(4) + js1;
      inds = indself(c, lay);
      indf = indfor(c, lay);
      if (specparm < 0.125_r) {
        p = fs - 1;
        p4 = POWI<4>(p);
        fk0 = p4;
        fk1 = 1 - p - 2.0_r * p4;
        fk2 = p + p4;
        fac000 = fk0 * fac00(c, lay);
        fac100 = fk1 * fac00(c, lay);
        fac200 = fk2 * fac00(c, lay);
        fac010 = fk0 * fac10(c, lay);
        fac110 = fk1 * fac10(c, lay);
        fac210 = fk2 * fac10(c, lay);
      } else if (specparm > 0.875_r) {
        p = -fs;
        p4 = POWI<4>(p);
        fk0 = p4;
        fk1 = 1 - p - 2.0_r * p4;
        fk2 = p + p4;
        fac000 = fk0 * fac00(c, lay);
        fac100 = fk1 * fac00(c, lay);
        fac200 = fk2 * fac00(c, lay);
        fac010 = fk0 * fac10(c, lay);
        fac110 = fk1 * fac10(c, lay);
        fac210 = fk2 * fac10(c, lay);
      } else {
        fac000 = (1.0_r - fs) * fac00(c, lay);
        fac010 = (1.0_r - fs) * fac10(c, lay);
        fac100 = fs * fac00(c, lay);
        fac110 = fs * fac10(c, lay);
      }
      if (specparm1 < 0.125_r) {
        p = fs1 - 1;
        p4 = POWI<4>(p);
        fk0 = p4;
        fk1 = 1 - p - 2.0_r * p4;
        fk2 = p + p4;
        fac001 = fk0 * fac01(c, lay);
        fac101 = fk1 * fac01(c, lay);
        fac201 = fk2 * fac01(c, lay);
        fac011 = fk0 * fac11(c, lay);
        fac111 = fk1 * fac11(c, lay);
        fac211 = fk2 * fac11(c, lay);
      } else if (specparm1 > 0.875_r) {
        p = -fs1;
        p4 = POWI<4>(p);
        fk0 = p4;
        fk1 = 1 - p - 2.0_r * p4;
        fk2 = p + p4;
        fac001 = fk0 * fac01(c, lay);
        fac101 = fk1 * fac01(c, lay);
        fac201 = fk2 * fac01(c, lay);
        fac011 = fk0 * fac11(c, lay);
        fac111 = fk1 * fac11(c, lay);
        fac211 = fk2 * fac11(c, lay);
      } else {
        fac001 = (1.0_r - fs1) * fac01(c, lay);
        fac011 = (1.0_r - fs1) * fac11(c, lay);
        fac101 = fs1 * fac01(c, lay);
        fac111 = fs1 * fac11(c, lay);
      }
      for (ig = 1; ig <= ng4; ++ig) {
        tauself = selffac(c, lay) * (selfref(inds, ig) + selffrac(c, lay)
            * (selfref(inds + 1, ig) - selfref(inds, ig)));
        taufor = forfac(c, lay) * (forref(indf, ig) + forfrac(c, lay) * (forref(indf + 1, ig) - forref(indf, ig)));
        if (specparm < 0.125_r) {
          tau_major = speccomb * (fac000 * absa(ind0, ig) + fac100 * absa(ind0 + 1, ig) + fac200 * absa(ind0 + 2, ig)
              + fac010 * absa(ind0 + 9, ig) + fac110 * absa(ind0 + 10, ig) + fac210 * absa(ind0 + 11, ig));
        } else if (specparm > 0.875_r) {
          tau_major = speccomb * (fac200 * absa(ind0 - 1, ig) + fac100 * absa(ind0, ig) + fac000 * absa(ind0 + 1, ig)
              + fac210 * absa(ind0 + 8, ig) + fac110 * absa(ind0 + 9, ig) + fac010 * absa(ind0 + 10, ig));
        } else {
          tau_major = speccomb * (fac000 * absa(ind0, ig) + fac100 * absa(ind0 + 1, ig) + fac010 * absa(ind0 + 9, ig)
              + fac110 * absa(ind0 + 10, ig));
        }
        if (specparm1 < 0.125_r) {
          tau_major1 = speccomb1 * (fac001 * absa(ind1, ig) + fac101 * absa(ind1 + 1, ig) + fac201
              * absa(ind1 + 2, ig) + fac011 * absa(ind1 + 9, ig) + fac111 * absa(ind1 + 10, ig) + fac211
              * absa(ind1 + 11, ig));
        } else if (specparm1 > 0.875_r) {
          tau_major1 = speccomb1 * (fac201 * absa(ind1 - 1, ig) + fac101 * absa(ind1, ig) + fac001
              * absa(ind1 + 1, ig) + fac211 * absa(ind1 + 8, ig) + fac111 * absa(ind1 + 9, ig) + fac011
              * absa(ind1 + 10, ig));
        } else {
          tau_major1 = speccomb1 * (fac001 * absa(ind1, ig) + fac101 * absa(ind1 + 1, ig) + fac011
              * absa(ind1 + 9, ig) + fac111 * absa(ind1 + 10, ig));
        }
        taug(c, lay, ig) = tau_major + tau_major1 + tauself + taufor;
        fracs(c, lay, ig) = fracrefa(ig, jpl) + fpl * (fracrefa(ig, jpl + 1) - fracrefa(ig, jpl));
      }
    }
    for (lay = laytrop + 1; lay <= nlayers; ++lay) {
      speccomb = colo3(c, lay) + rat_o3co2(c, lay) * colco2(c, lay);
      specparm = colo3(c, lay) / speccomb;
      if (specparm >= oneminus) specparm = oneminus;
      specmult = 4.0_r * (specparm);
      js = 1 + int(specmult);
      fs = frac(specmult);
      speccomb1 = colo3(c, lay) + rat_o3co2_1(c, lay) * colco2(c, lay);
      specparm1 = colo3(c, lay) / speccomb1;
      if (specparm1 >= oneminus) specparm1 = oneminus;
      specmult1 = 4.0_r * (specparm1);
      js1 = 1 + int(specmult1);
      fs1 = frac(specmult1);
      fac000 = (1.0_r - fs) * fac00(c, lay);
      fac010 = (1.0_r - fs) * fac10(c, lay);
      fac100 = fs * fac00(c, lay);
      fac110 = fs * fac10(c, lay);
      fac001 = (1.0_r - fs1) * fac01(c, lay);
      fac011 = (1.0_r - fs1) * fac11(c, lay);
      fac101 = fs1 * fac01(c, lay);
      fac111 = fs1 * fac11(c, lay);
      speccomb_planck = colo3(c, lay) + refrat_planck_b * colco2(c, lay);
      specparm_planck = colo3(c, lay) / speccomb_planck;
      if (specparm_planck >= oneminus) specparm_planck = oneminus;
      specmult_planck = 4.0_r * specparm_planck;
      jpl = 1 + int(specmult_planck);
      fpl = frac(specmult_planck);
      ind0 = ((jp(c, lay) - 13) * 5 + (jt(c, lay) - 1)) * nspb(4) + js;
      ind1 = ((jp(c, lay) - 12) * 5 + (jt1(c, lay) - 1)) * nspb(4) + js1;
      for (ig = 1; ig <= ng4; ++ig) {
        taug(c, lay, ig) = speccomb * (fac000 * absb(ind0, ig) + fac100 * absb(ind0 + 1, ig) + fac010
            * absb(ind0 + 5, ig) + fac110 * absb(ind0 + 6, ig)) + speccomb1
            * (fac001 * absb(ind1, ig) + fac101 * absb(ind1 + 1, ig) + fac011 * absb(ind1 + 5, ig) + fac111
            * absb(ind1 + 6, ig));
        fracs(c, lay, ig) = fracrefb(ig, jpl) + fpl * (fracrefb(ig, jpl + 1) - fracrefb(ig, jpl));
      }
      taug(c, lay, 8) = taug(c, lay, 8) * 0.92_r;
      taug(c, lay, 9) = taug(c, lay, 9) * 0.88_r;
      taug(c, lay, 10) = taug(c, lay, 10) * 1.07_r;
      taug(c, lay, 11) = taug(c, lay, 11) * 1.1_r;
      taug(c, lay, 12) = taug(c, lay, 12) * 0.99_r;
      taug(c, lay, 13) = taug(c, lay, 13) * 0.88_r;
      taug(c, lay, 14) = taug(c, lay, 14) * 0.943_r;
    }
  }

  KOKKOS_FUNCTION void taugb5(int c) const {
    const int laytrop = ntrop(c);
    const auto& fracrefa = kg05.fracrefa;
    const auto& fracrefb = kg05.fracrefb;
    const auto& absa = kg05.absa;
    const auto& absb = kg05.absb;
    const auto& ka_mo3 = kg05.ka_mo3;
    const auto& selfref = kg05.selfref;
    const auto& forref = kg05.forref;
    const auto& ccl4 = kg05.ccl4;
    int lay, ind0, ind1, inds, indf, indm, ig, js, js1, jmo3, jpl;
    Real speccomb, specparm, specmult, fs, speccomb1, specparm1, specmult1, fs1, speccomb_mo3, specparm_mo3,
        specmult_mo3, fmo3, speccomb_planck, specparm_planck, specmult_planck, fpl, p, p4, fk0, fk1, fk2, fac000,
        fac100, fac200, fac010, fac110, fac210, fac001, fac101, fac201, fac011, fac111, fac211, tauself, taufor,
        o3m1, o3m2, abso3, refrat_planck_a, refrat_planck_b, refrat_m_a, tau_major, tau_major1;
    refrat_planck_a = chi_mls(1, 5) / chi_mls(2, 5);
    refrat_planck_b = chi_mls(3, 43) / chi_mls(2, 43);
    refrat_m_a = chi_mls(1, 7) / chi_mls(2, 7);
    for (lay = 1; lay <= laytrop; ++lay) {
      speccomb = colh2o(c, lay) + rat_h2oco2(c, lay) * colco2(c, lay);
      specparm = colh2o(c, lay) / speccomb;
      if (specparm >= oneminus) specparm = oneminus;
      specmult = 8.0_r * (specparm);
      js = 1 + int(specmult);
      fs = frac(specmult);
      speccomb1 = colh2o(c, lay) + rat_h2oco2_1(c, lay) * colco2(c, lay);
      specparm1 = colh2o(c, lay) / speccomb1;
      if (specparm1 >= oneminus) specparm1 = oneminus;
      specmult1 = 8.0_r * (specparm1);
      js1 = 1 + int(specmult1);
      fs1 = frac(specmult1);
      speccomb_mo3 = colh2o(c, lay) + refrat_m_a * colco2(c, lay);
      specparm_mo3 = colh2o(c, lay) / speccomb_mo3;
      if (specparm_mo3 >= oneminus) specparm_mo3 = oneminus;
      specmult_mo3 = 8.0_r * specparm_mo3;
      jmo3 = 1 + int(specmult_mo3);
      fmo3 = frac(specmult_mo3);
      speccomb_planck = colh2o(c, lay) + refrat_planck_a * colco2(c, lay);
      specparm_planck = colh2o(c, lay) / speccomb_planck;
      if (specparm_planck >= oneminus) specparm_planck = oneminus;
      specmult_planck = 8.0_r * specparm_planck;
      jpl = 1 + int(specmult_planck);
      fpl = frac(specmult_planck);
      ind0 = ((jp(c, lay) - 1) * 5 + (jt(c, lay) - 1)) * nspa(5) + js;
      ind1 = (jp(c, lay) * 5 + (jt1(c, lay) - 1)) * nspa(5) + js1;
      inds = indself(c, lay);
      indf = indfor(c, lay);
      indm = indminor(c, lay);
      if (specparm < 0.125_r) {
        p = fs - 1;
        p4 = POWI<4>(p);
        fk0 = p4;
        fk1 = 1 - p - 2.0_r * p4;
        fk2 = p + p4;
        fac000 = fk0 * fac00(c, lay);
        fac100 = fk1 * fac00(c, lay);
        fac200 = fk2 * fac00(c, lay);
        fac010 = fk0 * fac10(c, lay);
        fac110 = fk1 * fac10(c, lay);
        fac210 = fk2 * fac10(c, lay);
      } else if (specparm > 0.875_r) {
        p = -fs;
        p4 = POWI<4>(p);
        fk0 = p4;
        fk1 = 1 - p - 2.0_r * p4;
        fk2 = p + p4;
        fac000 = fk0 * fac00(c, lay);
        fac100 = fk1 * fac00(c, lay);
        fac200 = fk2 * fac00(c, lay);
        fac010 = fk0 * fac10(c, lay);
        fac110 = fk1 * fac10(c, lay);
        fac210 = fk2 * fac10(c, lay);
      } else {
        fac000 = (1.0_r - fs) * fac00(c, lay);
        fac010 = (1.0_r - fs) * fac10(c, lay);
        fac100 = fs * fac00(c, lay);
        fac110 = fs * fac10(c, lay);
      }
      if (specparm1 < 0.125_r) {
        p = fs1 - 1;
        p4 = POWI<4>(p);
        fk0 = p4;
        fk1 = 1 - p - 2.0_r * p4;
        fk2 = p + p4;
        fac001 = fk0 * fac01(c, lay);
        fac101 = fk1 * fac01(c, lay);
        fac201 = fk2 * fac01(c, lay);
        fac011 = fk0 * fac11(c, lay);
        fac111 = fk1 * fac11(c, lay);
        fac211 = fk2 * fac11(c, lay);
      } else if (specparm1 > 0.875_r) {
        p = -fs1;
        p4 = POWI<4>(p);
        fk0 = p4;
        fk1 = 1 - p - 2.0_r * p4;
        fk2 = p + p4;
        fac001 = fk0 * fac01(c, lay);
        fac101 = fk1 * fac01(c, lay);
        fac201 = fk2 * fac01(c, lay);
        fac011 = fk0 * fac11(c, lay);
        fac111 = fk1 * fac11(c, lay);
        fac211 = fk2 * fac11(c, lay);
      } else {
        fac001 = (1.0_r - fs1) * fac01(c, lay);
        fac011 = (1.0_r - fs1) * fac11(c, lay);
        fac101 = fs1 * fac01(c, lay);
        fac111 = fs1 * fac11(c, lay);
      }
      for (ig = 1; ig <= ng5; ++ig) {
        tauself = selffac(c, lay) * (selfref(inds, ig) + selffrac(c, lay)
            * (selfref(inds + 1, ig) - selfref(inds, ig)));
        taufor = forfac(c, lay) * (forref(indf, ig) + forfrac(c, lay) * (forref(indf + 1, ig) - forref(indf, ig)));
        o3m1 = ka_mo3(jmo3, indm, ig) + fmo3 * (ka_mo3(jmo3 + 1, indm, ig) - ka_mo3(jmo3, indm, ig));
        o3m2 = ka_mo3(jmo3, indm + 1, ig) + fmo3 * (ka_mo3(jmo3 + 1, indm + 1, ig) - ka_mo3(jmo3, indm + 1, ig));
        abso3 = o3m1 + minorfrac(c, lay) * (o3m2 - o3m1);
        if (specparm < 0.125_r) {
          tau_major = speccomb * (fac000 * absa(ind0, ig) + fac100 * absa(ind0 + 1, ig) + fac200 * absa(ind0 + 2, ig)
              + fac010 * absa(ind0 + 9, ig) + fac110 * absa(ind0 + 10, ig) + fac210 * absa(ind0 + 11, ig));
        } else if (specparm > 0.875_r) {
          tau_major = speccomb * (fac200 * absa(ind0 - 1, ig) + fac100 * absa(ind0, ig) + fac000 * absa(ind0 + 1, ig)
              + fac210 * absa(ind0 + 8, ig) + fac110 * absa(ind0 + 9, ig) + fac010 * absa(ind0 + 10, ig));
        } else {
          tau_major = speccomb * (fac000 * absa(ind0, ig) + fac100 * absa(ind0 + 1, ig) + fac010 * absa(ind0 + 9, ig)
              + fac110 * absa(ind0 + 10, ig));
        }
        if (specparm1 < 0.125_r) {
          tau_major1 = speccomb1 * (fac001 * absa(ind1, ig) + fac101 * absa(ind1 + 1, ig) + fac201
              * absa(ind1 + 2, ig) + fac011 * absa(ind1 + 9, ig) + fac111 * absa(ind1 + 10, ig) + fac211
              * absa(ind1 + 11, ig));
        } else if (specparm1 > 0.875_r) {
          tau_major1 = speccomb1 * (fac201 * absa(ind1 - 1, ig) + fac101 * absa(ind1, ig) + fac001
              * absa(ind1 + 1, ig) + fac211 * absa(ind1 + 8, ig) + fac111 * absa(ind1 + 9, ig) + fac011
              * absa(ind1 + 10, ig));
        } else {
          tau_major1 = speccomb1 * (fac001 * absa(ind1, ig) + fac101 * absa(ind1 + 1, ig) + fac011
              * absa(ind1 + 9, ig) + fac111 * absa(ind1 + 10, ig));
        }
        taug(c, lay, ig) = tau_major + tau_major1 + tauself + taufor + abso3 * colo3(c, lay) + wx(c, 1, lay) * ccl4(ig);
        fracs(c, lay, ig) = fracrefa(ig, jpl) + fpl * (fracrefa(ig, jpl + 1) - fracrefa(ig, jpl));
      }
    }
    for (lay = laytrop + 1; lay <= nlayers; ++lay) {
      speccomb = colo3(c, lay) + rat_o3co2(c, lay) * colco2(c, lay);
      specparm = colo3(c, lay) / speccomb;
      if (specparm >= oneminus) specparm = oneminus;
      specmult = 4.0_r * (specparm);
      js = 1 + int(specmult);
      fs = frac(specmult);
      speccomb1 = colo3(c, lay) + rat_o3co2_1(c, lay) * colco2(c, lay);
      specparm1 = colo3(c, lay) / speccomb1;
      if (specparm1 >= oneminus) specparm1 = oneminus;
      specmult1 = 4.0_r * (specparm1);
      js1 = 1 + int(specmult1);
      fs1 = frac(specmult1);
      fac000 = (1.0_r - fs) * fac00(c, lay);
      fac010 = (1.0_r - fs) * fac10(c, lay);
      fac100 = fs * fac00(c, lay);
      fac110 = fs * fac10(c, lay);
      fac001 = (1.0_r - fs1) * fac01(c, lay);
      fac011 = (1.0_r - fs1) * fac11(c, lay);
      fac101 = fs1 * fac01(c, lay);
      fac111 = fs1 * fac11(c, lay);
      speccomb_planck = colo3(c, lay) + refrat_planck_b * colco2(c, lay);
      specparm_planck = colo3(c, lay) / speccomb_planck;
      if (specparm_planck >= oneminus) specparm_planck = oneminus;
      specmult_planck = 4.0_r * specparm_planck;
      jpl = 1 + int(specmult_planck);
      fpl = frac(specmult_planck);
      ind0 = ((jp(c, lay) - 13) * 5 + (jt(c, lay) - 1)) * nspb(5) + js;
      ind1 = ((jp(c, lay) - 12) * 5 + (jt1(c, lay) - 1)) * nspb(5) + js1;
      for (ig = 1; ig <= ng5; ++ig) {
        taug(c, lay, ig) = speccomb * (fac000 * absb(ind0, ig) + fac100 * absb(ind0 + 1, ig) + fac010
            * absb(ind0 + 5, ig) + fac110 * absb(ind0 + 6, ig)) + speccomb1
            * (fac001 * absb(ind1, ig) + fac101 * absb(ind1 + 1, ig) + fac011 * absb(ind1 + 5, ig) + fac111
            * absb(ind1 + 6, ig)) + wx(c, 1, lay) * ccl4(ig);
        fracs(c, lay, ig) = fracrefb(ig, jpl) + fpl * (fracrefb(ig, jpl + 1) - fracrefb(ig, jpl));
      }
    }
  }

  KOKKOS_FUNCTION void taugb6(int c) const {
    const int laytrop = ntrop(c);
    const auto& fracrefa = kg06.fracrefa;
    const auto& absa = kg06.absa;
    const auto& ka_mco2 = kg06.ka_mco2;
    const auto& selfref = kg06.selfref;
    const auto& forref = kg06.forref;
    const auto& cfc11adj = kg06.cfc11adj;
    const auto& cfc12 = kg06.cfc12;
    int lay, ind0, ind1, inds, indf, indm, ig;
    Real chi_co2, ratco2, adjfac, adjcolco2, tauself, taufor, absco2;
    for (lay = 1; lay <= laytrop; ++lay) {
      chi_co2 = colco2(c, lay) / (coldry(c, lay));
      ratco2 = 1.0e20_r * chi_co2 / chi_mls(2, jp(c, lay) + 1);
      if (ratco2 > 3.0_r) {
        adjfac = 2.0_r + libm::pow((ratco2 - 2.0_r), 0.77_r);
        adjcolco2 = adjfac * chi_mls(2, jp(c, lay) + 1) * coldry(c, lay) * 1.0e-20_r;
      } else {
        adjcolco2 = colco2(c, lay);
      }
      ind0 = ((jp(c, lay) - 1) * 5 + (jt(c, lay) - 1)) * nspa(6) + 1;
      ind1 = (jp(c, lay) * 5 + (jt1(c, lay) - 1)) * nspa(6) + 1;
      inds = indself(c, lay);
      indf = indfor(c, lay);
      indm = indminor(c, lay);
      for (ig = 1; ig <= ng6; ++ig) {
        tauself = selffac(c, lay) * (selfref(inds, ig) + selffrac(c, lay)
            * (selfref(inds + 1, ig) - selfref(inds, ig)));
        taufor = forfac(c, lay) * (forref(indf, ig) + forfrac(c, lay) * (forref(indf + 1, ig) - forref(indf, ig)));
        absco2 = (ka_mco2(indm, ig) + minorfrac(c, lay) * (ka_mco2(indm + 1, ig) - ka_mco2(indm, ig)));
        taug(c, lay, ig) = colh2o(c, lay) * (fac00(c, lay) * absa(ind0, ig) + fac10(c, lay) * absa(ind0 + 1, ig)
            + fac01(c, lay) * absa(ind1, ig) + fac11(c, lay) * absa(ind1 + 1, ig)) + tauself + taufor + adjcolco2
            * absco2 + wx(c, 2, lay) * cfc11adj(ig) + wx(c, 3, lay) * cfc12(ig);
        fracs(c, lay, ig) = fracrefa(ig);
      }
    }
    for (lay = laytrop + 1; lay <= nlayers; ++lay) {
      for (ig = 1; ig <= ng6; ++ig) {
        taug(c, lay, ig) = 0.0_r + wx(c, 2, lay) * cfc11adj(ig) + wx(c, 3, lay) * cfc12(ig);
        fracs(c, lay, ig) = fracrefa(ig);
      }
    }
  }

  KOKKOS_FUNCTION void taugb7(int c) const {
    const int laytrop = ntrop(c);
    const auto& fracrefa = kg07.fracrefa;
    const auto& fracrefb = kg07.fracrefb;
    const auto& absa = kg07.absa;
    const auto& absb = kg07.absb;
    const auto& ka_mco2 = kg07.ka_mco2;
    const auto& kb_mco2 = kg07.kb_mco2;
    const auto& selfref = kg07.selfref;
    const auto& forref = kg07.forref;
    int lay, ind0, ind1, inds, indf, indm, ig, js, js1, jmco2, jpl;
    Real speccomb, specparm, specmult, fs, speccomb1, specparm1, specmult1, fs1, speccomb_mco2, specparm_mco2,
        specmult_mco2, fmco2, speccomb_planck, specparm_planck, specmult_planck, fpl, p, p4, fk0, fk1, fk2, fac000,
        fac100, fac200, fac010, fac110, fac210, fac001, fac101, fac201, fac011, fac111, fac211, tauself, taufor,
        co2m1, co2m2, absco2, chi_co2, ratco2, adjfac, adjcolco2, refrat_planck_a, refrat_m_a, tau_major, tau_major1;
    refrat_planck_a = chi_mls(1, 3) / chi_mls(3, 3);
    refrat_m_a = chi_mls(1, 3) / chi_mls(3, 3);
    for (lay = 1; lay <= laytrop; ++lay) {
      speccomb = colh2o(c, lay) + rat_h2oo3(c, lay) * colo3(c, lay);
      specparm = colh2o(c, lay) / speccomb;
      if (specparm >= oneminus) specparm = oneminus;
      specmult = 8.0_r * (specparm);
      js = 1 + int(specmult);
      fs = frac(specmult);
      speccomb1 = colh2o(c, lay) + rat_h2oo3_1(c, lay) * colo3(c, lay);
      specparm1 = colh2o(c, lay) / speccomb1;
      if (specparm1 >= oneminus) specparm1 = oneminus;
      specmult1 = 8.0_r * (specparm1);
      js1 = 1 + int(specmult1);
      fs1 = frac(specmult1);
      speccomb_mco2 = colh2o(c, lay) + refrat_m_a * colo3(c, lay);
      specparm_mco2 = colh2o(c, lay) / speccomb_mco2;
      if (specparm_mco2 >= oneminus) specparm_mco2 = oneminus;
      specmult_mco2 = 8.0_r * specparm_mco2;
      jmco2 = 1 + int(specmult_mco2);
      fmco2 = frac(specmult_mco2);
      chi_co2 = colco2(c, lay) / (coldry(c, lay));
      ratco2 = 1.0e20_r * chi_co2 / chi_mls(2, jp(c, lay) + 1);
      if (ratco2 > 3.0_r) {
        adjfac = 3.0_r + libm::pow((ratco2 - 3.0_r), 0.79_r);
        adjcolco2 = adjfac * chi_mls(2, jp(c, lay) + 1) * coldry(c, lay) * 1.0e-20_r;
      } else {
        adjcolco2 = colco2(c, lay);
      }
      speccomb_planck = colh2o(c, lay) + refrat_planck_a * colo3(c, lay);
      specparm_planck = colh2o(c, lay) / speccomb_planck;
      if (specparm_planck >= oneminus) specparm_planck = oneminus;
      specmult_planck = 8.0_r * specparm_planck;
      jpl = 1 + int(specmult_planck);
      fpl = frac(specmult_planck);
      ind0 = ((jp(c, lay) - 1) * 5 + (jt(c, lay) - 1)) * nspa(7) + js;
      ind1 = (jp(c, lay) * 5 + (jt1(c, lay) - 1)) * nspa(7) + js1;
      inds = indself(c, lay);
      indf = indfor(c, lay);
      indm = indminor(c, lay);
      if (specparm < 0.125_r) {
        p = fs - 1;
        p4 = POWI<4>(p);
        fk0 = p4;
        fk1 = 1 - p - 2.0_r * p4;
        fk2 = p + p4;
        fac000 = fk0 * fac00(c, lay);
        fac100 = fk1 * fac00(c, lay);
        fac200 = fk2 * fac00(c, lay);
        fac010 = fk0 * fac10(c, lay);
        fac110 = fk1 * fac10(c, lay);
        fac210 = fk2 * fac10(c, lay);
      } else if (specparm > 0.875_r) {
        p = -fs;
        p4 = POWI<4>(p);
        fk0 = p4;
        fk1 = 1 - p - 2.0_r * p4;
        fk2 = p + p4;
        fac000 = fk0 * fac00(c, lay);
        fac100 = fk1 * fac00(c, lay);
        fac200 = fk2 * fac00(c, lay);
        fac010 = fk0 * fac10(c, lay);
        fac110 = fk1 * fac10(c, lay);
        fac210 = fk2 * fac10(c, lay);
      } else {
        fac000 = (1.0_r - fs) * fac00(c, lay);
        fac010 = (1.0_r - fs) * fac10(c, lay);
        fac100 = fs * fac00(c, lay);
        fac110 = fs * fac10(c, lay);
      }
      if (specparm1 < 0.125_r) {
        p = fs1 - 1;
        p4 = POWI<4>(p);
        fk0 = p4;
        fk1 = 1 - p - 2.0_r * p4;
        fk2 = p + p4;
        fac001 = fk0 * fac01(c, lay);
        fac101 = fk1 * fac01(c, lay);
        fac201 = fk2 * fac01(c, lay);
        fac011 = fk0 * fac11(c, lay);
        fac111 = fk1 * fac11(c, lay);
        fac211 = fk2 * fac11(c, lay);
      } else if (specparm1 > 0.875_r) {
        p = -fs1;
        p4 = POWI<4>(p);
        fk0 = p4;
        fk1 = 1 - p - 2.0_r * p4;
        fk2 = p + p4;
        fac001 = fk0 * fac01(c, lay);
        fac101 = fk1 * fac01(c, lay);
        fac201 = fk2 * fac01(c, lay);
        fac011 = fk0 * fac11(c, lay);
        fac111 = fk1 * fac11(c, lay);
        fac211 = fk2 * fac11(c, lay);
      } else {
        fac001 = (1.0_r - fs1) * fac01(c, lay);
        fac011 = (1.0_r - fs1) * fac11(c, lay);
        fac101 = fs1 * fac01(c, lay);
        fac111 = fs1 * fac11(c, lay);
      }
      for (ig = 1; ig <= ng7; ++ig) {
        tauself = selffac(c, lay) * (selfref(inds, ig) + selffrac(c, lay)
            * (selfref(inds + 1, ig) - selfref(inds, ig)));
        taufor = forfac(c, lay) * (forref(indf, ig) + forfrac(c, lay) * (forref(indf + 1, ig) - forref(indf, ig)));
        co2m1 = ka_mco2(jmco2, indm, ig) + fmco2 * (ka_mco2(jmco2 + 1, indm, ig) - ka_mco2(jmco2, indm, ig));
        co2m2 = ka_mco2(jmco2, indm + 1, ig) + fmco2 * (ka_mco2(jmco2 + 1, indm + 1, ig)
            - ka_mco2(jmco2, indm + 1, ig));
        absco2 = co2m1 + minorfrac(c, lay) * (co2m2 - co2m1);
        if (specparm < 0.125_r) {
          tau_major = speccomb * (fac000 * absa(ind0, ig) + fac100 * absa(ind0 + 1, ig) + fac200 * absa(ind0 + 2, ig)
              + fac010 * absa(ind0 + 9, ig) + fac110 * absa(ind0 + 10, ig) + fac210 * absa(ind0 + 11, ig));
        } else if (specparm > 0.875_r) {
          tau_major = speccomb * (fac200 * absa(ind0 - 1, ig) + fac100 * absa(ind0, ig) + fac000 * absa(ind0 + 1, ig)
              + fac210 * absa(ind0 + 8, ig) + fac110 * absa(ind0 + 9, ig) + fac010 * absa(ind0 + 10, ig));
        } else {
          tau_major = speccomb * (fac000 * absa(ind0, ig) + fac100 * absa(ind0 + 1, ig) + fac010 * absa(ind0 + 9, ig)
              + fac110 * absa(ind0 + 10, ig));
        }
        if (specparm1 < 0.125_r) {
          tau_major1 = speccomb1 * (fac001 * absa(ind1, ig) + fac101 * absa(ind1 + 1, ig) + fac201
              * absa(ind1 + 2, ig) + fac011 * absa(ind1 + 9, ig) + fac111 * absa(ind1 + 10, ig) + fac211
              * absa(ind1 + 11, ig));
        } else if (specparm1 > 0.875_r) {
          tau_major1 = speccomb1 * (fac201 * absa(ind1 - 1, ig) + fac101 * absa(ind1, ig) + fac001
              * absa(ind1 + 1, ig) + fac211 * absa(ind1 + 8, ig) + fac111 * absa(ind1 + 9, ig) + fac011
              * absa(ind1 + 10, ig));
        } else {
          tau_major1 = speccomb1 * (fac001 * absa(ind1, ig) + fac101 * absa(ind1 + 1, ig) + fac011
              * absa(ind1 + 9, ig) + fac111 * absa(ind1 + 10, ig));
        }
        taug(c, lay, ig) = tau_major + tau_major1 + tauself + taufor + adjcolco2 * absco2;
        fracs(c, lay, ig) = fracrefa(ig, jpl) + fpl * (fracrefa(ig, jpl + 1) - fracrefa(ig, jpl));
      }
    }
    for (lay = laytrop + 1; lay <= nlayers; ++lay) {
      chi_co2 = colco2(c, lay) / (coldry(c, lay));
      ratco2 = 1.0e20_r * chi_co2 / chi_mls(2, jp(c, lay) + 1);
      if (ratco2 > 3.0_r) {
        adjfac = 2.0_r + libm::pow((ratco2 - 2.0_r), 0.79_r);
        adjcolco2 = adjfac * chi_mls(2, jp(c, lay) + 1) * coldry(c, lay) * 1.0e-20_r;
      } else {
        adjcolco2 = colco2(c, lay);
      }
      ind0 = ((jp(c, lay) - 13) * 5 + (jt(c, lay) - 1)) * nspb(7) + 1;
      ind1 = ((jp(c, lay) - 12) * 5 + (jt1(c, lay) - 1)) * nspb(7) + 1;
      indm = indminor(c, lay);
      for (ig = 1; ig <= ng7; ++ig) {
        absco2 = kb_mco2(indm, ig) + minorfrac(c, lay) * (kb_mco2(indm + 1, ig) - kb_mco2(indm, ig));
        taug(c, lay, ig) = colo3(c, lay) * (fac00(c, lay) * absb(ind0, ig) + fac10(c, lay) * absb(ind0 + 1, ig)
            + fac01(c, lay) * absb(ind1, ig) + fac11(c, lay) * absb(ind1 + 1, ig)) + adjcolco2 * absco2;
        fracs(c, lay, ig) = fracrefb(ig);
      }
      taug(c, lay, 6) = taug(c, lay, 6) * 0.92_r;
      taug(c, lay, 7) = taug(c, lay, 7) * 0.88_r;
      taug(c, lay, 8) = taug(c, lay, 8) * 1.07_r;
      taug(c, lay, 9) = taug(c, lay, 9) * 1.1_r;
      taug(c, lay, 10) = taug(c, lay, 10) * 0.99_r;
      taug(c, lay, 11) = taug(c, lay, 11) * 0.855_r;
    }
  }

  KOKKOS_FUNCTION void taugb8(int c) const {
    const int laytrop = ntrop(c);
    const auto& fracrefa = kg08.fracrefa;
    const auto& fracrefb = kg08.fracrefb;
    const auto& absa = kg08.absa;
    const auto& absb = kg08.absb;
    const auto& ka_mco2 = kg08.ka_mco2;
    const auto& ka_mn2o = kg08.ka_mn2o;
    const auto& ka_mo3 = kg08.ka_mo3;
    const auto& kb_mco2 = kg08.kb_mco2;
    const auto& kb_mn2o = kg08.kb_mn2o;
    const auto& selfref = kg08.selfref;
    const auto& forref = kg08.forref;
    const auto& cfc12 = kg08.cfc12;
    const auto& cfc22adj = kg08.cfc22adj;
    int lay, ind0, ind1, inds, indf, indm, ig;
    Real tauself, taufor, absco2, abso3, absn2o, chi_co2, ratco2, adjfac, adjcolco2;
    for (lay = 1; lay <= laytrop; ++lay) {
      chi_co2 = colco2(c, lay) / (coldry(c, lay));
      ratco2 = 1.0e20_r * chi_co2 / chi_mls(2, jp(c, lay) + 1);
      if (ratco2 > 3.0_r) {
        adjfac = 2.0_r + libm::pow((ratco2 - 2.0_r), 0.65_r);
        adjcolco2 = adjfac * chi_mls(2, jp(c, lay) + 1) * coldry(c, lay) * 1.0e-20_r;
      } else {
        adjcolco2 = colco2(c, lay);
      }
      ind0 = ((jp(c, lay) - 1) * 5 + (jt(c, lay) - 1)) * nspa(8) + 1;
      ind1 = (jp(c, lay) * 5 + (jt1(c, lay) - 1)) * nspa(8) + 1;
      inds = indself(c, lay);
      indf = indfor(c, lay);
      indm = indminor(c, lay);
      for (ig = 1; ig <= ng8; ++ig) {
        tauself = selffac(c, lay) * (selfref(inds, ig) + selffrac(c, lay)
            * (selfref(inds + 1, ig) - selfref(inds, ig)));
        taufor = forfac(c, lay) * (forref(indf, ig) + forfrac(c, lay) * (forref(indf + 1, ig) - forref(indf, ig)));
        absco2 = (ka_mco2(indm, ig) + minorfrac(c, lay) * (ka_mco2(indm + 1, ig) - ka_mco2(indm, ig)));
        abso3 = (ka_mo3(indm, ig) + minorfrac(c, lay) * (ka_mo3(indm + 1, ig) - ka_mo3(indm, ig)));
        absn2o = (ka_mn2o(indm, ig) + minorfrac(c, lay) * (ka_mn2o(indm + 1, ig) - ka_mn2o(indm, ig)));
        taug(c, lay, ig) = colh2o(c, lay) * (fac00(c, lay) * absa(ind0, ig) + fac10(c, lay) * absa(ind0 + 1, ig)
            + fac01(c, lay) * absa(ind1, ig) + fac11(c, lay) * absa(ind1 + 1, ig)) + tauself + taufor + adjcolco2
            * absco2 + colo3(c, lay) * abso3 + coln2o(c, lay) * absn2o + wx(c, 3, lay) * cfc12(ig) + wx(c, 4, lay)
            * cfc22adj(ig);
        fracs(c, lay, ig) = fracrefa(ig);
      }
    }
    for (lay = laytrop + 1; lay <= nlayers; ++lay) {
      chi_co2 = colco2(c, lay) / coldry(c, lay);
      ratco2 = 1.0e20_r * chi_co2 / chi_mls(2, jp(c, lay) + 1);
      if (ratco2 > 3.0_r) {
        adjfac = 2.0_r + libm::pow((ratco2 - 2.0_r), 0.65_r);
        adjcolco2 = adjfac * chi_mls(2, jp(c, lay) + 1) * coldry(c, lay) * 1.0e-20_r;
      } else {
        adjcolco2 = colco2(c, lay);
      }
      ind0 = ((jp(c, lay) - 13) * 5 + (jt(c, lay) - 1)) * nspb(8) + 1;
      ind1 = ((jp(c, lay) - 12) * 5 + (jt1(c, lay) - 1)) * nspb(8) + 1;
      indm = indminor(c, lay);
      for (ig = 1; ig <= ng8; ++ig) {
        absco2 = (kb_mco2(indm, ig) + minorfrac(c, lay) * (kb_mco2(indm + 1, ig) - kb_mco2(indm, ig)));
        absn2o = (kb_mn2o(indm, ig) + minorfrac(c, lay) * (kb_mn2o(indm + 1, ig) - kb_mn2o(indm, ig)));
        taug(c, lay, ig) = colo3(c, lay) * (fac00(c, lay) * absb(ind0, ig) + fac10(c, lay) * absb(ind0 + 1, ig)
            + fac01(c, lay) * absb(ind1, ig) + fac11(c, lay) * absb(ind1 + 1, ig)) + adjcolco2 * absco2
            + coln2o(c, lay) * absn2o + wx(c, 3, lay) * cfc12(ig) + wx(c, 4, lay) * cfc22adj(ig);
        fracs(c, lay, ig) = fracrefb(ig);
      }
    }
  }

  KOKKOS_FUNCTION void taugb9(int c) const {
    const int laytrop = ntrop(c);
    const auto& fracrefa = kg09.fracrefa;
    const auto& fracrefb = kg09.fracrefb;
    const auto& absa = kg09.absa;
    const auto& absb = kg09.absb;
    const auto& ka_mn2o = kg09.ka_mn2o;
    const auto& kb_mn2o = kg09.kb_mn2o;
    const auto& selfref = kg09.selfref;
    const auto& forref = kg09.forref;
    int lay, ind0, ind1, inds, indf, indm, ig, js, js1, jmn2o, jpl;
    Real speccomb, specparm, specmult, fs, speccomb1, specparm1, specmult1, fs1, speccomb_mn2o, specparm_mn2o,
        specmult_mn2o, fmn2o, speccomb_planck, specparm_planck, specmult_planck, fpl, p, p4, fk0, fk1, fk2, fac000,
        fac100, fac200, fac010, fac110, fac210, fac001, fac101, fac201, fac011, fac111, fac211, tauself, taufor,
        n2om1, n2om2, absn2o, chi_n2o, ratn2o, adjfac, adjcoln2o, refrat_planck_a, refrat_m_a, tau_major, tau_major1;
    refrat_planck_a = chi_mls(1, 9) / chi_mls(6, 9);
    refrat_m_a = chi_mls(1, 3) / chi_mls(6, 3);
    for (lay = 1; lay <= laytrop; ++lay) {
      speccomb = colh2o(c, lay) + rat_h2och4(c, lay) * colch4(c, lay);
      specparm = colh2o(c, lay) / speccomb;
      if (specparm >= oneminus) specparm = oneminus;
      specmult = 8.0_r * (specparm);
      js = 1 + int(specmult);
      fs = frac(specmult);
      speccomb1 = colh2o(c, lay) + rat_h2och4_1(c, lay) * colch4(c, lay);
      specparm1 = colh2o(c, lay) / speccomb1;
      if (specparm1 >= oneminus) specparm1 = oneminus;
      specmult1 = 8.0_r * (specparm1);
      js1 = 1 + int(specmult1);
      fs1 = frac(specmult1);
      speccomb_mn2o = colh2o(c, lay) + refrat_m_a * colch4(c, lay);
      specparm_mn2o = colh2o(c, lay) / speccomb_mn2o;
      if (specparm_mn2o >= oneminus) specparm_mn2o = oneminus;
      specmult_mn2o = 8.0_r * specparm_mn2o;
      jmn2o = 1 + int(specmult_mn2o);
      fmn2o = frac(specmult_mn2o);
      chi_n2o = coln2o(c, lay) / (coldry(c, lay));
      ratn2o = 1.0e20_r * chi_n2o / chi_mls(4, jp(c, lay) + 1);
      if (ratn2o > 1.5_r) {
        adjfac = 0.5_r + libm::pow((ratn2o - 0.5_r), 0.65_r);
        adjcoln2o = adjfac * chi_mls(4, jp(c, lay) + 1) * coldry(c, lay) * 1.0e-20_r;
      } else {
        adjcoln2o = coln2o(c, lay);
      }
      speccomb_planck = colh2o(c, lay) + refrat_planck_a * colch4(c, lay);
      specparm_planck = colh2o(c, lay) / speccomb_planck;
      if (specparm_planck >= oneminus) specparm_planck = oneminus;
      specmult_planck = 8.0_r * specparm_planck;
      jpl = 1 + int(specmult_planck);
      fpl = frac(specmult_planck);
      ind0 = ((jp(c, lay) - 1) * 5 + (jt(c, lay) - 1)) * nspa(9) + js;
      ind1 = (jp(c, lay) * 5 + (jt1(c, lay) - 1)) * nspa(9) + js1;
      inds = indself(c, lay);
      indf = indfor(c, lay);
      indm = indminor(c, lay);
      if (specparm < 0.125_r) {
        p = fs - 1;
        p4 = POWI<4>(p);
        fk0 = p4;
        fk1 = 1 - p - 2.0_r * p4;
        fk2 = p + p4;
        fac000 = fk0 * fac00(c, lay);
        fac100 = fk1 * fac00(c, lay);
        fac200 = fk2 * fac00(c, lay);
        fac010 = fk0 * fac10(c, lay);
        fac110 = fk1 * fac10(c, lay);
        fac210 = fk2 * fac10(c, lay);
      } else if (specparm > 0.875_r) {
        p = -fs;
        p4 = POWI<4>(p);
        fk0 = p4;
        fk1 = 1 - p - 2.0_r * p4;
        fk2 = p + p4;
        fac000 = fk0 * fac00(c, lay);
        fac100 = fk1 * fac00(c, lay);
        fac200 = fk2 * fac00(c, lay);
        fac010 = fk0 * fac10(c, lay);
        fac110 = fk1 * fac10(c, lay);
        fac210 = fk2 * fac10(c, lay);
      } else {
        fac000 = (1.0_r - fs) * fac00(c, lay);
        fac010 = (1.0_r - fs) * fac10(c, lay);
        fac100 = fs * fac00(c, lay);
        fac110 = fs * fac10(c, lay);
      }
      if (specparm1 < 0.125_r) {
        p = fs1 - 1;
        p4 = POWI<4>(p);
        fk0 = p4;
        fk1 = 1 - p - 2.0_r * p4;
        fk2 = p + p4;
        fac001 = fk0 * fac01(c, lay);
        fac101 = fk1 * fac01(c, lay);
        fac201 = fk2 * fac01(c, lay);
        fac011 = fk0 * fac11(c, lay);
        fac111 = fk1 * fac11(c, lay);
        fac211 = fk2 * fac11(c, lay);
      } else if (specparm1 > 0.875_r) {
        p = -fs1;
        p4 = POWI<4>(p);
        fk0 = p4;
        fk1 = 1 - p - 2.0_r * p4;
        fk2 = p + p4;
        fac001 = fk0 * fac01(c, lay);
        fac101 = fk1 * fac01(c, lay);
        fac201 = fk2 * fac01(c, lay);
        fac011 = fk0 * fac11(c, lay);
        fac111 = fk1 * fac11(c, lay);
        fac211 = fk2 * fac11(c, lay);
      } else {
        fac001 = (1.0_r - fs1) * fac01(c, lay);
        fac011 = (1.0_r - fs1) * fac11(c, lay);
        fac101 = fs1 * fac01(c, lay);
        fac111 = fs1 * fac11(c, lay);
      }
      for (ig = 1; ig <= ng9; ++ig) {
        tauself = selffac(c, lay) * (selfref(inds, ig) + selffrac(c, lay)
            * (selfref(inds + 1, ig) - selfref(inds, ig)));
        taufor = forfac(c, lay) * (forref(indf, ig) + forfrac(c, lay) * (forref(indf + 1, ig) - forref(indf, ig)));
        n2om1 = ka_mn2o(jmn2o, indm, ig) + fmn2o * (ka_mn2o(jmn2o + 1, indm, ig) - ka_mn2o(jmn2o, indm, ig));
        n2om2 = ka_mn2o(jmn2o, indm + 1, ig) + fmn2o * (ka_mn2o(jmn2o + 1, indm + 1, ig)
            - ka_mn2o(jmn2o, indm + 1, ig));
        absn2o = n2om1 + minorfrac(c, lay) * (n2om2 - n2om1);
        if (specparm < 0.125_r) {
          tau_major = speccomb * (fac000 * absa(ind0, ig) + fac100 * absa(ind0 + 1, ig) + fac200 * absa(ind0 + 2, ig)
              + fac010 * absa(ind0 + 9, ig) + fac110 * absa(ind0 + 10, ig) + fac210 * absa(ind0 + 11, ig));
        } else if (specparm > 0.875_r) {
          tau_major = speccomb * (fac200 * absa(ind0 - 1, ig) + fac100 * absa(ind0, ig) + fac000 * absa(ind0 + 1, ig)
              + fac210 * absa(ind0 + 8, ig) + fac110 * absa(ind0 + 9, ig) + fac010 * absa(ind0 + 10, ig));
        } else {
          tau_major = speccomb * (fac000 * absa(ind0, ig) + fac100 * absa(ind0 + 1, ig) + fac010 * absa(ind0 + 9, ig)
              + fac110 * absa(ind0 + 10, ig));
        }
        if (specparm1 < 0.125_r) {
          tau_major1 = speccomb1 * (fac001 * absa(ind1, ig) + fac101 * absa(ind1 + 1, ig) + fac201
              * absa(ind1 + 2, ig) + fac011 * absa(ind1 + 9, ig) + fac111 * absa(ind1 + 10, ig) + fac211
              * absa(ind1 + 11, ig));
        } else if (specparm1 > 0.875_r) {
          tau_major1 = speccomb1 * (fac201 * absa(ind1 - 1, ig) + fac101 * absa(ind1, ig) + fac001
              * absa(ind1 + 1, ig) + fac211 * absa(ind1 + 8, ig) + fac111 * absa(ind1 + 9, ig) + fac011
              * absa(ind1 + 10, ig));
        } else {
          tau_major1 = speccomb1 * (fac001 * absa(ind1, ig) + fac101 * absa(ind1 + 1, ig) + fac011
              * absa(ind1 + 9, ig) + fac111 * absa(ind1 + 10, ig));
        }
        taug(c, lay, ig) = tau_major + tau_major1 + tauself + taufor + adjcoln2o * absn2o;
        fracs(c, lay, ig) = fracrefa(ig, jpl) + fpl * (fracrefa(ig, jpl + 1) - fracrefa(ig, jpl));
      }
    }
    for (lay = laytrop + 1; lay <= nlayers; ++lay) {
      chi_n2o = coln2o(c, lay) / (coldry(c, lay));
      ratn2o = 1.0e20_r * chi_n2o / chi_mls(4, jp(c, lay) + 1);
      if (ratn2o > 1.5_r) {
        adjfac = 0.5_r + libm::pow((ratn2o - 0.5_r), 0.65_r);
        adjcoln2o = adjfac * chi_mls(4, jp(c, lay) + 1) * coldry(c, lay) * 1.0e-20_r;
      } else {
        adjcoln2o = coln2o(c, lay);
      }
      ind0 = ((jp(c, lay) - 13) * 5 + (jt(c, lay) - 1)) * nspb(9) + 1;
      ind1 = ((jp(c, lay) - 12) * 5 + (jt1(c, lay) - 1)) * nspb(9) + 1;
      indm = indminor(c, lay);
      for (ig = 1; ig <= ng9; ++ig) {
        absn2o = kb_mn2o(indm, ig) + minorfrac(c, lay) * (kb_mn2o(indm + 1, ig) - kb_mn2o(indm, ig));
        taug(c, lay, ig) = colch4(c, lay) * (fac00(c, lay) * absb(ind0, ig) + fac10(c, lay) * absb(ind0 + 1, ig)
            + fac01(c, lay) * absb(ind1, ig) + fac11(c, lay) * absb(ind1 + 1, ig)) + adjcoln2o * absn2o;
        fracs(c, lay, ig) = fracrefb(ig);
      }
    }
  }

  KOKKOS_FUNCTION void taugb10(int c) const {
    const int laytrop = ntrop(c);
    const auto& fracrefa = kg10.fracrefa;
    const auto& fracrefb = kg10.fracrefb;
    const auto& absa = kg10.absa;
    const auto& absb = kg10.absb;
    const auto& selfref = kg10.selfref;
    const auto& forref = kg10.forref;
    int lay, ind0, ind1, inds, indf, ig;
    Real tauself, taufor;
    for (lay = 1; lay <= laytrop; ++lay) {
      ind0 = ((jp(c, lay) - 1) * 5 + (jt(c, lay) - 1)) * nspa(10) + 1;
      ind1 = (jp(c, lay) * 5 + (jt1(c, lay) - 1)) * nspa(10) + 1;
      inds = indself(c, lay);
      indf = indfor(c, lay);
      for (ig = 1; ig <= ng10; ++ig) {
        tauself = selffac(c, lay) * (selfref(inds, ig) + selffrac(c, lay)
            * (selfref(inds + 1, ig) - selfref(inds, ig)));
        taufor = forfac(c, lay) * (forref(indf, ig) + forfrac(c, lay) * (forref(indf + 1, ig) - forref(indf, ig)));
        taug(c, lay, ig) = colh2o(c, lay) * (fac00(c, lay) * absa(ind0, ig) + fac10(c, lay) * absa(ind0 + 1, ig)
            + fac01(c, lay) * absa(ind1, ig) + fac11(c, lay) * absa(ind1 + 1, ig)) + tauself + taufor;
        fracs(c, lay, ig) = fracrefa(ig);
      }
    }
    for (lay = laytrop + 1; lay <= nlayers; ++lay) {
      ind0 = ((jp(c, lay) - 13) * 5 + (jt(c, lay) - 1)) * nspb(10) + 1;
      ind1 = ((jp(c, lay) - 12) * 5 + (jt1(c, lay) - 1)) * nspb(10) + 1;
      indf = indfor(c, lay);
      for (ig = 1; ig <= ng10; ++ig) {
        taufor = forfac(c, lay) * (forref(indf, ig) + forfrac(c, lay) * (forref(indf + 1, ig) - forref(indf, ig)));
        taug(c, lay, ig) = colh2o(c, lay) * (fac00(c, lay) * absb(ind0, ig) + fac10(c, lay) * absb(ind0 + 1, ig)
            + fac01(c, lay) * absb(ind1, ig) + fac11(c, lay) * absb(ind1 + 1, ig)) + taufor;
        fracs(c, lay, ig) = fracrefb(ig);
      }
    }
  }

  KOKKOS_FUNCTION void taugb11(int c) const {
    const int laytrop = ntrop(c);
    const auto& fracrefa = kg11.fracrefa;
    const auto& fracrefb = kg11.fracrefb;
    const auto& absa = kg11.absa;
    const auto& absb = kg11.absb;
    const auto& ka_mo2 = kg11.ka_mo2;
    const auto& kb_mo2 = kg11.kb_mo2;
    const auto& selfref = kg11.selfref;
    const auto& forref = kg11.forref;
    int lay, ind0, ind1, inds, indf, indm, ig;
    Real scaleo2, tauself, taufor, tauo2;
    for (lay = 1; lay <= laytrop; ++lay) {
      ind0 = ((jp(c, lay) - 1) * 5 + (jt(c, lay) - 1)) * nspa(11) + 1;
      ind1 = (jp(c, lay) * 5 + (jt1(c, lay) - 1)) * nspa(11) + 1;
      inds = indself(c, lay);
      indf = indfor(c, lay);
      indm = indminor(c, lay);
      scaleo2 = colo2(c, lay) * scaleminor(c, lay);
      for (ig = 1; ig <= ng11; ++ig) {
        tauself = selffac(c, lay) * (selfref(inds, ig) + selffrac(c, lay)
            * (selfref(inds + 1, ig) - selfref(inds, ig)));
        taufor = forfac(c, lay) * (forref(indf, ig) + forfrac(c, lay) * (forref(indf + 1, ig) - forref(indf, ig)));
        tauo2 = scaleo2 * (ka_mo2(indm, ig) + minorfrac(c, lay) * (ka_mo2(indm + 1, ig) - ka_mo2(indm, ig)));
        taug(c, lay, ig) = colh2o(c, lay) * (fac00(c, lay) * absa(ind0, ig) + fac10(c, lay) * absa(ind0 + 1, ig)
            + fac01(c, lay) * absa(ind1, ig) + fac11(c, lay) * absa(ind1 + 1, ig)) + tauself + taufor + tauo2;
        fracs(c, lay, ig) = fracrefa(ig);
      }
    }
    for (lay = laytrop + 1; lay <= nlayers; ++lay) {
      ind0 = ((jp(c, lay) - 13) * 5 + (jt(c, lay) - 1)) * nspb(11) + 1;
      ind1 = ((jp(c, lay) - 12) * 5 + (jt1(c, lay) - 1)) * nspb(11) + 1;
      indf = indfor(c, lay);
      indm = indminor(c, lay);
      scaleo2 = colo2(c, lay) * scaleminor(c, lay);
      for (ig = 1; ig <= ng11; ++ig) {
        taufor = forfac(c, lay) * (forref(indf, ig) + forfrac(c, lay) * (forref(indf + 1, ig) - forref(indf, ig)));
        tauo2 = scaleo2 * (kb_mo2(indm, ig) + minorfrac(c, lay) * (kb_mo2(indm + 1, ig) - kb_mo2(indm, ig)));
        taug(c, lay, ig) = colh2o(c, lay) * (fac00(c, lay) * absb(ind0, ig) + fac10(c, lay) * absb(ind0 + 1, ig)
            + fac01(c, lay) * absb(ind1, ig) + fac11(c, lay) * absb(ind1 + 1, ig)) + taufor + tauo2;
        fracs(c, lay, ig) = fracrefb(ig);
      }
    }
  }

  KOKKOS_FUNCTION void taugb12(int c) const {
    const int laytrop = ntrop(c);
    const auto& fracrefa = kg12.fracrefa;
    const auto& absa = kg12.absa;
    const auto& selfref = kg12.selfref;
    const auto& forref = kg12.forref;
    int lay, ind0, ind1, inds, indf, ig, js, js1, jpl;
    Real speccomb, specparm, specmult, fs, speccomb1, specparm1, specmult1, fs1, speccomb_planck, specparm_planck,
        specmult_planck, fpl, p, p4, fk0, fk1, fk2, fac000, fac100, fac200, fac010, fac110, fac210, fac001, fac101,
        fac201, fac011, fac111, fac211, tauself, taufor, refrat_planck_a, tau_major, tau_major1;
    refrat_planck_a = chi_mls(1, 10) / chi_mls(2, 10);
    for (lay = 1; lay <= laytrop; ++lay) {
      speccomb = colh2o(c, lay) + rat_h2oco2(c, lay) * colco2(c, lay);
      specparm = colh2o(c, lay) / speccomb;
      if (specparm >= oneminus) specparm = oneminus;
      specmult = 8.0_r * (specparm);
      js = 1 + int(specmult);
      fs = frac(specmult);
      speccomb1 = colh2o(c, lay) + rat_h2oco2_1(c, lay) * colco2(c, lay);
      specparm1 = colh2o(c, lay) / speccomb1;
      if (specparm1 >= oneminus) specparm1 = oneminus;
      specmult1 = 8.0_r * (specparm1);
      js1 = 1 + int(specmult1);
      fs1 = frac(specmult1);
      speccomb_planck = colh2o(c, lay) + refrat_planck_a * colco2(c, lay);
      specparm_planck = colh2o(c, lay) / speccomb_planck;
      if (specparm_planck >= oneminus) specparm_planck = oneminus;
      specmult_planck = 8.0_r * specparm_planck;
      jpl = 1 + int(specmult_planck);
      fpl = frac(specmult_planck);
      ind0 = ((jp(c, lay) - 1) * 5 + (jt(c, lay) - 1)) * nspa(12) + js;
      ind1 = (jp(c, lay) * 5 + (jt1(c, lay) - 1)) * nspa(12) + js1;
      inds = indself(c, lay);
      indf = indfor(c, lay);
      if (specparm < 0.125_r) {
        p = fs - 1;
        p4 = POWI<4>(p);
        fk0 = p4;
        fk1 = 1 - p - 2.0_r * p4;
        fk2 = p + p4;
        fac000 = fk0 * fac00(c, lay);
        fac100 = fk1 * fac00(c, lay);
        fac200 = fk2 * fac00(c, lay);
        fac010 = fk0 * fac10(c, lay);
        fac110 = fk1 * fac10(c, lay);
        fac210 = fk2 * fac10(c, lay);
      } else if (specparm > 0.875_r) {
        p = -fs;
        p4 = POWI<4>(p);
        fk0 = p4;
        fk1 = 1 - p - 2.0_r * p4;
        fk2 = p + p4;
        fac000 = fk0 * fac00(c, lay);
        fac100 = fk1 * fac00(c, lay);
        fac200 = fk2 * fac00(c, lay);
        fac010 = fk0 * fac10(c, lay);
        fac110 = fk1 * fac10(c, lay);
        fac210 = fk2 * fac10(c, lay);
      } else {
        fac000 = (1.0_r - fs) * fac00(c, lay);
        fac010 = (1.0_r - fs) * fac10(c, lay);
        fac100 = fs * fac00(c, lay);
        fac110 = fs * fac10(c, lay);
      }
      if (specparm1 < 0.125_r) {
        p = fs1 - 1;
        p4 = POWI<4>(p);
        fk0 = p4;
        fk1 = 1 - p - 2.0_r * p4;
        fk2 = p + p4;
        fac001 = fk0 * fac01(c, lay);
        fac101 = fk1 * fac01(c, lay);
        fac201 = fk2 * fac01(c, lay);
        fac011 = fk0 * fac11(c, lay);
        fac111 = fk1 * fac11(c, lay);
        fac211 = fk2 * fac11(c, lay);
      } else if (specparm1 > 0.875_r) {
        p = -fs1;
        p4 = POWI<4>(p);
        fk0 = p4;
        fk1 = 1 - p - 2.0_r * p4;
        fk2 = p + p4;
        fac001 = fk0 * fac01(c, lay);
        fac101 = fk1 * fac01(c, lay);
        fac201 = fk2 * fac01(c, lay);
        fac011 = fk0 * fac11(c, lay);
        fac111 = fk1 * fac11(c, lay);
        fac211 = fk2 * fac11(c, lay);
      } else {
        fac001 = (1.0_r - fs1) * fac01(c, lay);
        fac011 = (1.0_r - fs1) * fac11(c, lay);
        fac101 = fs1 * fac01(c, lay);
        fac111 = fs1 * fac11(c, lay);
      }
      for (ig = 1; ig <= ng12; ++ig) {
        tauself = selffac(c, lay) * (selfref(inds, ig) + selffrac(c, lay)
            * (selfref(inds + 1, ig) - selfref(inds, ig)));
        taufor = forfac(c, lay) * (forref(indf, ig) + forfrac(c, lay) * (forref(indf + 1, ig) - forref(indf, ig)));
        if (specparm < 0.125_r) {
          tau_major = speccomb * (fac000 * absa(ind0, ig) + fac100 * absa(ind0 + 1, ig) + fac200 * absa(ind0 + 2, ig)
              + fac010 * absa(ind0 + 9, ig) + fac110 * absa(ind0 + 10, ig) + fac210 * absa(ind0 + 11, ig));
        } else if (specparm > 0.875_r) {
          tau_major = speccomb * (fac200 * absa(ind0 - 1, ig) + fac100 * absa(ind0, ig) + fac000 * absa(ind0 + 1, ig)
              + fac210 * absa(ind0 + 8, ig) + fac110 * absa(ind0 + 9, ig) + fac010 * absa(ind0 + 10, ig));
        } else {
          tau_major = speccomb * (fac000 * absa(ind0, ig) + fac100 * absa(ind0 + 1, ig) + fac010 * absa(ind0 + 9, ig)
              + fac110 * absa(ind0 + 10, ig));
        }
        if (specparm1 < 0.125_r) {
          tau_major1 = speccomb1 * (fac001 * absa(ind1, ig) + fac101 * absa(ind1 + 1, ig) + fac201
              * absa(ind1 + 2, ig) + fac011 * absa(ind1 + 9, ig) + fac111 * absa(ind1 + 10, ig) + fac211
              * absa(ind1 + 11, ig));
        } else if (specparm1 > 0.875_r) {
          tau_major1 = speccomb1 * (fac201 * absa(ind1 - 1, ig) + fac101 * absa(ind1, ig) + fac001
              * absa(ind1 + 1, ig) + fac211 * absa(ind1 + 8, ig) + fac111 * absa(ind1 + 9, ig) + fac011
              * absa(ind1 + 10, ig));
        } else {
          tau_major1 = speccomb1 * (fac001 * absa(ind1, ig) + fac101 * absa(ind1 + 1, ig) + fac011
              * absa(ind1 + 9, ig) + fac111 * absa(ind1 + 10, ig));
        }
        taug(c, lay, ig) = tau_major + tau_major1 + tauself + taufor;
        fracs(c, lay, ig) = fracrefa(ig, jpl) + fpl * (fracrefa(ig, jpl + 1) - fracrefa(ig, jpl));
      }
    }
    for (lay = laytrop + 1; lay <= nlayers; ++lay) {
      for (ig = 1; ig <= ng12; ++ig) {
        taug(c, lay, ig) = 0.0_r;
        fracs(c, lay, ig) = 0.0_r;
      }
    }
  }

  KOKKOS_FUNCTION void taugb13(int c) const {
    const int laytrop = ntrop(c);
    const auto& fracrefa = kg13.fracrefa;
    const auto& fracrefb = kg13.fracrefb;
    const auto& absa = kg13.absa;
    const auto& ka_mco2 = kg13.ka_mco2;
    const auto& ka_mco = kg13.ka_mco;
    const auto& kb_mo3 = kg13.kb_mo3;
    const auto& selfref = kg13.selfref;
    const auto& forref = kg13.forref;
    int lay, ind0, ind1, inds, indf, indm, ig, js, js1, jmco2, jmco, jpl;
    Real speccomb, specparm, specmult, fs, speccomb1, specparm1, specmult1, fs1, speccomb_mco2, specparm_mco2,
        specmult_mco2, fmco2, speccomb_mco, specparm_mco, specmult_mco, fmco, speccomb_planck, specparm_planck,
        specmult_planck, fpl, p, p4, fk0, fk1, fk2, fac000, fac100, fac200, fac010, fac110, fac210, fac001, fac101,
        fac201, fac011, fac111, fac211, tauself, taufor, co2m1, co2m2, absco2, com1, com2, absco, abso3, chi_co2,
        ratco2, adjfac, adjcolco2, refrat_planck_a, refrat_m_a, refrat_m_a3, tau_major, tau_major1;
    refrat_planck_a = chi_mls(1, 5) / chi_mls(4, 5);
    refrat_m_a = chi_mls(1, 1) / chi_mls(4, 1);
    refrat_m_a3 = chi_mls(1, 3) / chi_mls(4, 3);
    for (lay = 1; lay <= laytrop; ++lay) {
      speccomb = colh2o(c, lay) + rat_h2on2o(c, lay) * coln2o(c, lay);
      specparm = colh2o(c, lay) / speccomb;
      if (specparm >= oneminus) specparm = oneminus;
      specmult = 8.0_r * (specparm);
      js = 1 + int(specmult);
      fs = frac(specmult);
      speccomb1 = colh2o(c, lay) + rat_h2on2o_1(c, lay) * coln2o(c, lay);
      specparm1 = colh2o(c, lay) / speccomb1;
      if (specparm1 >= oneminus) specparm1 = oneminus;
      specmult1 = 8.0_r * (specparm1);
      js1 = 1 + int(specmult1);
      fs1 = frac(specmult1);
      speccomb_mco2 = colh2o(c, lay) + refrat_m_a * coln2o(c, lay);
      specparm_mco2 = colh2o(c, lay) / speccomb_mco2;
      if (specparm_mco2 >= oneminus) specparm_mco2 = oneminus;
      specmult_mco2 = 8.0_r * specparm_mco2;
      jmco2 = 1 + int(specmult_mco2);
      fmco2 = frac(specmult_mco2);
      chi_co2 = colco2(c, lay) / (coldry(c, lay));
      ratco2 = 1.0e20_r * chi_co2 / 3.55e-4_r;
      if (ratco2 > 3.0_r) {
        adjfac = 2.0_r + libm::pow((ratco2 - 2.0_r), 0.68_r);
        adjcolco2 = adjfac * 3.55e-4_r * coldry(c, lay) * 1.0e-20_r;
      } else {
        adjcolco2 = colco2(c, lay);
      }
      speccomb_mco = colh2o(c, lay) + refrat_m_a3 * coln2o(c, lay);
      specparm_mco = colh2o(c, lay) / speccomb_mco;
      if (specparm_mco >= oneminus) specparm_mco = oneminus;
      specmult_mco = 8.0_r * specparm_mco;
      jmco = 1 + int(specmult_mco);
      fmco = frac(specmult_mco);
      speccomb_planck = colh2o(c, lay) + refrat_planck_a * coln2o(c, lay);
      specparm_planck = colh2o(c, lay) / speccomb_planck;
      if (specparm_planck >= oneminus) specparm_planck = oneminus;
      specmult_planck = 8.0_r * specparm_planck;
      jpl = 1 + int(specmult_planck);
      fpl = frac(specmult_planck);
      ind0 = ((jp(c, lay) - 1) * 5 + (jt(c, lay) - 1)) * nspa(13) + js;
      ind1 = (jp(c, lay) * 5 + (jt1(c, lay) - 1)) * nspa(13) + js1;
      inds = indself(c, lay);
      indf = indfor(c, lay);
      indm = indminor(c, lay);
      if (specparm < 0.125_r) {
        p = fs - 1;
        p4 = POWI<4>(p);
        fk0 = p4;
        fk1 = 1 - p - 2.0_r * p4;
        fk2 = p + p4;
        fac000 = fk0 * fac00(c, lay);
        fac100 = fk1 * fac00(c, lay);
        fac200 = fk2 * fac00(c, lay);
        fac010 = fk0 * fac10(c, lay);
        fac110 = fk1 * fac10(c, lay);
        fac210 = fk2 * fac10(c, lay);
      } else if (specparm > 0.875_r) {
        p = -fs;
        p4 = POWI<4>(p);
        fk0 = p4;
        fk1 = 1 - p - 2.0_r * p4;
        fk2 = p + p4;
        fac000 = fk0 * fac00(c, lay);
        fac100 = fk1 * fac00(c, lay);
        fac200 = fk2 * fac00(c, lay);
        fac010 = fk0 * fac10(c, lay);
        fac110 = fk1 * fac10(c, lay);
        fac210 = fk2 * fac10(c, lay);
      } else {
        fac000 = (1.0_r - fs) * fac00(c, lay);
        fac010 = (1.0_r - fs) * fac10(c, lay);
        fac100 = fs * fac00(c, lay);
        fac110 = fs * fac10(c, lay);
      }
      if (specparm1 < 0.125_r) {
        p = fs1 - 1;
        p4 = POWI<4>(p);
        fk0 = p4;
        fk1 = 1 - p - 2.0_r * p4;
        fk2 = p + p4;
        fac001 = fk0 * fac01(c, lay);
        fac101 = fk1 * fac01(c, lay);
        fac201 = fk2 * fac01(c, lay);
        fac011 = fk0 * fac11(c, lay);
        fac111 = fk1 * fac11(c, lay);
        fac211 = fk2 * fac11(c, lay);
      } else if (specparm1 > 0.875_r) {
        p = -fs1;
        p4 = POWI<4>(p);
        fk0 = p4;
        fk1 = 1 - p - 2.0_r * p4;
        fk2 = p + p4;
        fac001 = fk0 * fac01(c, lay);
        fac101 = fk1 * fac01(c, lay);
        fac201 = fk2 * fac01(c, lay);
        fac011 = fk0 * fac11(c, lay);
        fac111 = fk1 * fac11(c, lay);
        fac211 = fk2 * fac11(c, lay);
      } else {
        fac001 = (1.0_r - fs1) * fac01(c, lay);
        fac011 = (1.0_r - fs1) * fac11(c, lay);
        fac101 = fs1 * fac01(c, lay);
        fac111 = fs1 * fac11(c, lay);
      }
      for (ig = 1; ig <= ng13; ++ig) {
        tauself = selffac(c, lay) * (selfref(inds, ig) + selffrac(c, lay)
            * (selfref(inds + 1, ig) - selfref(inds, ig)));
        taufor = forfac(c, lay) * (forref(indf, ig) + forfrac(c, lay) * (forref(indf + 1, ig) - forref(indf, ig)));
        co2m1 = ka_mco2(jmco2, indm, ig) + fmco2 * (ka_mco2(jmco2 + 1, indm, ig) - ka_mco2(jmco2, indm, ig));
        co2m2 = ka_mco2(jmco2, indm + 1, ig) + fmco2 * (ka_mco2(jmco2 + 1, indm + 1, ig)
            - ka_mco2(jmco2, indm + 1, ig));
        absco2 = co2m1 + minorfrac(c, lay) * (co2m2 - co2m1);
        com1 = ka_mco(jmco, indm, ig) + fmco * (ka_mco(jmco + 1, indm, ig) - ka_mco(jmco, indm, ig));
        com2 = ka_mco(jmco, indm + 1, ig) + fmco * (ka_mco(jmco + 1, indm + 1, ig) - ka_mco(jmco, indm + 1, ig));
        absco = com1 + minorfrac(c, lay) * (com2 - com1);
        if (specparm < 0.125_r) {
          tau_major = speccomb * (fac000 * absa(ind0, ig) + fac100 * absa(ind0 + 1, ig) + fac200 * absa(ind0 + 2, ig)
              + fac010 * absa(ind0 + 9, ig) + fac110 * absa(ind0 + 10, ig) + fac210 * absa(ind0 + 11, ig));
        } else if (specparm > 0.875_r) {
          tau_major = speccomb * (fac200 * absa(ind0 - 1, ig) + fac100 * absa(ind0, ig) + fac000 * absa(ind0 + 1, ig)
              + fac210 * absa(ind0 + 8, ig) + fac110 * absa(ind0 + 9, ig) + fac010 * absa(ind0 + 10, ig));
        } else {
          tau_major = speccomb * (fac000 * absa(ind0, ig) + fac100 * absa(ind0 + 1, ig) + fac010 * absa(ind0 + 9, ig)
              + fac110 * absa(ind0 + 10, ig));
        }
        if (specparm1 < 0.125_r) {
          tau_major1 = speccomb1 * (fac001 * absa(ind1, ig) + fac101 * absa(ind1 + 1, ig) + fac201
              * absa(ind1 + 2, ig) + fac011 * absa(ind1 + 9, ig) + fac111 * absa(ind1 + 10, ig) + fac211
              * absa(ind1 + 11, ig));
        } else if (specparm1 > 0.875_r) {
          tau_major1 = speccomb1 * (fac201 * absa(ind1 - 1, ig) + fac101 * absa(ind1, ig) + fac001
              * absa(ind1 + 1, ig) + fac211 * absa(ind1 + 8, ig) + fac111 * absa(ind1 + 9, ig) + fac011
              * absa(ind1 + 10, ig));
        } else {
          tau_major1 = speccomb1 * (fac001 * absa(ind1, ig) + fac101 * absa(ind1 + 1, ig) + fac011
              * absa(ind1 + 9, ig) + fac111 * absa(ind1 + 10, ig));
        }
        taug(c, lay, ig) = tau_major + tau_major1 + tauself + taufor + adjcolco2 * absco2 + colco(c, lay) * absco;
        fracs(c, lay, ig) = fracrefa(ig, jpl) + fpl * (fracrefa(ig, jpl + 1) - fracrefa(ig, jpl));
      }
    }
    for (lay = laytrop + 1; lay <= nlayers; ++lay) {
      indm = indminor(c, lay);
      for (ig = 1; ig <= ng13; ++ig) {
        abso3 = kb_mo3(indm, ig) + minorfrac(c, lay) * (kb_mo3(indm + 1, ig) - kb_mo3(indm, ig));
        taug(c, lay, ig) = colo3(c, lay) * abso3;
        fracs(c, lay, ig) = fracrefb(ig);
      }
    }
  }

  KOKKOS_FUNCTION void taugb14(int c) const {
    const int laytrop = ntrop(c);
    const auto& fracrefa = kg14.fracrefa;
    const auto& fracrefb = kg14.fracrefb;
    const auto& absa = kg14.absa;
    const auto& absb = kg14.absb;
    const auto& selfref = kg14.selfref;
    const auto& forref = kg14.forref;
    int lay, ind0, ind1, inds, indf, ig;
    Real tauself, taufor;
    for (lay = 1; lay <= laytrop; ++lay) {
      ind0 = ((jp(c, lay) - 1) * 5 + (jt(c, lay) - 1)) * nspa(14) + 1;
      ind1 = (jp(c, lay) * 5 + (jt1(c, lay) - 1)) * nspa(14) + 1;
      inds = indself(c, lay);
      indf = indfor(c, lay);
      for (ig = 1; ig <= ng14; ++ig) {
        tauself = selffac(c, lay) * (selfref(inds, ig) + selffrac(c, lay)
            * (selfref(inds + 1, ig) - selfref(inds, ig)));
        taufor = forfac(c, lay) * (forref(indf, ig) + forfrac(c, lay) * (forref(indf + 1, ig) - forref(indf, ig)));
        taug(c, lay, ig) = colco2(c, lay) * (fac00(c, lay) * absa(ind0, ig) + fac10(c, lay) * absa(ind0 + 1, ig)
            + fac01(c, lay) * absa(ind1, ig) + fac11(c, lay) * absa(ind1 + 1, ig)) + tauself + taufor;
        fracs(c, lay, ig) = fracrefa(ig);
      }
    }
    for (lay = laytrop + 1; lay <= nlayers; ++lay) {
      ind0 = ((jp(c, lay) - 13) * 5 + (jt(c, lay) - 1)) * nspb(14) + 1;
      ind1 = ((jp(c, lay) - 12) * 5 + (jt1(c, lay) - 1)) * nspb(14) + 1;
      for (ig = 1; ig <= ng14; ++ig) {
        taug(c, lay, ig) = colco2(c, lay) * (fac00(c, lay) * absb(ind0, ig) + fac10(c, lay) * absb(ind0 + 1, ig)
            + fac01(c, lay) * absb(ind1, ig) + fac11(c, lay) * absb(ind1 + 1, ig));
        fracs(c, lay, ig) = fracrefb(ig);
      }
    }
  }

  KOKKOS_FUNCTION void taugb15(int c) const {
    const int laytrop = ntrop(c);
    const auto& fracrefa = kg15.fracrefa;
    const auto& absa = kg15.absa;
    const auto& ka_mn2 = kg15.ka_mn2;
    const auto& selfref = kg15.selfref;
    const auto& forref = kg15.forref;
    int lay, ind0, ind1, inds, indf, indm, ig, js, js1, jmn2, jpl;
    Real speccomb, specparm, specmult, fs, speccomb1, specparm1, specmult1, fs1, speccomb_mn2, specparm_mn2,
        specmult_mn2, fmn2, speccomb_planck, specparm_planck, specmult_planck, fpl, p, p4, fk0, fk1, fk2, fac000,
        fac100, fac200, fac010, fac110, fac210, fac001, fac101, fac201, fac011, fac111, fac211, scalen2, tauself,
        taufor, n2m1, n2m2, taun2, refrat_planck_a, refrat_m_a, tau_major, tau_major1;
    refrat_planck_a = chi_mls(4, 1) / chi_mls(2, 1);
    refrat_m_a = chi_mls(4, 1) / chi_mls(2, 1);
    for (lay = 1; lay <= laytrop; ++lay) {
      speccomb = coln2o(c, lay) + rat_n2oco2(c, lay) * colco2(c, lay);
      specparm = coln2o(c, lay) / speccomb;
      if (specparm >= oneminus) specparm = oneminus;
      specmult = 8.0_r * (specparm);
      js = 1 + int(specmult);
      fs = frac(specmult);
      speccomb1 = coln2o(c, lay) + rat_n2oco2_1(c, lay) * colco2(c, lay);
      specparm1 = coln2o(c, lay) / speccomb1;
      if (specparm1 >= oneminus) specparm1 = oneminus;
      specmult1 = 8.0_r * (specparm1);
      js1 = 1 + int(specmult1);
      fs1 = frac(specmult1);
      speccomb_mn2 = coln2o(c, lay) + refrat_m_a * colco2(c, lay);
      specparm_mn2 = coln2o(c, lay) / speccomb_mn2;
      if (specparm_mn2 >= oneminus) specparm_mn2 = oneminus;
      specmult_mn2 = 8.0_r * specparm_mn2;
      jmn2 = 1 + int(specmult_mn2);
      fmn2 = frac(specmult_mn2);
      speccomb_planck = coln2o(c, lay) + refrat_planck_a * colco2(c, lay);
      specparm_planck = coln2o(c, lay) / speccomb_planck;
      if (specparm_planck >= oneminus) specparm_planck = oneminus;
      specmult_planck = 8.0_r * specparm_planck;
      jpl = 1 + int(specmult_planck);
      fpl = frac(specmult_planck);
      ind0 = ((jp(c, lay) - 1) * 5 + (jt(c, lay) - 1)) * nspa(15) + js;
      ind1 = (jp(c, lay) * 5 + (jt1(c, lay) - 1)) * nspa(15) + js1;
      inds = indself(c, lay);
      indf = indfor(c, lay);
      indm = indminor(c, lay);
      scalen2 = colbrd(c, lay) * scaleminor(c, lay);
      if (specparm < 0.125_r) {
        p = fs - 1;
        p4 = POWI<4>(p);
        fk0 = p4;
        fk1 = 1 - p - 2.0_r * p4;
        fk2 = p + p4;
        fac000 = fk0 * fac00(c, lay);
        fac100 = fk1 * fac00(c, lay);
        fac200 = fk2 * fac00(c, lay);
        fac010 = fk0 * fac10(c, lay);
        fac110 = fk1 * fac10(c, lay);
        fac210 = fk2 * fac10(c, lay);
      } else if (specparm > 0.875_r) {
        p = -fs;
        p4 = POWI<4>(p);
        fk0 = p4;
        fk1 = 1 - p - 2.0_r * p4;
        fk2 = p + p4;
        fac000 = fk0 * fac00(c, lay);
        fac100 = fk1 * fac00(c, lay);
        fac200 = fk2 * fac00(c, lay);
        fac010 = fk0 * fac10(c, lay);
        fac110 = fk1 * fac10(c, lay);
        fac210 = fk2 * fac10(c, lay);
      } else {
        fac000 = (1.0_r - fs) * fac00(c, lay);
        fac010 = (1.0_r - fs) * fac10(c, lay);
        fac100 = fs * fac00(c, lay);
        fac110 = fs * fac10(c, lay);
      }
      if (specparm1 < 0.125_r) {
        p = fs1 - 1;
        p4 = POWI<4>(p);
        fk0 = p4;
        fk1 = 1 - p - 2.0_r * p4;
        fk2 = p + p4;
        fac001 = fk0 * fac01(c, lay);
        fac101 = fk1 * fac01(c, lay);
        fac201 = fk2 * fac01(c, lay);
        fac011 = fk0 * fac11(c, lay);
        fac111 = fk1 * fac11(c, lay);
        fac211 = fk2 * fac11(c, lay);
      } else if (specparm1 > 0.875_r) {
        p = -fs1;
        p4 = POWI<4>(p);
        fk0 = p4;
        fk1 = 1 - p - 2.0_r * p4;
        fk2 = p + p4;
        fac001 = fk0 * fac01(c, lay);
        fac101 = fk1 * fac01(c, lay);
        fac201 = fk2 * fac01(c, lay);
        fac011 = fk0 * fac11(c, lay);
        fac111 = fk1 * fac11(c, lay);
        fac211 = fk2 * fac11(c, lay);
      } else {
        fac001 = (1.0_r - fs1) * fac01(c, lay);
        fac011 = (1.0_r - fs1) * fac11(c, lay);
        fac101 = fs1 * fac01(c, lay);
        fac111 = fs1 * fac11(c, lay);
      }
      for (ig = 1; ig <= ng15; ++ig) {
        tauself = selffac(c, lay) * (selfref(inds, ig) + selffrac(c, lay)
            * (selfref(inds + 1, ig) - selfref(inds, ig)));
        taufor = forfac(c, lay) * (forref(indf, ig) + forfrac(c, lay) * (forref(indf + 1, ig) - forref(indf, ig)));
        n2m1 = ka_mn2(jmn2, indm, ig) + fmn2 * (ka_mn2(jmn2 + 1, indm, ig) - ka_mn2(jmn2, indm, ig));
        n2m2 = ka_mn2(jmn2, indm + 1, ig) + fmn2 * (ka_mn2(jmn2 + 1, indm + 1, ig) - ka_mn2(jmn2, indm + 1, ig));
        taun2 = scalen2 * (n2m1 + minorfrac(c, lay) * (n2m2 - n2m1));
        if (specparm < 0.125_r) {
          tau_major = speccomb * (fac000 * absa(ind0, ig) + fac100 * absa(ind0 + 1, ig) + fac200 * absa(ind0 + 2, ig)
              + fac010 * absa(ind0 + 9, ig) + fac110 * absa(ind0 + 10, ig) + fac210 * absa(ind0 + 11, ig));
        } else if (specparm > 0.875_r) {
          tau_major = speccomb * (fac200 * absa(ind0 - 1, ig) + fac100 * absa(ind0, ig) + fac000 * absa(ind0 + 1, ig)
              + fac210 * absa(ind0 + 8, ig) + fac110 * absa(ind0 + 9, ig) + fac010 * absa(ind0 + 10, ig));
        } else {
          tau_major = speccomb * (fac000 * absa(ind0, ig) + fac100 * absa(ind0 + 1, ig) + fac010 * absa(ind0 + 9, ig)
              + fac110 * absa(ind0 + 10, ig));
        }
        if (specparm1 < 0.125_r) {
          tau_major1 = speccomb1 * (fac001 * absa(ind1, ig) + fac101 * absa(ind1 + 1, ig) + fac201
              * absa(ind1 + 2, ig) + fac011 * absa(ind1 + 9, ig) + fac111 * absa(ind1 + 10, ig) + fac211
              * absa(ind1 + 11, ig));
        } else if (specparm1 > 0.875_r) {
          tau_major1 = speccomb1 * (fac201 * absa(ind1 - 1, ig) + fac101 * absa(ind1, ig) + fac001
              * absa(ind1 + 1, ig) + fac211 * absa(ind1 + 8, ig) + fac111 * absa(ind1 + 9, ig) + fac011
              * absa(ind1 + 10, ig));
        } else {
          tau_major1 = speccomb1 * (fac001 * absa(ind1, ig) + fac101 * absa(ind1 + 1, ig) + fac011
              * absa(ind1 + 9, ig) + fac111 * absa(ind1 + 10, ig));
        }
        taug(c, lay, ig) = tau_major + tau_major1 + tauself + taufor + taun2;
        fracs(c, lay, ig) = fracrefa(ig, jpl) + fpl * (fracrefa(ig, jpl + 1) - fracrefa(ig, jpl));
      }
    }
    for (lay = laytrop + 1; lay <= nlayers; ++lay) {
      for (ig = 1; ig <= ng15; ++ig) {
        taug(c, lay, ig) = 0.0_r;
        fracs(c, lay, ig) = 0.0_r;
      }
    }
  }

  KOKKOS_FUNCTION void taugb16(int c) const {
    const int laytrop = ntrop(c);
    const auto& fracrefa = kg16.fracrefa;
    const auto& fracrefb = kg16.fracrefb;
    const auto& absa = kg16.absa;
    const auto& absb = kg16.absb;
    const auto& selfref = kg16.selfref;
    const auto& forref = kg16.forref;
    int lay, ind0, ind1, inds, indf, ig, js, js1, jpl;
    Real speccomb, specparm, specmult, fs, speccomb1, specparm1, specmult1, fs1, speccomb_planck, specparm_planck,
        specmult_planck, fpl, p, p4, fk0, fk1, fk2, fac000, fac100, fac200, fac010, fac110, fac210, fac001, fac101,
        fac201, fac011, fac111, fac211, tauself, taufor, refrat_planck_a, tau_major, tau_major1;
    refrat_planck_a = chi_mls(1, 6) / chi_mls(6, 6);
    for (lay = 1; lay <= laytrop; ++lay) {
      speccomb = colh2o(c, lay) + rat_h2och4(c, lay) * colch4(c, lay);
      specparm = colh2o(c, lay) / speccomb;
      if (specparm >= oneminus) specparm = oneminus;
      specmult = 8.0_r * (specparm);
      js = 1 + int(specmult);
      fs = frac(specmult);
      speccomb1 = colh2o(c, lay) + rat_h2och4_1(c, lay) * colch4(c, lay);
      specparm1 = colh2o(c, lay) / speccomb1;
      if (specparm1 >= oneminus) specparm1 = oneminus;
      specmult1 = 8.0_r * (specparm1);
      js1 = 1 + int(specmult1);
      fs1 = frac(specmult1);
      speccomb_planck = colh2o(c, lay) + refrat_planck_a * colch4(c, lay);
      specparm_planck = colh2o(c, lay) / speccomb_planck;
      if (specparm_planck >= oneminus) specparm_planck = oneminus;
      specmult_planck = 8.0_r * specparm_planck;
      jpl = 1 + int(specmult_planck);
      fpl = frac(specmult_planck);
      ind0 = ((jp(c, lay) - 1) * 5 + (jt(c, lay) - 1)) * nspa(16) + js;
      ind1 = (jp(c, lay) * 5 + (jt1(c, lay) - 1)) * nspa(16) + js1;
      inds = indself(c, lay);
      indf = indfor(c, lay);
      if (specparm < 0.125_r) {
        p = fs - 1;
        p4 = POWI<4>(p);
        fk0 = p4;
        fk1 = 1 - p - 2.0_r * p4;
        fk2 = p + p4;
        fac000 = fk0 * fac00(c, lay);
        fac100 = fk1 * fac00(c, lay);
        fac200 = fk2 * fac00(c, lay);
        fac010 = fk0 * fac10(c, lay);
        fac110 = fk1 * fac10(c, lay);
        fac210 = fk2 * fac10(c, lay);
      } else if (specparm > 0.875_r) {
        p = -fs;
        p4 = POWI<4>(p);
        fk0 = p4;
        fk1 = 1 - p - 2.0_r * p4;
        fk2 = p + p4;
        fac000 = fk0 * fac00(c, lay);
        fac100 = fk1 * fac00(c, lay);
        fac200 = fk2 * fac00(c, lay);
        fac010 = fk0 * fac10(c, lay);
        fac110 = fk1 * fac10(c, lay);
        fac210 = fk2 * fac10(c, lay);
      } else {
        fac000 = (1.0_r - fs) * fac00(c, lay);
        fac010 = (1.0_r - fs) * fac10(c, lay);
        fac100 = fs * fac00(c, lay);
        fac110 = fs * fac10(c, lay);
      }
      if (specparm1 < 0.125_r) {
        p = fs1 - 1;
        p4 = POWI<4>(p);
        fk0 = p4;
        fk1 = 1 - p - 2.0_r * p4;
        fk2 = p + p4;
        fac001 = fk0 * fac01(c, lay);
        fac101 = fk1 * fac01(c, lay);
        fac201 = fk2 * fac01(c, lay);
        fac011 = fk0 * fac11(c, lay);
        fac111 = fk1 * fac11(c, lay);
        fac211 = fk2 * fac11(c, lay);
      } else if (specparm1 > 0.875_r) {
        p = -fs1;
        p4 = POWI<4>(p);
        fk0 = p4;
        fk1 = 1 - p - 2.0_r * p4;
        fk2 = p + p4;
        fac001 = fk0 * fac01(c, lay);
        fac101 = fk1 * fac01(c, lay);
        fac201 = fk2 * fac01(c, lay);
        fac011 = fk0 * fac11(c, lay);
        fac111 = fk1 * fac11(c, lay);
        fac211 = fk2 * fac11(c, lay);
      } else {
        fac001 = (1.0_r - fs1) * fac01(c, lay);
        fac011 = (1.0_r - fs1) * fac11(c, lay);
        fac101 = fs1 * fac01(c, lay);
        fac111 = fs1 * fac11(c, lay);
      }
      for (ig = 1; ig <= ng16; ++ig) {
        tauself = selffac(c, lay) * (selfref(inds, ig) + selffrac(c, lay)
            * (selfref(inds + 1, ig) - selfref(inds, ig)));
        taufor = forfac(c, lay) * (forref(indf, ig) + forfrac(c, lay) * (forref(indf + 1, ig) - forref(indf, ig)));
        if (specparm < 0.125_r) {
          tau_major = speccomb * (fac000 * absa(ind0, ig) + fac100 * absa(ind0 + 1, ig) + fac200 * absa(ind0 + 2, ig)
              + fac010 * absa(ind0 + 9, ig) + fac110 * absa(ind0 + 10, ig) + fac210 * absa(ind0 + 11, ig));
        } else if (specparm > 0.875_r) {
          tau_major = speccomb * (fac200 * absa(ind0 - 1, ig) + fac100 * absa(ind0, ig) + fac000 * absa(ind0 + 1, ig)
              + fac210 * absa(ind0 + 8, ig) + fac110 * absa(ind0 + 9, ig) + fac010 * absa(ind0 + 10, ig));
        } else {
          tau_major = speccomb * (fac000 * absa(ind0, ig) + fac100 * absa(ind0 + 1, ig) + fac010 * absa(ind0 + 9, ig)
              + fac110 * absa(ind0 + 10, ig));
        }
        if (specparm1 < 0.125_r) {
          tau_major1 = speccomb1 * (fac001 * absa(ind1, ig) + fac101 * absa(ind1 + 1, ig) + fac201
              * absa(ind1 + 2, ig) + fac011 * absa(ind1 + 9, ig) + fac111 * absa(ind1 + 10, ig) + fac211
              * absa(ind1 + 11, ig));
        } else if (specparm1 > 0.875_r) {
          tau_major1 = speccomb1 * (fac201 * absa(ind1 - 1, ig) + fac101 * absa(ind1, ig) + fac001
              * absa(ind1 + 1, ig) + fac211 * absa(ind1 + 8, ig) + fac111 * absa(ind1 + 9, ig) + fac011
              * absa(ind1 + 10, ig));
        } else {
          tau_major1 = speccomb1 * (fac001 * absa(ind1, ig) + fac101 * absa(ind1 + 1, ig) + fac011
              * absa(ind1 + 9, ig) + fac111 * absa(ind1 + 10, ig));
        }
        taug(c, lay, ig) = tau_major + tau_major1 + tauself + taufor;
        fracs(c, lay, ig) = fracrefa(ig, jpl) + fpl * (fracrefa(ig, jpl + 1) - fracrefa(ig, jpl));
      }
    }
    for (lay = laytrop + 1; lay <= nlayers; ++lay) {
      ind0 = ((jp(c, lay) - 13) * 5 + (jt(c, lay) - 1)) * nspb(16) + 1;
      ind1 = ((jp(c, lay) - 12) * 5 + (jt1(c, lay) - 1)) * nspb(16) + 1;
      for (ig = 1; ig <= ng16; ++ig) {
        taug(c, lay, ig) = colch4(c, lay) * (fac00(c, lay) * absb(ind0, ig) + fac10(c, lay) * absb(ind0 + 1, ig)
            + fac01(c, lay) * absb(ind1, ig) + fac11(c, lay) * absb(ind1 + 1, ig));
        fracs(c, lay, ig) = fracrefb(ig);
      }
    }
  }
