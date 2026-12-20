// Gaseous optical depths of RRTMG's shortwave bands (taumol16..29 of module_ra_rrtmg_sw.F).
// Member functions of Shortwave, included inside the struct. For column c and every
// layer they set, for the g-points ig = 1..ng of the band only, the gaseous and
// Rayleigh optical depths ztaug and ztaur and the solar source zsflxzen(c, ig).

  KOKKOS_FUNCTION void taumol16(int c) const {
    const int laytrop = ntrop(c);
    const auto& absa = kg16.absa;
    const auto& absb = kg16.absb;
    const auto& forref = kg16.forref;
    const auto& selfref = kg16.selfref;
    const auto& sfluxref = kg16.sfluxref;
    const auto& rayl = kg16.rayl;
    const auto& layreffr = kg16.layreffr;
    const auto& strrat1 = kg16.strrat1;
    int ig, ind0, ind1, inds, indf, js, lay, laysolfr;
    Real fac000, fac001, fac010, fac011, fac100, fac101, fac110, fac111, fs, speccomb, specmult, specparm, tauray;
    for (lay = 1; lay <= laytrop; ++lay) {
      speccomb = colh2o(c, lay) + strrat1 * colch4(c, lay);
      specparm = colh2o(c, lay) / speccomb;
      if (specparm >= oneminus) specparm = oneminus;
      specmult = 8.0_r * (specparm);
      js = 1 + int(specmult);
      fs = frac(specmult);
      fac000 = (1.0_r - fs) * fac00(c, lay);
      fac010 = (1.0_r - fs) * fac10(c, lay);
      fac100 = fs * fac00(c, lay);
      fac110 = fs * fac10(c, lay);
      fac001 = (1.0_r - fs) * fac01(c, lay);
      fac011 = (1.0_r - fs) * fac11(c, lay);
      fac101 = fs * fac01(c, lay);
      fac111 = fs * fac11(c, lay);
      ind0 = ((jp(c, lay) - 1) * 5 + (jt(c, lay) - 1)) * nspa(16) + js;
      ind1 = (jp(c, lay) * 5 + (jt1(c, lay) - 1)) * nspa(16) + js;
      inds = indself(c, lay);
      indf = indfor(c, lay);
      tauray = colmol(c, lay) * rayl;
      for (ig = 1; ig <= ng16; ++ig) {
        ztaug(c, lay, ig) = speccomb * (fac000 * absa(ind0, ig) + fac100 * absa(ind0 + 1, ig) + fac010
            * absa(ind0 + 9, ig) + fac110 * absa(ind0 + 10, ig) + fac001 * absa(ind1, ig) + fac101
            * absa(ind1 + 1, ig) + fac011 * absa(ind1 + 9, ig) + fac111 * absa(ind1 + 10, ig)) + colh2o(c, lay)
            * (selffac(c, lay) * (selfref(inds, ig) + selffrac(c, lay) * (selfref(inds + 1, ig) - selfref(inds, ig)))
            + forfac(c, lay) * (forref(indf, ig) + forfrac(c, lay) * (forref(indf + 1, ig) - forref(indf, ig))));
        ztaur(c, lay, ig) = tauray;
      }
    }
    if (full_sun && laytrop == nlayers) {   // see full_sun
      for (ig = 1; ig <= ng16; ++ig) zsflxzen(c, ig) = sfluxref(ig);
    }
    laysolfr = nlayers;
    for (lay = laytrop + 1; lay <= nlayers; ++lay) {
      if (jp(c, lay - 1) < layreffr && jp(c, lay) >= layreffr) laysolfr = lay;
      ind0 = ((jp(c, lay) - 13) * 5 + (jt(c, lay) - 1)) * nspb(16) + 1;
      ind1 = ((jp(c, lay) - 12) * 5 + (jt1(c, lay) - 1)) * nspb(16) + 1;
      tauray = colmol(c, lay) * rayl;
      for (ig = 1; ig <= ng16; ++ig) {
        ztaug(c, lay, ig) = colch4(c, lay) * (fac00(c, lay) * absb(ind0, ig) + fac10(c, lay) * absb(ind0 + 1, ig)
            + fac01(c, lay) * absb(ind1, ig) + fac11(c, lay) * absb(ind1 + 1, ig));
        if (lay == laysolfr) zsflxzen(c, ig) = sfluxref(ig);
        ztaur(c, lay, ig) = tauray;
      }
    }
  }

  KOKKOS_FUNCTION void taumol17(int c) const {
    const int laytrop = ntrop(c);
    const auto& absa = kg17.absa;
    const auto& absb = kg17.absb;
    const auto& forref = kg17.forref;
    const auto& selfref = kg17.selfref;
    const auto& sfluxref = kg17.sfluxref;
    const auto& rayl = kg17.rayl;
    const auto& layreffr = kg17.layreffr;
    const auto& strrat = kg17.strrat;
    int ig, ind0, ind1, inds, indf, js, lay, laysolfr;
    Real fac000, fac001, fac010, fac011, fac100, fac101, fac110, fac111, fs, speccomb, specmult, specparm, tauray;
    for (lay = 1; lay <= laytrop; ++lay) {
      speccomb = colh2o(c, lay) + strrat * colco2(c, lay);
      specparm = colh2o(c, lay) / speccomb;
      if (specparm >= oneminus) specparm = oneminus;
      specmult = 8.0_r * (specparm);
      js = 1 + int(specmult);
      fs = frac(specmult);
      fac000 = (1.0_r - fs) * fac00(c, lay);
      fac010 = (1.0_r - fs) * fac10(c, lay);
      fac100 = fs * fac00(c, lay);
      fac110 = fs * fac10(c, lay);
      fac001 = (1.0_r - fs) * fac01(c, lay);
      fac011 = (1.0_r - fs) * fac11(c, lay);
      fac101 = fs * fac01(c, lay);
      fac111 = fs * fac11(c, lay);
      ind0 = ((jp(c, lay) - 1) * 5 + (jt(c, lay) - 1)) * nspa(17) + js;
      ind1 = (jp(c, lay) * 5 + (jt1(c, lay) - 1)) * nspa(17) + js;
      inds = indself(c, lay);
      indf = indfor(c, lay);
      tauray = colmol(c, lay) * rayl;
      for (ig = 1; ig <= ng17; ++ig) {
        ztaug(c, lay, ig) = speccomb * (fac000 * absa(ind0, ig) + fac100 * absa(ind0 + 1, ig) + fac010
            * absa(ind0 + 9, ig) + fac110 * absa(ind0 + 10, ig) + fac001 * absa(ind1, ig) + fac101
            * absa(ind1 + 1, ig) + fac011 * absa(ind1 + 9, ig) + fac111 * absa(ind1 + 10, ig)) + colh2o(c, lay)
            * (selffac(c, lay) * (selfref(inds, ig) + selffrac(c, lay) * (selfref(inds + 1, ig) - selfref(inds, ig)))
            + forfac(c, lay) * (forref(indf, ig) + forfrac(c, lay) * (forref(indf + 1, ig) - forref(indf, ig))));
        ztaur(c, lay, ig) = tauray;
      }
    }
    if (full_sun && laytrop == nlayers) {   // see full_sun
      speccomb = colh2o(c, nlayers) + strrat * colco2(c, nlayers);
      specmult = 4.0_r * Kokkos::min(colh2o(c, nlayers) / speccomb, oneminus);
      js = 1 + int(specmult);
      fs = frac(specmult);
      for (ig = 1; ig <= ng17; ++ig) zsflxzen(c, ig) = sfluxref(ig, js) + fs * (sfluxref(ig, js + 1) - sfluxref(ig, js));
    }
    laysolfr = nlayers;
    for (lay = laytrop + 1; lay <= nlayers; ++lay) {
      if (jp(c, lay - 1) < layreffr && jp(c, lay) >= layreffr) laysolfr = lay;
      speccomb = colh2o(c, lay) + strrat * colco2(c, lay);
      specparm = colh2o(c, lay) / speccomb;
      if (specparm >= oneminus) specparm = oneminus;
      specmult = 4.0_r * (specparm);
      js = 1 + int(specmult);
      fs = frac(specmult);
      fac000 = (1.0_r - fs) * fac00(c, lay);
      fac010 = (1.0_r - fs) * fac10(c, lay);
      fac100 = fs * fac00(c, lay);
      fac110 = fs * fac10(c, lay);
      fac001 = (1.0_r - fs) * fac01(c, lay);
      fac011 = (1.0_r - fs) * fac11(c, lay);
      fac101 = fs * fac01(c, lay);
      fac111 = fs * fac11(c, lay);
      ind0 = ((jp(c, lay) - 13) * 5 + (jt(c, lay) - 1)) * nspb(17) + js;
      ind1 = ((jp(c, lay) - 12) * 5 + (jt1(c, lay) - 1)) * nspb(17) + js;
      indf = indfor(c, lay);
      tauray = colmol(c, lay) * rayl;
      for (ig = 1; ig <= ng17; ++ig) {
        ztaug(c, lay, ig) = speccomb * (fac000 * absb(ind0, ig) + fac100 * absb(ind0 + 1, ig) + fac010
            * absb(ind0 + 5, ig) + fac110 * absb(ind0 + 6, ig) + fac001 * absb(ind1, ig) + fac101 * absb(ind1 + 1, ig)
            + fac011 * absb(ind1 + 5, ig) + fac111 * absb(ind1 + 6, ig)) + colh2o(c, lay) * forfac(c, lay)
            * (forref(indf, ig) + forfrac(c, lay) * (forref(indf + 1, ig) - forref(indf, ig)));
        if (lay == laysolfr) zsflxzen(c, ig) = sfluxref(ig, js) + fs * (sfluxref(ig, js + 1) - sfluxref(ig, js));
        ztaur(c, lay, ig) = tauray;
      }
    }
  }

  KOKKOS_FUNCTION void taumol18(int c) const {
    const int laytrop = ntrop(c);
    const auto& absa = kg18.absa;
    const auto& absb = kg18.absb;
    const auto& forref = kg18.forref;
    const auto& selfref = kg18.selfref;
    const auto& sfluxref = kg18.sfluxref;
    const auto& rayl = kg18.rayl;
    const auto& layreffr = kg18.layreffr;
    const auto& strrat = kg18.strrat;
    int ig, ind0, ind1, inds, indf, js, lay, laysolfr;
    Real fac000, fac001, fac010, fac011, fac100, fac101, fac110, fac111, fs, speccomb, specmult, specparm, tauray;
    laysolfr = laytrop;
    for (lay = 1; lay <= laytrop; ++lay) {
      if (lay < laytrop && jp(c, lay) < layreffr && jp(c, lay + 1) >= layreffr) laysolfr = Kokkos::min(lay + 1, laytrop);
      speccomb = colh2o(c, lay) + strrat * colch4(c, lay);
      specparm = colh2o(c, lay) / speccomb;
      if (specparm >= oneminus) specparm = oneminus;
      specmult = 8.0_r * (specparm);
      js = 1 + int(specmult);
      fs = frac(specmult);
      fac000 = (1.0_r - fs) * fac00(c, lay);
      fac010 = (1.0_r - fs) * fac10(c, lay);
      fac100 = fs * fac00(c, lay);
      fac110 = fs * fac10(c, lay);
      fac001 = (1.0_r - fs) * fac01(c, lay);
      fac011 = (1.0_r - fs) * fac11(c, lay);
      fac101 = fs * fac01(c, lay);
      fac111 = fs * fac11(c, lay);
      ind0 = ((jp(c, lay) - 1) * 5 + (jt(c, lay) - 1)) * nspa(18) + js;
      ind1 = (jp(c, lay) * 5 + (jt1(c, lay) - 1)) * nspa(18) + js;
      inds = indself(c, lay);
      indf = indfor(c, lay);
      tauray = colmol(c, lay) * rayl;
      for (ig = 1; ig <= ng18; ++ig) {
        ztaug(c, lay, ig) = speccomb * (fac000 * absa(ind0, ig) + fac100 * absa(ind0 + 1, ig) + fac010
            * absa(ind0 + 9, ig) + fac110 * absa(ind0 + 10, ig) + fac001 * absa(ind1, ig) + fac101
            * absa(ind1 + 1, ig) + fac011 * absa(ind1 + 9, ig) + fac111 * absa(ind1 + 10, ig)) + colh2o(c, lay)
            * (selffac(c, lay) * (selfref(inds, ig) + selffrac(c, lay) * (selfref(inds + 1, ig) - selfref(inds, ig)))
            + forfac(c, lay) * (forref(indf, ig) + forfrac(c, lay) * (forref(indf + 1, ig) - forref(indf, ig))));
        if (lay == laysolfr) zsflxzen(c, ig) = sfluxref(ig, js) + fs * (sfluxref(ig, js + 1) - sfluxref(ig, js));
        ztaur(c, lay, ig) = tauray;
      }
    }
    for (lay = laytrop + 1; lay <= nlayers; ++lay) {
      ind0 = ((jp(c, lay) - 13) * 5 + (jt(c, lay) - 1)) * nspb(18) + 1;
      ind1 = ((jp(c, lay) - 12) * 5 + (jt1(c, lay) - 1)) * nspb(18) + 1;
      tauray = colmol(c, lay) * rayl;
      for (ig = 1; ig <= ng18; ++ig) {
        ztaug(c, lay, ig) = colch4(c, lay) * (fac00(c, lay) * absb(ind0, ig) + fac10(c, lay) * absb(ind0 + 1, ig)
            + fac01(c, lay) * absb(ind1, ig) + fac11(c, lay) * absb(ind1 + 1, ig));
        ztaur(c, lay, ig) = tauray;
      }
    }
  }

  KOKKOS_FUNCTION void taumol19(int c) const {
    const int laytrop = ntrop(c);
    const auto& absa = kg19.absa;
    const auto& absb = kg19.absb;
    const auto& forref = kg19.forref;
    const auto& selfref = kg19.selfref;
    const auto& sfluxref = kg19.sfluxref;
    const auto& rayl = kg19.rayl;
    const auto& layreffr = kg19.layreffr;
    const auto& strrat = kg19.strrat;
    int ig, ind0, ind1, inds, indf, js, lay, laysolfr;
    Real fac000, fac001, fac010, fac011, fac100, fac101, fac110, fac111, fs, speccomb, specmult, specparm, tauray;
    laysolfr = laytrop;
    for (lay = 1; lay <= laytrop; ++lay) {
      if (lay < laytrop && jp(c, lay) < layreffr && jp(c, lay + 1) >= layreffr) laysolfr = Kokkos::min(lay + 1, laytrop);
      speccomb = colh2o(c, lay) + strrat * colco2(c, lay);
      specparm = colh2o(c, lay) / speccomb;
      if (specparm >= oneminus) specparm = oneminus;
      specmult = 8.0_r * (specparm);
      js = 1 + int(specmult);
      fs = frac(specmult);
      fac000 = (1.0_r - fs) * fac00(c, lay);
      fac010 = (1.0_r - fs) * fac10(c, lay);
      fac100 = fs * fac00(c, lay);
      fac110 = fs * fac10(c, lay);
      fac001 = (1.0_r - fs) * fac01(c, lay);
      fac011 = (1.0_r - fs) * fac11(c, lay);
      fac101 = fs * fac01(c, lay);
      fac111 = fs * fac11(c, lay);
      ind0 = ((jp(c, lay) - 1) * 5 + (jt(c, lay) - 1)) * nspa(19) + js;
      ind1 = (jp(c, lay) * 5 + (jt1(c, lay) - 1)) * nspa(19) + js;
      inds = indself(c, lay);
      indf = indfor(c, lay);
      tauray = colmol(c, lay) * rayl;
      for (ig = 1; ig <= ng19; ++ig) {
        ztaug(c, lay, ig) = speccomb * (fac000 * absa(ind0, ig) + fac100 * absa(ind0 + 1, ig) + fac010
            * absa(ind0 + 9, ig) + fac110 * absa(ind0 + 10, ig) + fac001 * absa(ind1, ig) + fac101
            * absa(ind1 + 1, ig) + fac011 * absa(ind1 + 9, ig) + fac111 * absa(ind1 + 10, ig)) + colh2o(c, lay)
            * (selffac(c, lay) * (selfref(inds, ig) + selffrac(c, lay) * (selfref(inds + 1, ig) - selfref(inds, ig)))
            + forfac(c, lay) * (forref(indf, ig) + forfrac(c, lay) * (forref(indf + 1, ig) - forref(indf, ig))));
        if (lay == laysolfr) zsflxzen(c, ig) = sfluxref(ig, js) + fs * (sfluxref(ig, js + 1) - sfluxref(ig, js));
        ztaur(c, lay, ig) = tauray;
      }
    }
    for (lay = laytrop + 1; lay <= nlayers; ++lay) {
      ind0 = ((jp(c, lay) - 13) * 5 + (jt(c, lay) - 1)) * nspb(19) + 1;
      ind1 = ((jp(c, lay) - 12) * 5 + (jt1(c, lay) - 1)) * nspb(19) + 1;
      tauray = colmol(c, lay) * rayl;
      for (ig = 1; ig <= ng19; ++ig) {
        ztaug(c, lay, ig) = colco2(c, lay) * (fac00(c, lay) * absb(ind0, ig) + fac10(c, lay) * absb(ind0 + 1, ig)
            + fac01(c, lay) * absb(ind1, ig) + fac11(c, lay) * absb(ind1 + 1, ig));
        ztaur(c, lay, ig) = tauray;
      }
    }
  }

  KOKKOS_FUNCTION void taumol20(int c) const {
    const int laytrop = ntrop(c);
    const auto& absa = kg20.absa;
    const auto& absb = kg20.absb;
    const auto& forref = kg20.forref;
    const auto& selfref = kg20.selfref;
    const auto& sfluxref = kg20.sfluxref;
    const auto& absch4 = kg20.absch4;
    const auto& rayl = kg20.rayl;
    const auto& layreffr = kg20.layreffr;
    int ig, ind0, ind1, inds, indf, lay, laysolfr;
    Real tauray;
    laysolfr = laytrop;
    for (lay = 1; lay <= laytrop; ++lay) {
      if (lay < laytrop && jp(c, lay) < layreffr && jp(c, lay + 1) >= layreffr) laysolfr = Kokkos::min(lay + 1, laytrop);
      ind0 = ((jp(c, lay) - 1) * 5 + (jt(c, lay) - 1)) * nspa(20) + 1;
      ind1 = (jp(c, lay) * 5 + (jt1(c, lay) - 1)) * nspa(20) + 1;
      inds = indself(c, lay);
      indf = indfor(c, lay);
      tauray = colmol(c, lay) * rayl;
      for (ig = 1; ig <= ng20; ++ig) {
        ztaug(c, lay, ig) = colh2o(c, lay) * ((fac00(c, lay) * absa(ind0, ig) + fac10(c, lay) * absa(ind0 + 1, ig)
            + fac01(c, lay) * absa(ind1, ig) + fac11(c, lay) * absa(ind1 + 1, ig)) + selffac(c, lay)
            * (selfref(inds, ig) + selffrac(c, lay) * (selfref(inds + 1, ig) - selfref(inds, ig))) + forfac(c, lay)
            * (forref(indf, ig) + forfrac(c, lay) * (forref(indf + 1, ig) - forref(indf, ig)))) + colch4(c, lay)
            * absch4(ig);
        ztaur(c, lay, ig) = tauray;
        if (lay == laysolfr) zsflxzen(c, ig) = sfluxref(ig);
      }
    }
    for (lay = laytrop + 1; lay <= nlayers; ++lay) {
      ind0 = ((jp(c, lay) - 13) * 5 + (jt(c, lay) - 1)) * nspb(20) + 1;
      ind1 = ((jp(c, lay) - 12) * 5 + (jt1(c, lay) - 1)) * nspb(20) + 1;
      indf = indfor(c, lay);
      tauray = colmol(c, lay) * rayl;
      for (ig = 1; ig <= ng20; ++ig) {
        ztaug(c, lay, ig) = colh2o(c, lay) * (fac00(c, lay) * absb(ind0, ig) + fac10(c, lay) * absb(ind0 + 1, ig)
            + fac01(c, lay) * absb(ind1, ig) + fac11(c, lay) * absb(ind1 + 1, ig) + forfac(c, lay)
            * (forref(indf, ig) + forfrac(c, lay) * (forref(indf + 1, ig) - forref(indf, ig)))) + colch4(c, lay)
            * absch4(ig);
        ztaur(c, lay, ig) = tauray;
      }
    }
  }

  KOKKOS_FUNCTION void taumol21(int c) const {
    const int laytrop = ntrop(c);
    const auto& absa = kg21.absa;
    const auto& absb = kg21.absb;
    const auto& forref = kg21.forref;
    const auto& selfref = kg21.selfref;
    const auto& sfluxref = kg21.sfluxref;
    const auto& rayl = kg21.rayl;
    const auto& layreffr = kg21.layreffr;
    const auto& strrat = kg21.strrat;
    int ig, ind0, ind1, inds, indf, js, lay, laysolfr;
    Real fac000, fac001, fac010, fac011, fac100, fac101, fac110, fac111, fs, speccomb, specmult, specparm, tauray;
    laysolfr = laytrop;
    for (lay = 1; lay <= laytrop; ++lay) {
      if (lay < laytrop && jp(c, lay) < layreffr && jp(c, lay + 1) >= layreffr) laysolfr = Kokkos::min(lay + 1, laytrop);
      speccomb = colh2o(c, lay) + strrat * colco2(c, lay);
      specparm = colh2o(c, lay) / speccomb;
      if (specparm >= oneminus) specparm = oneminus;
      specmult = 8.0_r * (specparm);
      js = 1 + int(specmult);
      fs = frac(specmult);
      fac000 = (1.0_r - fs) * fac00(c, lay);
      fac010 = (1.0_r - fs) * fac10(c, lay);
      fac100 = fs * fac00(c, lay);
      fac110 = fs * fac10(c, lay);
      fac001 = (1.0_r - fs) * fac01(c, lay);
      fac011 = (1.0_r - fs) * fac11(c, lay);
      fac101 = fs * fac01(c, lay);
      fac111 = fs * fac11(c, lay);
      ind0 = ((jp(c, lay) - 1) * 5 + (jt(c, lay) - 1)) * nspa(21) + js;
      ind1 = (jp(c, lay) * 5 + (jt1(c, lay) - 1)) * nspa(21) + js;
      inds = indself(c, lay);
      indf = indfor(c, lay);
      tauray = colmol(c, lay) * rayl;
      for (ig = 1; ig <= ng21; ++ig) {
        ztaug(c, lay, ig) = speccomb * (fac000 * absa(ind0, ig) + fac100 * absa(ind0 + 1, ig) + fac010
            * absa(ind0 + 9, ig) + fac110 * absa(ind0 + 10, ig) + fac001 * absa(ind1, ig) + fac101
            * absa(ind1 + 1, ig) + fac011 * absa(ind1 + 9, ig) + fac111 * absa(ind1 + 10, ig)) + colh2o(c, lay)
            * (selffac(c, lay) * (selfref(inds, ig) + selffrac(c, lay) * (selfref(inds + 1, ig) - selfref(inds, ig)))
            + forfac(c, lay) * (forref(indf, ig) + forfrac(c, lay) * (forref(indf + 1, ig) - forref(indf, ig))));
        if (lay == laysolfr) zsflxzen(c, ig) = sfluxref(ig, js) + fs * (sfluxref(ig, js + 1) - sfluxref(ig, js));
        ztaur(c, lay, ig) = tauray;
      }
    }
    for (lay = laytrop + 1; lay <= nlayers; ++lay) {
      speccomb = colh2o(c, lay) + strrat * colco2(c, lay);
      specparm = colh2o(c, lay) / speccomb;
      if (specparm >= oneminus) specparm = oneminus;
      specmult = 4.0_r * (specparm);
      js = 1 + int(specmult);
      fs = frac(specmult);
      fac000 = (1.0_r - fs) * fac00(c, lay);
      fac010 = (1.0_r - fs) * fac10(c, lay);
      fac100 = fs * fac00(c, lay);
      fac110 = fs * fac10(c, lay);
      fac001 = (1.0_r - fs) * fac01(c, lay);
      fac011 = (1.0_r - fs) * fac11(c, lay);
      fac101 = fs * fac01(c, lay);
      fac111 = fs * fac11(c, lay);
      ind0 = ((jp(c, lay) - 13) * 5 + (jt(c, lay) - 1)) * nspb(21) + js;
      ind1 = ((jp(c, lay) - 12) * 5 + (jt1(c, lay) - 1)) * nspb(21) + js;
      indf = indfor(c, lay);
      tauray = colmol(c, lay) * rayl;
      for (ig = 1; ig <= ng21; ++ig) {
        ztaug(c, lay, ig) = speccomb * (fac000 * absb(ind0, ig) + fac100 * absb(ind0 + 1, ig) + fac010
            * absb(ind0 + 5, ig) + fac110 * absb(ind0 + 6, ig) + fac001 * absb(ind1, ig) + fac101 * absb(ind1 + 1, ig)
            + fac011 * absb(ind1 + 5, ig) + fac111 * absb(ind1 + 6, ig)) + colh2o(c, lay) * forfac(c, lay)
            * (forref(indf, ig) + forfrac(c, lay) * (forref(indf + 1, ig) - forref(indf, ig)));
        ztaur(c, lay, ig) = tauray;
      }
    }
  }

  KOKKOS_FUNCTION void taumol22(int c) const {
    const int laytrop = ntrop(c);
    const auto& absa = kg22.absa;
    const auto& absb = kg22.absb;
    const auto& forref = kg22.forref;
    const auto& selfref = kg22.selfref;
    const auto& sfluxref = kg22.sfluxref;
    const auto& rayl = kg22.rayl;
    const auto& layreffr = kg22.layreffr;
    const auto& strrat = kg22.strrat;
    int ig, ind0, ind1, inds, indf, js, lay, laysolfr;
    Real fac000, fac001, fac010, fac011, fac100, fac101, fac110, fac111, fs, speccomb, specmult, specparm, tauray,
        o2adj, o2cont;
    o2adj = 1.6_r;
    laysolfr = laytrop;
    for (lay = 1; lay <= laytrop; ++lay) {
      if (lay < laytrop && jp(c, lay) < layreffr && jp(c, lay + 1) >= layreffr) laysolfr = Kokkos::min(lay + 1, laytrop);
      o2cont = 4.35e-4_r * colo2(c, lay) / (350.0_r * 2.0_r);
      speccomb = colh2o(c, lay) + o2adj * strrat * colo2(c, lay);
      specparm = colh2o(c, lay) / speccomb;
      if (specparm >= oneminus) specparm = oneminus;
      specmult = 8.0_r * (specparm);
      js = 1 + int(specmult);
      fs = frac(specmult);
      fac000 = (1.0_r - fs) * fac00(c, lay);
      fac010 = (1.0_r - fs) * fac10(c, lay);
      fac100 = fs * fac00(c, lay);
      fac110 = fs * fac10(c, lay);
      fac001 = (1.0_r - fs) * fac01(c, lay);
      fac011 = (1.0_r - fs) * fac11(c, lay);
      fac101 = fs * fac01(c, lay);
      fac111 = fs * fac11(c, lay);
      ind0 = ((jp(c, lay) - 1) * 5 + (jt(c, lay) - 1)) * nspa(22) + js;
      ind1 = (jp(c, lay) * 5 + (jt1(c, lay) - 1)) * nspa(22) + js;
      inds = indself(c, lay);
      indf = indfor(c, lay);
      tauray = colmol(c, lay) * rayl;
      for (ig = 1; ig <= ng22; ++ig) {
        ztaug(c, lay, ig) = speccomb * (fac000 * absa(ind0, ig) + fac100 * absa(ind0 + 1, ig) + fac010
            * absa(ind0 + 9, ig) + fac110 * absa(ind0 + 10, ig) + fac001 * absa(ind1, ig) + fac101
            * absa(ind1 + 1, ig) + fac011 * absa(ind1 + 9, ig) + fac111 * absa(ind1 + 10, ig)) + colh2o(c, lay)
            * (selffac(c, lay) * (selfref(inds, ig) + selffrac(c, lay) * (selfref(inds + 1, ig) - selfref(inds, ig)))
            + forfac(c, lay) * (forref(indf, ig) + forfrac(c, lay) * (forref(indf + 1, ig) - forref(indf, ig))))
            + o2cont;
        if (lay == laysolfr) zsflxzen(c, ig) = sfluxref(ig, js) + fs * (sfluxref(ig, js + 1) - sfluxref(ig, js));
        ztaur(c, lay, ig) = tauray;
      }
    }
    for (lay = laytrop + 1; lay <= nlayers; ++lay) {
      o2cont = 4.35e-4_r * colo2(c, lay) / (350.0_r * 2.0_r);
      ind0 = ((jp(c, lay) - 13) * 5 + (jt(c, lay) - 1)) * nspb(22) + 1;
      ind1 = ((jp(c, lay) - 12) * 5 + (jt1(c, lay) - 1)) * nspb(22) + 1;
      tauray = colmol(c, lay) * rayl;
      for (ig = 1; ig <= ng22; ++ig) {
        ztaug(c, lay, ig) = colo2(c, lay) * o2adj * (fac00(c, lay) * absb(ind0, ig) + fac10(c, lay)
            * absb(ind0 + 1, ig) + fac01(c, lay) * absb(ind1, ig) + fac11(c, lay) * absb(ind1 + 1, ig)) + o2cont;
        ztaur(c, lay, ig) = tauray;
      }
    }
  }

  KOKKOS_FUNCTION void taumol23(int c) const {
    const int laytrop = ntrop(c);
    const auto& absa = kg23.absa;
    const auto& forref = kg23.forref;
    const auto& selfref = kg23.selfref;
    const auto& sfluxref = kg23.sfluxref;
    const auto& rayl = kg23.rayl;
    const auto& layreffr = kg23.layreffr;
    const auto& givfac = kg23.givfac;
    int ig, ind0, ind1, inds, indf, lay, laysolfr;
    Real tauray;
    laysolfr = laytrop;
    for (lay = 1; lay <= laytrop; ++lay) {
      if (lay < laytrop && jp(c, lay) < layreffr && jp(c, lay + 1) >= layreffr) laysolfr = Kokkos::min(lay + 1, laytrop);
      ind0 = ((jp(c, lay) - 1) * 5 + (jt(c, lay) - 1)) * nspa(23) + 1;
      ind1 = (jp(c, lay) * 5 + (jt1(c, lay) - 1)) * nspa(23) + 1;
      inds = indself(c, lay);
      indf = indfor(c, lay);
      for (ig = 1; ig <= ng23; ++ig) {
        tauray = colmol(c, lay) * rayl(ig);
        ztaug(c, lay, ig) = colh2o(c, lay) * (givfac * (fac00(c, lay) * absa(ind0, ig) + fac10(c, lay)
            * absa(ind0 + 1, ig) + fac01(c, lay) * absa(ind1, ig) + fac11(c, lay) * absa(ind1 + 1, ig))
            + selffac(c, lay) * (selfref(inds, ig) + selffrac(c, lay) * (selfref(inds + 1, ig) - selfref(inds, ig)))
            + forfac(c, lay) * (forref(indf, ig) + forfrac(c, lay) * (forref(indf + 1, ig) - forref(indf, ig))));
        if (lay == laysolfr) zsflxzen(c, ig) = sfluxref(ig);
        ztaur(c, lay, ig) = tauray;
      }
    }
    for (lay = laytrop + 1; lay <= nlayers; ++lay) {
      for (ig = 1; ig <= ng23; ++ig) {
        ztaug(c, lay, ig) = 0.0_r;
        ztaur(c, lay, ig) = colmol(c, lay) * rayl(ig);
      }
    }
  }

  KOKKOS_FUNCTION void taumol24(int c) const {
    const int laytrop = ntrop(c);
    const auto& absa = kg24.absa;
    const auto& absb = kg24.absb;
    const auto& forref = kg24.forref;
    const auto& selfref = kg24.selfref;
    const auto& sfluxref = kg24.sfluxref;
    const auto& abso3a = kg24.abso3a;
    const auto& abso3b = kg24.abso3b;
    const auto& rayla = kg24.rayla;
    const auto& raylb = kg24.raylb;
    const auto& layreffr = kg24.layreffr;
    const auto& strrat = kg24.strrat;
    int ig, ind0, ind1, inds, indf, js, lay, laysolfr;
    Real fac000, fac001, fac010, fac011, fac100, fac101, fac110, fac111, fs, speccomb, specmult, specparm, tauray;
    laysolfr = laytrop;
    for (lay = 1; lay <= laytrop; ++lay) {
      if (lay < laytrop && jp(c, lay) < layreffr && jp(c, lay + 1) >= layreffr) laysolfr = Kokkos::min(lay + 1, laytrop);
      speccomb = colh2o(c, lay) + strrat * colo2(c, lay);
      specparm = colh2o(c, lay) / speccomb;
      if (specparm >= oneminus) specparm = oneminus;
      specmult = 8.0_r * (specparm);
      js = 1 + int(specmult);
      fs = frac(specmult);
      fac000 = (1.0_r - fs) * fac00(c, lay);
      fac010 = (1.0_r - fs) * fac10(c, lay);
      fac100 = fs * fac00(c, lay);
      fac110 = fs * fac10(c, lay);
      fac001 = (1.0_r - fs) * fac01(c, lay);
      fac011 = (1.0_r - fs) * fac11(c, lay);
      fac101 = fs * fac01(c, lay);
      fac111 = fs * fac11(c, lay);
      ind0 = ((jp(c, lay) - 1) * 5 + (jt(c, lay) - 1)) * nspa(24) + js;
      ind1 = (jp(c, lay) * 5 + (jt1(c, lay) - 1)) * nspa(24) + js;
      inds = indself(c, lay);
      indf = indfor(c, lay);
      for (ig = 1; ig <= ng24; ++ig) {
        tauray = colmol(c, lay) * (rayla(ig, js) + fs * (rayla(ig, js + 1) - rayla(ig, js)));
        ztaug(c, lay, ig) = speccomb * (fac000 * absa(ind0, ig) + fac100 * absa(ind0 + 1, ig) + fac010
            * absa(ind0 + 9, ig) + fac110 * absa(ind0 + 10, ig) + fac001 * absa(ind1, ig) + fac101
            * absa(ind1 + 1, ig) + fac011 * absa(ind1 + 9, ig) + fac111 * absa(ind1 + 10, ig)) + colo3(c, lay)
            * abso3a(ig) + colh2o(c, lay) * (selffac(c, lay)
            * (selfref(inds, ig) + selffrac(c, lay) * (selfref(inds + 1, ig) - selfref(inds, ig))) + forfac(c, lay)
            * (forref(indf, ig) + forfrac(c, lay) * (forref(indf + 1, ig) - forref(indf, ig))));
        if (lay == laysolfr) zsflxzen(c, ig) = sfluxref(ig, js) + fs * (sfluxref(ig, js + 1) - sfluxref(ig, js));
        ztaur(c, lay, ig) = tauray;
      }
    }
    for (lay = laytrop + 1; lay <= nlayers; ++lay) {
      ind0 = ((jp(c, lay) - 13) * 5 + (jt(c, lay) - 1)) * nspb(24) + 1;
      ind1 = ((jp(c, lay) - 12) * 5 + (jt1(c, lay) - 1)) * nspb(24) + 1;
      for (ig = 1; ig <= ng24; ++ig) {
        tauray = colmol(c, lay) * raylb(ig);
        ztaug(c, lay, ig) = colo2(c, lay) * (fac00(c, lay) * absb(ind0, ig) + fac10(c, lay) * absb(ind0 + 1, ig)
            + fac01(c, lay) * absb(ind1, ig) + fac11(c, lay) * absb(ind1 + 1, ig)) + colo3(c, lay) * abso3b(ig);
        ztaur(c, lay, ig) = tauray;
      }
    }
  }

  KOKKOS_FUNCTION void taumol25(int c) const {
    const int laytrop = ntrop(c);
    const auto& absa = kg25.absa;
    const auto& sfluxref = kg25.sfluxref;
    const auto& abso3a = kg25.abso3a;
    const auto& abso3b = kg25.abso3b;
    const auto& rayl = kg25.rayl;
    const auto& layreffr = kg25.layreffr;
    int ig, ind0, ind1, lay, laysolfr;
    Real tauray;
    laysolfr = laytrop;
    for (lay = 1; lay <= laytrop; ++lay) {
      if (lay < laytrop && jp(c, lay) < layreffr && jp(c, lay + 1) >= layreffr) laysolfr = Kokkos::min(lay + 1, laytrop);
      ind0 = ((jp(c, lay) - 1) * 5 + (jt(c, lay) - 1)) * nspa(25) + 1;
      ind1 = (jp(c, lay) * 5 + (jt1(c, lay) - 1)) * nspa(25) + 1;
      for (ig = 1; ig <= ng25; ++ig) {
        tauray = colmol(c, lay) * rayl(ig);
        ztaug(c, lay, ig) = colh2o(c, lay) * (fac00(c, lay) * absa(ind0, ig) + fac10(c, lay) * absa(ind0 + 1, ig)
            + fac01(c, lay) * absa(ind1, ig) + fac11(c, lay) * absa(ind1 + 1, ig)) + colo3(c, lay) * abso3a(ig);
        if (lay == laysolfr) zsflxzen(c, ig) = sfluxref(ig);
        ztaur(c, lay, ig) = tauray;
      }
    }
    for (lay = laytrop + 1; lay <= nlayers; ++lay) {
      for (ig = 1; ig <= ng25; ++ig) {
        tauray = colmol(c, lay) * rayl(ig);
        ztaug(c, lay, ig) = colo3(c, lay) * abso3b(ig);
        ztaur(c, lay, ig) = tauray;
      }
    }
  }

  KOKKOS_FUNCTION void taumol26(int c) const {
    const int laytrop = ntrop(c);
    const auto& sfluxref = kg26.sfluxref;
    const auto& rayl = kg26.rayl;
    int ig, lay, laysolfr;
    laysolfr = laytrop;
    for (lay = 1; lay <= laytrop; ++lay) {
      for (ig = 1; ig <= ng26; ++ig) {
        if (lay == laysolfr) zsflxzen(c, ig) = sfluxref(ig);
        ztaug(c, lay, ig) = 0.0_r;
        ztaur(c, lay, ig) = colmol(c, lay) * rayl(ig);
      }
    }
    for (lay = laytrop + 1; lay <= nlayers; ++lay) {
      for (ig = 1; ig <= ng26; ++ig) {
        ztaug(c, lay, ig) = 0.0_r;
        ztaur(c, lay, ig) = colmol(c, lay) * rayl(ig);
      }
    }
  }

  KOKKOS_FUNCTION void taumol27(int c) const {
    const int laytrop = ntrop(c);
    const auto& absa = kg27.absa;
    const auto& absb = kg27.absb;
    const auto& sfluxref = kg27.sfluxref;
    const auto& rayl = kg27.rayl;
    const auto& layreffr = kg27.layreffr;
    const auto& scalekur = kg27.scalekur;
    int ig, ind0, ind1, lay, laysolfr;
    Real tauray;
    for (lay = 1; lay <= laytrop; ++lay) {
      ind0 = ((jp(c, lay) - 1) * 5 + (jt(c, lay) - 1)) * nspa(27) + 1;
      ind1 = (jp(c, lay) * 5 + (jt1(c, lay) - 1)) * nspa(27) + 1;
      for (ig = 1; ig <= ng27; ++ig) {
        tauray = colmol(c, lay) * rayl(ig);
        ztaug(c, lay, ig) = colo3(c, lay) * (fac00(c, lay) * absa(ind0, ig) + fac10(c, lay) * absa(ind0 + 1, ig)
            + fac01(c, lay) * absa(ind1, ig) + fac11(c, lay) * absa(ind1 + 1, ig));
        ztaur(c, lay, ig) = tauray;
      }
    }
    if (full_sun && laytrop == nlayers) {   // see full_sun
      for (ig = 1; ig <= ng27; ++ig) zsflxzen(c, ig) = scalekur * sfluxref(ig);
    }
    laysolfr = nlayers;
    for (lay = laytrop + 1; lay <= nlayers; ++lay) {
      if (jp(c, lay - 1) < layreffr && jp(c, lay) >= layreffr) laysolfr = lay;
      ind0 = ((jp(c, lay) - 13) * 5 + (jt(c, lay) - 1)) * nspb(27) + 1;
      ind1 = ((jp(c, lay) - 12) * 5 + (jt1(c, lay) - 1)) * nspb(27) + 1;
      for (ig = 1; ig <= ng27; ++ig) {
        tauray = colmol(c, lay) * rayl(ig);
        ztaug(c, lay, ig) = colo3(c, lay) * (fac00(c, lay) * absb(ind0, ig) + fac10(c, lay) * absb(ind0 + 1, ig)
            + fac01(c, lay) * absb(ind1, ig) + fac11(c, lay) * absb(ind1 + 1, ig));
        if (lay == laysolfr) zsflxzen(c, ig) = scalekur * sfluxref(ig);
        ztaur(c, lay, ig) = tauray;
      }
    }
  }

  KOKKOS_FUNCTION void taumol28(int c) const {
    const int laytrop = ntrop(c);
    const auto& absa = kg28.absa;
    const auto& absb = kg28.absb;
    const auto& sfluxref = kg28.sfluxref;
    const auto& rayl = kg28.rayl;
    const auto& layreffr = kg28.layreffr;
    const auto& strrat = kg28.strrat;
    int ig, ind0, ind1, js, lay, laysolfr;
    Real fac000, fac001, fac010, fac011, fac100, fac101, fac110, fac111, fs, speccomb, specmult, specparm, tauray;
    for (lay = 1; lay <= laytrop; ++lay) {
      speccomb = colo3(c, lay) + strrat * colo2(c, lay);
      specparm = colo3(c, lay) / speccomb;
      if (specparm >= oneminus) specparm = oneminus;
      specmult = 8.0_r * (specparm);
      js = 1 + int(specmult);
      fs = frac(specmult);
      fac000 = (1.0_r - fs) * fac00(c, lay);
      fac010 = (1.0_r - fs) * fac10(c, lay);
      fac100 = fs * fac00(c, lay);
      fac110 = fs * fac10(c, lay);
      fac001 = (1.0_r - fs) * fac01(c, lay);
      fac011 = (1.0_r - fs) * fac11(c, lay);
      fac101 = fs * fac01(c, lay);
      fac111 = fs * fac11(c, lay);
      ind0 = ((jp(c, lay) - 1) * 5 + (jt(c, lay) - 1)) * nspa(28) + js;
      ind1 = (jp(c, lay) * 5 + (jt1(c, lay) - 1)) * nspa(28) + js;
      tauray = colmol(c, lay) * rayl;
      for (ig = 1; ig <= ng28; ++ig) {
        ztaug(c, lay, ig) = speccomb * (fac000 * absa(ind0, ig) + fac100 * absa(ind0 + 1, ig) + fac010
            * absa(ind0 + 9, ig) + fac110 * absa(ind0 + 10, ig) + fac001 * absa(ind1, ig) + fac101
            * absa(ind1 + 1, ig) + fac011 * absa(ind1 + 9, ig) + fac111 * absa(ind1 + 10, ig));
        ztaur(c, lay, ig) = tauray;
      }
    }
    if (full_sun && laytrop == nlayers) {   // see full_sun
      speccomb = colo3(c, nlayers) + strrat * colo2(c, nlayers);
      specmult = 4.0_r * Kokkos::min(colo3(c, nlayers) / speccomb, oneminus);
      js = 1 + int(specmult);
      fs = frac(specmult);
      for (ig = 1; ig <= ng28; ++ig) zsflxzen(c, ig) = sfluxref(ig, js) + fs * (sfluxref(ig, js + 1) - sfluxref(ig, js));
    }
    laysolfr = nlayers;
    for (lay = laytrop + 1; lay <= nlayers; ++lay) {
      if (jp(c, lay - 1) < layreffr && jp(c, lay) >= layreffr) laysolfr = lay;
      speccomb = colo3(c, lay) + strrat * colo2(c, lay);
      specparm = colo3(c, lay) / speccomb;
      if (specparm >= oneminus) specparm = oneminus;
      specmult = 4.0_r * (specparm);
      js = 1 + int(specmult);
      fs = frac(specmult);
      fac000 = (1.0_r - fs) * fac00(c, lay);
      fac010 = (1.0_r - fs) * fac10(c, lay);
      fac100 = fs * fac00(c, lay);
      fac110 = fs * fac10(c, lay);
      fac001 = (1.0_r - fs) * fac01(c, lay);
      fac011 = (1.0_r - fs) * fac11(c, lay);
      fac101 = fs * fac01(c, lay);
      fac111 = fs * fac11(c, lay);
      ind0 = ((jp(c, lay) - 13) * 5 + (jt(c, lay) - 1)) * nspb(28) + js;
      ind1 = ((jp(c, lay) - 12) * 5 + (jt1(c, lay) - 1)) * nspb(28) + js;
      tauray = colmol(c, lay) * rayl;
      for (ig = 1; ig <= ng28; ++ig) {
        ztaug(c, lay, ig) = speccomb * (fac000 * absb(ind0, ig) + fac100 * absb(ind0 + 1, ig) + fac010
            * absb(ind0 + 5, ig) + fac110 * absb(ind0 + 6, ig) + fac001 * absb(ind1, ig) + fac101 * absb(ind1 + 1, ig)
            + fac011 * absb(ind1 + 5, ig) + fac111 * absb(ind1 + 6, ig));
        if (lay == laysolfr) zsflxzen(c, ig) = sfluxref(ig, js) + fs * (sfluxref(ig, js + 1) - sfluxref(ig, js));
        ztaur(c, lay, ig) = tauray;
      }
    }
  }

  KOKKOS_FUNCTION void taumol29(int c) const {
    const int laytrop = ntrop(c);
    const auto& absa = kg29.absa;
    const auto& absb = kg29.absb;
    const auto& forref = kg29.forref;
    const auto& selfref = kg29.selfref;
    const auto& sfluxref = kg29.sfluxref;
    const auto& absh2o = kg29.absh2o;
    const auto& absco2 = kg29.absco2;
    const auto& rayl = kg29.rayl;
    const auto& layreffr = kg29.layreffr;
    int ig, ind0, ind1, inds, indf, lay, laysolfr;
    Real tauray;
    for (lay = 1; lay <= laytrop; ++lay) {
      ind0 = ((jp(c, lay) - 1) * 5 + (jt(c, lay) - 1)) * nspa(29) + 1;
      ind1 = (jp(c, lay) * 5 + (jt1(c, lay) - 1)) * nspa(29) + 1;
      inds = indself(c, lay);
      indf = indfor(c, lay);
      tauray = colmol(c, lay) * rayl;
      for (ig = 1; ig <= ng29; ++ig) {
        ztaug(c, lay, ig) = colh2o(c, lay) * ((fac00(c, lay) * absa(ind0, ig) + fac10(c, lay) * absa(ind0 + 1, ig)
            + fac01(c, lay) * absa(ind1, ig) + fac11(c, lay) * absa(ind1 + 1, ig)) + selffac(c, lay)
            * (selfref(inds, ig) + selffrac(c, lay) * (selfref(inds + 1, ig) - selfref(inds, ig))) + forfac(c, lay)
            * (forref(indf, ig) + forfrac(c, lay) * (forref(indf + 1, ig) - forref(indf, ig)))) + colco2(c, lay)
            * absco2(ig);
        ztaur(c, lay, ig) = tauray;
      }
    }
    if (full_sun && laytrop == nlayers) {   // see full_sun
      for (ig = 1; ig <= ng29; ++ig) zsflxzen(c, ig) = sfluxref(ig);
    }
    laysolfr = nlayers;
    for (lay = laytrop + 1; lay <= nlayers; ++lay) {
      if (jp(c, lay - 1) < layreffr && jp(c, lay) >= layreffr) laysolfr = lay;
      ind0 = ((jp(c, lay) - 13) * 5 + (jt(c, lay) - 1)) * nspb(29) + 1;
      ind1 = ((jp(c, lay) - 12) * 5 + (jt1(c, lay) - 1)) * nspb(29) + 1;
      tauray = colmol(c, lay) * rayl;
      for (ig = 1; ig <= ng29; ++ig) {
        ztaug(c, lay, ig) = colco2(c, lay) * (fac00(c, lay) * absb(ind0, ig) + fac10(c, lay) * absb(ind0 + 1, ig)
            + fac01(c, lay) * absb(ind1, ig) + fac11(c, lay) * absb(ind1 + 1, ig)) + colh2o(c, lay) * absh2o(ig);
        if (lay == laysolfr) zsflxzen(c, ig) = sfluxref(ig);
        ztaur(c, lay, ig) = tauray;
      }
    }
  }
