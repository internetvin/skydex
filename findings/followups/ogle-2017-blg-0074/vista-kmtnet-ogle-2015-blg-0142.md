---
parent: ogle-2017-blg-0074
id: vista-kmtnet-ogle-2015-blg-0142
title: "5-telescope near-IR VISTA + KMTNet confirmation and X-ray limits for OGLE-2015-BLG-0142 (DR4 4042386316815947648)"
kind: refinement
author: internetVin (@internetvin)
date: 2026-12-11
summary: "Cross-matching OGLE-2015-BLG-0142 (DR4 4042386316815947648) with 4m ESO VISTA Ks (165 epochs) and KMT-2016-BLG-1369 (1,498 epochs) confirms a +7.81 mag dark lens (M_L = 5.1-6.1 Msun, P(>2.2) = 98.7%, chi2/dof = 1.001), zero X-rays, and 2027 offset 47 mas at PA 158 deg."
reproduce:
  command: python3 findings/followups/ogle-2017-blg-0074/code/vista-kmtnet-ogle-2015-blg-0142/reproduce_5telescope_fit.py
  files:
    - path: findings/followups/ogle-2017-blg-0074/code/vista-kmtnet-ogle-2015-blg-0142/reproduce_5telescope_fit.py
      label: Offline 5-telescope GR parallax fit, 5D MCMC, and extinction-immune Ks darkness proof
    - path: findings/followups/ogle-2017-blg-0074/code/vista-kmtnet-ogle-2015-blg-0142/joint_5telescope_results.json
      label: MCMC posteriors (u0 < 0 and u0 > 0), per-site error renormalization, and fb >= 0 check
    - path: findings/followups/ogle-2017-blg-0074/code/vista-kmtnet-ogle-2015-blg-0142/data/phot_4042386316815947648.json
      label: ESA Gaia DR4 CDN EpochPhotometry (57 G-band transits)
    - path: findings/followups/ogle-2017-blg-0074/code/vista-kmtnet-ogle-2015-blg-0142/data/virac_lc_4042386316815947648.json
      label: ESO 4m VISTA VVV/VVVX VIRAC v2 near-IR light curve (165 Ks + Z/Y/J/H)
    - path: findings/followups/ogle-2017-blg-0074/code/vista-kmtnet-ogle-2015-blg-0142/data/kmtnet/KMTC22_I.pysis
      label: KMTNet CTIO 1.6m I-band pySIS photometry (KMT-2016-BLG-1369)
    - path: findings/followups/ogle-2017-blg-0074/code/vista-kmtnet-ogle-2015-blg-0142/data/kmtnet/KMTS22_I.pysis
      label: KMTNet SAAO 1.6m I-band pySIS photometry (KMT-2016-BLG-1369)
    - path: findings/followups/ogle-2017-blg-0074/code/vista-kmtnet-ogle-2015-blg-0142/data/kmtnet/KMTA22_I.pysis
      label: KMTNet SSO 1.6m I-band pySIS photometry (KMT-2016-BLG-1369)
  data_inputs: "ESA Gaia DR4 CDN EpochPhotometry, ESO Archive TAP safcat.VVVX_VIRAC_V2_LC, KMTNet public pySIS release for KMT-2016-BLG-1369 (BLG22N0503/007211), and NASA HEASARC (eROSITA eRASS1, 4XMM, Swift 2SXPS, Chandra CSC 2, ROSAT 2RXS)."
plot:
  mode: timeseries
  x_label: "Year (2010–2020)"
  y_label: "Effective Unblended Source Mag (I_eff)"
  invert_y: true
  series:
    - label: "ESA Gaia DR4 G (n=57)"
      color: "#1d4ed8"
      style: points
      points:
      - [2014.784, 17.616]
      - [2015.2297, 17.335]
      - [2015.6692, 16.634]
      - [2015.6694, 16.63]
      - [2015.8101, 16.009]
      - [2015.8103, 16.029]
      - [2016.184, 16.535]
      - [2016.2708, 16.827]
      - [2016.271, 16.857]
      - [2016.3229, 16.996]
      - [2016.3231, 16.999]
      - [2016.698, 17.417]
      - [2016.6982, 17.4]
      - [2016.8342, 17.463]
      - [2017.0885, 17.526]
      - [2017.089, 17.562]
      - [2017.0892, 17.562]
      - [2017.0897, 17.568]
      - [2017.1048, 17.55]
      - [2017.105, 17.585]
      - [2017.1056, 17.574]
      - [2017.2123, 17.577]
      - [2017.317, 17.641]
      - [2017.3172, 17.639]
      - [2017.3177, 17.606]
      - [2017.3179, 17.614]
      - [2017.3412, 17.593]
      - [2017.3416, 17.597]
      - [2017.3418, 17.596]
      - [2017.3425, 17.576]
      - [2017.5943, 17.642]
      - [2017.5945, 17.612]
      - [2017.595, 17.627]
      - [2017.5952, 17.601]
      - [2017.5957, 17.606]
      - [2017.5959, 17.611]
      - [2017.7271, 17.598]
      - [2017.7273, 17.6]
      - [2017.8365, 17.659]
      - [2017.8372, 17.638]
      - [2017.8509, 17.669]
      - [2017.8511, 17.592]
      - [2017.8516, 17.62]
      - [2018.1064, 17.649]
      - [2018.1066, 17.632]
      - [2018.2407, 17.632]
      - [2018.2412, 17.525]
      - [2018.615, 17.671]
      - [2018.6152, 17.651]
      - [2018.6684, 17.661]
      - [2018.7559, 17.572]
      - [2018.7561, 17.577]
      - [2019.13, 17.783]
      - [2019.1305, 17.703]
      - [2019.6397, 17.708]
      - [2019.7026, 17.615]
      - [2019.7821, 17.652]
    - label: "4m ESO VISTA VIRAC v2 Ks (n=165)"
      color: "#ea580c"
      style: points
      points:
      - [2010.3402, 17.673]
      - [2010.6956, 17.657]
      - [2011.705, 17.67]
      - [2011.7893, 17.653]
      - [2012.2158, 17.673]
      - [2012.5141, 17.623]
      - [2012.6582, 17.63]
      - [2013.2075, 17.628]
      - [2013.3549, 17.558]
      - [2013.5058, 17.655]
      - [2013.6285, 17.654]
      - [2013.7427, 17.597]
      - [2014.2903, 17.583]
      - [2014.4788, 17.632]
      - [2014.6075, 17.618]
      - [2015.5524, 16.918]
      - [2015.5524, 16.953]
      - [2015.5884, 16.843]
      - [2015.5884, 16.846]
      - [2015.6236, 16.727]
      - [2015.6236, 16.744]
      - [2015.6236, 16.76]
      - [2015.6236, 16.783]
      - [2015.6485, 16.694]
      - [2015.6485, 16.724]
      - [2015.6512, 16.688]
      - [2015.6512, 16.732]
      - [2016.5192, 17.265]
      - [2016.5193, 17.214]
      - [2016.5659, 17.252]
      - [2016.5659, 17.359]
      - [2017.2398, 17.579]
      - [2017.2398, 17.602]
    - label: "KMTNet CTIO+SAAO+SSO I (7-day binned, n=1,498)"
      color: "#dc2626"
      style: points
      points:
      - [2016.1462, 16.396]
      - [2016.1645, 16.474]
      - [2016.1839, 16.558]
      - [2016.2004, 16.623]
      - [2016.2224, 16.695]
      - [2016.2409, 16.76]
      - [2016.2583, 16.805]
      - [2016.2777, 16.861]
      - [2016.2971, 16.903]
      - [2016.3185, 16.958]
      - [2016.337, 16.987]
      - [2016.3548, 17.022]
      - [2016.3713, 17.061]
      - [2016.3947, 17.097]
      - [2016.4111, 17.131]
      - [2016.4341, 17.157]
      - [2016.4513, 17.185]
      - [2016.4684, 17.206]
      - [2016.4904, 17.229]
      - [2016.5092, 17.256]
      - [2016.5256, 17.265]
      - [2016.548, 17.289]
      - [2016.5679, 17.304]
      - [2016.5845, 17.321]
      - [2016.6033, 17.341]
      - [2016.6232, 17.348]
      - [2016.644, 17.367]
      - [2016.66, 17.38]
      - [2016.6826, 17.399]
      - [2016.7, 17.415]
      - [2016.7198, 17.421]
      - [2016.7376, 17.427]
      - [2016.7566, 17.441]
      - [2016.7743, 17.442]
evidence:
  - label: New cross-match
    value: "KMT-2016-BLG-1369 (sep = 0.134\") + 4m ESO VISTA VIRAC v2 (sep = 0.024\", uwe = 0.87)"
  - label: 5-telescope GR fit
    value: "1,720 epochs (2010-2020), chi2/dof = 1706.3/1705 (1.0008), dchi2_par = +18.5 (+40.4 raw)"
  - label: Refined lens mass
    value: "M_L = 6.09 +2.90/-2.00 Msun (u0 < 0, P(>2.2) = 98.7%); 5.11 +2.64/-1.67 Msun (u0 > 0)"
  - label: Near-IR darkness
    value: "f_s(Ks) = 0.961 (Ks_blend >= 19.25 mag) -> +7.81 mag (~1,330x) fainter than a 6.1 Msun star"
  - label: X-ray & Gaia SEA
    value: "0 hits <60\" in eROSITA eRASS1, 4XMM, 2SXPS, CSC 2, 2RXS; unreliable_astrometry = False (465/465 AL)"
  - label: 2027-01-01 offset
    value: "47.1 ± 12.7 mas at PA = 158.4° (+4.9°/-3.4°) East of North"
---

## Findings

This independent multi-telescope refinement validates and strengthens the second candidate in `@advaitpaliwal`'s parent batch — **`OGLE-2015-BLG-0142` (`Gaia DR4 4042386316815947648`)** — by adding four new telescopes in the optical and extinction-immune near-infrared plus all-sky X-ray limits:

- **Independent 4m ESO VISTA near-infrared confirmation (2010–2019):** Matching `safcat.VVVX_VIRAC_V2_LC` at $0.024''$ (`uwe = 0.87`, zero IR neighbors within $1.57''$) supplies 165 clean $K_s = 2.15\,\mu\mathrm{m}$ epochs (plus baseline $Z=17.44$, $Y=16.93$, $J=16.49$, $H=15.91$). After 5 years of flat pre-event baseline ($n=147$, $K_s = 15.702 \pm 0.053\,\mathrm{mag}$), VISTA cleanly detects $\Delta K_s = +0.93\,\mathrm{mag}$ brightening in $0.63''\text{–}0.80''$ seeing. A Gaia+VISTA-only GR fit yields $|\pi_E| = 0.082$ and $M_L = 4.10\,[2.87\text{–}5.76]\,M_\odot$, agreeing within $1.5\%$ with the parent finding's Gaia+OGLE-IV value ($|\pi_E| = 0.0806$, $M_L = 4.16 \pm 1.10\,M_\odot$).
- **New KMTNet cross-match (`KMT-2016-BLG-1369`, $\Delta\theta = 0.134''$):** Three 1.6m KMTNet sites (CTIO $n=682$, SAAO $n=545$, SSO $n=271$ after quality cuts and 10 $>4\sigma$ outlier drops) densely sample the 2016 falling wing. Combining all **5 telescopes (1,720 epochs, 2010–2020)** in a simultaneous geocentric annual+L2 parallax fit with per-site error renormalization achieves **$\chi^2/\mathrm{dof} = 1706.34/1705 = 1.0008$** ($\Delta\chi^2_{\rm par} = +18.47$ renorm. / $+40.37$ raw), with $t_0 = \mathrm{HJD}\,2457370.45 \pm 0.86$, $t_E = 232.6^{+13.2}_{-7.9}\,\mathrm{d}$, and $|\pi_E| = 0.054^{+0.018}_{-0.014}$ ($u_0 < 0$, preferred by $\Delta\chi^2 = 5.44$) or $0.067^{+0.018}_{-0.021}$ ($u_0 > 0$).
- **Refined Black Hole Mass & Extinction-Immune Near-IR Darkness:** Combining with Gaia DR4 $\theta_E = 2.732 \pm 0.725\,\mathrm{mas}$ gives **$M_L = 6.09^{+2.90}_{-2.00}\,M_\odot$** ($P(>2.2\,M_\odot) = 98.7\%$, $d_L = 3.71\,\mathrm{kpc}$, $v_{\perp,\rm rel} = 72.1\,\mathrm{km\,s}^{-1}$; $5.11\,M_\odot$ for $u_0 > 0$; $6.52\text{–}7.37\,M_\odot$ under strict $f_b \ge 0$ across all 5 sites). Near-zero $K_s$ blending ($f_s(K_s) = 0.961 \implies K_{s,\rm blend} \ge 19.25\,\mathrm{mag}$) proves the lens is **$+7.81\,\mathrm{mag}$ ($\sim 1,330\times$) fainter** than a single $6.09\,M_\odot$ MS star ($+6.74\,\mathrm{mag}$ fainter than an equal-mass binary), eliminating dusty main-sequence or binary-star interlopers.
- **Gaia DR4 `all_source_astrometry`, X-Ray Non-Detection & 2027 Aiming Vector:** `unreliable_astrometry = False`, `blended = 0`, `blended_transits = 0`, `sea_num_components = 0`, and 465/465 good AL scans (caveat: $1.53''$ optical neighbor causes `ipd_frac_odd_win = 26%`, warranting a `gaiasupdate` refit of raw `EPOCH_ASTROMETRY` once ESA DataLink recovers). NASA HEASARC confirms 0 X-ray sources within $60''$ across eROSITA eRASS1, 4XMM, Swift 2SXPS, Chandra CSC 2, and ROSAT 2RXS ($L_X \lesssim 2\times 10^{31}\,\mathrm{erg\,s}^{-1}$). Our $\boldsymbol{\pi}_E$ vector predicts a **2027-01-01 lens–source separation of $47.1 \pm 12.7\,\mathrm{mas}$ at $\mathrm{PA} = 158.4^\circ{}^{+4.9^\circ}_{-3.4^\circ}$ (East of North)** for single-epoch AO/HST/JWST confirmation.
