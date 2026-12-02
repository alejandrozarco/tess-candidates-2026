# TESS transit candidates and other TESS results, 2026

Status: computational results from public data, not peer reviewed. Date of this record: 2026-12-02 (UTC); first version 2026-10-18. Author: A. Zarco.

> [!IMPORTANT]
> **Produced by AI models** under the direction of the repository owner; not peer reviewed, and not checked by a
> professional astronomer. See [`AI_DISCLOSURE.md`](AI_DISCLOSURE.md). The five candidates are leads for independent
> follow-up, not discoveries; none is confirmed. Credit for confirming, refining or refuting them belongs to whoever
> does that work. To refer to this record, please cite the archived repository: Zenodo, [doi:10.5281/zenodo.23453967](https://doi.org/10.5281/zenodo.23453967) (all versions; v1.1: [10.5281/zenodo.23463030](https://doi.org/10.5281/zenodo.23463030)).
> Questions, checks and corrections: [GitHub issues](https://github.com/alejandrozarco/tess-candidates-2026/issues).

This record reports periodic transit-shaped signals on five stars observed in TESS full-frame images, a candidate
second transit signal on one of them, and further TESS results: eclipsing binaries whose eclipses change, nine
eclipsing binaries without a previous eclipse report, dimming events of a young M dwarf, and changes in the transits
of four known planets and of one TESS planet candidate (TOI-2638.01), and a transit-like signal at the period and phase
of TOI-1117 c, a planet known from radial velocities, a candidate change of the transit chords of both planets of TOI-421, a candidate change of the transit chord of WASP-167 b, and duration or depth changes of two eclipsing binaries listed as candidates (TOI-2954.01, whose deepening was reported earlier by S. Price, and EPIC 202092782.01). Each object has a detail page in [`docs/`](docs/); the section numbers of the earlier single-page
version are kept. The full summary paragraphs are in [docs/summary.md](docs/summary.md).

## Summary of all objects

| object | type | key numbers | status / caveat | earlier public records | details |
|---|---|---|---|---|---|
| TIC 402710280 | planet candidate | $`P = 36.34005`$ d, about 1680 ppm, $`R_\mathrm{p} \approx 3.7\,R_\oplus`$ | not confirmed; mid-transit times deviate from a linear ephemeris by up to 29 min (four epochs); FPP about $`10^{-3}`$; Gaia DR4 lists an astrometric acceleration (11σ), not explained here and not claimed as a companion ([section 1.10](docs/1_TIC402710280.md#110-gaia-dr4-astrometric-acceleration-added-2026-12-02)) | R. Vora, Zenodo 2026-10-15; duotransit table samgill844/bruce (GitHub), 2025-10-23 | [section 1](docs/1_TIC402710280.md) |
| TIC 324429952 | planet candidate | $`P = 42.37574`$ d, about 1500 ppm, $`R_\mathrm{p} \approx 3.9\,R_\oplus`$ | not confirmed; FPP about 0.03 (above the validation threshold) | one sector-13 transit marked by a Planet Hunters TESS volunteer, 2019-08-30 | [section 2](docs/2_TIC324429952.md) |
| TIC 89247735 (SCR J1820-4533) | planet candidate | $`P = 18.323173`$ d, 1.13-1.22 % (dilution corrected), $`R_\mathrm{p} = 8.7 \pm 0.6\,R_\oplus`$ | not confirmed; a brown dwarf below about 30 $`M_\mathrm{J}`$ is not excluded | F. Molina, Zenodo 2026-10-17 | [section 3](docs/3_TIC89247735.md) |
| TIC 455017950 (HD 134147) | planet candidate | $`P = 40.60566`$ d, about 1310 ppm, $`R_\mathrm{p} = 3.16 \pm 0.12\,R_\oplus`$ | not confirmed; timing variation not established; FPP $`(6 \pm 4) \times 10^{-4}`$ | none listed | [section 4](docs/4_TIC455017950.md) |
| TIC 311179599 b | planet candidate | $`P = 24.82686`$ d, about 1430 ppm, $`R_\mathrm{p} = 2.47 \pm 0.10\,R_\oplus`$ | not confirmed; sector-39 transit 2.2 h early, timing variation not established; FPP 0.025-0.031 | none listed | [section 5](docs/5_TIC311179599.md) |
| TIC 311179599 c | candidate second transit signal | $`P = 73.8672`$ d or $`36.9336`$ d, about 880 ppm, $`R_\mathrm{p} \approx 2.0\,R_\oplus`$ | three events; the transit of 2026-11-02 13:16 UTC occurs only for the shorter period | none listed | [section 5.10](docs/5_TIC311179599.md#510-a-second-transit-signal-candidate-c) |
| TIC 11613676 (CD-30 448) | eclipsing binary, changing eclipses | $`P = 12.1158`$ d; primary absent in 2018, 0.69 % (2020), 5.4 % (2025), 4.0-4.1 % (2026) | inclination change inferred from models; third body not detected | Planet Hunters TESS volunteers, 2020-11/12 (sector 30), PHT eclipsing-binary candidate list; SPOC threshold-crossing events (2021) | [section 6.1](docs/6.1_TIC11613676.md) |
| TOI-540 b | known planet, transits not detected in one sector | $`P = 1.239`$ d; about 1.7 ppt in sectors 4-32, $`81 \pm 268`$ ppm in sector 98 | one sector; a data problem is not excluded; one ground-based transit decides | planet: Ment et al. (2021) | [section 6.2](docs/6.2_TOI-540b.md) |
| TIC 13957664 | eclipsing binary | $`P = 245.66`$ d (Gaia orbit), one 2.0 % eclipse | single eclipse at the conjunction predicted by the Gaia DR3 orbit | none listed | [section 6.3](docs/6.3_eclipsing_binaries.md) |
| TIC 304936165 | eclipsing binary | $`P = 61.7000`$ d, 2.5-2.8 % | two eclipses; period selected by the Gaia SB1 period | none listed | [section 6.3](docs/6.3_eclipsing_binaries.md) |
| TIC 120522352 | eclipsing binary (Gaia SB1) | $`P = 8.517`$ d, 6.3 % / 0.46 % | no spectroscopy | Planet Hunters TESS volunteers, 2020-11; PHT eclipsing-binary candidate list | [section 6.3](docs/6.3_eclipsing_binaries.md) |
| TIC 382523691 | eclipsing binary (Gaia SB1) | $`P = 4.915`$ d, 2.6 % / 1.17 % | no spectroscopy | Planet Hunters TESS volunteers, 2020-11; PHT eclipsing-binary candidate list | [section 6.3](docs/6.3_eclipsing_binaries.md) |
| TIC 261702897 | eclipsing binary (Gaia SB1) | $`P = 6.934`$ d, 7.5 % / 0.55 % | no spectroscopy | none listed | [section 6.3](docs/6.3_eclipsing_binaries.md) |
| TIC 265436769 | eclipsing binary (Gaia SB1) | $`P = 15.475`$ d, 0.52 % | grazing; no secondary eclipse | none listed | [section 6.3](docs/6.3_eclipsing_binaries.md) |
| TIC 433642561 (CPD-62 2890) | eclipsing binary in NGC 4609 | $`P = 356.182/n`$ d, 17.5-27 % | period not determined | none listed | [section 6.3](docs/6.3_eclipsing_binaries.md) |
| TIC 245068282 | eclipsing binary in a hierarchical triple | $`P = 1.7075`$ d, about 50 % / 18 % | association with a G dwarf 13.2" away from Gaia parallax and proper motion | Planet Hunters TESS volunteers, 2026-04/06 | [section 6.3](docs/6.3_eclipsing_binaries.md) |
| TIC 342194997 (TYC 9251-1375-1) | eclipsing binary (known Gaia binary) | $`P = 550.75`$ d (Gaia orbit), one 16.9 % eclipse | single eclipse; predicted occultation not observed | T. Chopard-Vilhem, Zenodo 2026-10-13 | [section 6.3](docs/6.3_eclipsing_binaries.md) |
| TIC 124751008 | eclipsing binary, changing eclipses | $`P = 12.61`$ d; primary 2.25 % (2018), 0.28 % (2024-2025), 0.77 % (2026) | inclination change inferred from models; third body not detected | none listed | [section 6.4](docs/6.4_TIC124751008.md) |
| HIP 23309 (TIC 220473309) | dimming events | three further events of 1.9-5.7 %, about 1 d long | no interpretation established | two earlier events: Gollotti et al. (2024) | [section 6.5](docs/6.5_HIP23309.md) |
| L 98-59 d | known planet, evidence for a decreasing transit duration | $`\mathrm{d}T_{14}/\mathrm{d}t = -1.185 \pm 0.112`$ min/yr (about 51 to 44 min, 2019-2025; nominal local $`z`$ = 6.7-7.4; an illustrative Gaussian trials adjustment gives $`z`$ = 5.4-6.4, subject to the assumptions in section 6.6.10) | rests on four TESS campaigns (1.8 $`\sigma`$ within campaigns); its two JWST NIRSpec detectors differ by about 0.8 min per visit, with opposite signs; with the post-hoc detector averaging and empirical systematic floor, the NIRSpec pair differs from no change by 1.3 $`\sigma`$, and adding NIRISS gives a slope 2.2 $`\sigma`$ from zero; both are consistent with the TESS trend, and JWST does not independently confirm it; change of the orbit not established | earlier duration search, not significant: Bessho et al. (2025) | [section 6.6](docs/6.6_L98-59d.md) |
| TOI-620 b | known planet, transit-duration change candidate (weaker) | $`-2.9 \pm 0.4`$ min/yr (about 80 to 62 min, 2019-2026) | slope depends on the aperture; five epochs | TTV report: Naponiello (2026) | [section 6.7](docs/6.7_TOI-620b.md) |
| TOI-6482.01 (TIC 189300053) | known TOI, ephemeris update | $`P = 20.047937 \pm 0.000060`$ d (six TESS transits, 2019-2026; TOI table: 1483.5175 d), about 9.4 ppt, $`R_\mathrm{p} \approx 17\,R_\oplus`$ (TIC stellar radius) | planet candidate (TOI); nature not established | TOI (TESS project); TFOP period 20.04753 d in the ExoFOP notes; earlier version of this ephemeris: ExoFOP upload 2026-10-20 | [section 6.8](docs/6.8_TOI-6482.md) |
| TOI-2638.01 (TIC 458342769) | known TOI, transit depth increasing | $`P = 3.92995`$ d; depth 1.8 ppt (2021) to 4.3 ppt (2026) in SPOC PDCSAP, $`+384 \pm 56`$ ppm/yr; grazing; A-type host, $`v \sin i = 110`$ km/s | change seen in every TESS product and on the target in pixel-level fits; the shape change that separates a geometric change from dilution is about 2.6-3.1 $`\sigma`$; cause and companion nature not established; TESS data only | TOI (TESS project); no earlier report of the change found | [section 6.9](docs/6.9_TOI-2638.md) |
| TOI-1117 c (TIC 295541511) | known RV planet, transit-like signal | $`P = 4.5786510`$ d, about 490 ppm, $`T_{14} = 1.85`$ h, $`R_\mathrm{p} = 2.73^{+0.16}_{-0.15}\,R_\oplus`$ if on the target; times within 1.0 $`\sigma`$ of the RV-predicted conjunctions of c | not confirmed; a $`G = 19.6`$ star at 34" disfavoured only at $`\Delta\chi^2 = 7.5`$; impact parameter 0.85 with the stellar-density prior, boxier shape without it ($`\chi^2`$ lower by 3.5, not calibrated as a significance); TRICERATOPS FPP 0.0146-0.0149 with an approximate contrast curve, NFPP 0.013 (above the 0.001 threshold); TESS data and published RVs only | planet c: Lockley et al. (2025), RVs, described as non-transiting; no earlier transit report found (ExoFOP unreachable) | [section 6.10](docs/6.10_TOI-1117c.md) |
| LHS 475 b (TIC 369327947, GJ 4102, TOI-910.01) | known planet (JWST transmission spectrum), candidate decrease of the transit duration | $`P = 2.0291`$ d; $`T_{14}`$ about 42.6 min (2019-2021) to about 35.4 min (2025-2026); $`\mathrm{d}b/\mathrm{d}t = +0.0156 \pm 0.0043`$ yr$`^{-1}`$ with injection-calibrated errors at $`a/R_\star = 15.77`$ (local 3.7 $`\sigma`$) | selected from a screen of 271 known planets, about 2-3 $`\sigma`$ after that selection for Gaussian tails and about 0.4-0.9 $`\sigma`$ with the screen's heavier tail; TESS data only (ten sectors, per-transit S/N about 4); the rate in $`b`$ depends on the adopted $`a/R_\star`$; own refit of the 2022 JWST transits ($`T_{14} = 39.85`$ min) agrees with the trend but does not confirm it | planet: Ment et al. (2024), Lustig-Yaeger et al. (2023); no earlier report of a change found | [section 6.11](docs/6.11_LHS475b.md) |
| TOI-421 c and b (TIC 94986319, BD-14 1137) | known planets, candidate change of the transit chords | c: $`P = 16.07`$ d; $`b`$ at a fixed template 0.765 (2018-2020) to 0.729 (2025-2026), $`\mathrm{d}b/\mathrm{d}t = -0.0051 \pm 0.0010`$ yr$`^{-1}`$ (local about 4.5 $`\sigma`$); trapezoid $`T_{14}`$ 158.4 to 169.6 min (4.1 $`\sigma`$); b: $`P = 5.20`$ d; $`b`$ 0.935 to 0.979, depth within 30 min of mid-transit 547 to 320 ppm | effectively two TESS epochs; 2.8 $`\sigma`$ without sector 98; selected from 271 screened planets, about 3.1 $`\sigma`$ after that selection for Gaussian tails and about 0.8-1.0 $`\sigma`$ with the screen's heavier tail; the rate in $`b`$ depends on $`a/R_\star`$; CHEOPS 2022 does not discriminate; implied mutual inclination at the $`-1\sigma`$ edge of the Rossiter-McLaughlin value; recorded predictions with kill criteria for TESS sectors 109-110 | planets: Carleo et al. (2020), Krenn et al. (2024); earlier public records of a change: none listed | [section 6.12](docs/6.12_TOI-421.md) |
| WASP-167 b (TIC 104024556, KELT-13 b, TOI-748.01) | known planet, candidate change of the transit chord | $`P = 2.02`$ d; $`b`$ at a fixed template 0.761 (2019) to 0.733 (2026), $`\mathrm{d}b/\mathrm{d}t = -0.0039 \pm 0.0005`$ yr$`^{-1}`$; template $`T_{14}`$ $`+0.80 \pm 0.10`$ min/yr (local 7.2-8.6 $`\sigma`$); trapezoid $`+0.54 \pm 0.21`$ min/yr (2.6 $`\sigma`$) | the significance depends on the template (2.1-2.6 $`\sigma`$ without it); among 271 screened planets, about 6.3-7.9 $`\sigma`$ after that selection for Gaussian tails and about 2.0-2.5 $`\sigma`$ with the screen's heavier tail; pulsating host; no TESS sector through 134; recorded predictions for 2027-2029 | planet: Temple et al. (2017); Kálmán et al. (2024) raise a precession of the orbit as one possible cause of a less than 1.7 $`\sigma`$ inclination difference; earlier public records of a change: none listed | [section 6.13](docs/6.13_WASP-167b.md) |
| TOI-2954.01 (TIC 464328419) | known TOI (treated as an eclipsing binary; ExoFOP: PC), eclipse depth increasing | $`P = 4.84`$ d; trapezoid depth 22.2 ppt (2019, QLP) to 33.0 ppt (2025, QLP), $`+1.81 \pm 0.16`$ ppt/yr without QLP sector 99; SPOC 31.3-37.2 ppt (2023-2026), $`+1.73 \pm 0.40`$ ppt/yr; duration $`+2.5`$ to $`+3.1`$ min/yr (2.3-3.2 $`\sigma`$) | the QLP trend depends on leaving out sector 99 (with it, 0.5 $`\sigma`$); four SPOC sectors; the public TFOP light curves are not used; recorded predictions for TESS sectors 111-113 | V-shaped, large star (TOI comment); eclipsing binary in IJspeert et al. (2024) and in Planet Hunters TESS tags (2023); **depth change reported earlier: S. Price (KESTREL), Planet Hunters TESS Talk and GitHub, 2026-10-27** | [section 6.14](docs/6.14_TOI-2954.md) |
| EPIC 202092782.01 (TIC 337079474) | K2 candidate (eclipsing binary, possibly in a triple), eclipse duration increasing | $`P = 13.347`$ d; template $`T_{14}`$ 155.3 min (K2, 2014) to 181-193 min (TESS, 2021-2023); TESS-SPOC $`+3.7 \pm 1.2`$ min/yr (3.2 $`\sigma`$), with K2 $`+3.4 \pm 0.2`$ min/yr | rests on the K2 point (vetting record; 6.5 $`\sigma`$ local with the K2 value of Kruse et al. 2019) and the 30-min sector 6; 2.1 $`\sigma`$ without sector 6, 1.2 $`\sigma`$ in SPOC 120-s data alone; after 686 trials about 0.5 $`\sigma`$ (TESS only, Gaussian) and 3.2-3.3 $`\sigma`$ (with K2, heavier tail); no TESS sector through 134 | Kruse et al. (2019), candidate; Marcadon and Prša (2025), period; Planet Hunters TESS eclipsing-binary tags (2021-2023); earlier public records of a change: none listed | [section 6.15](docs/6.15_EPIC202092782.md) |

Earlier public records. Two of the five signals were reported publicly by others before this record: TIC 402710280 by
R. Vora (Zenodo, 2026-10-15) and TIC 89247735 by F. Molina (Zenodo, 2026-10-17, doi:10.5281/zenodo.23443245); see sections
[1.8](docs/1_TIC402710280.md#18-catalogue-and-literature-checks) and [3.8](docs/3_TIC89247735.md#38-catalogue-and-literature-checks).
TIC 402710280 is also listed in a public duotransit table (2025-10-23), and a single sector-13 transit of TIC 324429952
was marked by a Planet Hunters TESS volunteer in 2019 (section [2.7](docs/2_TIC324429952.md#27-catalogue-and-literature-checks)).
Earlier records of the eclipses of TIC 11613676 and of four of the binaries of section 6.3 are listed in sections
[6.1.7](docs/6.1_TIC11613676.md#617-catalogue-and-literature-checks) and [6.3](docs/6.3_eclipsing_binaries.md).
HIP 23309 has two published dimming events (Gollotti et al. 2024); the three events of section
[6.5](docs/6.5_HIP23309.md) are further ones.
The deepening of the eclipse of TOI-2954.01 was reported publicly by S. Price (KESTREL checks, Planet Hunters TESS Talk and GitHub `moosesteve21/PlanetCandidates`, 2026-10-27) before this record; section [6.14](docs/6.14_TOI-2954.md) gives a measurement of the same change and credits that report.

## Data and reproduction

The tables in [`data/`](data/) are recomputed from public MAST, Gaia and ESO products by the scripts in
[`scripts/`](scripts/); the exceptions (values from the vetting record without a script here), the commands and the
software versions are in section [8](docs/8_data_and_reproduction.md). The figures are regenerated with
`python figures/make_figures.py` from the CSV files alone; `shasum -a 256 -c MANIFEST.sha256` checks every file.

## Caveats

- Not peer reviewed; nothing in this record has been checked by anyone outside the production of the record.
- No high-resolution imaging and no radial velocities were obtained for this work; none of the candidates is
  confirmed, and companions close to the targets are constrained only partly (by Gaia DR3 and, for TIC 455017950, a
  published SOAR speckle observation).
- The deviations of the mid-transit times from linear ephemerides rest on few epochs; for TIC 455017950 and
  TIC 311179599 a transit-timing variation is not established.
- The third bodies of TIC 11613676 and TIC 124751008 are inferred from the eclipse histories, not detected; the
  nodal and outer periods are orders of magnitude. The TOI-540 b non-detection rests on one TESS sector.
- The duration-change evidence for L 98-59 d and TOI-620 b rests on few observing campaigns of one instrument. For
  L 98-59 d, the within-campaign diagnostic is only 1.8 $`\sigma`$ and JWST does not independently confirm the trend. Its quoted
  trials-adjusted significance assumes Gaussian tails and 801 or 3204 independent trials; TOI-620 b has no
  corresponding adjustment.
- The depth change of TOI-2638.01 rests on seven TESS sectors (one of them QLP only); the shape change that distinguishes
  a change of the transit geometry from a change of dilution is about 2.6-3.1 $`\sigma`$. Only TESS data are used; the
  ground-based follow-up listed on ExoFOP is not used.
- The transit-like signal of TOI-1117 c (section 6.10) rests on TESS data and the published HARPS velocities. It is not
  validated: the pixel data disfavour a $`G = 19.6`$ star at 34" only at $`\Delta\chi^2 = 7.5`$, the transit needs an impact
  parameter of 0.85 with the stellar-density prior, the sector-13 transits are 13-22 min early, and ExoFOP could not be
  checked for earlier reports.
- The duration change of LHS 475 b (section 6.11) rests on ten TESS sectors of one instrument at a per-transit S/N of
  about 4. Its local significance (3.7 $`\sigma`$) uses injection-calibrated errors; the planet was selected from a
  screen of 271 planets, which leaves about 2-3 $`\sigma`$ for Gaussian tails and about 0.4-0.9 $`\sigma`$ with the
  heavier tail measured in the screen. The rate in $`b`$ depends on the adopted $`a/R_\star`$; the
  JWST epoch of 2022 lies mid-baseline and does not confirm the change.
- The changes of TOI-421 c and b (section 6.12) rest on effectively two TESS epochs (2018-2020 and 2025-2026); without
  sector 98 the slope of c is 2.8 $`\sigma`$, and after the selection from 271 screened planets about 3.1 $`\sigma`$
  remains for Gaussian tails, about 0.8-1.0 $`\sigma`$ with the heavier tail measured in the screen. The rate in $`b`$ depends on the adopted $`a/R_\star`$, while the trapezoid duration change (4.1 $`\sigma`$) does
  not; the public CHEOPS transits of 2022 do not discriminate; the implied mutual inclination lies at the $`-1\sigma`$
  edge of the published Rossiter-McLaughlin value. Only public TESS, CHEOPS and JWST data and published values are used.
- The chord change of WASP-167 b (section 6.13) is 7.2-8.6 $`\sigma`$ (local) only for fits that hold the shape of
  ingress and egress to a template; a trapezoid gives 2.6 $`\sigma`$ and a fit with $`a/R_\star`$ free 2.1 $`\sigma`$.
  The planet is among the 271 planets of the screen of section 6.11, which leaves about 6.3-7.9 $`\sigma`$ for Gaussian
  tails and about 2.0-2.5 $`\sigma`$ with the screen's heavier tail. The host star pulsates; ground-based epochs of
  2007 and 2015 do not discriminate; no TESS sector through 134 covers the star.
- The depth change of TOI-2954.01 (section 6.14) was reported earlier by S. Price (2026-10-27). Its QLP trend depends on
  leaving out the QLP depth of sector 99, which disagrees with SPOC by a third; the SPOC series has four sectors; the
  duration change is 2.3-3.2 $`\sigma`$. The system is treated as an eclipsing binary (ExoFOP disposition: PC).
- The duration change of EPIC 202092782.01 (section 6.15) rests on a K2 value from the vetting record (with the K2 value and error of Kruse et al.
  2019 the local significance falls from 16.6 to 6.5 $`\sigma`$) and on one 30-min TESS sector; the SPOC 120-s data alone give 1.2 $`\sigma`$. The system is treated as an eclipsing binary, possibly in a triple.
- QLP light curves carry a barycentric timing notice for sectors 99-104. QLP-derived mid-times enter the ephemerides of
  TOI-6482.01 (section 6.8) and TOI-2638.01 (sector 10 only; section 6.9). The TOI-2638 product comparisons also use QLP
  timestamps, including sector 99. See section [7](docs/7_caveats.md) for the timing qualifications.

## How to cite

A. Zarco (2026). TESS transit candidates and other TESS results, 2026. Zenodo. DOI: 10.5281/zenodo.23453967 (all versions).
Citation metadata: `CITATION.cff`.

## Licence

Data, figures and text: CC BY 4.0. Scripts: MIT. See `LICENSE`, which also lists the third-party material not covered.

## Contents

- [`docs/`](docs/): sections 1-8 (one file per section; section 6 split by subsection), the
  [summary paragraphs](docs/summary.md), the [references](docs/references.md) and the
  [per-file list](docs/files.md)
- [`data/`](data/): CSV tables; lines starting with `#` identify the file and its columns
- [`figures/`](figures/): light and dark SVG figures, made by `figures/make_figures.py` from `data/`
- [`scripts/`](scripts/): download, photometry, fit, vetting and table scripts
- `AI_DISCLOSURE.md`, `CITATION.cff`, `.zenodo.json`, `LICENSE`, `requirements.txt`, `MANIFEST.sha256`: disclosure,
  citation metadata, licence, environment, checksums
