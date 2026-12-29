# Real Solar System Hierarchical Multi-Body Catalog — Sources & Methodology

**Catalog file:** [`catalog.json`](catalog.json)
**Compiled:** 2026-12-29 (UTC) for `ias-15-next-steps` (`session13_real_systems`)
**Provenance disclosure:** Compiled and programmatically verified by an AI research assistant (Antigravity / Gemini) directly from NASA/JPL Solar System Dynamics tables, the JPL Small-Body Database (SBDB) API, the JPL Horizons API, and primary peer-reviewed publications (author tables verified via arXiv LaTeX/PDF sources, EuropePMC full-text XML, and publisher records).

---

## Constants & Derived Quantity Definitions

- **Exact IAU / JPL constants:**
  - `AU_KM = 149597870.7` km
  - `GM_SUN_KM3_S2 = 1.32712440018e11` km³ s⁻²
  - `DAY_S = 86400.0` s
  - `REBOUND_T_DAYS = sqrt(AU_KM**3 / GM_SUN_KM3_S2) / DAY_S = 58.13244087229237` days rad⁻¹ (for REBOUND code units $G = 1$, $M_\odot = 1$, $1\text{ AU} = 1$)
  - `G_SI = 6.67430e-11` m³ kg⁻¹ s⁻² (CODATA 2018/2022; used only to convert between published kg masses and $GM$ when $GM$ is not directly published; where $GM$ is published directly, $m/M_\odot = GM/GM_\odot$ is independent of $G$)
- **Derived ratios** (with $m_{\text{parent}} = 1\,M_\odot$, outer perihelion $q_{\text{out}} = R_{\text{out}}(1 - e_{\text{out}})$, and mutual binary mass $m_{\text{bin}} = m_1 + m_2$, or enclosed mass for each moon of 87 Sylvia):
  - Perihelion Hill radius: $r_{\text{Hill,peri}} = q_{\text{out}} \left(m_{\text{bin}} / (3\,m_{\text{parent}})\right)^{1/3}$, Hill fraction $f_{\text{Hill}} = a_{\text{in}} / r_{\text{Hill,peri}}$
  - Mean solar-to-mutual acceleration ratio: $\text{PR}_{\text{mean}} = (m_{\text{parent}} / R_{\text{out}}^2) / (m_{\text{bin}} / a_{\text{in}}^2)$
  - Perihelion mean pull ratio: $\text{PR}_{\text{peri}} = (m_{\text{parent}} / q_{\text{out}}^2) / (m_{\text{bin}} / a_{\text{in}}^2)$
  - Peak pull ratio (outer perihelion, inner apocenter): $\text{PR}_{\text{peak}} = (m_{\text{parent}} / q_{\text{out}}^2) / \left(m_{\text{bin}} / [a_{\text{in}}(1 + e_{\text{in}})]^2\right)$
  - Lighter-component acceleration ratio: $\rho_{\text{lighter,mean}} = (1 + q_m)\,\text{PR}_{\text{mean}}$ with $q_m = \min(m_1, m_2)/\max(m_1, m_2)$ (or $m_{\text{moon}}/m_{\text{Sylvia}}$ for 87 Sylvia)
  - Kepler 3rd-law check: $\Delta GM\% = 100 \times (4\pi^2 a_{\text{in}}^3 / P_{\text{in}}^2 - GM_{\text{adopted}}) / GM_{\text{adopted}}$ (all 15 inner orbits across the 14 systems satisfy $|\Delta GM\%| < 2\%$)

---

## Summary Table (Sorted by `pull_ratio_peri_mean`)

*Note: System #8 (`87 Sylvia–Romulus–Remus`) is a single 4-body triple system (Sun + Sylvia + Remus + Romulus) shown on two rows so both the inner moon (Remus) and outer moon (Romulus) are fully represented; total = 14 real observed Solar System systems (15 inner orbits).*

| # | System | Category | $R_{\text{out}}$ (AU) | $e_{\text{out}}$ | $q_{\text{out}}$ (AU) | $a_{\text{in}}$ (km) | $e_{\text{in}}$ | $P_{\text{in}}$ (d) | $m_{\text{bin}}$ ($M_\odot$) | $q_m$ | $f_{\text{Hill}}$ | $\text{PR}_{\text{mean}}$ | $\text{PR}_{\text{peri}}$ | $\text{PR}_{\text{peak}}$ | $\rho_{\text{lighter}}$ | $\Delta GM\%$ |
|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 3 | Jupiter–Europa | Planetary moon | 5.2029 | 0.0484 | 4.9511 | 671,100 | 0.0090 | 3.5512 | `9.546e-04` | `2.53e-05` | 0.0133 | `7.79e-04` | `8.60e-04` | `8.76e-04` | `7.79e-04` | +0.05% |
| 2 | Pluto–Charon | Dwarf binary | 39.4821 | 0.2488 | 29.6579 | 19,595.8 | 0.0002 | 6.3872 | `7.350e-09` | `1.22e-01` | 0.0033 | `1.50e-03` | `2.65e-03` | `2.66e-03` | `1.68e-03` | +0.00% |
| 14 | Neptune–Nereid | Outer moon | 30.0699 | 0.0086 | 29.8116 | 5,513,900 | 0.7510 | 360.133 | `5.150e-05` | `3.49e-07` | 0.0479 | `2.92e-02` | `2.97e-02` | `9.10e-02` | `2.92e-02` | +0.01% |
| 8 | 87 Sylvia–Remus (inner) | MBA triple (4-body) | 3.4909 | 0.0942 | 3.1619 | 694.2 | 0.0050 | 1.3570 | `7.243e-12` | `5.42e-05` | 0.0109 | `0.244` | `0.297` | `0.300` | `0.244` | -0.04% |
| 11 | 66652 Borasisi–Pabu | Classical KBO binary | 43.7251 | 0.0847 | 40.0207 | 4,528 | 0.4700 | 46.2888 | `1.726e-12` | `5.45e-01` | 0.0091 | `0.278` | `0.331` | `0.716` | `0.429` | +0.02% |
| 13 | Jupiter–Pasiphae | Retrograde irregular | 5.2029 | 0.0484 | 4.9511 | 23,463,200 | 0.4120 | 734.422 | `9.546e-04` | `7.99e-11` | 0.4640 | `0.952` | `1.051` | `2.096` | `0.952` | -0.03% |
| 8 | 87 Sylvia–Romulus (outer) | MBA triple (4-body) | 3.4909 | 0.0942 | 3.1619 | 1,340.6 | 0.0000 | 3.6413 | `7.243e-12` | `9.72e-05` | 0.0211 | `0.910` | `1.109` | `1.109` | `0.910` | -0.02% |
| 4 | 617 Patroclus–Menoetius | Trojan binary | 5.2060 | 0.1391 | 4.4816 | 688.5 | 0.0000 | 4.2827 | `7.091e-13` | `6.90e-01` | 0.0166 | `1.102` | `1.487` | `1.487` | `1.863` | +0.01% |
| 1 | Earth–Moon | Planetary moon | 1.0000 | 0.0167 | 0.9833 | 384,400 | 0.0554 | 27.3217 | `3.040e-06` | `1.23e-02` | 0.2602 | `2.172` | `2.246` | `2.502` | `2.198` | -0.27% |
| 7 | 243 Ida–Dactyl | Main-belt binary | 2.8633 | 0.0461 | 2.7313 | 108.0 | 0.2000 | 1.5400 | `2.112e-14` | `8.86e-05` | 0.0138 | `3.009` | `3.307` | `4.762` | `3.010` | +0.20% |
| 9 | 1998 WW31 | Classical KBO binary | 44.9108 | 0.0805 | 41.2949 | 22,617 | 0.8193 | 587.270 | `1.338e-12` | `5.75e-01` | 0.0479 | `8.471` | `10.02` | `33.16` | `13.35` | -0.07% |
| 12 | 88611 Teharonhiawako–Sawiskera | Classical KBO binary | 43.9888 | 0.0281 | 42.7544 | 27,670 | 0.2494 | 828.760 | `1.230e-12` | `3.80e-01` | 0.0582 | `14.38` | `15.22` | `23.76` | `19.83` | -0.05% |
| 5 | 65803 Didymos–Dimorphos (post-DART) | Apollo NEA binary | 1.6427 | 0.3831 | 1.0133 | 1.152 | 0.0274 | 0.4736 | `2.667e-19` | `7.81e-03` | 0.0170 | `82.38` | `216.5` | `228.5` | `83.03` | +1.81% |
| 10 | 2001 QW322 | Ultra-wide KBO binary | 43.8978 | 0.0244 | 42.8256 | 101,500 | 0.4600 | 6,212.9 | `1.081e-12` | `9.59e-01` | 0.2226 | `220.9` | `232.1` | `494.8` | `432.9` | -0.16% |
| 6 | 66391 Moshup–Squannit (1999 KW4) | Aten NEA binary | 0.6424 | 0.6884 | 0.2002 | 2.548 | 0.0004 | 0.7274 | `1.251e-18` | `5.74e-02` | 0.1139 | `561.8` | `5,786` | `5,790` | `594.1` | -0.43% |

**Span across the 14 real systems:**
- `pull_ratio_mean`: `7.79 × 10⁻⁴` (Jupiter–Europa) to `561.8` (66391 Moshup–Squannit) — **5.86 orders of magnitude**
- `pull_ratio_peri_mean`: `8.60 × 10⁻⁴` (Jupiter–Europa) to `5,786` (66391 Moshup–Squannit) — **6.83 orders of magnitude**
- `pull_ratio_peak`: `8.76 × 10⁻⁴` (Jupiter–Europa) to `5,790` (66391 Moshup–Squannit) — **6.82 orders of magnitude**

---

## Source Discrepancies Audited & Resolved

1. **Jupiter–Europa orbital period (`JUP365`):** NASA/JPL SSD `sats/elem/` lists `P = 3.525463 d` alongside `P_apsis = 1.394 yr`, which is Europa's forced anomalistic/epicyclic period $2\pi / (n - \dot{\varpi})$ in the 2:1 Io–Europa Laplace resonance (producing a $+1.51\%$ Keplerian $GM$ discrepancy). We adopt Europa's sidereal orbital period `P = 3.551181 d` (NASA NSSDC Jovian Satellite Fact Sheet; JPL Horizons J2000 osculating `PR = 3.5532 d`), which matches Kepler's 3rd law to $+0.05\%$ (the residual is Jupiter's $J_2$).
2. **617 Patroclus–Menoetius mixed-source inconsistency:** Johnston's Archive pairs Berthier et al. (2020) `a = 695 ± 10 km` with Marchis et al. (2006) `M = 1.36 × 10¹⁸ kg`, creating a $+6.5\%$ Kepler violation. We adopt the single self-consistent HST+Keck circular orbit fit of Grundy et al. (2018, Table 2: `a = 688.5 ± 4.7 km`, `P = 4.282680 d`, `GM = 0.0941 km³ s⁻²`, `M = 1.410 × 10¹⁸ kg`, $\Delta GM = +0.01\%$), paired with Berthier et al. (2020) volume/mass ratio `q = 0.69 ± 0.08`.
3. **87 Sylvia–Romulus–Remus mixed-source inconsistency:** Johnston's Archive mixes Berthier et al. (2014) semi-major axes (`701.64` / `1351.35 km`) with Fang et al. (2012) periods (`1.373` / `3.654 d`). We adopt the latest 16.5-year VLT/SPHERE + astrometric multi-moon solution of Carry et al. (2021, Table 4: `M_Sylvia = 1.440 × 10¹⁹ kg`, Remus `694.2 km / 1.35699 d`, Romulus `1340.6 km / 3.64126 d`), self-consistent for both moons to $\le 0.04\%$.
4. **65803 Didymos–Dimorphos (post-DART) mass & oblateness shift:** Naidu et al. (2024, PSJ 5:74) report post-DART `a = 1.152 ± 0.018 km`, `e = 0.0274 ± 0.0015`, `P = 11.3675 h` (matching Scheirich et al. 2024 `11.3675 ± 0.0012 h` and `e = 0.028 ± 0.016`), and `GM = 35.4 ± 1.5 m³ s⁻²` (`M = 5.304 × 10¹¹ kg`, consistent within $1\sigma$ with Daly et al. 2023 `5.6 ± 0.5 × 10¹¹ kg` and Naidu et al. 2020 `5.4 ± 0.4 × 10¹¹ kg`). Spherical Keplerian $4\pi^2 a^3 / P^2 = 36.04\text{ m}^3\text{ s}^{-2}$ exceeds dynamical `GM = 35.4 m³ s⁻²` by $+1.81\%$, consistent with Didymos's oblate $J_2$ gravity field.
5. **243 Ida–Dactyl early press-release value vs. dynamical solution:** Secondary summaries sometimes quote an early `90 km / 20 h` orbit, which violates Kepler's 3rd law by a factor of $2\times$ for `M_Ida = 4.2 × 10¹⁶ kg`. We use the peer-reviewed Galileo dynamical nominal orbit (`a = 108 km`, `P = 1.54 d`, representative `e = 0.20`, $\Delta GM = +0.20\%$) from Belton et al. (1995, 1996) and Petit et al. (1997), while flagging its short 5.5-hour flyby observation arc.
6. **Grundy et al. (2011) Tables 4 & 5 unit typo:** Tables 4 (66652 Borasisi–Pabu, `0.2291`) and 5 (88611 Teharonhiawako–Sawiskera, `0.1632`) print units `km³ day⁻²` for $GM_{\text{sys}}$, whereas dimensional analysis and the accompanying masses (`3.433 × 10¹⁸` and `2.445 × 10¹⁸ kg`) verify the values are in `km³ s⁻²` ($\Delta GM \le 0.05\%$).
7. **Jupiter–Pasiphae vs. Jupiter–Sinope selection:** Both have `JUP347` mean elements and NEOWISE diameters (Grav et al. 2015). We selected **Jupiter–Pasiphae** (`a = 23,463,200 km`, `e = 0.412`, `P = 734.4215 d`, `D = 57.8 km`) over Sinope (`23,679,300 km`, `e = 0.262`, `P = 744.5951 d`, `D = 35.0 km`) because Pasiphae has cleaner agreement across JPL `JUP347` mean (`734.4 d`), Horizons J2000 osculating (`732.5 d`), and Horizons header (`735 d`) periods (vs. `744.6 / 711.2 / 758 d` for Sinope), is the largest retrograde Jovian satellite, and reaches a stronger peak solar pull at apojove (`2.10` vs. `1.71`).

---

## Modeling Caveats (Important for Benchmark Interpretation)

- **Point-mass 3-body / 4-body idealization:** All entries are parameterized for Newtonian point-mass Sun + binary (or Sun + triple for 87 Sylvia) benchmarks. Real physical effects omitted here include primary oblateness and triaxiality ($J_2, C_{22}$, dynamically important for Didymos, Moshup, Ida, Sylvia, and Jupiter–Europa), spin–orbit coupling and post-impact reshaping (Didymos–Dimorphos), tidal dissipation, BYORP/YORP thermal drift (measured on Moshup by Scheirich et al. 2021), solar radiation pressure, and third-body perturbations from giant planets (Jupiter for Trojans, main-belt asteroids, and NEAs; Saturn/Neptune for KBOs and outer irregular moons).
- **Non-separated component masses:** Only Earth–Moon, Pluto–Charon, Jupiter–Europa, 66391 Moshup–Squannit (radar-modeled), and 87 Sylvia–Romulus–Remus (3-body dynamical fit) have individually constrained component masses. For Patroclus, Didymos, Ida–Dactyl, 1998 WW31, 2001 QW322, Borasisi–Pabu, and Teharonhiawako–Sawiskera, individual masses are split from published total dynamical mass using published equal-density diameter or flux ratios. For Pasiphae and Nereid, satellite masses are unmeasured and estimated from thermal diameters assuming $\rho = 1.5\text{ g cm}^{-3}$ (in both cases $m_2/m_1 < 4 \times 10^{-7}$, so all dynamical ratios are invariant to the assumed density).
- **Ida–Dactyl orbit family uncertainty:** Because *Galileo* observed Dactyl over only 5.5 hours, its orbit (`a = 108 km, P = 1.54 d, e = 0.20`) is a representative nominal member of a constrained bound prograde family rather than a uniquely determined multi-orbit ephemeris.
- **Didymos–Dimorphos post-DART evolution:** The adopted `e_in = 0.0274` represents the excited post-impact orbit (impact through late 2022; Naidu et al. 2024; Scheirich et al. 2024); photometry from Dec 2022–Feb 2023 suggests subsequent eccentricity damping or chaotic spin–orbit evolution ~70 days post-impact.

---

## Full Bibliography & Authoritative URLs

### NASA / JPL Solar System Dynamics & Databases
- **NASA/JPL SSD — Planetary Satellite Physical Parameters (`DE440`, `JUP365`, `NEP097/101`, `PLU060`):** https://ssd.jpl.nasa.gov/sats/phys_par/
- **NASA/JPL SSD — Planetary Satellite Mean Elements (`DE405/LE405`, `JUP365`, `JUP347`, `NEP105`, `PLU060`):** https://ssd.jpl.nasa.gov/sats/elem/
- **NASA/JPL SSD — Approximate Positions of the Planets (Standish 1992, Table 1, 1800–2050 AD):** https://ssd.jpl.nasa.gov/planets/approx_pos.html
- **NASA/JPL Horizons On-Line Ephemeris System (API):** https://ssd.jpl.nasa.gov/horizons/
- **NASA/JPL Small-Body Database (SBDB) Lookup & API (epoch JD 2461200.5, DE441):** https://ssd.jpl.nasa.gov/tools/sbdb_lookup.html
- **Johnston's Archive — Asteroids with Satellites Database (cross-check / discovery archive):** https://www.johnstonsarchive.net/astro/asteroidmoons.html

### Peer-Reviewed Primary Literature
1. **Earth–Moon:** Pham, D., Rein, H., & Spiegel, D. S. (2024), *Open Journal of Astrophysics*, 7 — https://arxiv.org/abs/2401.02849
2. **Pluto–Charon:** Brozović, M., & Jacobson, R. A. (2024), *Post-New Horizons Orbits and Masses for the Satellites of Pluto*, AJ 167, 256 (`PLU060`) — https://doi.org/10.3847/1538-3881/ad3351
3. **Jupiter–Europa:** Jacobson, R. A. (2021), *The Orbits of the Regular Jovian Satellites and the Orientation of the Pole of Jupiter* (`JUP365`, delivered to JPL Horizons/SSD) — https://ssd.jpl.nasa.gov/sats/elem/
4. **617 Patroclus–Menoetius:**
   - Grundy, W. M., et al. (2018), *The Upcoming Mutual Event Season for the Patroclus–Menoetius Trojan Binary*, Icarus 305, 198–202 — https://arxiv.org/abs/1903.03729
   - Berthier, J., Descamps, P., Vachier, F., et al. (2020), *Physical characterization of double asteroid (617) Patroclus from 2007/2012 mutual events observations*, Icarus 352, 113990 — https://doi.org/10.1016/j.icarus.2020.113990
   - Marchis, F., et al. (2006), *A low density of 0.8 g cm⁻³ for the Trojan binary asteroid 617 Patroclus*, Nature 439, 565–567 — https://arxiv.org/abs/astro-ph/0602033
5. **65803 Didymos–Dimorphos (post-DART):**
   - Naidu, S. P., Chesley, S. R., Moskovitz, N., et al. (2024), *Orbital and Physical Characterization of Asteroid Dimorphos Following the DART Impact*, PSJ 5, 74 — https://doi.org/10.3847/PSJ/ad26e7
   - Scheirich, P., Pravec, P., Meyer, A. J., et al. (2024), *Dimorphos Orbit Determination from Mutual Events Photometry*, PSJ 5, 17 — https://arxiv.org/abs/2403.02804
   - Daly, R. T., Ernst, C. M., Barnouin, O. S., et al. (2023), *Successful kinetic impact into an asteroid for planetary defence*, Nature 616, 443–447 — https://doi.org/10.1038/s41586-023-05810-5
   - Thomas, C. A., et al. (2023), *Orbital period change of Dimorphos due to the DART kinetic impact*, Nature 616, 448–451 — https://doi.org/10.1038/s41586-023-05805-2
6. **66391 Moshup–Squannit (1999 KW4):**
   - Ostro, S. J., Margot, J.-L., Benner, L. A. M., et al. (2006), *Radar Imaging of Binary Near-Earth Asteroid (66391) 1999 KW4*, Science 314, 1276–1280 — https://doi.org/10.1126/science.1133622
   - Scheirich, P., Pravec, P., Kušnirák, P., et al. (2021), *A satellite orbit drift in binary near-Earth asteroids (66391) 1999 KW4 and (88710) 2001 SL9 — Indication of the BYORP effect*, Icarus 360, 114321 — https://arxiv.org/abs/1912.06456
7. **243 Ida–Dactyl:**
   - Belton, M. J. S., Chapman, C. R., Thomas, P. C., et al. (1995), *Bulk density of asteroid 243 Ida from the orbit of its satellite Dactyl*, Nature 374, 785–788 — https://doi.org/10.1038/374785a0
   - Belton, M. J. S., Mueller, B. E. A., D'Amario, L. A., et al. (1996), *The Discovery and Orbit of 1993 (243)1 Dactyl*, Icarus 120, 185–199 — https://doi.org/10.1006/icar.1996.0044
   - Petit, J.-M., Durda, D. D., Greenberg, R., Hurford, T. A., & Geissler, P. E. (1997), *The Long-Term Dynamics of Dactyl's Orbit*, Icarus 130, 177–197 — https://doi.org/10.1006/icar.1997.5788
8. **87 Sylvia–Romulus–Remus:**
   - Carry, B., Vernazza, P., Vachier, F., et al. (2021), *Evidence for differentiation of the most primitive small bodies*, A&A 650, A129 — https://arxiv.org/abs/2103.06349
   - Fang, J., Margot, J.-L., Rojo, P., et al. (2012), *Orbits, Masses, and Evolution of Main Belt Triple (87) Sylvia*, AJ 144, 70 — https://arxiv.org/abs/1206.5755
   - Marchis, F., Descamps, P., Hestroffer, D., & Berthier, J. (2005), *Discovery of the triple asteroidal system 87 Sylvia*, Nature 436, 822–824 — https://doi.org/10.1038/nature04018
9. **1998 WW31:**
   - Grundy, W. M., Noll, K. S., Roe, H. G., et al. (2019), *Mutual orbit orientations of transneptunian binaries*, Icarus 334, 62–78 — https://doi.org/10.1016/j.icarus.2019.03.035
   - Veillet, C., Parker, J. W., Griffin, I., et al. (2002), *The binary Kuiper-belt object 1998 WW31*, Nature 416, 711–713 — https://doi.org/10.1038/416711a
10. **2001 QW322:**
    - Parker, A. H., Kavelaars, J. J., Petit, J.-M., et al. (2011), *Characterization of Seven Ultra-Wide Trans-Neptunian Binaries*, ApJ 743, 1 — https://arxiv.org/abs/1108.2505
    - Petit, J.-M., Kavelaars, J. J., Gladman, B. J., et al. (2008), *The Extreme Kuiper Belt Binary 2001 QW322*, Science 322, 432–434 — https://doi.org/10.1126/science.1163148
11. **66652 Borasisi–Pabu:**
    - Grundy, W. M., Noll, K. S., Nimmo, F., et al. (2011), *Five New and Three Improved Mutual Orbits of Transneptunian Binaries*, Icarus 213, 678–692 — https://arxiv.org/abs/1103.2751
    - Noll, K. S., Stephens, D. C., Grundy, W. M., & Griffin, I. (2004), *The Orbit, Mass, and Albedo of Transneptunian Binary (66652) 1999 RZ253*, Icarus 172, 402–407 — https://doi.org/10.1016/j.icarus.2004.06.009
    - Vilenius, E., Kiss, C., Müller, T., et al. (2014), *TNOs are Cool X: Analysis of classical Kuiper belt objects from Herschel and Spitzer observations*, A&A 564, A35 — https://arxiv.org/abs/1403.6309
12. **88611 Teharonhiawako–Sawiskera:**
    - Grundy, W. M., Noll, K. S., Nimmo, F., et al. (2011), *Five New and Three Improved Mutual Orbits of Transneptunian Binaries*, Icarus 213, 678–692 — https://arxiv.org/abs/1103.2751
    - Osip, D. J., Kern, S. D., & Elliot, J. L. (2003), *Physical Characterization of the Binary Edgeworth-Kuiper Belt Object 2001 QT297*, Earth, Moon, and Planets 92, 409–421 — https://doi.org/10.1023/B:MOON.0000031955.71072.8d
    - Vilenius, E., Kiss, C., Müller, T., et al. (2014), *TNOs are Cool X*, A&A 564, A35 — https://arxiv.org/abs/1403.6309
13. **Jupiter–Pasiphae:**
    - Jacobson, R. A. (2025), *Ephemerides of the Jovian irregulars — JUP347* (NASA/JPL SSD Mean Elements) — https://ssd.jpl.nasa.gov/sats/elem/
    - Brozović, M., & Jacobson, R. A. (2017), *The Orbits of Jupiter's Irregular Satellites*, AJ 153, 147 — https://doi.org/10.3847/1538-3881/aa5e4d
    - Grav, T., Bauer, J. M., Mainzer, A. K., et al. (2015), *NEOWISE: Observations of the Irregular Satellites of Jupiter and Saturn*, ApJ 809, 3 — https://arxiv.org/abs/1505.07820
14. **Neptune–Nereid:**
    - Jacobson, R. A. (2024), *Update of the orbit of the irregular Neptunian satellite Nereid with data through 2021 — NEP105* (NASA/JPL SSD Mean Elements) — https://ssd.jpl.nasa.gov/sats/elem/
    - Jacobson, R. A. (2009), *The Orbits of the Neptunian Satellites and the Orientation of the Pole of Neptune*, AJ 137, 4322–4329 — https://doi.org/10.1088/0004-6256/137/5/4322
    - Kiss, C., Pál, A., Farkas-Takács, A. I., et al. (2016), *Nereid from space: Rotation, size and shape analysis from Kepler/K2, Herschel and Spitzer observations*, MNRAS 457, 2908–2917 — https://arxiv.org/abs/1601.02395
