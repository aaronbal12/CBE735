# Rh(111) 3x3 — results summary (WGS step 1: H2O* -> OH* + H*)

All energies are VASP E0 (sigma -> 0), PBE, 400 eV. Paths are relative to the repo root (`~/work/proj` on Euclid). Energies in eV, frequencies in cm-1.

## 1. Energy profile: H2O* -> OH* + H*

| state | E0 | E - E(IS) | max force (eV/A) | folder | job |
|---|---|---|---|---|---|
| IS: H2O* top | -196.5978 | 0.000 | 0.018 | `ads/H2O/top` | 39719 |
| **TS1: O-H scission** | -195.6533 | **+0.944** | 0.004 (CI image) | `neb/H2O_to_OH_H/split/ci_IS_to_bridge_fire2/04` | 50766 |
| Int: OH* bridge + H* hcp | -196.3828 | +0.215 | 0.015 | `ads/OH_H_intermediate` | 50915 |
| TS2: H* hcp -> fcc hop | pending | pending | - | `neb/H2O_to_OH_H/split/neb_Hhcp_to_fcc` | not run |
| OH* bridge + H* fcc | -196.3475 | +0.250 | 0.019 | `ads/OH_bridge_H` | 50064 |
| TS3: OH* bridge -> fcc hop | -196.2591 | +0.339 (+0.088 from bridge) | 0.020 | `neb/H2O_to_OH_H/split/neb_bridge_to_fcc/02` | 50135 |
| FS: OH* fcc + H* fcc | -196.3728 | +0.225 | 0.019 | `ads/OH_H` | 49985 |

- **Ea (H2O* -> OH* + H*) = 0.944 eV**, ZPE-corrected about 0.76 eV (0.944 + 0.439 - 0.625).
- **Reaction energy** (co-adsorbed FS) = +0.225 eV. At infinite separation (OH* fcc + H* fcc in separate slabs) it is +0.142 eV.
- The TS1 band is converged at the climbing image only. The tail has the H* hcp intermediate, so the band is being re-run split: `split/ci_IS_to_Hhcp` (IS -> Int) and `split/neb_Hhcp_to_fcc` (Int -> OH* bridge + H* fcc).

## 2. NEB / CI-NEB runs

| step | folder | images | result | status |
|---|---|---|---|---|
| IS -> OH* bridge + H* fcc, regular NEB | `split/neb_IS_to_bridge` | 7 | peak 0.96 eV (image 04) | converged (EDIFFG -0.2), job 50077 |
| same, CI, FIRE + capped steps | `split/ci_IS_to_bridge_fire2` | 7 | **CI 0.944 eV, 0.004 eV/A** | CI converged; tail not, job 50766 |
| same, CI, straightened tail | `split/ci_IS_to_bridge_fire3` | 7 | CI 0.944 eV (image 03, 0.0002 eV/A) | tail took the hcp detour again; cancelled, job 50829 |
| IS -> Int (H* hcp), CI | `split/ci_IS_to_Hhcp` | 5 | - | staged, not run |
| Int -> OH* bridge + H* fcc, CI | `split/neb_Hhcp_to_fcc` | 3 | - | staged, not run |
| OH* bridge -> fcc, CI | `split/neb_bridge_to_fcc` | 3 | **0.088 eV** (image 02) | **fully converged**, jobs 50078/50079/50114/50135 |
| full path, regular + CI (superseded) | `full/neb`, `full/cineb` | 7 | 0.85 / 0.83 eV | not converged (kinked at the OH bridge) |
| failed / dropped | `split/ci_IS_to_bridge_damped`, `ci_IS_to_bridge_fire`, `ci_IS_to_bridge_qm` | 7 | - | band fell apart |

All NEB folders are under `neb/H2O_to_OH_H/`. CI settings that worked (fire2): `IBRION = 3`, `POTIM = 0`, `IOPT = 7` (FIRE), `MAXMOVE = 0.1`, `TIMESTEP = 0.05`, `LCLIMB = .TRUE.`, `EDIFFG = -0.02`.

## 3. Vibrational frequencies (cm-1)

| species | folder | job | real modes | imaginary | ZPE (eV) |
|---|---|---|---|---|---|
| **TS1** (fire2 CI image) | `vib/TS_H2O_to_OH_ci` | 50830 | 3626, 1240, 737, 548, 443, 224, 176, 85 | **490i** (one) | 0.439 |
| TS1, equivalent saddle (old FIRE image 04, 0.943 eV) | `vib/TS_H2O_to_OH_bridge` | 50763 | 3638, 911, 692, 573, 417, 223, 110, 92 | 790i (one) | 0.413 |
| **TS3** (OH bridge -> fcc) | `vib/TS_OH_bridge_fcc` | 50162 | 3645, 1196, 830, 577, 533, 384, 255, 119 | **264i** (one) | 0.467 |
| H2O* top | `vib/H2O_top` | 45050 | 3660, 3554, 1533, 484, 476, 190, 94, 86 | 60i (soft rotation) | 0.625 |
| H2* top | `vib/H2_top` | 45033 | 2282, 1785, 825, 345, 249, 65 | none | 0.344 |
| CO* hcp | `vib/CO_hcp` | 44059 | 1749, 336, 261, 260, 147, 146 | none | 0.180 |
| CO* top | `vib/CO_top` | 45650 | 1930, 461, 234, 233 | 40i, 43i | 0.177 |
| CO2* fcc | `vib/CO2_fcc` | 45459 | 2356, 1317, 627, 620, 25, 6 | 20i, 24i, 38i | 0.307 |
| H2(g) | `gas/H2/vib` | 44064 | 4303 (stretch) | rot/trans only | 0.267 |
| CO(g) | `gas/CO/vib` | 44066 | 2128 (stretch) | rot/trans only | 0.132 |
| CO2(g) | `gas/CO2/vib` | 44060 | 2372, 1321, 630, 630 | rot/trans only | 0.307 |
| H* fcc, OH* fcc, O* fcc | `vib/H_fcc`, `vib/OH_fcc`, `vib/O_fcc` | - | not run | - | - |

Adsorbate ZPEs sum every real mode. Gas ZPEs use only the true vibrations; the near-zero rotation/translation modes are left out.

## 4. Reference and adsorption energies (E0, eV)

| system | E0 | folder | note |
|---|---|---|---|
| clean Rh(111) 3x3 | -182.0573 | `clean/Rh` | 27 Rh, all fixed |
| H2(g) | -6.7596 | `gas/H2/relax` | |
| CO(g) | -14.7977 | `gas/CO/relax` | |
| CO2(g) | -22.9895 | `gas/CO2/relax` | |
| H2O(g) | not run | `gas/H2O/relax` | staged only |

Most stable site for each adsorbate (other sites in `ads/<species>/<site>`; "bridge" for H, O and OH relaxed into fcc):

| adsorbate | best site | E0 | 2nd site (E0, dE) | folder |
|---|---|---|---|---|
| H* | fcc | -185.8833 | hcp -185.8450 (+0.038) | `ads/H/fcc_hollow` |
| O* | fcc | -188.8813 | hcp -188.7365 (+0.145) | `ads/O/fcc_hollow` |
| OH* | fcc | -192.6296 | hcp -192.4551 (+0.174) | `ads/OH/fcc_hollow` |
| H2O* | top | -196.5978 | others not converged | `ads/H2O/top` |
| CO* | hcp | -198.6393 | top -198.5610 (+0.078) | `ads/CO/hcp_hollow` |
| CO2* | fcc | -205.0688 | all sites within 0.004 (physisorbed) | `ads/CO2/fcc_hollow` |
| H2* | top | -189.1795 | hollows -188.82 (desorbed) | `ads/H2/top` |

- E_ads(H*, vs 1/2 H2) = -185.8833 + 182.0573 + 3.3798 = **-0.446 eV**.
- E_ads(CO*) = -198.6393 + 182.0573 + 14.7977 = **-1.784 eV**.
- E_ads(CO2*) = -205.0688 + 182.0573 + 22.9895 = **-0.022 eV** (physisorbed).
