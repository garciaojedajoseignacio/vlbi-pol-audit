# A Noise-Bias-Free Cross-Band Method for Upper Limits on Short-Timescale Stokes $V$ Variability in EHT 2017 VLBI Data (`vlbi-pol-audit` v0.2.1)

> **Historical version (v0.2.1).** This Markdown file is retained as an earlier translation. The current manuscript is [main.pdf](main.pdf) / [main.tex](main.tex), describing vlbi-pol-audit v0.2.4, published at https://github.com/garciaojedajoseignacio/vlbi-pol-audit with tag `v0.2.4`.

**Author:** José Ignacio García Ojeda (Actimbar SpA, Osorno, Chile — Independent Researcher)
**Software and version:** `vlbi-pol-audit` `v0.2.1` ([github.com/garciaojedajoseignacio/vlbi-pol-audit](https://github.com/garciaojedajoseignacio/vlbi-pol-audit), codebase at commit `50a2530d29c975e934f4b49c88df5de2ec15f7d4`)
**Cutoff date:** December 31, 2026 (UTC-3)
**Nature of this work:** Methodological bounding and reproducible validation study. **This work does not constitute an astrophysical discovery** or a positive detection of variable circular polarization.

---

## Abstract

We present a reproducible method to set upper limits on short-timescale variability ($\tau \in [10, 120]\,\mathrm{s}$) of the signed net circular polarization, $v_{\text{net}} = \mathrm{Re}(V/I)$, in public intra-site baseline visibilities from the Event Horizon Telescope (EHT) 2017 campaign. The method is implemented in the open-source Python package `vlbi-pol-audit` (`v0.2.1`). The main estimator uses the cross-covariance and the cross-structure function between the independent `hi` and `lo` sub-bands (centered at $229.1$ and $227.1\,\mathrm{GHz}$). Under independent thermal noise in the two sub-bands, the cross estimator is free of the additive thermal-noise variance bias, and working with signed $\mathrm{Re}(V/I)$ avoids the Rice bias associated with $|V|$. Using the 24 public UVFITS files of Sgr A\* (`2024-D02-01`, DOI [`10.25739/k39c-mh27`](https://doi.org/10.25739/k39c-mh27)) and M87\* (`2023-D01-01`, DOI [`10.25739/q46m-m857`](https://doi.org/10.25739/q46m-m857)), with 68,503 records and 29,937 `hi/lo` pairs, the combined 95% upper limit (UL95) on Sgr A\* is **$0.0350\text{–}0.0438\%$** and the conservative limit (worst day-pipeline set) is **$0.1723\%$**, with no significant excess over the M87\* HOPS instrumental control ($q_{\text{BH}} = 0.9767$ across all three bins). As an additional instrumental reference, the 8 M87\* HOPS `ALMArot` files give a combined 95% upper limit of **$0.1250\text{–}0.1661\%$** and a conservative limit of **$0.2702\%$**, with band-dependent sign changes in the mean $v_{\text{net}}$ consistent with residual R/L gain offsets. We also document why an analogous audit of the 2017 calibrators 3C 279 and OJ 287 is currently blocked by the lack of public full-Stokes calibrated UVFITS, and why their high linear polarization ($m_L \sim 5\text{–}15\%$) means they are not guaranteed nulls of $V = 0$. This is a methodological bounding study and does not claim a detection of variable circular polarization.

---

## 1. Introduction

Circular polarimetry (Stokes $V$) in very long baseline interferometry (VLBI) at $230\,\mathrm{GHz}$ is sensitive to plasma composition, magnetic field geometry, and Faraday conversion near the event horizon of supermassive black holes (Bower et al. 2018, DOI [`10.3847/1538-4357/aae983`](https://doi.org/10.3847/1538-4357/aae983); EHT Collaboration 2023, DOI [`10.3847/2041-8213/acff70`](https://doi.org/10.3847/2041-8213/acff70); EHT Collaboration 2024, DOI [`10.3847/2041-8213/ad2df0`](https://doi.org/10.3847/2041-8213/ad2df0); Emami et al. 2021, DOI [`10.3847/1538-4357/ac2950`](https://doi.org/10.3847/1538-4357/ac2950)). However, measuring or bounding rapid variability in $V/I$ from public calibrated EHT data products faces three well-known instrumental and statistical obstacles:

1. **Rice bias in the modulus $|V|$:** operating on $|V|/I$ in the low signal-to-noise regime introduces a positive bias of order $\sigma_V \sqrt{\pi/2}$ (Rice 1944, DOI [`10.1002/j.1538-7305.1944.tb00874.x`](https://doi.org/10.1002/j.1538-7305.1944.tb00874.x); Rice 1945, DOI [`10.1002/j.1538-7305.1945.tb00453.x`](https://doi.org/10.1002/j.1538-7305.1945.tb00453.x)) that depends on instantaneous sensitivity and can be mistaken for real variability.
2. **R/L calibration floor and polarimetric leakage:** relative gains between right- and left-hand circular polarizations ($g_R/g_L$) and instrumental leakage terms (*D-terms*; Hamaker et al. 1996, DOI [`10.1051/aas:1996146`](https://doi.org/10.1051/aas:1996146); EHT Collaboration 2019 Paper III, DOI [`10.3847/2041-8213/ab0c57`](https://doi.org/10.3847/2041-8213/ab0c57)) mix Stokes $I$, $Q$, and $U$ into $V$. In the public EHT 2017 products, the R/L gain calibration of Sgr A\* and M87\* CASA assumes $V_{\text{intrinsic}} = 0$, which attenuates slow variations and sets a systematic floor of $\sim 0.8\text{–}1\%$ between sub-bands and pipelines.
3. **Thermal noise in auto-variances:** the standard temporal variance of $v(t)$ within a single band contains the additive term $\langle \epsilon^2 \rangle > 0$, whose subtraction depends on the accuracy of the visibility weights.

The objective of this work is **strictly methodological**: to document a noise-bias-free cross-band estimator implemented in `vlbi-pol-audit` `v0.2.1`, verify its exact reproducibility on public EHT 2017 data, quantify the M87\* HOPS instrumental reference, and state explicitly what can and cannot be claimed with the available software and data.

---

## 2. Methodology

### 2.1 Public Data and Traceability

The primary analysis uses exclusively public calibrated EHT 2017 data products released under the ODC-PDDL 1.0 license:

- **Sgr A\* (target):** product `2024-D02-01` (DOI [`10.25739/k39c-mh27`](https://doi.org/10.25739/k39c-mh27); EHT Collaboration 2024, DOI [`10.3847/2041-8213/ad2df0`](https://doi.org/10.3847/2041-8213/ad2df0)), 8 UVFITS files corresponding to days of year (DOY) 096 and 097, `hi` ($229.1\,\mathrm{GHz}$) and `lo` ($227.1\,\mathrm{GHz}$) sub-bands, processed with the CASA (rPICARD; Janssen et al. 2019, DOI [`10.1051/0004-6361/201935181`](https://doi.org/10.1051/0004-6361/201935181)) and EHT-HOPS (Blackburn et al. 2019, DOI [`10.3847/1538-4357/ab328d`](https://doi.org/10.3847/1538-4357/ab328d)) pipelines.
- **M87\* (instrumental control):** product `2023-D01-01` (DOI [`10.25739/q46m-m857`](https://doi.org/10.25739/q46m-m857); EHT Collaboration 2023, DOI [`10.3847/2041-8213/acff70`](https://doi.org/10.3847/2041-8213/acff70)), 16 UVFITS files (DOY 095, 096, 100, and 101; `hi`/`lo`; CASA and HOPS `ALMArot`). The 8 HOPS `zbl-dtcal+selfcal` files are excluded by default (`--exclude-stage zbl`) because zero-baseline self-calibration absorbs intra-site signal.

Each run generates `run_metadata.json` containing the SHA-256 hashes of all input UVFITS files, dependency versions, CLI parameters, and the pseudorandom seed. Appendix A lists all 24 verified SHA-256 hashes. The built-in reader (`fitsio.py`) implements the FITS/UVFITS random-groups specification and AIPS AN tables (Pence et al. 2010, DOI [`10.1051/0004-6361/201015362`](https://doi.org/10.1051/0004-6361/201015362)) without requiring `astropy` at runtime, and is cross-checked against `astropy` in the test suite.

### 2.2 Sign Preservation and IAU/IEEE Convention

Following the IAU/IEEE radio interferometry convention (Hamaker et al. 1996, DOI [`10.1051/aas:1996146`](https://doi.org/10.1051/aas:1996146)), we form from the circular correlations $RR$ and $LL$:

$$I = \frac{RR + LL}{2}, \qquad V = \frac{RR - LL}{2}, \qquad v_{\text{net}} = \mathrm{Re}\!\left(\frac{V}{I}\right).$$

On a near-zero-spacing intra-site baseline (ALMA–APEX, `AA-AP`), the visibility measures the integrated flux without resolving microarcsecond-scale structure, so $\mathrm{Re}(V/I)$ preserves the sign of the net circular polarization and $\mathrm{Im}(V/I)$ serves as a control channel for noise and phase errors. Physical timescales are expressed in gravitational time units $r_g/c = GM/c^3$, using $M_{\text{Sgr A*}} = 4.0 \times 10^6\,M_\odot$ ($r_g/c = 19.70\,\mathrm{s}$; EHT Collaboration 2022 Paper I, DOI [`10.3847/2041-8213/ac6674`](https://doi.org/10.3847/2041-8213/ac6674)) and $M_{\text{M87*}} = 6.5 \times 10^9\,M_\odot$ ($r_g/c = 32{,}017\,\mathrm{s} \approx 8.9\,\mathrm{h}$; EHT Collaboration 2019 Paper I, DOI [`10.3847/2041-8213/ab0ec7`](https://doi.org/10.3847/2041-8213/ab0ec7)).

### 2.3 `hi/lo` Sub-Band Pairing

Records from the `hi` and `lo` sub-bands are paired by default via one-to-one nearest-neighbor matching with a $\pm 5\,\mathrm{s}$ tolerance (`--pairing nearest`), avoiding the rounding collisions at $x5.000\,\mathrm{s}$ boundaries observed in the legacy `round(jd·86400/10)` pairing (`--pairing legacy_round`).

### 2.4 Noise-Bias-Free Cross Estimator

**Two-band signal-plus-noise model.** For each paired $10\,\mathrm{s}$ visibility record $k$ at epoch $t_k$ in scan $m(k)$, let $v_{\text{hi},k} = \mathrm{Re}(V/I)_{\text{hi},k}$ and $v_{\text{lo},k} = \mathrm{Re}(V/I)_{\text{lo},k}$ denote the signed circular-polarization ratios in the disjoint `hi` ($229.1\,\mathrm{GHz}$) and `lo` ($227.1\,\mathrm{GHz}$) sub-bands, with formal thermal uncertainties $\sigma_{\text{hi},k} = \sigma_{V,\text{hi},k}/|I_{\text{hi},k}|$ and $\sigma_{\text{lo},k} = \sigma_{V,\text{lo},k}/|I_{\text{lo},k}|$ ($|I|/\sigma_I \gg 1$). In the idealized two-band model without common-mode systematics,

$v_{\text{hi}}(t) = s(t) + \epsilon_{\text{hi}}(t), \qquad v_{\text{lo}}(t) = s(t) + \epsilon_{\text{lo}}(t),$

where $s(t)$ is the weakly stationary intrinsic sky signal with variance $\mathrm{Var}(s) = \sigma_s^2$ and autocorrelation $\rho_s(\tau)$, and the thermal noise terms satisfy $\mathbb{E}[\epsilon_{\text{hi}}] = \mathbb{E}[\epsilon_{\text{lo}}] = 0$, $\mathrm{Cov}(\epsilon_{\text{hi}}(t), \epsilon_{\text{lo}}(t')) = 0$, and $\mathrm{Cov}(s(t), \epsilon_b(t')) = 0$. In real VLBI data, common-mode systematics $c_{\text{hi}}, c_{\text{lo}}$ and optically thin Faraday conversion ($V \propto \nu^{-3}$; Jones & O'Dell 1977) with $\alpha = (229.1/227.1)^{-3} \approx 0.97404$ generalize this to $v_{\text{hi}} = \alpha s + c_{\text{hi}} + \epsilon_{\text{hi}}$, $v_{\text{lo}} = s + c_{\text{lo}} + \epsilon_{\text{lo}}$. Thermal noise still drops out, but common-mode systematics do not cancel ($\mathrm{Cov}(c_{\text{hi}}, c_{\text{lo}}) > 0$ adds to the cross estimator), making the bound an upper limit on sky variability and motivating the M87\* HOPS control. In `estimators.py`, neither `cross_covariance` nor `cross_structure_function` rescales by $\alpha$ (effectively $\alpha = 1$, a $1.3\%$ RMS difference since $\sqrt{0.974} \approx 0.987$), whereas `null_tests.burst_detection` explicitly applies `FARADAY_HI_LO = 0.974` to the second band during injection.

**Zero thermal-noise bias.** Under the idealized model, $\mathrm{Cov}_{\times}(v_{\text{hi}}, v_{\text{lo}}) = \mathrm{Var}(s)$ (with no additive thermal-noise variance bias; empirically weighted by $w_k = 1/(\sigma_{\text{hi},k}\sigma_{\text{lo},k})$ in `intra_scan` and `entre_scans`, both enforcing $\ge 5$ degrees of freedom: $N - N_{\text{scan}} \ge 5$ in `intra_scan` and $N_{\text{scan}} \ge 5$ in `entre_scans`). Similarly, the classical cross-structure function satisfies $S_{\times}(\tau) = \mathbb{E}[\Delta v_{\text{hi}}\,\Delta v_{\text{lo}}] = 2\,\mathrm{Var}(s)(1 - \rho_s(\tau))$. The package implements the variance-normalized (half) cross-structure function directly:

$D_{\times}(\tau_k) \equiv \frac{1}{2} S_{\times}(\tau_k) = \frac{1}{2 N_k} \sum_{(i,j) \in \mathcal{P}_k} (\tilde{v}_{\text{hi},j} - \tilde{v}_{\text{hi},i})(\tilde{v}_{\text{lo},j} - \tilde{v}_{\text{lo},i}),$

with $N_k \ge 20$ pairs per bin and $\mathbb{E}[D_{\times}(\tau)] = \mathrm{Var}(s)(1 - \rho_s(\tau))$.

**RMS amplitude, scan-block null SE, and UL95.** Because $D_{\times} = S_{\times}/2$ already includes the factor of $1/2$, $\sigma_{\times} = \sqrt{\max(0, D_{\times})} = \sqrt{\max(0, S_{\times}/2)}$ (signed output: $\mathrm{sign}(D_{\times})\sqrt{|D_{\times}|}$). The null standard error $\mathrm{sd}_{\text{null}}(\tau_k)$ is estimated non-parametrically by scan-wise Rademacher sign-flipping of $\tilde{v}_{\text{hi}}$ (`nsim = 500` realizations; warning when $N_{\text{scan}} \le 9$, exact enumeration of all $2^{N_{\text{scan}}}$ flips in `burst_detection`). The one-sided 95% upper limit implemented in `upper_limit` floors $D_{\times}$ at $0$ *before* adding $1.645\,\mathrm{sd}_{\text{null}}$:

$\mathrm{UL95}(\tau_k) = \sqrt{\max\big(D_{\times}(\tau_k),\, 0\big) + 1.645\,\mathrm{sd}_{\text{null}}(\tau_k)}.$

**Three reported bounds (`summarize_bounds`).** Across day–pipeline sets $g \in \mathcal{G}$ and short-timescale bins $\mathcal{K}_{\text{short}}$ ($\tau_{\text{hi}} \le 120\,\mathrm{s}$): (1) **Per-set UL95** is $\mathrm{UL95}_{g,k} = \sqrt{\max(D_{g,k},0) + 1.645\,e_{g,k}}$; (2) **Combined UL95** aggregates sets per bin via inverse-variance weighting ($w_{g,k} = 1/e_{g,k}^2$) into $(\widehat{D}_{\text{comb},k}, e_{\text{comb},k})$ and applies `upper_limit`; (3) **Conservative UL95** is $\max_{k \in \mathcal{K}_{\text{short}}} \max_{g \in \mathcal{G}} \mathrm{UL95}_{g,k}$. Against the M87\* HOPS control $(\widehat{D}_{\text{ctrl},k}, e_{\text{ctrl},k})$, $z_{\text{obj}-\text{ctrl},k} = (\widehat{D}_{\text{comb},k} - \widehat{D}_{\text{ctrl},k})/\sqrt{e_{\text{comb},k}^2 + e_{\text{ctrl},k}^2}$ and $p_k = 1 - \Phi(z_{\text{obj}-\text{ctrl},k})$. This cross estimator is an original method of `vlbi-pol-audit` (labeled `MISSING_VERIFIED_SOURCE` in `docs/FUENTES.md` because it has no prior publication with a DOI; its unbiasedness under thermal noise is verified in `tests/test_cross_estimator_null.py`).

### 2.5 Instrumental Control, Null Tests, Injection, and Diagnostics

- **Instrumental control:** M87\* HOPS (`ALMArot`) serves as a control from the same campaign and array whose dynamical timescale ($r_g/c \approx 8.9\,\mathrm{h}$) is $\sim 1{,}625$ times longer than that of Sgr A\* ($19.7\,\mathrm{s}$), so over $\tau \in [10, 120]\,\mathrm{s}$ any observable variation in M87\* is dominated by the instrumental floor. M87\* CASA is excluded from the control because its R/L calibration imposing $V = 0$ underestimates the instrumental floor.
- **False discovery rate (FDR) control:** Benjamini–Hochberg correction (`q_BH`; Benjamini & Hochberg 1995, DOI [`10.1111/j.2517-6161.1995.tb02031.x`](https://doi.org/10.1111/j.2517-6161.1995.tb02031.x)).
- **Burst injection and recovery:** square bursts of duration $20\,\mathrm{s}$ and $60\,\mathrm{s}$ are injected at rates of $2\,\mathrm{h}^{-1}$ and $10\,\mathrm{h}^{-1}$, applying the inter-band Faraday conversion ratio $(229.1/227.1)^{-3} = 0.97404$ (`FARADAY_HI_LO = 0.974`; Jones & O'Dell 1977, DOI [`10.1086/155278`](https://doi.org/10.1086/155278)), to find the 95% recovery amplitude $A_{95}$.
- **Instrumental diagnostics:** correlations of $v_{\text{net}}$ with ALMA elevation, number of stations per scan, $\mathrm{SNR}_I$ drops, and `intra` vs. `larga` baseline contrast.
- **Seed reproducibility:** each Monte Carlo test derives its generator via `SeedSequence([seed, crc32(clave)])`, making results invariant to execution order.

### 2.6 Critical Fixes Implemented in `v0.2.1`

<!-- TODO: For final journal/arXiv submission, consider moving this software changelog subsection to a brief appendix or keeping it in the repository changelog. -->

Following the formal audit of `v0.2.0` (`docs/AUDITORIA_0.2.0_20261231.md`), version `0.2.1` (commit `50a2530`) incorporated exclusively three critical fixes without altering the estimator logic or the H1′ results:

1. **Graceful handling of missing intra-site baselines or empty groups:** `summarize_bounds` and `audit.run` degrade explicitly with a well-formed empty table and warning instead of failing with `AttributeError`/`StopIteration`, and the CLI adds `--sf-class intra|corta|larga`.
2. **Generalization of `io.py` for calibrators:** resolution of FITS axes (`STOKES`, `FREQ`, `IF`, `RA`, `DEC`) via `CTYPEk` instead of fixed `CRVAL4/6/7` indices; extension of `NAME_RE` to accept `-` and `+` (such as `J1924-2914` and `0851+202`); `log.warning` for every discarded `.uvfits` file; and explicit rejection with a warning for files with $>1$ channel or $>1$ IF (avoiding uncontrolled averaging that could contaminate $V$ through Faraday rotation or bandpass effects).
3. **Degrees-of-freedom guards and degenerate null space:** enforcement of the minimum degrees of freedom in `intra_scan` as well (preventing `amp_UL95 = 0.0` with 1 sample per scan), a warning when $N_{\text{scan}} \le 9$, and exact enumeration of all $2^{N_{\text{scan}}}$ sign flips in `burst_detection` when $N_{\text{scan}} \le 9$.

---

## 3. Results

### 3.1 Exact Reproduction of H1′ (Sgr A\* Target vs. M87\* HOPS Control)

<!-- TODO: Make this section fully self-contained with respect to internal report H1' (M8, MISSING_VERIFIED_SOURCE) or link public docs/INFORME_H1prima_resumen.md. -->

The complete run of `vlbi-pol-audit v0.2.1` (December 31, 2026) over the 24 public UVFITS files reproduces **byte for byte** the 5 CSV files in `validation/validacion_box/`, the `resultados.json` file (except `tiempo_s`), and all 24/24 SHA-256 hashes in `run_metadata.json`. The full test suite passes: **36/36** with real data and `astropy` (`35` passed + `1` skipped without data).

- **Processed volume:** $68{,}503$ records and $29{,}937$ `hi/lo` pairs.
- **Sgr A\* UL95 bounds in $\tau \in [10, 120]\,\mathrm{s}$ (`intra` AA-AP class):**
  - **Combined UL95:** **$0.0350\% \text{–} 0.0438\%$** (`0.0003502 – 0.0004382`).
  - **Per-set UL95 (range):** **$0.0395\% \text{–} 0.1723\%$** (`96_casa`: `0.0395–0.0725%`; `96_hops`: `0.0414–0.0540%`; `97_casa`: `0.1221–0.1723%`; `97_hops`: `0.1128–0.1392%`).
  - **Conservative UL95 (worst set):** **$0.1723\%$** (`0.0017232`).

| $\tau$ bin (s) | $\tau / (r_g/c)$ (Sgr A\*) | Sgr A\* combined UL95 (%) | Max per-set UL95 (%) | M87\* HOPS control RMS (%) | Excess UL95 (%) | $z_{\text{obj}-\text{ctrl}}$ | $q_{\text{BH}}$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| $10\text{–}30$ | $0.88$ | $0.0350$ | $0.1221$ | $0.0855$ | $0.0916$ | $-1.71$ | $0.9767$ |
| $30\text{–}60$ | $2.15$ | $0.0438$ | $0.1373$ | $0.0865$ | $0.0958$ | $-1.20$ | $0.9767$ |
| $60\text{–}120$ | $4.31$ | $0.0388$ | $0.1723$ | $0.1198$ | $0.1155$ | $-1.78$ | $0.9767$ |

Across all three short-timescale $\tau$ bins, the difference statistic $z_{\text{obj}-\text{ctrl}}$ is negative ($-1.20$ to $-1.78$, $q_{\text{BH}} = 0.9767$): Sgr A\* shows no excess intra-scan variability over the M87\* HOPS instrumental control. The identical value $q_{\text{BH}} = 0.9767$ across all three bins is a mathematical consequence of the Benjamini–Hochberg step-up monotonicity recursion $q_{(k)} = \min(q_{(k+1)}, (m/k)p_{(k)})$ applied to all $m = 11$ lag bins ($10\text{–}38{,}400\,\mathrm{s}$): although the three short-timescale bins have distinct one-sided $p$-values ($0.9561$, $0.8853$, $0.9625$; ranks 8, 7, 10), the largest $p$-value occurs in the $19{,}200\text{–}38{,}400\,\mathrm{s}$ bin ($z = -1.99$, $p_{(11)} = 0.976713$), and $(11/k)p_{(k)} \ge 1.0587 > 0.976713$ for all ranks $k = 4\text{–}10$, clipping all eight negative-$z$ bins to $q_{\text{BH}} = 0.976713$.

- **Cross-covariance:** 80 of 130 tests yield $q_{\text{BH}} < 0.05$, reflecting instrumental structure and inter-scan offsets. Median intra-site RMS amplitudes in $\mathrm{Re}(V/I)$ are $0.0700\%$ (`intra_scan`) and $0.3245\%$ (`entre_scans`) in Sgr A\*, versus $0.1346\%$ (`intra_scan`) and $0.1206\%$ (`entre_scans`) in M87\* (in the $\mathrm{Im}(V/I)$ control channel: $0.0477\%$ intra-scan in Sgr A\* and $0.0342\%$ in M87\*).
- **Burst injection ($A_{95}$) and DOY 097 baseline threshold:** in `burst_detection`, the baseline threshold $\mathrm{thr}_{95}$ is the 95th percentile of the scan-wise sign-flip null of $D_{\times}([10, 120]\,\mathrm{s})$ (`nnull = 300`) on uninjected data. Both DOY 097 sets ($N_{\text{scan}} = 24$, not a small-$N_{\text{scan}}$ artifact) already exceed $\mathrm{thr}_{95}$ without injection (`umbral_superado_sin_inyeccion = true`): `97_casa` has $D_{\times,\text{obs}} = 1.3484 \times 10^{-6}$ (RMS $\approx 0.116\%$) vs. $\mathrm{thr}_{95} = 1.0387 \times 10^{-6}$ ($p_{\text{obs}} = 0.0033$), and `97_hops` has $9.8283 \times 10^{-7}$ (RMS $\approx 0.099\%$) vs. $6.3946 \times 10^{-7}$ ($p_{\text{obs}} = 0.0033$), comparable to the M87\* HOPS instrumental floor ($0.0855\text{–}0.1198\%$ RMS) and consistent with common-mode intra-scan systematics. Because `obs > thr95` already holds at $A = 0$, every grid amplitude yields `frac_detect = 1.000` and collapses raw $A_{95}$ artificially to $0.05\%$, so both DOY 097 sets are excluded from `A95_peor_conjunto`. Among the informative DOY 096 sets ($p_{\text{obs}} = 0.4153$ and $0.8870$), the worst set reaches $A_{95} = 0.8\%$ for $20\,\mathrm{s}$ bursts at $10\,\mathrm{h}^{-1}$ (`0.4%` in `96_casa` and `0.8%` in `96_hops`) and $A_{95} = 0.4\%$ for $60\,\mathrm{s}$ bursts at $10\,\mathrm{h}^{-1}$; at a rate of $2\,\mathrm{h}^{-1}$ no grid amplitude reached 95% recovery (`null`).
- **Instrumental diagnostics:** significant elevation dependence ($q_{\text{BH}} < 0.05$) in 5/24 files, station-count dependence in 1/24, low-elevation fraction $2.80\%$, $\mathrm{SNR}_I$ drop fraction $0.49\%$, artifacts $0/9$, and significant `intra` vs. `larga` difference ($|z| > 3$) in 14/24 files.

### 3.2 M87\* HOPS Instrumental Reference Run with `v0.2.1`

The complete artifacts (CSVs, `resultados.json`, sanitized `run_metadata.json` with the 8 SHA-256 hashes of the `ALMArot` UVFITS files, `series_hi_lo.csv`, and 4 PNG figures) are stored in `resultados_calibradores_2017/referencia_m87_hops/`, with a detailed report in `docs/AUDITORIA_CALIBRADORES_2017.md`.

- **M87\* HOPS UL95 bounds** ($\tau \in [10, 120]\,\mathrm{s}$, `intra` AA-AP class):
  - **Combined UL95:** **$0.1250\% \text{–} 0.1661\%$** (`0.001250 – 0.001661`).
  - **Per-set UL95:** **$0.1177\% \text{–} 0.2702\%$** (`95_hops`: `0.2216–0.2560%`; `96_hops`: `0.2317–0.2702%`; `100_hops`: `0.1177–0.1605%`; `101_hops`: `0.1473–0.2427%`).
  - **Conservative UL95:** **$0.2702\%$** (`0.002702`).
- **Mean $v_{\text{net}}$ per band (`intra` class):**
  - DOY 95: `−0.6792%` (`hi`) vs. `+0.8825%` (`lo`)
  - DOY 96: `−0.4567%` (`hi`) vs. `+1.3284%` (`lo`)
  - DOY 100: `−0.0074%` (`hi`) vs. `+1.6748%` (`lo`)
  - DOY 101: `−0.9723%` (`hi`) vs. `+1.0755%` (`lo`)
  The systematic sign change between `hi` and `lo` evidences band-dependent residual R/L gain offsets on the order of $\sim 1\%$.
- **`hi/lo` cross-variance in $\mathrm{Re}(V/I)$ (`intra` class):** `intra_scan` between **$0.1312\%$** (DOY 100) and **$0.3262\%$** (DOY 96); `entre_scans` between **$0.3161\%$** (DOY 95) and **$0.8357\%$** (DOY 100).
- **Diagnostics on DOY 96:** significant correlation of `lo` with elevation ($\rho = +0.684$, $q_{\text{BH}} = 0.0070$) and of `hi` with stations per scan ($\rho = +0.740$, $q_{\text{BH}} = 4.39 \times 10^{-4}$).
- **Production validation of `v0.2.1` fix #3:** DOY 95 ($N_{\text{scan}} = 5$) and DOY 100 ($N_{\text{scan}} = 6$) triggered the discrete null-space warning and executed exact enumeration of sign flips ($2^5 = 32$ and $2^6 = 64$ combinations, respectively).

<!-- KNOWN FIGURE DEFECTS (do not alter PNGs here; regenerate before submission):
     1. sf_cruzada_y_cotas.png: stray "r_g/c" label at bottom-right with no axis, legend typo/rendering issue ("Ev_net" / "δv_net"), Spanish labels, shows only M87* HOPS (not Sgr A* vs. M87*).
     2. vnet_por_scan.png: Spanish labels.
     3. inyeccion_rafagas.png: DOY 95 panel saturated near 1.0 (needs explanation in text/caption), slightly overlapping log x-axis tick labels, Spanish labels.
     4. calidad.png: overlapping/illegible x-axis labels in the third panel, Spanish labels. -->

![Cross-structure function and RMS variability upper limits for M87* HOPS](../../resultados_calibradores_2017/referencia_m87_hops/figuras/sf_cruzada_y_cotas.png)
*Figure 1.* Cross-band structure function and variability upper limits for the M87\* HOPS (`ALMArot`) instrumental reference run (`v0.2.1`, intra-site baseline `AA-AP`). Left: signed cross-structure function $\mathrm{sign}(D_{\times})\sqrt{|D_{\times}|}$ [%] versus lag $\tau$ [s] for DOY 95, 96, 100, and 101. Right: RMS variability upper limits on $v_{\text{net}}$ [%] versus $\tau$ [s], comparing the combined 95% upper limit, the conservative (worst-set) upper limit, the M87\* HOPS shared RMS, and the 95% excess-over-control bound.

![Scan-averaged signed v_net for M87* HOPS hi and lo sub-bands](../../resultados_calibradores_2017/referencia_m87_hops/figuras/vnet_por_scan.png)
*Figure 2.* Scan-averaged signed $v_{\text{net}} = \mathrm{Re}(V/I)$ [%] versus UT time [h] on the intra-site baseline for M87\* HOPS (`ALMArot`) on DOY 95, 96, 100, and 101, showing `hi` (blue circles) and `lo` (orange squares). The persistent sign reversal between sub-bands reflects residual R/L gain offsets at the $\sim 1\%$ level.

![Burst injection and recovery curves for M87* HOPS](../../resultados_calibradores_2017/referencia_m87_hops/figuras/inyeccion_rafagas.png)
*Figure 3.* Burst injection-and-recovery curves (detected fraction versus injected amplitude $A$ in % $v_{\text{net}}$) for M87\* HOPS on DOY 95, 96, 100, and 101, for square bursts of duration $20\,\mathrm{s}$ and $60\,\mathrm{s}$ at rates of $2\,\mathrm{h}^{-1}$ and $10\,\mathrm{h}^{-1}$ (horizontal dotted line marks the 95% recovery threshold).

![Instrumental quality diagnostics for M87* HOPS](../../resultados_calibradores_2017/referencia_m87_hops/figuras/calidad.png)
*Figure 4.* Instrumental quality diagnostics for the M87\* HOPS reference run. Left: scan-averaged signed $\mathrm{Re}(V/I)$ [%] versus minimum elevation [deg]. Center: histograms of $\log_{10}(\mathrm{SNR}_I)$ by baseline class (`corta`, `intra`, `larga`). Right: percentage of records flagged per UVFITS file for low elevation and $\mathrm{SNR}_I$ drops.

### 3.3 Status of the EHT 2017 Calibrator Audit (3C 279 and OJ 287)

Live verification on December 31, 2026 against the official EHT GitHub repositories and DataCite (prefix `10.25739`) confirmed that **no public full-Stokes calibrated UVFITS files exist** for 3C 279 or OJ 287 from the EHT 2017 campaign:

- **3C 279 (`J1256-0547`):** the public release `2020-D01-01` (DOI [`10.25739/vty0-ve39`](https://doi.org/10.25739/vty0-ve39); Kim et al. 2020, A&A 640, A69, DOI [`10.1051/0004-6361/202037493`](https://doi.org/10.1051/0004-6361/202037493)) contains 8 HOPS `netcal` UVFITS files, but polarization was deliberately removed (`RL = LR = 0`, `RR = LL = I`, hence $V \equiv 0$). It is unusable for bounding Stokes $V$.
- **OJ 287 (`0851+202`):** no public calibrated release (neither Stokes $I$ nor full-Stokes) exists on GitHub or CyVerse Data Commons.
- **Raw L1 data:** the only public data for both targets are the Level 1 correlator outputs from the EHT 2017 public release (DOI [`10.25739/kat4-na03`](https://doi.org/10.25739/kat4-na03), ALMA projects `2016.1.01176.V` and `2016.1.01114.V`), which require full VLBI reduction with polarimetric calibration (EHT-HOPS or CASA/rPICARD) before ingestion. The technical and hardware plan is documented in `pendientes/REDUCCION_L1_CALIBRADORES_2017.md`.

---

## 4. Discussion

### 4.1 What the Method Supports and Does Not Support

What `vlbi-pol-audit v0.2.1` **does support** with reproducible evidence:
- A `hi/lo` cross-band estimator unbiased under independent thermal noise that preserves the sign of $v_{\text{net}} = \mathrm{Re}(V/I)$ and reproduces byte for byte the Sgr A\* upper limits ($0.0350\text{–}0.0438\%$ combined; $0.1723\%$ conservative) in $\tau \in [10, 120]\,\mathrm{s}$.
- An explicit quantification of the instrumental floor in M87\* HOPS ($0.1250\text{–}0.1661\%$ combined; $0.2702\%$ conservative) and of inter-band R/L offsets ($\sim 1\%$).
- Absence of statistically significant excess of Sgr A\* over M87\* HOPS on timescales of $1\text{–}4\,r_g/c$ ($q_{\text{BH}} = 0.9767$).

What the method **does not allow us to claim**:
- It does not constitute positive evidence of variable circular polarization or $e^+e^-$ pair production in magnetospheric gaps.
- It does not rule out intrinsic variability absorbed by R/L calibration (especially on slow timescales $\tau \gtrsim 1\,\mathrm{h}$), nor low-rate bursts ($2\,\mathrm{h}^{-1}$) where recovery did not reach 95%.
- It does not test the $\nu^{-3}$ frequency dependence of Faraday conversion with the $227.1 / 229.1\,\mathrm{GHz}$ data (the $2.6\%$ spectral separation requires a precision far beyond the current systematic floor).

### 4.2 Impact of the Calibrator Blockage and Physical Caveat on Blazars

The current inability to audit 3C 279 and OJ 287 **does not weaken** the upper limits already obtained for Sgr A\*, because those already rely on M87\* HOPS from the same campaign and array as an instrumental control; it simply prevents adding an independent auxiliary control for now.

More importantly, once full-Stokes calibrated UVFITS files for 3C 279 and OJ 287 become available, a **central physical caveat** applies: both objects are **blazars with high linear polarization** ($m_L \sim 5\text{–}15\%$; Goddi et al. 2021, DOI [`10.3847/2041-8213/abee6a`](https://doi.org/10.3847/2041-8213/abee6a)), **not guaranteed nulls of $V = 0$**. Their $V/I$ measurements will inevitably mix:
1. Instrumental $Q, U \to V$ leakage mediated by residual D-terms and parallactic-angle rotation (Hamaker et al. 1996).
2. Possible intrinsic circular polarization from relativistic jets (Faraday conversion in magnetized plasma; Jones & O'Dell 1977).
3. R/L gain instabilities.

Consequently, a larger UL95 in 3C 279 or OJ 287 would not by itself invalidate the Sgr A\* bounds, but rather place a conservative bound on the sum of those three terms; conversely, finding intra-scan bounds comparable to M87\* HOPS ($\sim 0.12\text{–}0.27\%$) would reinforce short-timescale instrumental stability on $10\text{–}120\,\mathrm{s}$.

---

## 5. Limitations

1. **R/L calibration floor:** the public Sgr A\* and M87\* CASA products were calibrated assuming $V_{\text{intrinsic}} = 0$. All reported bounds are strictly **upper limits on variability that survives calibration**.
2. **Lack of usable 2017 full-Stokes calibrators:** 3C 279 (`2020-D01-01`) has $V \equiv 0$ and OJ 287 has no public calibrated release; resolving this requires reducing raw L1 data (`10.25739/kat4-na03`).
3. **Degeneracy between intrinsic $V$ and instrumental leakage:** without a polarimetric imaging model, the package does not separate resolved $V$ structure from D-term leakage; therefore, bounds are restricted to intra-site baselines (`AA-AP`).
4. **Format restriction:** `v0.2.1` accepts only UVFITS collapsed to 1 IF $\times$ 1 channel $\times$ 4 Stokes (rejecting multi-channel/multi-IF files with a warning).
5. **Automated test coverage:** line coverage measured in the `0.2.0` audit is **68%** (669/988 statements), with gaps in `audit.py` (21%) and `plots.py` (0%); the 12 tests added in `0.2.1` cover the three critical fixes, but a complete synthetic integration test of `audit.run()` is still missing.
6. **Open audit recommendations (`docs/AUDITORIA_0.2.0_20261231.md`):**
   - *Important (6 open):* (i) group by `(source, doy, pipeline, stage, bl)` in `cross_structure_function` and injection for future campaigns with multiple intra-site baselines; (ii) review `min(p_perm, p_flip)` in BH-FDR, heteroscedastic intra-scan permutation, and $1/(\sigma_a \sigma_b)$ weighting in $D_\times(\tau)$; (iii) propagate `--tau-max` to `burst_detection` and use $T = t_{\max} - t_{\min}$; (iv) raise `pytest` coverage to $\ge 85\%$; (v) pin a reproducible environment with a lockfile and publish GitHub tags/releases; (vi) incorporate the already-verified DOIs into source-code docstrings (already closed in `docs/FUENTES.md`).
   - *Minor (5 open):* (i) remove redundant `category -> str` conversions and double `artefact_flags` calls in `audit.py`; (ii) parameterize plot labels in `plots.py` according to the actual control; (iii) add type hints to public functions; (iv) sort `inventario.csv` by basename; (v) add an optional $Q, U \to V$ leakage diagnostic (correlation with $|P|/I$ and parallactic angle) for future blazar studies.

---

## 6. Verified References

All external references with DOIs were verified live on December 31, 2026 against Crossref and DataCite (full details and status of all 32 entries in `docs/FUENTES.md`: **28 `VERIFIED_PUBLIC`**, **4 `MISSING_VERIFIED_SOURCE`**).

### Observational Datasets
- **D1:** EHT Collaboration (2024), *EHT Sagittarius A\* Polarized Data* (`2024-D02-01`), DOI: [`10.25739/k39c-mh27`](https://doi.org/10.25739/k39c-mh27).
- **D2:** EHT Collaboration (2023), *EHT M87 Polarized Data* (`2023-D01-01`), DOI: [`10.25739/q46m-m857`](https://doi.org/10.25739/q46m-m857).
- **D4:** EHT Collaboration (2020), *First 3C279 EHT Results: Calibrated Data* (`2020-D01-01`, Stokes $I$ only), DOI: [`10.25739/vty0-ve39`](https://doi.org/10.25739/vty0-ve39).
- **D5:** EHT Collaboration (2022), *Public Data Release of the Event Horizon Telescope 2017 Observations* (L1), DOI: [`10.25739/kat4-na03`](https://doi.org/10.25739/kat4-na03).

### Scientific Literature and Methods
- **P1:** EHT Collaboration (2024), *First Sagittarius A\* Event Horizon Telescope Results. VII. Polarization of the Ring*, ApJL 964, L25, DOI: [`10.3847/2041-8213/ad2df0`](https://doi.org/10.3847/2041-8213/ad2df0).
- **P2:** EHT Collaboration (2023), *First M87 Event Horizon Telescope Results. IX. Detection of Near-horizon Circular Polarization*, ApJL 957, L20, DOI: [`10.3847/2041-8213/acff70`](https://doi.org/10.3847/2041-8213/acff70).
- **P3:** Goddi, C. et al. (2021), *Polarimetric Properties of Event Horizon Telescope Targets from ALMA*, ApJL 910, L14, DOI: [`10.3847/2041-8213/abee6a`](https://doi.org/10.3847/2041-8213/abee6a).
- **P4:** Bower, G. C. et al. (2018), *ALMA Polarimetry of Sgr A\*: Probing the Accretion Flow from the Event Horizon to the Bondi Radius*, ApJ 868, 101, DOI: [`10.3847/1538-4357/aae983`](https://doi.org/10.3847/1538-4357/aae983).
- **P5:** Emami, R. et al. (2021), *Positron Effects on Polarized Images and Spectra from Jet and Accretion Flow Models of M87\* and Sgr A\**, ApJ 923, 272, DOI: [`10.3847/1538-4357/ac2950`](https://doi.org/10.3847/1538-4357/ac2950).
- **P6:** EHT Collaboration (2019), *First M87 Event Horizon Telescope Results. I. The Shadow of the Supermassive Black Hole*, ApJL 875, L1, DOI: [`10.3847/2041-8213/ab0ec7`](https://doi.org/10.3847/2041-8213/ab0ec7).
- **P7:** EHT Collaboration (2022), *First Sagittarius A\* Event Horizon Telescope Results. I. The Shadow of the Supermassive Black Hole in the Center of the Milky Way*, ApJL 930, L12, DOI: [`10.3847/2041-8213/ac6674`](https://doi.org/10.3847/2041-8213/ac6674).
- **P8:** Hamaker, J. P., Bregman, J. D., & Sault, R. J. (1996), *Understanding radio polarimetry. I. Mathematical foundations*, A&AS 117, 137–147, DOI: [`10.1051/aas:1996146`](https://doi.org/10.1051/aas:1996146).
- **P9:** EHT Collaboration (2019), *First M87 Event Horizon Telescope Results. III. Data Processing and Calibration*, ApJL 875, L3, DOI: [`10.3847/2041-8213/ab0c57`](https://doi.org/10.3847/2041-8213/ab0c57).
- **P10:** Kim, J.-Y. et al. (2020), *Event Horizon Telescope imaging of the archetypal blazar 3C 279 at an extreme 20 microarcsecond resolution*, A&A 640, A69, DOI: [`10.1051/0004-6361/202037493`](https://doi.org/10.1051/0004-6361/202037493).
- **M1:** Benjamini, Y. & Hochberg, Y. (1995), *Controlling the False Discovery Rate: A Practical and Powerful Approach to Multiple Testing*, JRSS-B 57, 289–300, DOI: [`10.1111/j.2517-6161.1995.tb02031.x`](https://doi.org/10.1111/j.2517-6161.1995.tb02031.x).
- **M2:** Rice, S. O. (1944, 1945), *Mathematical Analysis of Random Noise*, Bell Syst. Tech. J. 23 (282–332) & 24 (46–156), DOIs: [`10.1002/j.1538-7305.1944.tb00874.x`](https://doi.org/10.1002/j.1538-7305.1944.tb00874.x), [`10.1002/j.1538-7305.1945.tb00453.x`](https://doi.org/10.1002/j.1538-7305.1945.tb00453.x).
- **M3:** Blackburn, L. et al. (2019), *EHT-HOPS Pipeline for Millimeter VLBI Data Reduction*, ApJ 882, 23, DOI: [`10.3847/1538-4357/ab328d`](https://doi.org/10.3847/1538-4357/ab328d).
- **M4:** Janssen, M. et al. (2019), *rPICARD: A CASA-based calibration pipeline for VLBI data*, A&A 626, A75, DOI: [`10.1051/0004-6361/201935181`](https://doi.org/10.1051/0004-6361/201935181).
- **M6:** Jones, T. W. & O'Dell, S. L. (1977), *Transfer of polarized radiation in self-absorbed synchrotron sources. I - Results for a homogeneous source*, ApJ 214, 522, DOI: [`10.1086/155278`](https://doi.org/10.1086/155278).
- **M7:** Pence, W. D. et al. (2010), *Definition of the Flexible Image Transport System (FITS), version 3.0*, A&A 524, A42, DOI: [`10.1051/0004-6361/201015362`](https://doi.org/10.1051/0004-6361/201015362).

### Entries Without a Public DOI (`MISSING_VERIFIED_SOURCE`)
- **D3:** Index portal `eventhorizontelescope.org/for-astronomers/data` (HTTP 403 to automated queries; does not affect D1–D5).
- **M5:** Noise-bias-free `hi/lo` cross estimator (original method of `vlbi-pol-audit`, no prior publication with DOI).
- **M8:** Internal report H1′ (internal Actimbar SpA document dated November 28, 2026; public summary in `docs/INFORME_H1prima_resumen.md`).
- **C1:** Physical constants $G$, $M_\odot$, $c$ in `estimators.py` (standard values without DOI citation in source code).

---

## Appendix A. SHA-256 Hashes of the 24 Public Input UVFITS Files

Extracted from `validation/validacion_box/run_metadata.json` and verified identically in the `v0.2.1` run (the 8 files marked "Yes" in the last column match byte for byte with `resultados_calibradores_2017/referencia_m87_hops/run_metadata.json`).

| # | UVFITS File | Dataset (DOI) | Bytes | SHA-256 | In M87\* HOPS ref. |
|---:|---|---|---:|---|---|
| 1 | `ER6_SGRA_2017_096_hi_casa_netcal_LMTcal_10s_ALMArot_dtermcal.uvfits` | D1 (`10.25739/k39c-mh27`) | 838080 | `28bf68413c52cbcaa549769fc48a73b5233ed3c39df2227d782b4648e4d9a4bf` | No |
| 2 | `ER6_SGRA_2017_096_lo_casa_netcal_LMTcal_10s_ALMArot_dtermcal.uvfits` | D1 (`10.25739/k39c-mh27`) | 800640 | `a69bcf3651c998cd8711255dbaa265ce5da8667a8ae24c8e1bf88959b4e3ed1f` | No |
| 3 | `ER6_SGRA_2017_097_hi_casa_netcal_LMTcal_10s_ALMArot_dtermcal.uvfits` | D1 (`10.25739/k39c-mh27`) | 950400 | `57f9ce424ea7e6e69e25c8e5ba24c681ba9b5ec673deb615d9a496123e960409` | No |
| 4 | `ER6_SGRA_2017_097_lo_casa_netcal_LMTcal_10s_ALMArot_dtermcal.uvfits` | D1 (`10.25739/k39c-mh27`) | 1088640 | `526d08cc794d103e0250e316bac951e70327561e77807d29d4b92eee0120ced2` | No |
| 5 | `ER6_SGRA_2017_096_hi_hops_netcal_LMTcal_10s_ALMArot_dtermcal.uvfits` | D1 (`10.25739/k39c-mh27`) | 806400 | `eed1a91d3dbe0fb04d0c7420fd05b08d76c888f8e6e1f445d346625ecfb83bf9` | No |
| 6 | `ER6_SGRA_2017_096_lo_hops_netcal_LMTcal_10s_ALMArot_dtermcal.uvfits` | D1 (`10.25739/k39c-mh27`) | 766080 | `bcd7dcf8503f07eb45a43fe968aafdfb44830c94aec063f9c79868028b57382a` | No |
| 7 | `ER6_SGRA_2017_097_hi_hops_netcal_LMTcal_10s_ALMArot_dtermcal.uvfits` | D1 (`10.25739/k39c-mh27`) | 941760 | `dfb0c8ff76444a65de6c7d6cb032a064d771f9955698d4e95987033f35778040` | No |
| 8 | `ER6_SGRA_2017_097_lo_hops_netcal_LMTcal_10s_ALMArot_dtermcal.uvfits` | D1 (`10.25739/k39c-mh27`) | 1088640 | `5690caebc7a15fb874f5f45782f85dae0bd35da500cb27c8cb98e93e9be95c36` | No |
| 9 | `SR2_M87_2017_095_hi_casa_EVPA_rotation+dcal+ampscale+netcal+10s-avg+RLgain-amp.uvfits` | D2 (`10.25739/q46m-m857`) | 527040 | `bb3c00e4beb6005f46ef76973483ebed7fbae3eca9afc3375fc84ea9b9fd5022` | No |
| 10 | `SR2_M87_2017_095_lo_casa_EVPA_rotation+dcal+ampscale+netcal+10s-avg+RLgain-amp.uvfits` | D2 (`10.25739/q46m-m857`) | 521280 | `1a20613ca6d5b4a1fa1938932066132ec3e99d09a99addafc4ba94a14e4b60e6` | No |
| 11 | `SR2_M87_2017_096_hi_casa_EVPA_rotation+dcal+ampscale+netcal+10s-avg+RLgain-amp.uvfits` | D2 (`10.25739/q46m-m857`) | 812160 | `508446a506de0eb54e051417b00a9bd9efe603023a7b61297c0d0643d411ae60` | No |
| 12 | `SR2_M87_2017_096_lo_casa_EVPA_rotation+dcal+ampscale+netcal+10s-avg+RLgain-amp.uvfits` | D2 (`10.25739/q46m-m857`) | 774720 | `e89eea7d42a61d90a797660c0282da2713b57667b693563b567e785028e209e8` | No |
| 13 | `SR2_M87_2017_100_hi_casa_EVPA_rotation+dcal+ampscale+netcal+10s-avg+RLgain-amp.uvfits` | D2 (`10.25739/q46m-m857`) | 256320 | `7e5dcb16ba9584a3614a87ba6347baa758120e2bddbf62b4bbd20c4ee1dc6d96` | No |
| 14 | `SR2_M87_2017_100_lo_casa_EVPA_rotation+dcal+ampscale+netcal+10s-avg+RLgain-amp.uvfits` | D2 (`10.25739/q46m-m857`) | 236160 | `9d368785dd319f7490ed603f8521c78290d57c27e82532e8495ecdc105efe2ad` | No |
| 15 | `SR2_M87_2017_101_hi_casa_EVPA_rotation+dcal+ampscale+netcal+10s-avg+RLgain-amp.uvfits` | D2 (`10.25739/q46m-m857`) | 711360 | `7bc1d6e32a20b50464ef6e065e6a4930ee54fb553b6c123805dc62827c5efc3a` | No |
| 16 | `SR2_M87_2017_101_lo_casa_EVPA_rotation+dcal+ampscale+netcal+10s-avg+RLgain-amp.uvfits` | D2 (`10.25739/q46m-m857`) | 688320 | `66d484195999d98e5bd6bd76495914c69f4b7e9783c539d641144eff36c94f9b` | No |
| 17 | `SR2_M87_2017_095_hi_hops_ALMArot.uvfits` | D2 (`10.25739/q46m-m857`) | 573120 | `26aaff4ec83d6a4bba76c984625acb1ce6756d71d77653961c05679139dc9527` | Yes |
| 18 | `SR2_M87_2017_095_lo_hops_ALMArot.uvfits` | D2 (`10.25739/q46m-m857`) | 573120 | `fa2646cf92e0647e493b5d879c0c27704cba055b06090b13d201eca472f7fab6` | Yes |
| 19 | `SR2_M87_2017_096_hi_hops_ALMArot.uvfits` | D2 (`10.25739/q46m-m857`) | 792000 | `c0313dc7dfc3041e64e3e8aad6ac3fcd7cc2b3408505da54a6179758b682906d` | Yes |
| 20 | `SR2_M87_2017_096_lo_hops_ALMArot.uvfits` | D2 (`10.25739/q46m-m857`) | 757440 | `c5711720e0a5a8549eaeb7cc3ecf59fae201c676735c6cee121ac4604a45c3f4` | Yes |
| 21 | `SR2_M87_2017_100_hi_hops_ALMArot.uvfits` | D2 (`10.25739/q46m-m857`) | 250560 | `4ff8316173899f30c2b4df8c6e38a7531d0cd58f387163bae443b305ef6f20da` | Yes |
| 22 | `SR2_M87_2017_100_lo_hops_ALMArot.uvfits` | D2 (`10.25739/q46m-m857`) | 230400 | `1d4390ea67db8ecb2ac660159229e8831a40781013611870d18ab343904f5dfc` | Yes |
| 23 | `SR2_M87_2017_101_hi_hops_ALMArot.uvfits` | D2 (`10.25739/q46m-m857`) | 708480 | `184c203e275b0abd13ef8112148cec60d4304c7d841ba051de8d088cbf64b842` | Yes |
| 24 | `SR2_M87_2017_101_lo_hops_ALMArot.uvfits` | D2 (`10.25739/q46m-m857`) | 656640 | `cdfb0dff2da40ecb7914160c80446d7584b1708e44cccd3fe30b25447c1324fd` | Yes |

---

## Appendix B. SHA-256 Hashes of Output Artifacts in This Repository

| Repository Path | SHA-256 |
|---|---|
| `validation/validacion_box/cotas_objetivo_vs_control.csv` | `a14691214145ee9f4f20eaf6e22a0fc4b9c311ff5986ff77b714064f169a16ca` |
| `validation/validacion_box/covarianza_cruzada.csv` | `10746a8fa7d2ba703bf2a5dda8127dd3e47e4524f1b34ddaf567d4b99e6b213f` |
| `validation/validacion_box/funcion_estructura_cruzada.csv` | `5ad30f3094ab58158f518580bed40d25ba350dba0d9f8bdb3be825f448412422` |
| `validation/validacion_box/inventario.csv` | `defa4fe03b1ad8ce1157b7d06965e4fade7812a7c00eca9015b80e6f99edc20d` |
| `validation/validacion_box/inyeccion_rafagas.csv` | `79b00fd4c113639be8140b8dc2e9089500ce1d1c960cb2f8b00d5460d8873a12` |
| `validation/validacion_box/resultados.json` | `f3e751b0d29dae53b770de802895d8cf90f0d80a31aec125dd337d94ec1d7e45` |
| `validation/validacion_box/run_metadata.json` | `8b6937cd529194d5c2921bc3d9d116444228e730d970f6ed7940ab5fd956f454` |
| `resultados_calibradores_2017/referencia_m87_hops/cotas_objetivo_vs_control.csv` | `54af8b6f1399ff680abb845ae4c80d83cb413eeb28b1727177cb89365742b620` |
| `resultados_calibradores_2017/referencia_m87_hops/covarianza_cruzada.csv` | `4662fcae58e961e97eca4895283571906208b3b36b93029d995dcfcd9092f6a7` |
| `resultados_calibradores_2017/referencia_m87_hops/diag_artefactos.csv` | `4d0f3d7249b80d1d90086864e4566df0444a8cf1afd32ac52bc7f696fdb07534` |
| `resultados_calibradores_2017/referencia_m87_hops/diag_elevacion.csv` | `c7ee7b388ed0844bbc2c1d060292c4eae32ebe08fc11489447ec598d0ac7da7b` |
| `resultados_calibradores_2017/referencia_m87_hops/diag_estaciones_por_scan.csv` | `78eb4b07db48f2fe79a5b4cb2852070b404c93580a44028262e935dd26e2ae11` |
| `resultados_calibradores_2017/referencia_m87_hops/diag_estaciones_vs_v.csv` | `daf3b63227c3e26a574ff10e74b2f5300d20d3554b32beeb1857a3d07aa23bde` |
| `resultados_calibradores_2017/referencia_m87_hops/diag_intra_vs_larga.csv` | `2a699fe580833da6b877401fdf3f3adccedd0cea5c5e8c4ca43d79dc1c1e11af` |
| `resultados_calibradores_2017/referencia_m87_hops/funcion_estructura_cruzada.csv` | `4a9e0069ad77d2933e938c90065750db1b727d696376e262ec2215ed5668fffb` |
| `resultados_calibradores_2017/referencia_m87_hops/inventario.csv` | `484527211408499e58b43dc12148946f254a75166e48e88989fa0bde951e8a51` |
| `resultados_calibradores_2017/referencia_m87_hops/inyeccion_rafagas.csv` | `10d256c1b471d757ec1317a0b61d178b05a523ee50a843572aff1e29831b91f4` |
| `resultados_calibradores_2017/referencia_m87_hops/medias_por_archivo_clase.csv` | `4090d2a7960529cd4aae1e1ef8489ace33c8a9cbfc0b5d2838ce45b33354db7f` |
| `resultados_calibradores_2017/referencia_m87_hops/medias_por_scan.csv` | `7982bc6c794ffc546c6b7d2807119c7d0334e9a85a664da1a6dd7b2f5926f3c7` |
| `resultados_calibradores_2017/referencia_m87_hops/series_hi_lo.csv` | `628521c02b58d15651d743d8d504442ca3fd3f4cbeea3e463b34deabae62d92c` |
| `resultados_calibradores_2017/referencia_m87_hops/resultados.json` | `173f3abead21e8ec3fcf0027879e1f38eabfc1e60ceee634cfc8fc8f59dc76b1` |
| `resultados_calibradores_2017/referencia_m87_hops/run_metadata.json` | `0dd19b55ea8d1aa3426ac6540f180deb85dda653ec96804cf21a68120d2a28cd` |
| `resultados_calibradores_2017/referencia_m87_hops/figuras/calidad.png` | `ee833941601e5c54e0d63ccc3baed7c0b19bb70a24d4ddba6a7af80cd8352a13` |
| `resultados_calibradores_2017/referencia_m87_hops/figuras/inyeccion_rafagas.png` | `df31f1d8b4ad8ef4d2156c739c0a1967406f835be42dfe769a9126f5981539c1` |
| `resultados_calibradores_2017/referencia_m87_hops/figuras/sf_cruzada_y_cotas.png` | `a6d7f26d1f9b44e929b098b3fe231f9daf7e2d940209d1462fbae63c9a299cb2` |
| `resultados_calibradores_2017/referencia_m87_hops/figuras/vnet_por_scan.png` | `6962928eb7c45cc00002f1199b4c9e2094e3351a9bb5a85197d6fd4f3b1ba029` |

---

## Appendix C. Reproduction from Scratch

With the virtual environment installed (`pip install -e ".[test]"`) and public data products D1 (`2024-D02-01`) and D2 (`2023-D01-01`) downloaded into `data/`:

```bash
# 1. Run the full test suite (35+1 without data; 36/36 with VPA_DATA and astropy)
pytest -q

# 2. Reproduce the H1' run (Sgr A* target vs. M87* HOPS control)
vlbi-pol-audit audit --data data/ --out runs/h1_v021

# 3. Reproduce the M87* HOPS instrumental reference
vlbi-pol-audit audit \
  --data data/2023-D01-01/hops_data \
  --out runs/ref_m87_hops \
  --target M87 --control M87 --control-pipelines hops --export-series
```

The CSVs and `resultados.json` (except `tiempo_s`) must match byte for byte with `validation/validacion_box/` and `resultados_calibradores_2017/referencia_m87_hops/`.
