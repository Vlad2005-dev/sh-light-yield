# Measuring the light yield of water with a wavelength shifter for neutrino applications

Senior Honours project by Vladimir Sheydorov, School of Physics and Astronomy, University of Edinburgh (2026).
Supervisors: Dr Deb Sankar Bhattacharya and Prof Matthew Needham.

**[Read the final report (PDF)](report/report.pdf)**

Large neutrino detectors use water because it is cheap, safe and transparent, but its Cherenkov light is faint
and mostly ultraviolet, where photomultiplier tubes (PMTs) are inefficient. This project tested whether adding the
wavelength shifter **4-methylumbelliferone (4-MU)**, which absorbs the UV light and re-emits it in the blue,
increases the light detected from cosmic muons crossing 1 L of water.

The project has two parts:

1. **PMT gain calibration**: single-photoelectron (SPE) calibration of a Hamamatsu H1949-51 PMT with a
   Hamamatsu C10196 picosecond laser, at supply voltages from −1800 to −2400 V, read out with a CAEN DT5742 digitiser.
2. **Light yield measurements**: cosmic-muon-triggered runs with pure water and 4-MU in water, read out first with
   the H1949-51 and then with a 10-inch Hamamatsu R7081-100-10 PMT.

## Main results

### 1. PMT gain calibration

<img src="images/calibration_setup.png" width="70%">

The laser was dimmed until about 95% of triggers were empty, so almost every recorded pulse comes from a single
photoelectron. A custom ROOT/C++ code finds each pulse and integrates it: the **area of the pulse is its charge**,
Q = (1/R) ∫ V dt with R = 60 Ω, and the gain is G = Q/e.

<img src="images/report_spe_pulse.png" width="80%">

*The median single-photoelectron pulse at −2400 V in the pulse viewer. Top: the full 204.8 ns record with the baseline (blue), the 5σ threshold (green) and the 85–115 ns time gate (yellow). Bottom: zoom on the pulse; the shaded area between the baseline crossings (dashed red) is the charge, here Q = 4.10 pC, i.e. G = 2.6 × 10⁷.*

The SPE charge spectrum at each voltage was fitted with a Polya distribution (binned Poisson likelihood). The mean gain
follows a power law in the supply voltage:

**G = G₂₀₀₀ (|V| / 2000 V)<sup>b</sup>, with G₂₀₀₀ = (5.98 ± 0.10) × 10⁶ and b = 8.73 ± 0.14**

<img src="images/report_gain_spectra.png" width="49%"> <img src="images/report_gain_vs_hv.png" width="49%">

*Left: gain spectra at each supply voltage, normalised to unit area. Right: Polya mean gain at each voltage (points) and the power-law fit (line).*

The gain rises from 2.3 × 10⁶ at −1800 V to 2.9 × 10⁷ at −2400 V. With 12 dynode stages, b = kn gives k ≈ 0.73 per
stage, in the 0.7–0.8 range expected for typical dynodes. Changing the start point of the Polya fits moves G₂₀₀₀ by
3–7%, which is quoted as a systematic uncertainty.

### 2. Light from cosmic muons

Two scintillator paddles in coincidence select cosmic muons that cross the beaker, and the muons emit Cherenkov light
as they travel faster than light in water. Each photoelectron adds the same average charge, so the pulse area grows in
proportion to the number of photons detected: **N<sub>pe</sub> = Q / (G e)**. N<sub>pe</sub> per muon is an estimate of
the light yield (it includes the PMT efficiencies and the acceptance), quoted per muon rather than per unit energy.

With the small H1949-51 no muon peak was seen (only 0.05% of triggers above 20 photoelectrons), so another detector was
tried: a 10-inch Hamamatsu R7081-100-10. Its curved photocathode sat 2–3 mm below the beaker with an air gap, so only
light from about the last 34 mm of the muon track reaches it:

<img src="images/r7081_acceptance.png" width="60%">

With the R7081 every sample shows a clear muon peak, fitted with a Crystal Ball function plus an exponential
background (χ²/ndf = 1.01–1.14):

<img src="images/muon_spectrum_water_full.png" width="49%"> <img src="images/muon_spectrum_water_zoom.png" width="49%">

*Photoelectrons per muon in water: full range (left) and zoomed in to the fit range (right). Red: Crystal Ball + exponential background; black dashed: Crystal Ball only; green dotted: the background part of the red fit.*

### 3. Does 4-MU increase the light yield?

<img src="images/light_yield_4mu.png" width="60%">

| Sample | N<sub>pe</sub> per muon | per cm of acceptance height (h = 3.4 cm) | per cm of liquid (13.2 cm) | vs water |
|---|---|---|---|---|
| Water | 630.4 ± 1.2 | 185.4 ± 0.4 | 47.8 ± 0.1 | – |
| 30 ppm 4-MU | 667.9 ± 1.9 | 196.4 ± 0.6 | 50.6 ± 0.1 | +6% |
| 100 ppm 4-MU | 641.5 ± 1.0 | 188.7 ± 0.3 | 48.6 ± 0.1 | +2% |
| 600 ppm 4-MU | 543.2 ± 1.2 | 159.8 ± 0.4 | 41.2 ± 0.1 | −14% |

**4-MU did not increase the light yield.** The changes of +6%, +2% and −14% are far from the factor of about 2 reported
for 4-MU in water (Sweany et al., 2012), and the light decreases as more 4-MU is added. Likely reasons:

- **Saturation:** Nyanda et al. (2025) find the light yield saturates at about 1 ppm, so every concentration used here
  is above it. Beyond saturation, extra 4-MU only re-absorbs light and lowers the transparency of the solution.
- **Acquisition window:** the digitiser records only 204.8 ns after each trigger, so 4-MU light emitted later than this
  is never measured.
- **Foam and bubbles** formed in the 600 ppm sample and scatter light.

The beaker was not optically coupled to the R7081, so these are relative, not absolute, measurements.

**Next steps:** optical coupling, a larger beaker and a larger flat-faced PMT, concentrations of 1–30 ppm, and a longer
digitiser acquisition window.

## Contents

| Folder | File | Purpose |
|---|---|---|
| `calibration/` | `pmt_events.C` | Main pulse-finding macro: reads the DT5742 waveforms, finds pulses in the time gate, computes baseline, height, charge, gain and 50% arrival time |
| | `pulse_viewer.C` | Displays single waveforms with the found pulse, baseline and integration window |
| | `extract_histograms.C` | Height, charge, gain, noise and baseline distributions |
| | `extract_gain.C` | Polya fits (binned Poisson likelihood) to the gain spectra and power-law fit of gain against voltage |
| | `extract_tts.C` | Arrival-time distributions |
| `light_yield/` | `h1949_npe_nofit.C` | Photoelectron spectra of the H1949-51 muon runs |
| | `cb_fit_charge.C` | Crystal Ball and Polya fits, with and without an exponential background, to the R7081 muon spectra |
| | `npe.C` | SPE charge fit for the R7081 and photoelectron summary |
| `diagrams/` | `calib_schematic.py`, `acceptance_schematic.py`, `dome_acceptance.py` | Setup diagrams and the ray trace of the Cherenkov light onto the R7081 dome |
| | `summary_plots.py` | The 4-MU comparison plot in this README (also draws poster versions of the gain and pulse plots) |
| `report/` | `report.pdf`, `report.tex` | The final report and its LaTeX source |
| `images/` | | Plots shown in this README |

The ROOT macros run with ROOT 6, e.g. `root -l -b -q pmt_events.C`. The Python scripts need `numpy` and `matplotlib`.
Raw data files (`.root`, `.dat`) are not included because of their size.

## AI use

Claude (Anthropic) was used to help make some of the diagrams and to help write and debug parts of the analysis code,
as stated in the report's AI Declaration.
