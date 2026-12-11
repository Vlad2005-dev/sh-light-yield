# Light Yield of Water with a Wavelength Shifter

This repository contains the analysis code accompanying my Senior Honours project report, **“Measuring the Light Yield of Water with a Wavelength Shifter for Neutrino Applications”** (University of Edinburgh, December 2026).

The project was carried out at the School of Physics and Astronomy under the supervision of **Dr Deb Sankar Bhattacharya** and **Prof Matthew Needham**.

📄 **The full report can be found here: [report/report.pdf](report/report.pdf)**

Large neutrino detectors use water because it is cheap, safe and transparent, but its Cherenkov light is faint and mostly ultraviolet, where photomultiplier tubes (PMTs) are inefficient. The wavelength shifter **4-methylumbelliferone (4-MU)** absorbs this UV light and re-emits it in the blue. The central question is whether adding 4-MU increases the light detected from cosmic muons crossing 1 L of water.

The charge of a PMT pulse is its area, and each photoelectron contributes on average the gain $G$ times the electron charge, so

$$
Q=\frac{1}{R}\int V(t)\,\mathrm{d}t,\qquad N_\mathrm{pe}=\frac{Q}{G\,e}.
$$

$N_\mathrm{pe}$ per muon is used as an estimate of the light yield, quoted per muon (and per unit track length) rather than per unit energy.

## Main results

- **PMT gain calibration.** A Hamamatsu H1949-51 PMT was calibrated with single photoelectrons from a picosecond laser (about 95% empty triggers, Polya fits by binned Poisson likelihood). From −1800 to −2400 V the gain follows

  $$G=G_{2000}\left(\frac{|V|}{2000\ \mathrm{V}}\right)^{b},\qquad G_{2000}=(5.98\pm0.10)\times10^{6},\quad b=8.73\pm0.14,$$

  with a 3–7% systematic on $G_{2000}$. For 12 dynodes this gives $k=b/12\approx0.73$ per stage.

- **No muon peak with the small PMT.** With the H1949-51 only 0.05% of muon triggers gave more than 20 photoelectrons, so another detector was tried: a 10-inch Hamamatsu R7081-100-10.

- **Clear muon peak with the 10-inch PMT.** Every sample shows a peak, fitted with a Crystal Ball function plus an exponential background ($\chi^2/\mathrm{ndf}=1.01$–$1.14$). In water the peak is at $N_\mathrm{pe}=630.4\pm1.2$ per muon, or $185.4\pm0.4$ per cm of acceptance height.

- **4-MU did not increase the light yield.** Relative to water the peak changed by +6% (30 ppm), +2% (100 ppm) and −14% (600 ppm), far from the factor of about 2 reported in the literature. Likely reasons are saturation at about 1 ppm, beyond which extra 4-MU only re-absorbs light; the 204.8 ns digitiser acquisition window, which misses any later 4-MU emission; and foam and bubbles at 600 ppm.

| Sample | $N_\mathrm{pe}$ per muon | per cm of acceptance height ($h=3.4$ cm) | per cm of liquid (13.2 cm) | vs water |
|---|---|---|---|---|
| Water | 630.4 ± 1.2 | 185.4 ± 0.4 | 47.8 ± 0.1 | – |
| 30 ppm 4-MU | 667.9 ± 1.9 | 196.4 ± 0.6 | 50.6 ± 0.1 | +6% |
| 100 ppm 4-MU | 641.5 ± 1.0 | 188.7 ± 0.3 | 48.6 ± 0.1 | +2% |
| 600 ppm 4-MU | 543.2 ± 1.2 | 159.8 ± 0.4 | 41.2 ± 0.1 | −14% |

![Muon peak for each sample](images/light_yield_4mu_v2.png)

## Figures

**Calibration setup.** The C10196 laser light reaches the PMT through an optical fibre inside the light-tight tent. The laser's SYNCH output, delayed by 100 ns in the ORTEC 416A, triggers the CAEN DT5742 digitiser, which records the PMT signal.

<img src="images/calibration_setup.png" width="80%">

**A single-photoelectron pulse.** The median pulse at −2400 V. The shaded area between the baseline crossings is the charge, here $Q=4.10$ pC, i.e. $G=2.6\times10^{7}$.

![Single-photoelectron pulse](images/report_spe_pulse.png)

**Gain calibration.** Left: gain spectra at each supply voltage, normalised to unit area. Right: Polya mean gain against voltage with the power-law fit.

<img src="images/report_gain_spectra.png" width="49%"> <img src="images/report_gain_vs_hv.png" width="49%">

**Acceptance of the 10-inch PMT.** The beaker sat 2–3 mm above the bare glass dome with an air gap, so the Cherenkov light bends from 41.4° to 61.8° and only light from about the last 34 mm of the track reaches the photocathode.

<img src="images/r7081_acceptance.png" width="70%">

**Muon spectrum in water.** Full range (left) and zoomed to the fit range (right). Red: Crystal Ball + exponential background; black dashed: Crystal Ball only; green dotted: the background part of the red fit.

<img src="images/muon_spectrum_water_full.png" width="49%"> <img src="images/muon_spectrum_water_zoom.png" width="49%">

## Repository structure

```text
├── calibration/    ROOT/C++ macros for the single-photoelectron gain calibration
├── light_yield/    ROOT/C++ macros for the muon spectra and peak fits
├── diagrams/       Python scripts for the setup diagrams, acceptance ray trace and summary plot
├── images/         Figures shown in this README
└── report/         Final report (PDF) and its LaTeX source
```

| File | Purpose |
|---|---|
| `calibration/pmt_events.C` | Main pulse finder: reads the DT5742 waveforms, finds pulses in the time gate, computes baseline, height, charge, gain and 50% arrival time |
| `calibration/pulse_viewer.C` | Steps through single waveforms with the found pulse, baseline and integration window |
| `calibration/extract_histograms.C` | Height, charge, gain, noise and baseline distributions |
| `calibration/extract_gain.C` | Polya fits to the gain spectra and the power-law fit of gain against voltage |
| `calibration/extract_tts.C` | Arrival-time distributions |
| `light_yield/h1949_npe_nofit.C` | Photoelectron spectra of the H1949-51 muon runs |
| `light_yield/cb_fit_charge.C` | Crystal Ball and Polya fits, with and without an exponential background, to the R7081 muon spectra |
| `light_yield/npe.C` | Single-photoelectron charge of the R7081 and the photoelectron summary |
| `diagrams/*.py` | Calibration and acceptance diagrams, the dome ray trace, and the 4-MU summary plot |

## Reproduce the analysis

The macros need ROOT 6, and the Python scripts need `numpy` and `matplotlib`. Raw data (`.dat` and `.root` files) are not included because of their size; each macro has its data path as a setting at the top.

```bash
# gain calibration
root -l 'calibration/pmt_events.C("2400V.dat")'        # pulse finding for one run
root -l calibration/extract_gain.C                     # Polya fits and gain against voltage

# light yield
cd light_yield
root -l -b -q h1949_npe_nofit.C                        # H1949-51 muon spectra
root -l -b -q 'cb_fit_charge.C(true)'                  # R7081 peak fits in photoelectrons

# diagrams and summary plot
python3 diagrams/dome_acceptance.py
python3 diagrams/summary_plots.py diagrams/pulse_2400V_event186424.csv images
```

## Research transparency

- The 10-inch PMT was not optically coupled to the beaker, so the light yields are **relative** comparisons between samples, not absolute values.
- Uncertainties in the tables are statistical; the 2–3 mm air gap adds about ±3% to the acceptance height, common to all samples.
- The simple acceptance model predicts 120–200 photoelectrons per muon, while about 630 were measured, so the absolute number is not well understood.
- Claude (Anthropic) was used to help make some of the diagrams and to help write and debug parts of the analysis code, as stated in the report's AI Declaration.

The full method, results and discussion are in the [final report](report/report.pdf). It is an undergraduate project report, not a peer-reviewed publication.

## Author

**Vladimir Sheydorov**  
Physics, University of Edinburgh  
[LinkedIn](https://www.linkedin.com/in/vladimir-sheydorov-803100320)
