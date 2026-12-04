# Measuring the light yield of liquid scintillators for neutrino applications

Analysis code for the Senior Honours project report by Vladimir Sheydorov (University of Edinburgh, 2026).

The project has two parts:

1. **PMT gain calibration**: single-photoelectron (SPE) calibration of a Hamamatsu H1949-51 PMT with a
   Hamamatsu C10196 picosecond laser, at supply voltages from -1800 to -2400 V, read out with a CAEN DT5742 digitiser.
2. **Light yield measurements**: cosmic-muon-triggered runs with pure water and 4-methylumbelliferone (4-MU)
   in water, read out with the H1949-51 and a 10-inch Hamamatsu R7081-100-10 PMT.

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

The ROOT macros run with ROOT 6, e.g. `root -l -b -q pmt_events.C`. The Python scripts need `numpy` and `matplotlib`.
Raw data files (`.root`, `.dat`) are not included because of their size.

The diagram scripts were written with the help of Claude (Anthropic).
