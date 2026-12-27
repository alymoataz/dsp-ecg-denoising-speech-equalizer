# DSP Final Project (Fall 2026): ECG Denoising and Multi-Band Speech Equalizer

MATLAB implementation of two digital signal processing tasks:

1. **Part I: ECG denoising.** Three-stage filter cascades (high-pass, 50 Hz notch, low-pass) built with FIR (Hamming window), IIR Butterworth, and IIR Chebyshev Type I designs, applied to a noisy version of MIT-BIH record 100.
2. **Part II: Multi-band speech equalizer.** A user-configurable parallel filter bank (4 to 12 custom bands, or an 8-band speech preset) with per-band dB gains, FIR or IIR filtering, optional output resampling, and time/frequency/spectrogram analysis.

## Repository layout

| Path | Contents |
|---|---|
| `part1_ecg_denoising/part1.m` | Loads record 100, adds baseline wander, 50 Hz hum and EMG noise, designs and applies all 9 filters, computes SNR and plots |
| `part2_speech_equalizer/part2_equalizer.m` | Interactive entry point (prompts for file, bands, gains, filter family, order, output rate) |
| `part2_speech_equalizer/run_equalizer.m` | Core equalizer function: band design, filtering, summation, normalization, resampling, plots, WAV export |
| `part2_speech_equalizer/run_part2_demos.m` | Runs the four required demonstrations (FIR, IIR, output rate x4, output rate /2) |
| `part*/report/` | Written reports |

## Requirements

- MATLAB (tested on R20xx, adjust if you're on something else)
- Signal Processing Toolbox (for `fir1`, `butter`, `cheby1`, `resample`, and related functions; see the note below)

## How to run

**Part I**
```matlab
cd part1_ecg_denoising
part1
```
Prints input and output SNR for each filter family and opens the analysis figures.

**Part II, interactive**
```matlab
cd part2_speech_equalizer
part2_equalizer
```

**Part II, all four demos**
```matlab
cd part2_speech_equalizer
run_part2_demos
```
Writes `output_demo1_FIR_Hamming.wav`, `output_demo2_IIR_Butterworth.wav`, `output_demo3_fs_x4.wav`, and `output_demo4_fs_div2.wav`.

## Part I: design summary

| Stage | FIR (Hamming) | IIR Butterworth | IIR Chebyshev I (Rp = 0.5 dB) |
|---|---|---|---|
| High-pass, 0.5 Hz | order 400 | order 2 | order 2 |
| Notch, 48 to 52 Hz | order 200 | order 2 | order 2 |
| Low-pass, 45 Hz | order 100 | order 4 | order 4 |

Sampling rate is 360 Hz. The FIR cascade has linear phase but a group delay of roughly 350 samples (about 0.97 s).

## Part II: design summary

- Working rate is 44.1 kHz. Inputs at or below 40 kHz are resampled up so the 20 kHz band edge sits below Nyquist.
- Each band is filtered independently, scaled by `10^(gain_dB/20)`, and summed in the time domain. Peaks above 0.99 are normalized.
- IIR filters are converted to second-order sections for numerical stability.
- Output is resampled with `rat` and `resample` if the requested output rate differs from the working rate.

## Limitations

- SNR values in Part I are computed on the raw sample-by-sample difference, so they penalize the DC offset and the filter delay. They should not be read as a fair measure of denoising quality. See the Part I report for the discussion.
- FIR bands with a high order introduce a noticeable startup transient and latency.
- Summing IIR bands with different phase responses produces crossover ripple in the composite EQ response.

## Data

`100.dat` is Record 100 from the MIT-BIH Arrhythmia Database, available from PhysioNet under the Open Data Commons Attribution License. `harvard.wav` is the standard Harvard Sentences speech sample.

## Author

<your name>, <course>, <term>
