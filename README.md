<h1 align="center">📈 DSP Final Project</h1>
<p align="center"><b>ECG Signal Denoising &nbsp;•&nbsp; Multi-Band Speech Equalizer</b></p>

<p align="center">
  <img alt="MATLAB / Octave" src="https://img.shields.io/badge/MATLAB%20%2F%20Octave-0076A8?logo=mathworks&logoColor=white">
  <img alt="Part I" src="https://img.shields.io/badge/Part%20I-ECG%20denoising-C0392B">
  <img alt="Part II" src="https://img.shields.io/badge/Part%20II-Speech%20equalizer-2E8B57">
  <img alt="Filters" src="https://img.shields.io/badge/Filters-FIR%20%C2%B7%20Butterworth%20%C2%B7%20Chebyshev-8E44AD">
  <img alt="Course" src="https://img.shields.io/badge/Digital%20Signal%20Processing-Fall%202026-4B7BEC">
</p>

Final project for the **Digital Signal Processing** course, Faculty of Engineering, Alexandria University (Fall 2026). It has two parts, both written in MATLAB / Octave:

| | Part | Goal |
|---|---|---|
| 🫀 | **Part I: ECG denoising** | Remove baseline wander, 50 Hz mains and muscle noise from a real ECG while keeping the P, QRS and T waves. |
| 🎚️ | **Part II: Speech equalizer** | Build an 8-band (or 4 to 12 custom band) equalizer for speech, with the filters, FFT and resampler written from scratch. |

---

## 📑 Table of contents

[🫀 Part I](#-part-i-ecg-signal-denoising) · [🎚️ Part II](#️-part-ii-multi-band-speech-equalizer) · [🚀 How to run](#-how-to-run) · [📂 Structure](#-repository-structure) · [⚠️ Limitations](#️-limitations) · [👥 Team](#-team)

---

## 🫀 Part I: ECG signal denoising

An ECG from **MIT-BIH record 100** (360 Hz, first channel, first 60 s) is corrupted with three noise sources and cleaned with a high-pass, notch and low-pass filter chain. Three filter families are designed, verified against the specifications and compared.

```mermaid
flowchart LR
    A["💾 Record 100<br/>(format 212)"] --> B["🔓 Decode to mV"]
    B --> C["➕ Add noise<br/>wander + 50 Hz + EMG"]
    C --> D["⬆️ High-pass"]
    D --> E["🚫 Notch 50 Hz"]
    E --> F["⬇️ Low-pass"]
    F --> G["📊 SNR, PSD,<br/>spectrograms"]
```

### The noise

| Noise | Frequency | Cause | Added as | Removed by |
|---|---|---|---|---|
| Baseline wander | below 0.5 Hz | Respiration | 0.3 mV sine at 0.15 Hz | High-pass |
| Power line | 50 Hz | Mains supply | 0.2 mV sine at 50 Hz | Notch (band-stop) |
| Muscle (EMG) | 20 to 150 Hz | Muscle activity | Random noise band-limited to 20 to 150 Hz | Low-pass |

The input SNR is **-3.35 dB**. A fixed random seed (`rng(1)`) makes every run repeatable.

<p align="center"><img src="docs/images/p1_noisy_ecg.png" width="640" alt="Original ECG, noisy ECG and the noisy spectrum"></p>

### Filter specifications

| Filter | Passband | Stopband | Max ripple | Min attenuation | Transition |
|---|---|---|---|---|---|
| High-pass | f ≥ 0.5 Hz | f ≤ 0.2 Hz | 0.5 dB | 30 dB | 0.3 Hz |
| Notch | f ≤ 48 Hz and f ≥ 52 Hz | 49.5 to 50.5 Hz | 0.5 dB | 30 dB | 1.5 Hz |
| Low-pass | f ≤ 100 Hz | f ≥ 120 Hz | 0.5 dB | 40 dB | 20 Hz |

Every design is checked in code: the measured ripple and attenuation are compared with the table, and the IIR poles are checked to be inside the unit circle. **All nine filters meet the specifications.**

### Three designs compared

| Design | Orders (HP / notch / LP) | Multiplications per sample | Phase |
|---|---|---|---|
| 🟦 **Butterworth** | 5 / 8 / 16 | 61 | Nonlinear |
| 🟧 **Chebyshev I** | 4 / 6 / 7 | 37 | Nonlinear |
| 🟩 **FIR (Hamming window)** | 4000 / 1000 / 60 | 5063 | Linear |

Each chain is applied with `filtfilt` (forward and backward), which removes the phase delay. This works for offline analysis but not for real-time use.

<p align="center"><img src="docs/images/p1_butterworth_highpass.png" width="520" alt="Butterworth high-pass: magnitude, phase, impulse, step and pole-zero plots"></p>
<p align="center"><i>Example of the five required plots per filter (Butterworth high-pass).</i></p>

### Results

<p align="center"><img src="docs/images/p1_filtered_comparison.png" width="640" alt="Noisy, filtered and original ECG for the three designs"></p>

| Method | SNR before | SNR after | Improvement |
|---|---|---|---|
| Butterworth | -3.35 dB | 10.79 dB | **14.14 dB** |
| Chebyshev I | -3.35 dB | 10.27 dB | **13.62 dB** |
| FIR | -3.35 dB | 10.81 dB | **14.16 dB** |

The first and last 5 s are excluded from the SNR to avoid edge effects.

<p align="center"><img src="docs/images/p1_welch_psd.png" width="560" alt="Welch power spectral density before and after filtering"></p>
<p align="center"><img src="docs/images/p1_spectrograms.png" width="560" alt="Spectrograms: the 50 Hz line disappears after filtering"></p>

### 💡 Findings

- The output SNR stays around 10 to 11 dB because muscle noise between 20 and 100 Hz overlaps the ECG itself and cannot be removed without removing ECG content.
- The filters also change the clean ECG (for example, they remove its own baseline wander). The SNR counts that as error even when it is useful. Splitting the error shows it:

| Method | Noise removal SNR | Preservation SNR |
|---|---|---|
| Butterworth | 14.38 dB | 13.13 dB |
| Chebyshev I | 14.88 dB | 11.45 dB |
| FIR | 14.16 dB | 13.32 dB |

- **Chebyshev I** removes slightly more noise but preserves the original least, because of its passband ripple.
- **Butterworth and FIR** give almost the same result (within 0.02 dB overall), but Butterworth needs about 80 times fewer multiplications per sample.
- The notch also removes any real ECG content near 50 Hz.
- **Conclusion:** for offline analysis, Butterworth with `filtfilt` is a good balance of quality and cost. For live wearable monitoring, a causal IIR filter has low delay but distorts phase, so it would have to be evaluated separately.

---

## 🎚️ Part II: Multi-band speech equalizer

A speech equalizer that splits `sample_speech.wav` (mono, 44.1 kHz, 5 s) into bands, applies a gain to each band and adds them back together. The filter design, FFT, STFT and resampler are **written from scratch**, without built-in DSP functions.

```mermaid
flowchart LR
    A["🎤 Load WAV<br/>(mono)"] --> B["✂️ Choose bands<br/>preset or custom"]
    B --> C["🔧 Design a filter<br/>for each band"]
    C --> D["📈 Six analysis plots<br/>per band"]
    C --> E["🎚️ Filter + gain<br/>10^(dB/20)"]
    E --> F["➕ Sum the bands"]
    F --> G["🔁 Resample<br/>(optional)"]
    G --> H["🛡️ Normalize<br/>(no clipping)"]
    H --> I["💾 equalized_output.wav<br/>+ comparison plots"]
```

### Features

- **Two modes:** preset (8 bands, 0 to 20 kHz) or custom (4 to 12 bands from your own cutoffs).
- **Six filter options:** FIR windowed-sinc with Hamming, Hanning or Blackman windows, or IIR Butterworth, Chebyshev Type I or Chebyshev Type II.
- **Six analyses per band:** magnitude (dB), unwrapped phase, impulse response, step response, filter order and pole-zero plot.
- **Sample-rate conversion** by any rational factor (tested at 1x, 4x and 0.5x).
- **Comparison plots:** time domain, spectrum, Welch PSD and spectrogram, before and after.

### Preset band gains (speech clarity)

| Band | Range (Hz) | Gain | Purpose |
|---|---|---|---|
| 1 | 0 to 200 | -6 dB | Reduce low-frequency rumble |
| 2 | 200 to 500 | -3 dB | Thin boxy low-mids |
| 3 | 500 to 1000 | +2 dB | Support speech body |
| 4 | 1000 to 2000 | +5 dB | Vowel intelligibility |
| 5 | 2000 to 4000 | +6 dB | Consonant presence |
| 6 | 4000 to 6000 | +4 dB | Articulation crispness |
| 7 | 6000 to 10000 | +1 dB | Gentle air |
| 8 | 10000 to 20000 | -2 dB | Tame hiss |

### How the pieces are built

| Piece | Method |
|---|---|
| **FIR band-pass** | Difference of two ideal sinc low-pass filters, multiplied by a window. Linear phase, always stable. Transition width is about 3.3 Fs / N. |
| **IIR band-pass** | Analog low-pass prototype, pre-warped edges `2·Fs·tan(πf/Fs)`, low-pass to band-pass transformation (the order doubles), then the bilinear transform. |
| **Resampling** | Rational factor P/Q from `rat`, zero-stuffing, Hamming FIR anti-imaging / anti-aliasing filter at 0.45 × min(Fs_in, Fs_out), delay removal and decimation. |
| **STFT / Welch** | 1024-sample Hamming frames with a 512-sample hop. Welch PSD averages the squared STFT magnitudes. |

<p align="center"><img src="docs/images/p2_filter_family_band4.png" width="640" alt="Band 4 magnitude and phase for FIR, Butterworth, Chebyshev I and Chebyshev II"></p>
<p align="center"><i>Band 4 (1 to 2 kHz) across the four filter families. At N = 80 the FIR filter rolls off slowly; the IIR band-pass filters reach full gain with steeper edges but nonlinear phase.</i></p>

### Validation runs

The same gain vector was used in three runs:

| Run | Filter | Order | Output rate | Samples | Peak before normalizing |
|---|---|---|---|---|---|
| 1 | FIR Hamming | 80 | 44100 Hz (1x) | 220500 | 0.7097 |
| 2 | IIR Butterworth | 4 (band-pass 8) | 176400 Hz (4x) | 882000 | 1.2469 |
| 3 | IIR Chebyshev I | 4 (band-pass 8) | 22050 Hz (0.5x) | 110250 | 1.1816 |

<p align="center"><img src="docs/images/p2_run1_time_spectrum.png" width="560" alt="Run 1: time-domain and spectrum, original versus equalized"></p>
<p align="center"><img src="docs/images/p2_run1_spectrogram.png" width="560" alt="Run 1: spectrogram, original versus equalized"></p>

### 💡 Findings

- **FIR resolution at low frequencies:** with N = 80 the Hamming transition is about 1819 Hz wide, so the narrow bands under 1 kHz peak at only -8.4 to -6.7 dB. A higher order fixes this, at the cost of delay and computation.
- **Phase:** every FIR band has the same linear phase and a constant delay of 40 samples (0.91 ms), so summing the bands keeps them aligned. The IIR filters shift phase near the band edges.
- **Stability:** all IIR poles are inside the unit circle. Chebyshev I pushes the band 2 poles to |p| = 0.99828, which makes it sensitive to numerical precision.
- **Clipping:** boosting several bands at once pushed the peak above 1.0 in Runs 2 and 3. Dividing by `max(1, peak)` prevents clipping and keeps the band balance.
- **Sample rate:** 4x upsampling quadruples the data without adding any content above 22.05 kHz. 0.5x downsampling saves space but removes everything above 11.025 kHz.
- **Conclusion:** for clean speech at 44.1 kHz, IIR Butterworth (order 4, band-pass order 8) separates the narrow low bands well at low cost. FIR Hamming keeps linear phase but needs an order far above 80 to isolate the sub-1 kHz bands.

---

## 🚀 How to run

**Requirements:** MATLAB, or GNU Octave with the `signal` package (`pkg install -forge signal`).

**Part I**
1. Download record **100** (`100.dat`) from the [MIT-BIH Arrhythmia Database on PhysioNet](https://physionet.org/content/mitdb/) and put it next to the script.
2. Run the Part I script. It prints the specification check for all nine filters, shows the figures and prints the SNR table.

**Part II**
1. Put `sample_speech.wav` (or any audio file) in the same folder.
2. Run the Part II script and answer the prompts: file name, mode, gains, filter type, order and output sample rate.
3. The result is saved as `equalized_output.wav`.

## 📂 Repository structure

```
.
├── part1_ecg_denoising.m        # Part I script (rename to match your file)
├── part2_speech_equalizer.m     # Part II script and helper functions
├── data/
│   ├── 100.dat                  # MIT-BIH record 100 (download, not included)
│   └── sample_speech.wav
├── docs/
│   ├── report.pdf               # full project report
│   └── images/                  # figures used in this README
└── README.md
```

## ⚠️ Limitations

- Part I adds synthetic noise to a clean record, so the results show how well the filters remove *known* noise, not real recording artefacts.
- `filtfilt` needs the whole recording, so the Part I chains are not real-time.
- In Part II the three runs change the filter family and the sample rate together, so they show each setup, not a pure one-variable comparison.

## 👥 Team

- Moaaz Mohamed Moustafa
- Hamza Ayman Saad

Faculty of Engineering, Alexandria University, Fall 2026.
