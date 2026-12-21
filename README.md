# Physical-Layer Complex IQ Signal Integrity & Spectral Forensics

A pre-demodulation RF signal characterization and quality-assurance toolkit in **Python & NumPy** that audits raw complex baseband IQ captures (`2.4 MSPS` `.cf32`) prior to protocol decoding.

## Diagnostic Capabilities
* **Hardware Impairment & Balance Audit:** Quantifies residual DC offset ($I/Q$ mean), quadrature gain imbalance (`dB`), and $I/Q$ phase orthogonality correlation.
* **Burst-Gated Power Spectral Density (PSD):** Separates high-energy packet bursts from background thermal noise to measure true occupied bandwidth (`3 dB` & `10 dB` BW) and burst-to-noise spectral margin.
* **Time-Frequency Waterfall Analysis:** Renders high-resolution STFT spectrograms to verify Carrier Frequency Offset (CFO) centering and detect adjacent-channel interference.

## Spectral & I/Q Integrity Dashboard
![IQ Spectral Integrity Dashboard](reports/iq_spectral_integrity_dashboard.png)

## Repository Contents
* `scripts/iq_spectral_integrity_profiler.py` — Audits DC offset, I/Q gain/phase balance, burst-gated PSD, and STFT waterfall spectrograms.
* `reports/iq_integrity_metrics.json` — Quantitative RF hardware and spectral integrity metrics.
* `reports/iq_spectral_integrity_dashboard.png` — 3-panel burst PSD, I/Q constellation plane, and time-frequency waterfall plot.

---

## Author & License

- **Author:** Shahnawaz Khurram — Principal RF & DSP Engineer
- **Organization:** [Signal Research Lab](https://github.com/signalresearchlab-dotcom)
- **License:** MIT License (`Copyright (c) 2026 Shahnawaz Khurram — Signal Research Lab`)

## Consulting, Custom R&D & Collaboration

![Signal Research Lab — Consulting & Collaboration](https://raw.githubusercontent.com/signalresearchlab-dotcom/rf-iq-signal-integrity-and-cfo-profiler/main/SIGNAL_RESEARCH_LAB_SERVICES.png)
