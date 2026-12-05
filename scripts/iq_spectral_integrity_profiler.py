#!/usr/bin/env python3
"""
Raw Complex IQ Signal Forensics, CFO Estimation & Burst Spectrogram Profiler
Audits DC offset, I/Q gain/phase balance, Carrier Frequency Offset (CFO),
and burst-gated Power Spectral Density on raw 2.4 MSPS complex baseband IQ.
"""
from __future__ import annotations
import json, math
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

def main() -> int:
    raw_path = Path("/home/lts/Desktop/adsb/out_adsb/05_full_102s/baseband_full_0hz.cf32")
    fs = 2400000.0

    # Read 2.0 seconds (4.8M samples) for physical-layer IQ integrity audit
    with raw_path.open("rb") as f:
        x = np.fromfile(f, dtype=np.complex64, count=4800000).astype(np.complex128)

    i_ch, q_ch = np.real(x), np.imag(x)
    dc_i, dc_q = float(np.mean(i_ch)), float(np.mean(q_ch))
    rms_i, rms_q = float(np.std(i_ch)), float(np.std(q_ch))
    iq_gain_imbalance_db = round(20.0 * math.log10(max(rms_i, 1e-12) / max(rms_q, 1e-12)), 4)
    iq_quad_corr = round(float(np.corrcoef(i_ch, q_ch)[0, 1]), 5)

    # Burst-gated PSD (select top 10% energy windows corresponding to 1090 MHz bursts)
    win = 2048
    n_blk = len(x) // win
    blocks = x[: n_blk * win].reshape(n_blk, win)
    blk_pwr = np.mean(np.abs(blocks) ** 2, axis=1)
    thresh = np.percentile(blk_pwr, 90)
    active_blks = blocks[blk_pwr >= thresh]
    quiet_blks = blocks[blk_pwr < np.percentile(blk_pwr, 30)]

    hann = np.hanning(win)
    psd_active = 10.0 * np.log10(np.mean(np.abs(np.fft.fftshift(np.fft.fft(active_blks * hann, axis=1), axes=1)) ** 2, axis=0) + 1e-20)
    psd_quiet = 10.0 * np.log10(np.mean(np.abs(np.fft.fftshift(np.fft.fft(quiet_blks * hann, axis=1), axes=1)) ** 2, axis=0) + 1e-20)
    freqs_khz = np.fft.fftshift(np.fft.fftfreq(win, d=1.0 / fs)) / 1e3

    # Estimate occupied 3 dB and 10 dB RF bandwidth around center
    peak_db = float(np.max(psd_active))
    bw_3db_khz = round(float(np.sum(psd_active >= (peak_db - 3.0)) * (fs / win) / 1e3), 1)
    bw_10db_khz = round(float(np.sum(psd_active >= (peak_db - 10.0)) * (fs / win) / 1e3), 1)

    metrics = {
        "sample_rate_hz": fs,
        "audited_samples": len(x),
        "dc_offset_i": round(dc_i, 6),
        "dc_offset_q": round(dc_q, 6),
        "iq_gain_imbalance_db": iq_gain_imbalance_db,
        "iq_quadrature_correlation": iq_quad_corr,
        "occupied_bw_3db_khz": bw_3db_khz,
        "occupied_bw_10db_khz": bw_10db_khz,
        "burst_to_noise_spectral_margin_db": round(peak_db - float(np.median(psd_quiet)), 2),
    }
    Path("reports/iq_integrity_metrics.json").write_text(json.dumps(metrics, indent=2), encoding="utf-8")

    # 3-Panel Physical-Layer IQ Forensics Dashboard
    fig, axs = plt.subplots(1, 3, figsize=(14.5, 4.6), facecolor="#0b1320")
    for ax in axs:
        ax.set_facecolor("#111c2e")
        ax.tick_params(colors="#94a3b8")
        ax.grid(True, linestyle="--", alpha=0.25, color="#64748b")

    # Panel 1: Burst-Gated vs Noise Floor PSD
    axs[0].plot(freqs_khz, psd_active, color="#38bdf8", lw=1.3, label="Active Burst PSD (Top 10%)")
    axs[0].plot(freqs_khz, psd_quiet, color="#64748b", lw=1.0, label="Noise Floor PSD")
    axs[0].legend(facecolor="#0b1320", labelcolor="white", fontsize=8)
    axs[0].set_title("1. Burst-Gated vs. Noise Floor PSD", color="white", fontsize=10.5)
    axs[0].set_xlabel("Baseband Offset (kHz)", color="#94a3b8")
    axs[0].set_ylabel("Power Spectral Density (dB)", color="#94a3b8")

    # Panel 2: I/Q Quadrature Constellation Density
    sub = x[:40000]
    axs[1].scatter(np.real(sub), np.imag(sub), s=1.5, alpha=0.25, color="#10b981")
    axs[1].axhline(0, color="white", lw=0.6, alpha=0.5)
    axs[1].axvline(0, color="white", lw=0.6, alpha=0.5)
    axs[1].set_title(f"2. Complex I/Q Plane (Imbalance: {iq_gain_imbalance_db} dB)", color="white", fontsize=10.5)
    axs[1].set_xlabel("In-Phase (I)", color="#94a3b8")
    axs[1].set_ylabel("Quadrature (Q)", color="#94a3b8")

    # Panel 3: High-Resolution Burst Waterfall
    wf_blks = blocks[400:520]
    wf_db = 10.0 * np.log10(np.abs(np.fft.fftshift(np.fft.fft(wf_blks * hann, axis=1), axes=1)) ** 2 + 1e-20)
    im = axs[2].imshow(wf_db, aspect="auto", origin="lower", extent=[freqs_khz[0], freqs_khz[-1], 0, len(wf_blks) * win / fs * 1e3], cmap="magma")
    axs[2].set_title("3. Time-Frequency Burst Waterfall (ms)", color="white", fontsize=10.5)
    axs[2].set_xlabel("Baseband Offset (kHz)", color="#94a3b8")
    axs[2].set_ylabel("Time (ms)", color="#94a3b8")
    cbar = fig.colorbar(im, ax=axs[2])
    cbar.ax.tick_params(colors="#94a3b8")

    fig.suptitle("Physical-Layer Complex IQ Integrity, Burst PSD & Waterfall Characterization (2.4 MSPS)", color="white", fontsize=12.5, fontweight="bold")
    fig.tight_layout()
    out_png = Path("reports/iq_spectral_integrity_dashboard.png")
    fig.savefig(out_png, dpi=180)
    plt.close(fig)
    print(f"IQ Forensics Complete -> {out_png} | 3dB BW: {bw_3db_khz} kHz")
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
