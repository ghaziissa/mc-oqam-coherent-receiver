# Multicarrier Offset-QAM coherent receiver (MATLAB)

Offline DSP receiver for three-subcarrier dual-polarization offset-QAM (DP-OQAM) in coherent
optical systems, together with the simulated channel used to evaluate it. It is the code of the
M.Sc. thesis [*Design and Evaluation of DSP Algorithms for Multicarrier Offset-QAM in Coherent
Optical Communications*](docs/Ghazi_Issa_MSc_Thesis_Coherent_Optical_OQAM.pdf) (Ghazi Issa,
Politecnico di Torino, 2026; supervisor Dr. Dario Pilori).

- **Timing recovery without periodically inserted pilots** (main contribution). A rail-separated
  Gardner detector evaluates I and Q on their own sampling grids, so the two rails add instead of
  cancelling. The two edge subcarriers drive one PI loop that corrects all subcarriers and both
  polarizations. The 128-symbol preamble is used only for the initial acquisition.
- **Closed-form blind polarization demultiplexing** (secondary contribution). The constant-modulus
  minimum of a unitary one-tap equalizer, obtained as the smallest eigenvector of a 3×3 Stokes
  matrix, with sliding window tracking for polarization changes within a frame.
- A complete receiver around them: CFO estimation and the CFO-induced dispersion delay, preamble
  acquisition, blind detector-gain calibration, phase protection of the timing detector, and
  carrier-phase recovery (decision-directed pretracker, then modified blind phase search).

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/receiver_chain_dark.svg">
  <img alt="Receiver chain: polarization demultiplexing with sliding window tracking, X/Y order, coarse CFO and CFO-induced CD delay, preamble acquisition, timing recovery, carrier-phase recovery, demapping and BER" src="docs/receiver_chain_light.svg" width="100%">
</picture>

## How to run

Requirements: MATLAB (developed with R2026a) and the Signal Processing Toolbox.

1. Get the code: `git clone https://github.com/ghaziissa/mc-oqam-coherent-receiver.git`,
   or **Code → Download ZIP** on GitHub.
2. In MATLAB, go to the folder and add the code to the path:
   ```matlab
   cd mc-oqam-coherent-receiver
   setup_receiver
   ```
3. Run one frame (about one second):
   ```matlab
   example_single_frame
   ```
   It prints the M-BPS BER and the timing error. With the default settings (100 km, 20 dB SNR,
   20 ppm clock offset) the BER is 0.
4. Change settings before simulating (all settings and their defaults are in
   `default_configuration.m`):
   ```matlab
   cfg = default_configuration();      % or default_configuration(seed)
   cfg.electrical_snr_db = 8;
   cfg.fiber_length_km   = 1000;
   cfg.clock_offset_ppm  = -50;
   out = simulate_and_receive(cfg);
   out.ber.pooled_by_cpr.mbps          % about 2.5e-3 for this frame
   ```

Other examples in `examples/`:

| Command | What it does |
|---|---|
| `example_small_ber_sweep` | BER at 8 and 10 dB SNR, printed as a table |
| `example_polarization_comparison` | The four polarization methods on the same frames (8, 10, 12 dB) |
| `reproduce_stored_frame("frame_1000km_7dB")` | Reruns a stored frame from `validation/fixtures` and checks its error count |

## Signal

Three subcarriers at −R_s, 0 and +R_s, 1 GBd each, dual-polarization QPSK in OQAM form, RRC
roll-off 0.4, 4 samples per symbol. Frames have 8192 symbols by default (configurable), starting
with a 128-symbol known preamble.

## Simulated chain

`simulate_and_receive` simulates and receives one frame:

Tx → Tx laser phase noise → chromatic dispersion → Jones matrix J(t) → LO phase noise, CFO and
carrier-phase offset → timing offset and sampling-clock offset → X/Y AWGN → known CD
compensation → **polarization demultiplexing** → **receiver** → BER

The frame position is known in simulation, so frame synchronization is not part of this package.
`receive_samples.m` is the receiver interface for external samples: one
post-CD-compensation frame, X and Y rows, 4 samples per symbol (2 × 32,898 samples for the
default frame).

## Timing recovery

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/timing_recovery_dark.svg">
  <img alt="Timing recovery loop: upsampling by two, cubic Lagrange interpolator, subcarrier demux, phase protection, rail-separated Gardner detector, X/Y average and gain normalization, PI loop filter and timing correction, with the detector S-curves" src="docs/timing_recovery_light.svg" width="100%">
</picture>

The loop is in `src/receiver/timing/`: `track_timing.m` (16-symbol blocks and the PI loop
filter), `timing_observation.m` (phase protection and the rail-separated detector),
`extract_rails.m` (subcarrier demux and the I/Q strobes), `upsample_by_two.m` and
`farrow_interpolator.m` (interpolation), and `calibrate_detector_gain.m` (blind gain). The
initial timing comes from `src/receiver/acquisition/preamble_acquisition.m`.

## Polarization demultiplexing

Selected by `cfg.polarization_compensation.mode`:

| Mode | Method |
|---|---|
| `"sliding_window_tracking"` (default) | Closed-form blind Stokes estimate in 2048-symbol windows every 512 symbols, joined by SU(2) interpolation |
| `"blind_stokes"` | The same closed-form blind estimate on one 2048-symbol window (static) |
| `"preamble"` | Static Jones matrix fitted to the known preamble |
| `"oracle"` | True J^H (simulation-only benchmark) |

The static methods also report `out.polarization.inverse_residual`, the Jones-matrix error
computed against the true channel. `examples/example_polarization_comparison.m` compares the
four methods on the same frames.

## Receiver steps

The receiver is `src/receiver/pipeline/receive_frame.m`. Its steps, and the file of each:

1. **First pass** (`first_receiver_pass.m`): coarse CFO, CFO-induced CD delay correction,
   preamble acquisition, then `receive_after_acquisition.m`: detector-gain calibration (with
   window retry), the rail-separated Gardner PI timing loop and carrier-phase recovery.
2. **Full-turn refit**: the acquisition is redone when the unwrapped and the complex carrier fits
   of the preamble differ by a full turn (2π).
3. **Joint X/Y re-acquisition** (`joint_xy_reacquisition.m`): timing and CFO are estimated jointly
   from both polarizations when step 2 fired, timing failed, or the timing lies outside
   (−0.5, 0.5) T.
4. **Second timing pass** (`needs_second_timing_pass.m`): the gain calibration and the timing loop
   are rerun with 128-symbol phase contexts when the 16- and 128-symbol phase references differ
   by more than 45°, or when timing stopped.
5. **Carrier-phase recovery** (`src/receiver/cpr/carrier_phase_recovery.m`): decision-directed
   pretracker, then joint M-BPS (64 angles, 15 symbols) with a full-frame integer-π correction.

`out.fallbacks` reports which of steps 2-4 fired. Steps 4 and 5 use future samples, so this is an
offline receiver that processes whole frames.

| Thesis block | Folder |
|---|---|
| Timing recovery: detector, phase protection, gain calibration, PI loop, interpolator | `src/receiver/timing/` |
| Preamble acquisition and CFO | `src/receiver/acquisition/`, `src/receiver/carrier/` |
| Polarization demultiplexing | `src/receiver/polarization/` |
| Carrier-phase recovery | `src/receiver/cpr/` |

## Layout

| Path | Contents |
|---|---|
| `simulate_and_receive.m` | Simulate and receive one frame |
| `default_configuration.m` | All default settings |
| `setup_receiver.m` | Adds the package to the MATLAB path |
| `receive_samples.m` | Receiver interface for external samples |
| `src/transmitter`, `src/channel` | Waveform generation and simulated channel |
| `src/receiver/{polarization,acquisition,carrier,timing,cpr,pipeline}` | Receiver blocks |
| `src/evaluation/score_receiver_output.m` | BER and EVM of the M-BPS output |
| `examples/` | Usage examples and the fixture reproduction |
| `validation/` | Tests and five stored frames with their expected error counts |
| `docs/` | The thesis PDF and the README diagrams (light and dark versions) |

## Tests

```matlab
setup_receiver
run_tests   % block, receiver, estimator and API tests, 5 stored frames
```

Each stored frame must be reproduced exactly: the same samples and the same error count.

## Results reported in the thesis

- Back-to-back simulation with all impairments: about 6.3 dB SNR at BER 10⁻², about 0.2 dB from
  theory; SNR penalty below 0.3 dB for clock offsets from −90 to +60 ppm.
- Laboratory experiment (3 × 1 GBd, back to back, ASE loading): no measurable penalty at ±20 ppm.
- Polarization: the static blind estimator is within 0.1 dB of the oracle; sliding window
  tracking keeps the BER near 2 × 10⁻⁵ for rotations up to 80° per frame.

The thesis also used this receiver on a simulated WDM fiber link (split-step Fourier simulation)
and on laboratory captures. That simulation and laboratory code is not part of this repository.

Laboratory setup of the experiment:

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/lab_setup_dark.svg">
  <img alt="Laboratory setup: ECL and DP-I/Q MZM driven by a 92 GSa/s AWG, EDFA, ASE noise added through a 3-dB coupler with a VOA and an OSA, coherent receiver with an LO ECL, 100 GSa/s real-time oscilloscope, then offline DSP with this receiver" src="docs/lab_setup_light.svg" width="100%">
</picture>

## Credits

`src/channel/CD_compensation.m` is by Dario Pilori (Politecnico di Torino, 2016); see `NOTICE`.

## Citation

G. Issa, *Design and Evaluation of DSP Algorithms for Multicarrier Offset-QAM in Coherent Optical
Communications*, M.Sc. thesis, Politecnico di Torino, 2026.
[PDF](docs/Ghazi_Issa_MSc_Thesis_Coherent_Optical_OQAM.pdf)

## License

Copyright 2026 Ghazi Issa. Licensed under the Apache License, Version 2.0: see `LICENSE`.
