# 20x20 Commutator crossbar: neuromorphic benchmarks from your TCAD numbers

Script: commutator_20x20_neuromorphic.py (runs in ~1 minute). Results: results_20x20.json. Figures: fig1-fig4.
Model: 20x20 array solved as a resistive network (wire R per segment) with cell currents from your TCAD tables
(8 read levels at 0.5 V, recovery curve R1, SET/RESET energy), 8-bit-class ADC readout, hardware-aware training.
Task: scikit-learn digits (8x8, 1797 images), 20 PCA features -> 20 hidden (one 20x20 array) -> 10 classes (20x10).
This is NOT MNIST and NOT a SPICE/layout simulation, so its accuracies are not comparable with published MNIST numbers.

## What was assumed (not measured)
- I(V) ohmic below 0.5 V (TCAD only simulated 0.5 V). Device width 0.1 um. Ideal reference column, digital biases.
- Cell-to-cell spread: no TCAD number exists; swept 0-15% of the level range, nominal 2.5%.
- Wire resistance 10 ohm per segment nominal (swept 1 ohm to 10 kohm).
- ADC/DAC energy = 30 fJ x 2^bits (Murmann-survey range 5-100 fJ).
- Other devices (RRAM 4 level, FeFET 4/5 level, SRAM 3 bit) use the level counts from the earlier cited benchmark and the same noise model.
- Retention scale s: s=1 is the TCAD trap surrogate; larger s is hypothetical.

## Results
1. Accuracy vs spread (3 trainings each, digits test set, float weights 95.6%):
   | spread | SRAM 3b | RRAM 2b | FeFET 2b | FeFET 5lv | Commutator native 8lv | Commutator calibrated 8lv |
   |---|---|---|---|---|---|---|
   | 0% | 93.3 | 84.4 | 84.4 | 86.6 | 86.5 | 93.3 |
   | 1% | 93.3 | 77.4 | 77.5 | 86.9 | 85.5 | 91.7 |
   | 2.5% | 93.3 | 74.1 | 76.7 | 83.1 | 77.6 | 87.9 |
   | 5% | 93.3 | 62.7 | 66.0 | 65.2 | 63.9 | 70.3 |
   | 10% | 93.3 | 23.8 | 24.9 | 25.8 | 26.8 | 29.4 |
   The native TCAD levels are no better than the other analog devices: 5 of the 8 levels sit in the lowest quarter of the range. Equal-spaced levels (needs write-verify, an assumption) reach SRAM accuracy at zero spread and lead at 1-2.5%, because 8 levels beat 2-5. Every analog device collapses above ~5% spread. Number of levels, not the device physics, drives this ranking.
2. Physical array (calibrated levels, 2.5% spread): digital 89.5%, with IR drop at 1 / 10 / 100 / 1000 ohm per segment 85.8 / 89.4 / 88.1 / 86.2%, at 10 kohm 39.6%. Wire resistance is irrelevant until ~1 kohm per segment because cell currents are tiny (tens of nA). ADC: 5-8 bit within ~2 points, 4 bit 81%.
3. Time after programming (TCAD recovery curve): accuracy stays at base (88.6%) for s=1 only until ~100 ns, then collapses to 10% (chance). Usable retention (within 3 points): s=1 100 ns, s=100 10 us, s>=1e4 more than 1 ms (limit of window tested).
4. Energy per inference (600 MACs, 20-20-10): array cells 0.02 pJ, i.e. 0.03 fJ/MAC. Converters dominate: 4-bit 34 pJ, 6-bit 135 pJ, 8-bit 538 pJ (at 30 fJ/step). Refresh of the whole tile (57 pJ) added every 100 ns at s=1 gives 68 pJ total (4-bit); negligible at s>=100. System-level 57 fJ/MAC (4-bit, s>=100) to 897 fJ/MAC (8-bit). For scale, the earlier H100 estimate was ~1.8 pJ/MAC (datasheet-derived, 40% utilisation, assumed), so the tile is ~2x to ~30x lower per MAC but excludes control, routing, activation and memory.
5. Reprogramming the whole tile (class values from the earlier imc_arch_benchmark, assumed): Commutator 57 pJ (TCAD), FeFET 32 pJ, RRAM 12.8 nJ, PCM 96 nJ. The Commutator is ~220x below RRAM and ~1700x below PCM but not below FeFET.
6. Hopfield associative memory (20 neurons, 20x20, 2 of 20 bits flipped, 150 trials, about +/-4 points): recall at 3 stored patterns: float 97%, RRAM 93%, SRAM 93%, FeFET 91%, Commutator 91% (physical 95%, 60 trials). At 4 patterns: float 78, SRAM 81, FeFET 77, Commutator 70-71, RRAM 62. The Commutator is in the same band as the other analog devices; not a clear winner.
7. Spiking network (rate coded, 100 steps, 200 test images): accuracy 76.5% calibrated / 66.5% native, ~24,500 synaptic operations per image. Array energy per synaptic op 0.13 fJ (cell read only) against Loihi 23.6 pJ (Davies 2018, Table 2) and TrueNorth 26 pJ (Rajendran et al., arXiv:1901.03690). That is five orders lower per op but excludes neuron updates, spike routing and memory, so it is not a like-for-like chip comparison. The run takes ~3 us; with s=1 the weights drift mid-inference and accuracy falls to 44.5%, with s>=1e3 it holds at 84-89%.

## Where the device sits
- Strengths: 8 usable levels per cell, extremely low cell read energy, tile reprogramming ~200-1700x cheaper than RRAM/PCM, IR drop is a non-issue.
- Weaknesses shown by the simulation: retention of the TCAD surrogate allows only ~100 ns between programming and inference; the native level spacing is poor; accuracy needs spread below ~2.5%; at system level converters, not cells, set the energy.
- What would change the picture: a retention of 10 us or longer (s>=100), write-verify to equalise levels, and a measured spread. The next TCAD runs worth doing: I-V of fixed states below 0.5 V (tests the ohmic assumption) and level-to-level variability.

Sources: Davies et al., IEEE Micro 2018 (Loihi, Table 2); Rajendran et al., arXiv:1901.03690 (Table I); level counts and class energies from the earlier cim_benchmark / imc_arch_benchmark in this project (themselves sourced to Mehonic & Joksas, Haensch et al., arXiv:2206.08735).
