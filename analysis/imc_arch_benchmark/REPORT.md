# Commutator vs in-memory computing vs GPU: architecture-level benchmark

Model: device -> 256x256 analog crossbar (cell read, ADC, row drivers, shift-add) -> workload (weight writes, reuse, refresh). 8b x 8b MAC, bit-sliced weights, differential pairs, PWM input (1 ns/LSB).
Script: commutator_imc_arch_benchmark.py. All results: imc_results.json. Figures: fig_*.png.

## Validation
Model of the HERMES configuration (PCM, 256 rows, PWM input) gives 8.2 TOPS/W. Published chip: 9.76 TOPS/W (1-phase), 2.48 (4-phase) (Le Gallo et al., arXiv:2212.02872). Within ~16%.

## Sourced inputs
- HBM2 access 3.92-3.97 pJ/bit (O'Connor, MICRO 2017) -> 31.6 pJ to fetch one 8-bit weight.
- IMC chips: 351 TOPS/W 7 nm SRAM 4b/4b, 32.2 TOPS/W Intel 22 nm 8b (Khan et al., arXiv:2401.14428).
- Write energy/endurance classes: Mehonic & Joksas Table 1; Haensch review (PCM 5/30 pJ).
- Commutator: ATLAS runs (E_SET 8.93e-13 J/um, E_RESET 4.9e-15, E_read 2.75e-16 J/um; width 0.1 um assumed).
- H100 1979 TFLOPS dense FP8, 700 W: from memory of the datasheet, verify. Utilisation 40%, ADC FOM 30 fJ/step, cell G, program-verify iterations: ASSUMPTIONS (swept in Monte Carlo).

## Results (energy per 8b MAC, fJ)
Static weights (R = 1e6 reuse): FeFET 213, PCM 244, Commutator multilevel 2b/1 s 322, RRAM 490, Commutator 1b/10-yr 580, GPU 1769. Canonical Commutator (1 us retention): 3.3e5 to 3.3e7 (refresh dominates).
Dynamic weights from DRAM (R = 1): GPU 33.4 pJ, FeFET 32.0, Commutator 32.6-33.6, RRAM 92, PCM 482. The DRAM fetch (31.6 pJ) hides any write advantage.
Weights generated on-chip (no DRAM fetch), R = 1: FeFET 0.36 pJ, Commutator 1.0 pJ (2b) / 2.0 pJ (1b), RRAM 60 pJ, PCM 450 pJ. R = 64: FeFET 215 fJ, Commutator 301/603 fJ, RRAM 1427, PCM 7275.
Accuracy (digits MLP, 8b sliced, 8b ADC): 95-97% all, float 97.96%. Driven by the ASSUMED programming spread; accuracy falls from 96.3% at 6% spread to 85.9% at 15%.

## Honest reading
1. Commutator beats RRAM and PCM on write energy by 40-400x in dynamic workloads, which is real and comes from its 90 fJ SET.
2. It does not beat FeFET (a few fJ per write, 1e8 endurance) anywhere in this model.
3. Versus the GPU it wins only on static, high-reuse workloads, as every IMC device does (~3-8x here), and only if retention is long.
4. The canonical device (1 us retention, 10 demonstrated cycles) loses everywhere. Wins need: retention >= ~1 s with 2 bits/cell, or a 10-yr trap, and endurance >> 10 (the 10-yr 1b case at 1 update/s lasts 32 years only if 1e9 cycles hold).
5. Per-cell read power is low (~7 fJ vs ~50 fJ per column op for RRAM at PWM), but ADC cost dominates and erases most device differences.
6. Monte Carlo win probabilities are in fig_mc_win.png (4000 draws per cell).
Limits: analytic model, no IR drop, no layout, accuracy only on a small MLP; Commutator multilevel and retention values are scenarios, not measurements.
