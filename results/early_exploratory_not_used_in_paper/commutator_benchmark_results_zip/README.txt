COMMUTATOR HEAVY AI BENCHMARK

This benchmark separates:
1. TCAD-backed device numbers
2. same-network ML hardware emulation
3. reusable-array architecture projections
4. actual Colab GPU measurements
5. virtual 1M-transistor CMOS sensitivity

TCAD-backed numerical basis:
I_HIGH = +8.22e-9 A/um @ 0.3 V
I_LOW  = -2.68e-7 A/um @ 0.3 V
|I_LOW|/|I_HIGH| = 32.603x
exploratory width = 0.1 um
read pulse = 100 ns benchmark convention
average bare read energy = approximately 0.4143 fJ/MAC

The 4-bit and 8-bit one-device analog representations are architectural
projections, not demonstrated multibit nonvolatile device states.

The idealized array numbers exclude ADC/DAC, drivers, accumulation,
interconnect, controller, memory movement, variability, and array-level
parasitics. The peripheral sensitivity table explicitly sweeps those costs.

The solver-derived 74 ps / 188 fs settling figures are not treated as
validated physical switching speeds.
