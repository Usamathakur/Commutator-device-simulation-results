# Commutator live demo: how to run and check

Files: commutator_live_demo.in (ATLAS deck), check_demo.py (reads the logs, prints PASS/FAIL, makes slide plots).

## 1. Run
Run the deck exactly as you ran the earlier decks (same head, same stepping, same solver settings as deck 5).
It writes, in the run folder:
- DEMO_1_cycles.log + 5 structure files (DEMO_0_equilibrium.str, DEMO_1_cycle1/2_after_SET/RESET.str)
- DEMO_2_recovery.log
- DEMO_3_drainmap.log
Sections run in that order, one log each. You can stop after any section. Section 1 is the essential one (about 520 solves, the same as the A0K check you already ran).
I cannot run Silvaco, so I have not seen run times; section 1 should take about as long as your A0K run.

## 2. What the sections prove
1. Two SET / READ / RESET / READ cycles: the device switches, the two states are different, and the second cycle repeats the first.
   Expected (your A0K run): HIGH 2.343e-7, LOW about 1.8e-9 A/um, ratio about 129, cycle 2 identical to cycle 1.
   Also gives SET energy (about 98 fJ at 0.1 um width, 110 ns) and RESET energy (about 0.5 fJ).
2. Recovery: reads at about 0.1, 0.3, 1, 3, 10 and 100 us after RESET. This is the honest part: the LOW state climbs back toward rest within about 1 us. Show it; do not hide it.
3. Drain RESET map (exploratory): SET, then cumulative drain pulses of -0.2 to -2.0 V with a read after each. Not yet run with this exact protocol, so I do not know what it will show.

## 3. Check the output (2 minutes)
Put check_demo.py in the run folder and run:
    python check_demo.py
It prints a summary, writes DEMO_SUMMARY.txt, and saves DEMO_fig1_two_cycles.png, DEMO_fig2_recovery.png, DEMO_fig3_drainmap.png (plots need matplotlib).
PASS lines to look for in section 1: ratio > 20, cycles repeat within 2%, HIGH near 2.3e-7.
I tested the parser on your real CFC_E5_A0K.log (same protocol): it gave HIGH 2.3429e-7, LOW 1.8113e-9, ratio 129, identical cycles, SET 9.8e-13 J/um, RESET 4.96e-15 J/um. Sections 2 and 3 are parsed by the same code but I have not seen real logs for them.

## 4. What to send me
Send DEMO_SUMMARY.txt first. If anything says FAIL, CHECK or "not found", also send the matching DEMO_*.log.
Quick manual check without Python: open DEMO_1_cycles.log; each line starting with "d " is
    time | bottomX V, V, I | topX V, V, I | drainX V, V, I   (currents in A/um)
The read value is the topX current (7th number after "d") on the last line where topX is at 0.5 V. Ignore the first line of every log: it is a start-up artefact (current about 1e10).

## 5. Structure plots for slides (TonyPlot)
Open DEMO_0_equilibrium.str, then DEMO_1_cycle1_after_SET.str and DEMO_1_cycle1_after_RESET.str.
Use Plot > Display > Contours (or Cutline). Useful quantities: Net Doping, Electron Concentration, Potential, Net Charge. Compare after-SET with after-RESET in region 5 (the top 0.05 um).
Trapped-charge/occupancy contours may not appear because the deck does not set a specific output flag. If it is missing, tell me and I will add the right output statement.

## 6. What to say and not say when presenting
Say: separate SET / READ / RESET terminals; same two reads in both cycles; write energy of tens of fJ; about 129 read ratio shortly after programming.
Say clearly: the state recovers within about 1 us in this configuration; this is simulation, the storage layer is a trap model.
Do not say: non-volatile, memory, or multi-level proven (see Section 2 of the manuscript).
