# Endurance diagnostic 5 (Silvaco ATLAS)

Problem: only ~10 cycles shown. Two separate causes, so two decks.

## Single deck: commutator_endurance_diagnostic5.in (order: A0 checks, E1-E6, T1-T3, then A1, A2 last)

## Part A (canonical device) (canonical device, the one that self-resets in ~1 us)
Run order inside the deck: A0F, A0C, A0K, A0S1, A0S2, A1, A2.
- A0F vs A0C: same cycle with the old 1 ps stepping vs the coarse stepping used for 100 cycles. Reads must agree within ~2%. If not, tell me and I tighten the steps.
- A0K vs A0S2: continuous 2 cycles vs 1 cycle + save + load + 1 cycle. This proves the chained 1000-cycle decks are valid. If ATLAS continues time from the saved file, tstop must be offset (tell me, 1-line fix).
- A1: 100 cycles nominal (SET 2 V ~108 ns, read, RESET -0.8 V 1 ns, read). Saves structures at cycles 1, 10, 50, 100 (open in TonyPlot: trapped charge in region 5 = wear-out fingerprint). Ends with a retention probe.
- A2: same at stress (SET 3 V, RESET -1.5 V).
- 1000-cycle chain: not included yet; I will add it once A0S passes.
Pass: HIGH and LOW reads and the window ratio drift < ~10% over 100 cycles and no trapped-charge build-up between structures.

## Part B (wide-gap device; the real blocker)
In the wide-gap device the level only goes down (X/Y runs), so cycling cannot work until something raises it again.
- E1-E6: after SET + RESET -3.5 V, try six erase attempts (bottomX reverse -2/-4/-3 V long, topX +2 V, drainX +3 V for 1 us, combined). Each then does a second SET and a hold.
- T1-T3: 350/400/450 K, hold to 10 ms: gives the trap activation energy and shows whether heat restores the level.
Success: the read after the erase climbs back toward the post-SET value, and the second SET works. Whichever erase works becomes the cycle's third step and I generate the 1000-cycle wide-gap deck (the generator gen5.py already has the cycle builder).

## Analysis
python3 analyze_endurance.py <folder with CFC_E5_*.log>   (needs analyze_multistate.py in the parent folder)
Parser tested on a synthetic log only; not yet on real ATLAS output.

Not run by me (I cannot run Silvaco). Unverified syntax: `load infile=... master` chaining and negative bottomX bias convergence.
