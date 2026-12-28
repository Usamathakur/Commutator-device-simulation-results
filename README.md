# Commutator: TCAD decks, logs and analysis

Supporting data for "A Three-Terminal Tunnel-Injection Trap Cell for In-Array AI Compute".
All results are simulations (Silvaco ATLAS 5.28.1.R and Python models). No measured device data.

## Layout
- `decks/` ATLAS input decks (`sections/` holds the same diagnostics split into blocks)
- `logs/` ATLAS transient and sweep logs, grouped by campaign
- `analysis/` parsers, array-level models, their results and figures
- `results/early_exploratory_not_used_in_paper/` early outputs, kept for transparency. The paper does not rely on them; the transformer-workload projection was withdrawn.
- `CLAIMS.md` which log supports which headline number
- `FILE_INDEX.csv` every file with size and SHA-256

## Reading the logs
Lines starting `d ` are: time, then (V, V, I) for bottomX, topX, drainX. Currents are A/um.
The first data row of a transient is a start-up artefact (very large current); skip it.
A read value is the topX current at the last point of a read pulse.

## Notes
- `*__variantN` files share a name with another file but differ in content.
- The log named `100CYCLE` contains 21 completed, identical cycles, not 100. The paper claims ten.
- Structure files (`.str`, several GB) are not included; available from the author.
- Scripts were written for the author's folder layout; input paths may need editing.
- File headers carry Silvaco's standard SSF format notice; leave it in place.
