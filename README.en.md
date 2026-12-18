# dft-paper-evidence

[한국어](README.md)

An agent skill that turns DFT outputs (CP2K, Quantum ESPRESSO) into evidence for a paper. The agent reads `SKILL.md` and runs `scripts/dft_evidence.py`. The instructions are written in Korean.

- Reads energies, SCF and geometry convergence, and settings from output files into an evidence ledger (JSON).
- When forming interaction, adsorption, binding, deformation or relative energies, checks that atom counts, charge, functional, cutoff, basis, potential, U, solvent and field agree.
- Audits the energies in a manuscript (`.tex`, `.md`, `.txt`) against the ledger: values from unconverged runs, sign, rounding and unit slips, misnamed energies (an interaction energy called an adsorption energy), and values with no source.
- Lists the common settings for a Computational Methods section and the items the outputs cannot tell.

## Status

| Item | Status |
|---|---|
| CP2K outputs | Tested on real CP2K 2025.2 and 2026.2 outputs, including PRINT_LEVEL LOW, UKS, BSSE and aborted runs. Convergence verdicts for 72 outputs match an independent count |
| Quantum ESPRESSO outputs | Tested on the 108 pw.x benchmark outputs (6.1 to 7.5) of the official test-suite. U, charge, cell and fixed atoms checked against the input files; 8 outputs edited to fail are all rejected. DFT+U+V values are not read |
| Manuscript audit | Some notations are not read. See [`references/known-issues.md`](references/known-issues.md) |
| Tests | `python3 -m unittest discover -s tests`, 172 passing |

VASP, Gaussian and ORCA outputs are not supported.

## Install

For Claude Code, clone into the skills folder:

```bash
git clone https://github.com/jongsu-king/dft-paper-evidence ~/.claude/skills/dft-paper-evidence
```

Python 3 standard library only (tested on Python 3.14).

## Use

```bash
python3 scripts/dft_evidence.py scan runs/ -o dft_evidence.json
python3 scripts/dft_evidence.py derive dft_evidence.json E_int "r3 - r1 - r2" --kind interaction
python3 scripts/dft_evidence.py settings dft_evidence.json --ids r1,r2,r3
python3 scripts/dft_evidence.py audit dft_evidence.json paper.tex --strict
python3 scripts/dft_evidence.py drop dft_evidence.json r5        # remove from the ledger (--restore to undo)
```

"Usable" means the run finished properly, not that it is physically right. Cutoff, k-point and slab convergence, magnetic state and starting structure are not judged. A "match" in the audit means the numbers agree; check important values against the raw output once more.

## License

MIT
