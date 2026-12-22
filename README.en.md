# dft-paper-evidence

[![tests](https://github.com/jongsu-king/dft-paper-evidence/actions/workflows/tests.yml/badge.svg)](https://github.com/jongsu-king/dft-paper-evidence/actions/workflows/tests.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
![Python 3.9+](https://img.shields.io/badge/python-3.9%2B-blue)
![dependencies: none](https://img.shields.io/badge/dependencies-none-brightgreen)
![codes: CP2K | Quantum ESPRESSO](https://img.shields.io/badge/codes-CP2K%20%7C%20Quantum%20ESPRESSO-orange)

[한국어](README.md) | **English**

An agent skill and command-line tool that turns DFT outputs (CP2K, Quantum ESPRESSO) into evidence for a paper.

1. It reads energies, SCF and geometry-optimisation convergence, and calculation settings from the output files and builds an **evidence ledger** (JSON).
2. It computes interaction, adsorption, binding, deformation and relative energies **while checking their premises**. Differences of runs whose atoms, charge, functional, cutoff, basis, pseudopotential or U do not match are still computed and stored, but marked "unusable" (for `--kind other`, unbalanced atoms or charge give only "check"); differing k-points, smearing or cell mark them "check".
3. It **audits every energy written in a manuscript** (`.tex`, `.md`, `.txt`) against the ledger. It finds values taken from unconverged runs, sign, rounding and unit errors, energies called by the wrong name, and values with no source.
4. It collects the **common settings** for the Computational Methods section and lists what cannot be known from the outputs and must be checked separately.

> **The program's own output is in Korean** (tables, reasons, verdicts). It reads English and Korean manuscripts alike. Every Korean term that appears in the output is translated in the [Glossary](#glossary), and the examples below are annotated in English.

```mermaid
flowchart LR
  A["CP2K · QE outputs<br/>.out .log .pwo"] -->|scan| B["evidence ledger<br/>dft_evidence.json"]
  B -->|derive| C["derived values<br/>E_int · E_ads · E_def"]
  C --> B
  B -->|settings| D["common settings<br/>for Methods"]
  E["manuscript<br/>.tex .md .txt"] -->|audit| F["verdict table<br/>match · mismatch · no evidence …"]
  B --> F
```

Mistakes it catches (real output of the [walkthrough](#4-five-minute-walkthrough) and [§10.10](#1010-settings-in-the-text)):

| Written in the manuscript | Verdict | Why |
|---|---|---|
| −0.221 eV from an optimisation that stopped at the step limit | unusable value | that geometry optimisation never finished |
| An energy from fragments cut out of the complex, called "binding energy" | wrong name | the ledger has it as an interaction energy |
| An electronic energy difference called "Gibbs free energy" | wrong name | the ledger value has no zero-point or thermal correction |
| Deformation energy −0.0091 eV | mismatch | opposite sign (ledger: +0.0091 eV) |
| −0.25 eV that is nowhere in the ledger | no evidence | no run it could come from |
| The Hartree value 200 from the output written as "200 Ry" | mismatch | the real cutoff is 400 Ry |

---

## Contents

1. [What it does and does not do](#1-what-it-does-and-does-not-do)
2. [Why](#2-why)
3. [Installation](#3-installation)
4. [Five-minute walkthrough](#4-five-minute-walkthrough)
5. [Using it through an agent](#5-using-it-through-an-agent)
6. [Command reference](#6-command-reference)
7. [The ledger file](#7-the-ledger-file)
8. [Run status rules](#8-run-status-rules)
9. [Derived values and premise checks](#9-derived-values-and-premise-checks)
10. [Manuscript audit](#10-manuscript-audit)
11. [Conservative by design](#11-conservative-by-design)
12. [Validation](#12-validation)
13. [Limitations](#13-limitations)
14. [Troubleshooting](#14-troubleshooting)
15. [FAQ](#15-faq)
16. [Development](#16-development)
17. [License](#17-license)
18. [Citation](#18-citation)
- [Glossary](#glossary)

---

## 1. What it does and does not do

### What it does

| Task | Command | Result |
|---|---|---|
| Read output files and give each run a status (usable, check, unusable) with reasons | `scan` | the ledger `dft_evidence.json` and a run table |
| Look at the ledger again | `show` | run table and derived-value table |
| Remove a run added by mistake, or bring it back | `drop` | updated ledger |
| Build energy differences from ledger runs and check their premises | `derive` | the value (eV, meV, kJ/mol) with status and reasons |
| Collect the settings for the Methods section | `settings` | common settings, settings that differ, items to check, reference DOIs printed in the outputs |
| Audit the numbers in a manuscript | `audit` | a verdict and evidence (file:line) for every number |

Installed as a skill in an agent (Claude Code and others), the agent follows the procedure in [`SKILL.md`](SKILL.md), runs these commands and uses the results to write Methods and Results paragraphs or to audit a manuscript. You can also run the commands yourself.

### What it does not do

- **It does not run calculations or write inputs.** It only reads finished outputs.
- **It does not judge whether the physics is right.** "Usable" means the SCF converged, the program ended normally and, for an optimisation, the completion line was printed. It does not judge whether the cutoff, k-points or slab thickness are converged, or whether the magnetic state and starting structure are right.
- **It cannot read VASP, Gaussian or ORCA outputs.** Only CP2K and Quantum ESPRESSO pw.x. For other programs the agent reads the outputs itself by the same standard and says so.
- **It does not judge MD, NEB or TDDFT automatically.** Such runs get "check".
- **It does not check numbers in figures, lengths, angles, charges or claims made in words** ("the most stable").
- **It does not edit the manuscript.** Outputs and manuscripts are only read. The agent edits the manuscript only when the user asks.
- **It never connects to the network.** The script sends no data off your computer.

---

## 2. Why

Energies in a paper are usually copied several times: output file → spreadsheet or notes → figure or table → manuscript. Along the way:

- The last energy of an unfinished geometry optimisation gets used.
- A calculation is rerun but the manuscript keeps the old value.
- An **interaction energy** (fragments frozen in the complex geometry) is called an **adsorption energy**. The two differ by the deformation energy.
- An electronic energy difference is called a **free energy**.
- The sign flips when the sign convention changes.
- A cutoff that CP2K prints in Hartree is copied as Ry.
- Runs with different cutoffs, U, pseudopotentials or k-points are subtracted.

This tool makes **every number pass through the ledger** on its way from output to manuscript, and finds these mistakes mechanically. A number that is not in the ledger has no evidence behind it.

---

## 3. Installation

### 3.1 Requirements

- Python 3.9 or newer. **Standard library only** (no `pip install`).
- Tested: all 172 automated tests pass with Python 3.9.6, 3.11, 3.12 and 3.14 on macOS. GitHub Actions reruns them on every change on Linux (Ubuntu) with Python 3.9–3.14 and on macOS ([results](https://github.com/jongsu-king/dft-paper-evidence/actions/workflows/tests.yml)). Not tested on Windows.
- Optional: to audit a Word manuscript (`.docx`), convert it to Markdown first with [pandoc](https://pandoc.org). The script never calls pandoc itself.

### 3.2 As a Claude Code skill

Clone into your personal skills folder to use it in every project:

```bash
git clone https://github.com/jongsu-king/dft-paper-evidence ~/.claude/skills/dft-paper-evidence
```

or into one project's `.claude/skills/` to use it only there:

```bash
git clone https://github.com/jongsu-king/dft-paper-evidence .claude/skills/dft-paper-evidence
```

Once installed, the agent uses the skill without being told its name whenever DFT results go into text or manuscript numbers need checking, for example "write the Methods paragraph", "tabulate the adsorption energies" or "check the numbers in my draft" ([§5](#5-using-it-through-an-agent)).

### 3.3 Other agents

An agent that reads skill folders with a `SKILL.md` (Agent Skills) installs it the same way, into the folder where that agent looks for skills. For an agent without skill support, say:

> Read SKILL.md in this repository and follow its procedure. The script is scripts/dft_evidence.py.

The script behaves the same whichever agent runs it.

### 3.4 Command line only

Clone anywhere and run it. There is no install step.

```bash
git clone https://github.com/jongsu-king/dft-paper-evidence
python3 dft-paper-evidence/scripts/dft_evidence.py -h
```

### 3.5 Check the installation

```bash
cd ~/.claude/skills/dft-paper-evidence
python3 scripts/dft_evidence.py -h          # prints the command list
python3 -m unittest discover -s tests       # 172 tests, about a minute
```

The last lines should read `Ran 172 tests` and `OK`.

### 3.6 Update and remove

```bash
git -C ~/.claude/skills/dft-paper-evidence pull     # update
rm -rf ~/.claude/skills/dft-paper-evidence          # remove
```

Ledgers (`*.json`) live in your own working folders and are not removed with the skill.

---

## 4. Five-minute walkthrough

[`examples/water-dimer/`](examples/water-dimer) holds a water-dimer example. **The output files are synthetic: written in the CP2K 2026.2 output format for this example, not produced by a real calculation** (the first line of each file says so). Their numbers are of the size you would expect for a water dimer.

| File | Run | Planted problem |
|---|---|---|
| `runs/dimer_opt.out` | dimer geometry optimisation (GEO_OPT), completed | - |
| `runs/dimer_sp.out` | single point (ENERGY) of the optimised dimer, with coordinates | - |
| `runs/frag_a.out`, `runs/frag_b.out` | single points of the two water molecules cut out of the dimer | - |
| `runs/water_opt.out` | geometry optimisation of one water molecule, completed | - |
| `runs/water_opt_short.out` | the same optimisation | stopped at the step limit |
| `runs/*.inp` | inputs of these runs (read for fixed atoms) | - |
| `paper.md`, `paper_ko.md` | made-up English and Korean manuscripts | wrong names, flipped sign, unsupported values and more |

Run everything from that folder. The outputs below are verbatim (only absolute paths and long lines are shortened); English notes follow each block.

```bash
cd examples/water-dimer
```

### 4.1 Build the ledger: `scan`

```bash
python3 ../../scripts/dft_evidence.py scan runs -o dft_evidence.json
```

```text
기준 폴더: …/examples/water-dimer/runs

| ID | 파일:행 | 종류 | 조성 | 에너지 (Ha) | 상태 | 이유·메모 |
|---|---|---|---|---|---|---|
| r1 | dimer_opt.out:28 | GEO_OPT | H4 O2 | -34.44828766 | 사용 가능 | - |
| r2 | dimer_sp.out:26 | ENERGY | H4 O2 | -34.44828766 | 사용 가능 | - |
| r3 | frag_a.out:23 | ENERGY | H2 O | -17.21998849 | 사용 가능 | - |
| r4 | frag_b.out:23 | ENERGY | H2 O | -17.21995198 | 사용 가능 | - |
| r5 | water_opt.out:25 | GEO_OPT | H2 O | -17.22013793 | 사용 가능 | r6와(과) 시작 구조·설정이 같음: 독립된 계산이 아닐 수 있음 |
| r6 | water_opt_short.out:25 | GEO_OPT | H2 O | -17.22009000 | 사용 불가 | 구조 최적화 미완료(단계 한도에 걸려 끝남, 에너지 2개 기록); r5와(과) 시작 구조·설정이 같음: 독립된 계산이 아닐 수 있음 |

계산 6개: 사용 가능 5, 확인 필요 0, 사용 불가 1
```

- Columns: ID | file:line | run type | composition | energy (Ha) | status | reasons and notes. The last line reads "6 runs: usable 5, check 0, unusable 1".
- Each run gets an ID `r1`, `r2` …, which stays the same when you scan again.
- `file:line` is the line of the output that holds the ledger energy. Open that line to trace a number in the manuscript.
- `r6` is **unusable**: "geometry optimisation not finished (stopped at the step limit, 2 energies recorded)". `r5` and `r6` carry the note "same starting structure and settings as r6/r5: may not be independent runs", that is, possibly the same calculation run twice.

### 4.2 Build derived values: `derive`

Interaction energy: the dimer single point minus the two fragments frozen in the dimer geometry.

```bash
python3 ../../scripts/dft_evidence.py derive dft_evidence.json E_int "r2 - r3 - r4" --kind interaction
```

```text
E_int = r2 - r3 - r4 = -0.227139 eV = -227.14 meV = -21.916 kJ/mol
상태: 사용 가능
- (메모) 원자 중심 기저라 BSSE 보정 여부를 밝혀야 한다
- (메모) 조각 좌표가 복합체 r2 안의 위치와 같고, 조각들이 겹치지 않게 복합체의 원자를 모두 덮는다(평행 이동 허용, 0.002 Å 안)
```

Status: usable. Notes: "atom-centred basis: say whether BSSE was corrected" and "the fragment coordinates match their positions in complex r2 and together cover every atom of the complex exactly once (translation allowed, within 0.002 Å)".

Binding energy: the relaxed dimer minus two separately relaxed water molecules.

```bash
python3 ../../scripts/dft_evidence.py derive dft_evidence.json E_b "r1 - 2*r5" --kind binding
```

```text
E_b = r1 - 2*r5 = -0.218012 eV = -218.01 meV = -21.035 kJ/mol
상태: 사용 가능
- (메모) 원자 중심 기저라 BSSE 보정 여부를 밝혀야 한다
```

The deformation energy:

```bash
python3 ../../scripts/dft_evidence.py derive dft_evidence.json E_def "r3 + r4 - 2*r5" --kind deformation
```

```text
E_def = r3 + r4 - 2*r5 = 0.009126 eV = 9.13 meV = 0.881 kJ/mol
상태: 사용 가능
```

A value that uses the unfinished optimisation `r6` as reference:

```bash
python3 ../../scripts/dft_evidence.py derive dft_evidence.json E_b_draft "r1 - 2*r6" --kind binding
```

```text
E_b_draft = r1 - 2*r6 = -0.220621 eV = -220.62 meV = -21.287 kJ/mol
상태: 사용 불가
- r6 사용 불가(구조 최적화 미완료(단계 한도에 걸려 끝남, 에너지 2개 기록))
- 기준 r6이(가) 이완 계산이 아니다. 따로 이완한 구조의 단일점이라는 근거가 없으면 흡착·결합 에너지가 아니라 상호작용 에너지(E_int)다
- (메모) 원자 중심 기저라 BSSE 보정 여부를 밝혀야 한다
```

`E_b_draft` is unusable: "r6 unusable (optimisation not finished …)" and "reference r6 is not a relaxed run. Without evidence that it is a single point on a separately relaxed structure, this is an interaction energy (E_int), not an adsorption or binding energy".

E_int (−0.227) + E_def (+0.009) = E_b (−0.218), so the definitions agree. All derived values are stored in the ledger, where `audit` uses them.

### 4.3 Look at the ledger: `show`

```bash
python3 ../../scripts/dft_evidence.py show dft_evidence.json
```

The run table (as in 4.1) is followed by the derived values (`차이값`): name | kind | formula | eV | kJ/mol | status | reasons and notes.

```text
### 차이값

| 이름 | 종류 | 식 | eV | kJ/mol | 상태 | 이유·메모 |
|---|---|---|---|---|---|---|
| E_int | interaction | r2 - r3 - r4 | -0.227139 | -21.916 | 사용 가능 | 원자 중심 기저라 BSSE 보정 여부를 밝혀야 한다; 조각 좌표가 복합체 r2 안의 위치와 같고, … |
| E_b | binding | r1 - 2*r5 | -0.218012 | -21.035 | 사용 가능 | 원자 중심 기저라 BSSE 보정 여부를 밝혀야 한다 |
| E_def | deformation | r3 + r4 - 2*r5 | 0.009126 | 0.881 | 사용 가능 | - |
| E_b_draft | binding | r1 - 2*r6 | -0.220621 | -21.287 | 사용 불가 | r6 사용 불가(…); 기준 r6이(가) 이완 계산이 아니다. … |
```

### 4.4 Settings for Methods: `settings`

Select only the runs used as results.

```bash
python3 ../../scripts/dft_evidence.py settings dft_evidence.json --ids r1,r2,r3,r4,r5
```

```text
### 공통 설정

| 항목 | 값 |
|---|---|
| program | CP2K 2026.2 |
| functional | "PBE" |
| cutoff_Ry | 400.0 |
| basis | H: DZVP-MOLOPT-SR-GTH, O: DZVP-MOLOPT-SR-GTH |

### 계산마다 다른 설정

| 항목 | 값 ← 계산 |
|---|---|
| fixed_atoms | 0 ← r1, r5; 기록 없음 ← r2, r3, r4 |

### 출력만으로 알 수 없어 따로 확인할 것

- 구조 출처, 슬랩 두께, 진공 두께
- 컷오프·k점·셀 크기 수렴 시험
- BSSE 보정, 쌍극자 보정
- 진동수 계산(극소점 확인), 영점 에너지
- 구조 최적화 기준(힘·변위)
- 스핀 처리(스핀 분극, 비공선, 스핀-궤도 결합)
```

- "Common settings": program, functional, cutoff, basis per element. `cutoff_Ry` is the Hartree value 200 printed by CP2K, converted to Ry.
- "Settings that differ between runs": `fixed_atoms` is 0 for the optimisations and "not recorded" for the single points, which have no fixed-atom record.
- "Not in the outputs, check separately": source of the structure, slab and vacuum thickness; convergence tests for cutoff, k-points and cell; BSSE and dipole corrections; frequencies (minimum check) and zero-point energy; optimisation criteria (force, displacement); spin treatment. These are not in the outputs and must be found in the input files or research notes; the agent reports any it cannot find as missing, without guessing.

### 4.5 Audit the manuscript: `audit`

[`paper.md`](examples/water-dimer/paper.md) contains planted mistakes.

```bash
python3 ../../scripts/dft_evidence.py audit dft_evidence.json paper.md
```

```text
| 판정 | 위치 | 값 | 근거·이유 |
|---|---|---|---|
| 사용 불가 값 | paper.md:10 | -0.221 eV | E_b_draft = r1 - 2*r6 — r6 사용 불가(구조 최적화 미완료(단계 한도에 걸려 끝남, 에너지 2개 기록)); 기준 r6이(가) 이완 계산이 아니다. 따로 이완한 구조의 단일점이라는 근거가 없으면 흡착·결합 에너지가 아니라 상호작용 에너지(E_int)다 |
| 이름 틀림 | paper.md:8 | -0.227 eV | E_int = r2 - r3 - r4 — 장부에서는 상호작용 에너지인데 본문은 흡착·결합 에너지(이)라고 부름 |
| 이름 틀림 | paper.md:16 | -0.218 eV | E_b = r1 - 2*r5 — 장부 값은 전자 에너지(영점·열 보정 없음)인데 본문은 자유 에너지·엔탈피라고 부름 |
| 불일치 | paper.md:12 | -0.0091 eV | 부호가 반대: E_def = r3 + r4 - 2*r5 = 0.0091 eV |
| 근거 없음 | paper.md:18 | -0.25 eV | 장부에 같은 값이 없음 |
| 확인 필요 | paper.md:14 | -0.227 eV | E_int = r2 - r3 - r4 — 값 앞에 나눈 기준이 있다(per molecule). 나눈 기준(원자·분자·셀)을 직접 확인 |
| 문헌값 | paper.md:20 | -0.24 eV | 인용이 붙은 값. 장부가 아니라 인용한 논문에서 확인 |
| 일치 | paper.md:4 | 400 Ry | 컷오프 cutoff (r1 외 5개) |
| 일치 | paper.md:6 | -0.227 eV | E_int = r2 - r3 - r4 |
| 일치 | paper.md:24 | -0.227 eV | E_int = r2 - r3 - r4 |
| 일치 | paper.md:24 | -0.218 eV | E_b = r1 - 2*r5 |

값 11개: 사용 불가 값 1, 이름 틀림 2, 불일치 1, 근거 없음 1, 확인 필요 1, 문헌값 1, 일치 4

검사하지 않은 것: 그림 속 숫자, 길이·각도·전하, 글로 쓴 주장. 표는 첫 줄을 머리로 보고 열마다 이름·단위를 붙인다.
```

Columns: verdict | location | value | evidence and reason. The summary reads "11 values: unusable value 1, wrong name 2, mismatch 1, no evidence 1, check 1, literature value 1, match 4", and the footer "Not checked: numbers in figures, lengths, angles and charges, claims made in words. Tables take the first row as the header and attach a name and unit to each column."

Line by line:

| Line | Manuscript | Verdict |
|---|---|---|
| 4 | `All calculations used the PBE functional with a 400 Ry density cutoff.` | match: the ledger cutoff |
| 6 | `The interaction energy of the water dimer is −0.227 eV.` | match |
| 8 | `The binding energy (−0.227 eV) shows that the dimer is weakly bound.` | wrong name: −0.227 is the interaction energy |
| 10 | `From the first optimisation, the binding energy is −0.221 eV.` | unusable value: it comes from the unfinished optimisation r6 |
| 12 | `The deformation energy is −0.0091 eV.` | mismatch: opposite sign |
| 14 | `The interaction energy per molecule is −0.227 eV.` | check: called "per molecule" but equal to the undivided value |
| 16 | `The Gibbs free energy of binding is −0.218 eV.` | wrong name: the ledger value is an electronic energy |
| 18 | `A second configuration gives an interaction energy of −0.25 eV.` | no evidence |
| 20 | `A previous study reported −0.24 eV with a larger basis set [12].` | literature value: check it in the cited paper |
| 24 | table cells `−0.227`, `−0.218` | match: names and units come from the column headers `E_int (eV)`, `E_b (eV)` |

With `--strict` the command exits with 1 when something must be fixed, for a last check before submission or in automation:

```bash
python3 ../../scripts/dft_evidence.py audit dft_evidence.json paper.md --strict; echo $?    # 1
```

Korean manuscripts are read the same way:

```bash
python3 ../../scripts/dft_evidence.py audit dft_evidence.json paper_ko.md
```

```text
| 판정 | 위치 | 값 | 근거·이유 |
|---|---|---|---|
| 이름 틀림 | paper_ko.md:6 | -0.227 eV | E_int = r2 - r3 - r4 — 장부에서는 상호작용 에너지인데 본문은 흡착·결합 에너지(이)라고 부름 |
| 근거 없음 | paper_ko.md:10 | 500 Ry | 장부에 같은 컷오프가 없다. 장부의 컷오프: cutoff 400 Ry |
| 확인 필요 | paper_ko.md:8 | 0.009 eV | E_def = r3 + r4 - 2*r5 — 자릿수가 적거나 후보가 여럿이라 출처를 단정할 수 없음 |
| 일치 | paper_ko.md:4 | -0.227 eV | E_int = r2 - r3 - r4 |
| 일치 | paper_ko.md:4 | -0.218 eV | E_b = r1 - 2*r5 |

값 5개: 이름 틀림 1, 근거 없음 1, 확인 필요 1, 일치 2

검사하지 않은 것: 그림 속 숫자, 길이·각도·전하, 글로 쓴 주장. 표는 첫 줄을 머리로 보고 열마다 이름·단위를 붙인다.
```

`0.009 eV` has a single significant digit and could match by chance, so it is not called a match ("too few digits or several candidates; cannot tell the source"). Written as `0.0091` it would be checked. `500 Ry` gets "no such cutoff in the ledger; ledger cutoff: 400 Ry".

### 4.6 Clean up

The ledger is an ordinary JSON file; delete it when done. (`.gitignore` excludes `*.json`, so ledgers never enter the repository.)

```bash
rm dft_evidence.json
```

---

## 5. Using it through an agent

### 5.1 What to say

| Goal | Example request |
|---|---|
| Convergence check | "Check whether the runs in this folder converged and can go into the paper" |
| Energy differences | "Tabulate the water adsorption energies on Pt(111)", "Split the binding energy into interaction and deformation energies" |
| Methods | "Write the Computational Methods paragraph from these runs" |
| Results | "Write the Results paragraph with a table of adsorption energies" |
| Manuscript audit | "Check that the numbers in draft.tex match the calculations", "Is every value in the SI tables backed by a run?" |
| Word manuscript | "Check the numbers in paper.docx" (the agent converts it to a temporary Markdown file with pandoc and leaves the original untouched) |

The skill is not used for writing inputs, submitting jobs or polishing prose only.

### 5.2 What the agent does

This is the order written in `SKILL.md`. It is always **outputs → ledger → text**, and only numbers that went through the ledger go into the text.

1. **Ledger.** It runs `scan` in the user's working folder. When writing, it scans only the runs used as results. When auditing, it scans the whole topic folder including failed runs, because a failed run missing from the ledger shows up as "no evidence" instead of "unusable value". If the outputs are only on a remote server, it says which files are needed and has the user fetch them or asks for permission.
2. **Status.** It explains usable, check and unusable, and says that "usable" means the run finished properly, not that it is physically right. It asks the user about cutoff, k-point and slab convergence, the magnetic state and the starting structure. When project or folder names disagree with the composition in the output, it trusts the output and says so.
3. **Differences.** It never subtracts by hand or with ad-hoc code; it uses `derive`. It picks `--kind` by what was subtracted, and it never changes `--kind` to silence a warning. Instead it renames the quantity or names the missing reference calculation.
4. **Methods.** It runs `settings --ids` on the runs used as results. Only the common settings go into the main text; settings that differ are written separately once the reason is confirmed. Items under "check separately" are looked up in the input files; if they are not there, they are reported as missing, never guessed, even for common values. Citations are picked from the DOIs printed in the outputs, only for methods actually used, after checking the bibliographic data.
5. **Results.** Every value in a sentence is paired with a ledger name. No ordering is claimed when a difference is smaller than the convergence error. It does not infer mobility, lifetime or device efficiency from static DFT, and does not call a Kohn–Sham gap an optical gap.
6. **Audit.** Before auditing, it builds every energy difference the manuscript reports (adsorption, interaction, deformation energies …) with `derive`; differences missing from the ledger all come out as "no evidence", even values from failed runs that should be "unusable value". It passes every file of a split manuscript (`\input`, `\import`) to `audit` and acts on each verdict as in [§10.7](#107-verdicts-and-what-to-do). It checks by hand the lines the script could not read and what the script cannot see (two-row table headers, numbers in figures, distances, angles, charges, claims in words).

### 5.3 Report format

Short, in this order:

1. One line: can this go into the paper now?
2. What must be fixed: location, current value, correct value, evidence (file:line)
3. What the user must decide: wording, missing calculations, values of unknown origin
4. If text was written: the text and a table of evidence for each value

Items without problems are reported as counts only. The manuscript is edited only on request, and changes to the scientific meaning (term, sign, strength of a claim) are announced first.

---

## 6. Command reference

All commands share one form:

```bash
python3 scripts/dft_evidence.py <command> [options] …
python3 scripts/dft_evidence.py <command> -h      # help for one command
```

| Exit code | Meaning |
|---|---|
| 0 | success, whatever the verdicts (except `audit --strict`) |
| 1 | bad path, ID or formula; `audit --strict` found problems; missing file |
| 2 | wrong options (argparse error) |

Results go to standard output. Errors, and the `주의: rN: 장부를 만든 뒤 원본 파일이 바뀌었다 …` warning ("warning: the output changed after the ledger was built") printed when a ledger is loaded, go to standard error. Two other `주의:` ("warning") lines go to standard output: the `settings` warning `주의: rN은(는) 결과로 쓸 수 있는 상태가 아니다.` and the `주의:` lines of `drop --restore`. Tables are Markdown and can be pasted into documents as they are.

### 6.1 `scan`: read outputs into the ledger

```text
scan [-o LEDGER] paths [paths ...]
```

| Argument | Meaning |
|---|---|
| `paths` | output files or folders; several are allowed |
| `-o`, `--ledger` | ledger path, default `dft_evidence.json` in the current folder; updated if it exists |

**Which files are read**

- A folder is walked recursively, reading files whose names end in `.out`, `.log` or `.pwo` (any case). Files whose names start with `.` are skipped.
- Subfolders that are symbolic links are not followed, and nothing says so; name linked folders on the command line (a linked folder named there is walked).
- A file named on the command line is read whatever its extension.
- Every line `PROGRAM STARTED AT` (CP2K) or `Program PWSCF … starts on` (QE pw.x) starts a new run. Several runs appended in one file each get their own ledger record, even CP2K and QE mixed.
- A file without any CP2K or QE run is skipped without error and counted in `CP2K·QE(pw.x) 출력이 아닌 파일 N개는 건너뜀` ("N files that are not CP2K or QE outputs were skipped").
- A path that does not exist stops the command with `없는 경로: …` ("no such path", exit 1) and no ledger is written.
- Input files next to the outputs are read, never written. CP2K: the input file named in the output (`CP2K| Input file name`, any extension, with `@INCLUDE`, `@SET`, `@IF`), to count the fixed atoms of GEO_OPT, CELL_OPT and MD runs; if the output cut that name at 50 bytes, the `.inp`, `.in` and `.cp2k` files in the output's folder are searched for one with the same `PROJECT` and `RUN_TYPE`, used only if exactly one matches ([§9.6](#96-fixed-atoms)). QE: the file named by `Reading input from`, then `<output stem>.in`, then `<output stem>.pwi`, for k-points and external forces ([§8.3](#83-quantum-espresso-pwx)).

**Scanning again**

- The same run (same file, same run position) keeps its ID. New runs get the next number; numbers of vanished runs are never reused.
- Files under the given paths are reparsed from scratch, changed or not. Runs from paths not given stay in the ledger unchanged.
- Runs and derived values whose energy or status changed are listed under `지난 검사 뒤 바뀐 계산:` ("changed since the last scan"):

```text
지난 검사 뒤 바뀐 계산:
- r5: 사용 가능 -17.220137930816 → 사용 가능 -17.220237930816
- E_b: 사용 가능 -0.218012 eV → 사용 가능 -0.212570 eV
```

- When a new run is appended to a file (a rerun), it gets a new ID and every derived value that uses the earlier run becomes "check", telling you to update the formula to the new ID.
- If an output file disappears, its run stays in the ledger with `원본 파일이 없다` ("source file missing"); a usable run becomes "check", an unusable run stays unusable. If a run disappears from a file, its record is removed and derived values that used it become "unusable", showing their last value.
- Runs are identified by the absolute path of their output, so after moving or renaming the folder every run gets a new ID; see [§8.5](#85-outputs-changed-after-scanning).
- Runs removed with `drop` are not added back ([§6.3](#63-drop-remove-and-restore-runs)).

**Table columns**: ID; file:line (path relative to the base folder and the line of the ledger energy); run type (CP2K `GEO_OPT`, `ENERGY` …, QE `scf`, `relax`, `vc-relax` …); composition (C and H first when carbon is present; ghost atoms excluded); energy in Hartree with 8 decimals; status; reasons and notes.

### 6.2 `show`: look at the ledger

```text
show [--ids IDS] ledger
```

Prints the same run table as `scan`, followed by the `### 차이값` (derived values) table. `--ids r1,r3` filters the run table only (all derived values are always shown). IDs are separated by commas or spaces. The ledger is not changed.

### 6.3 `drop`: remove and restore runs

```text
drop [--restore] ledger ids
```

```bash
python3 scripts/dft_evidence.py drop dft_evidence.json r4,r6
python3 scripts/dft_evidence.py drop dft_evidence.json r4 --restore
```

- Removes runs added by mistake (another project's outputs, trial runs) from the ledger. **Output files are not touched.**
- Dropped runs are not added back when the folder is scanned again; scan says `drop 으로 뺀 계산 N개는 다시 넣지 않음(되살리기: drop --restore)` ("N dropped runs not re-added; restore with drop --restore") and reports if a dropped output changed.
- Derived values that used a dropped run become "unusable" (`재료가 된 계산 rN이(가) 장부에 없다`, "input run rN is not in the ledger") and are listed as `영향받은 차이값: …` ("affected derived values").
- `--restore` brings dropped runs back with the values of their last scan, and asks you to scan again.

### 6.4 `derive`: build a derived value

```text
derive --kind {interaction,adsorption,binding,deformation,relative,other} [--per PER] ledger name formula
```

| Argument | Meaning |
|---|---|
| `name` | name of the value; spaces and non-ASCII are fine (`"E_ads (PBE)"`). Deriving an existing name replaces it without warning |
| `formula` | e.g. `"r3 - r1 - 2*r2"` ([§9.1](#91-formula-syntax)) |
| `--kind` | required; each kind runs different checks ([§9.2](#92-choosing---kind)) |
| `--per` | divide the whole value by this number (formula units, molecules …); must be > 0; default 1 |

Output format:

```text
<name> = <formula> = <value> eV = <value> meV = <value> kJ/mol
상태: <사용 가능|확인 필요|사용 불가>        ← status: usable | check | unusable
- <reason>             ← why the status was lowered
- (메모) <note>         ← information that does not change the status
```

If a term has no energy (for example a run with `에너지가 한 번도 출력되지 않았다`, "no energy was ever printed"), the first line is `<name>: 값을 낼 수 없음` ("no value can be given") instead, the status is unusable, the exit code is still 0 and the entry is stored with `value_eV` null.

With `--per 2` the formula is shown as `(r1 - 2*r5)/2` and the divided value is stored; balance checks still use the undivided formula. The exit code is 0 whatever the status. A bad formula stops with `식을 읽지 못했다: …` ("could not read the formula") and an unknown ID with `장부에 없는 ID: …` ("ID not in the ledger"), both exit 1.

```text
E_b_per = (r1 - 2*r5)/2 = -0.109006 eV = -109.01 meV = -10.517 kJ/mol
상태: 사용 가능
- (메모) 원자 중심 기저라 BSSE 보정 여부를 밝혀야 한다
```

### 6.5 `settings`: settings for Methods

```text
settings [--ids IDS] ledger
```

Without `--ids` every run in the ledger is used, unusable ones included; select the runs used as results with `--ids`. Output, in order:

1. `### 공통 설정` (common settings): values shared by all selected runs. The first row is always `program` (program and version); if the versions differ, this row lists them all, comma-separated (`CP2K 2025.2, CP2K 2026.2`).
2. A line if a periodic CP2K run has no k-point record.
3. `### 계산마다 다른 설정` (settings that differ), as `value ← runs`; `기록 없음` means not recorded in that output.
4. `### 출력만으로 알 수 없어 따로 확인할 것` (not in the outputs, check separately): always the structure source and slab/vacuum thickness, convergence tests, BSSE and dipole corrections, frequencies and zero-point energy; when relevant also `고정한 원자` (fixed atoms, added to the first item when no selected run has a fixed-atom record), optimisation criteria, the QE k-point grid, the EXX q-point grid, external forces, magnetisation constraints, spin treatment and the target pressure of cell optimisations.
5. `### 프로그램이 출력에 적은 참고문헌 DOI` (reference DOIs printed by the program): CP2K prints references for libraries you may not have used, so cite only the ones for methods you used, after checking them.
6. `주의: rN은(는) 결과로 쓸 수 있는 상태가 아니다.` if a selected run is not usable ("rN is not in a state to be used as a result").

Basis, pseudopotential, U and J are grouped by element (a kind named `Ow` counts as O). Elements whose value is the same in every selected run go under common settings and elements whose value differs go under settings that differ, so one row such as `basis` can appear in both tables (`H: DZVP-MOLOPT-SR-GTH` in the first, `O DZVP-MOLOPT-SR-GTH ← r1, r3; TZV2P-MOLOPT-GTH ← r2` in the second). CP2K cutoffs are converted from Hartree to Ry (`cutoff_Ry`, `rel_cutoff_Ry`). For QE k-points, write the `k_points(입력)` row (read from the input file) in Methods, not `n_kpoints(대칭으로 줄인 수)` (the symmetry-reduced count in the output). QE example (inputs next to r1 and r2, none for r3):

```text
### 계산마다 다른 설정

| 항목 | 값 ← 계산 |
|---|---|
| k_points(입력) | 4x4x4 ← r1; 6x6x6, 이동 1 1 1 ← r2; 기록 없음 ← r3 |
```

(`이동` = shift.)

### 6.6 `audit`: check a manuscript

```text
audit [-o OUTPUT] [--strict] ledger manuscript [manuscript ...]
```

| Argument | Meaning |
|---|---|
| `manuscript` | manuscript files; several are allowed; folders are not |
| `-o`, `--output` | also write the verdicts to a JSON file |
| `--strict` | exit 1 if anything must be fixed or a line could not be read |

Build every energy difference the manuscript reports with `derive` before auditing. The ledger holds only run totals, Fermi levels, gaps, settings and the values you derived, so a difference that was never derived comes out as "no evidence" (after `scan` alone, the walkthrough's `paper.md` gives `값 11개: 근거 없음 9, 문헌값 1, 일치 1`, and the value from the unfinished run is "no evidence" instead of "unusable value").

The ledger and the manuscripts are not changed. Details in [§10](#10-manuscript-audit).

---

## 7. The ledger file

The ledger is indented UTF-8 JSON. It is written to `<ledger>.tmp` first and then renamed over the ledger (an atomic replace), so an interrupted write cannot corrupt it.

**Top level**

| Key | Meaning |
|---|---|
| `records` | runs, sorted by ID |
| `derived` | derived values |
| `next_id` | next ID number to assign |
| `updated` | time of the last scan (local time) |
| `dropped` | runs removed with `drop` (created on first use) |

**Main keys of a run (`records`)**

| Key | Meaning |
|---|---|
| `id` | `r1` etc. |
| `code`, `version` | `CP2K` or `QE`, program version |
| `file`, `run_index`, `start_line` | absolute path of the output, position of the run in the file (from 0), line where the run starts |
| `run_type`, `project` | run type, CP2K project name |
| `started`, `ended` | start time as printed, in each program's format (the text after CP2K `PROGRAM STARTED AT`, e.g. `2026-12-16 10:00:00.000`, or after QE `starts on`, e.g. `16Dec2026 at 10:00:00`); normal-end marker (CP2K: the time after `PROGRAM ENDED AT`; QE: the literal string `JOB DONE`; `null` without a normal-end line) |
| `natoms`, `elements`, `ghosts` | number of atoms, atoms per element (ghosts excluded), number of ghost atoms |
| `energy_Ha`, `energy_eV`, `energy_line` | last energy in Hartree and eV, and its line |
| `n_energies`, `n_scf_bad` | energies printed, steps whose SCF did not converge |
| `optimized` | whether an optimisation finished with its completion line |
| `fermi_eV`, `fermi_by_spin_eV`, `gaps_eV` | Fermi level, per-spin Fermi levels (when they differ), gaps (`전체` total, `알파` alpha, `베타` beta) |
| `settings` | calculation settings (the rows of [§6.5](#65-settings-settings-for-methods)) |
| `xyz`, `start_key` | first coordinates (up to 3000 atoms), translation-invariant fingerprint of the starting structure |
| `dois` | reference DOIs printed by CP2K |
| `status`, `reasons`, `notes` | `usable`, `check` or `unusable`; reasons; notes (the "same starting structure and settings" note of [§8.4](#84-notes) is not stored here) |
| `mtime`, `mtime_ns`, `size` | modification time and size at scan time (used to detect changed outputs) |

**Keys of a derived value (`derived`)**

| Key | Meaning |
|---|---|
| `name`, `kind` | name, `--kind` |
| `terms` | `[{"id": "r1", "coef": 1.0}, {"id": "r5", "coef": -2.0}]` |
| `per` | divisor |
| `value_eV` | value in eV, after division; `null` if it cannot be computed |
| `last_value_eV` | the previous value, kept when the value is lost |
| `status`, `reasons`, `notes` | as for runs |

You rarely need to edit a ledger by hand; the exception is deleting a derived value ([§15](#15-faq)). This repository's `.gitignore` ignores `*.json`, so ledgers made in the examples are not committed; in your own project, decide yourself whether to commit the ledger.

---

## 8. Run status rules

### 8.1 The three statuses

| Status (output) | Ledger value | Meaning |
|---|---|---|
| 사용 가능 | `usable` | the SCF of the last energy converged, the program ended normally, an optimisation printed its completion line, and none of the check or unusable conditions below applies |
| 확인 필요 | `check` | cannot be decided automatically; open the output |
| 사용 불가 | `unusable` | not converged, optimisation unfinished, no energy, aborted … must not be used as a result |

When several conditions apply, the worst status wins. All reasons appear in the reasons column.

### 8.2 CP2K

The ledger energy is the value of the last `ENERGY| Total FORCE_EVAL` line (Hartree). The last SCF message before it decides convergence; an inner-SCF failure followed by `outer SCF loop converged` counts as converged.

**Unusable**

| Reason (as printed) | English | Condition |
|---|---|---|
| `SCF 미수렴` | SCF not converged | the SCF of the last energy, or an SCF started after it (e.g. the next step aborted), did not converge |
| `구조 최적화 미완료(단계 한도에 걸려 끝남, 에너지 N개 기록)` | optimisation unfinished (step limit, N energies) | GEO_OPT/CELL_OPT hit the step limit |
| `구조 최적화 미완료(완료 문구 없음, 에너지 N개 기록)` | optimisation unfinished (no completion line) | ended without the completion line (killed, out of time …) |
| `최종 에너지 줄이 없다(…)` | no final energy line | no `ENERGY\|` line, only the SCF `Total energy:` |
| `에너지가 한 번도 출력되지 않았다` | no energy was ever printed | |
| `값이 발산했다(숫자 칸이 ***로 넘침, N행)` | value diverged (field overflowed with ***) | numeric field printed as `****` |
| `프로그램이 중단됨([ABORT]: …)` | program aborted | an `[ABORT]` box |

**Check**

| Reason | English | Condition |
|---|---|---|
| `마지막 에너지의 SCF 수렴 문구를 찾지 못했다` | no SCF message for the last energy | |
| `중간 단계 N번에서 SCF 미수렴` | SCF failed at N intermediate steps | |
| `정상 종료 문구 없음(실행 중이거나 중간에 끊김)` | no normal-end line (still running or cut off) | no `PROGRAM ENDED AT` |
| `<RUN_TYPE> 실행은 자동 판정하지 않는다` | run type not judged automatically | MD, VIBRATIONAL_ANALYSIS …; BSSE runs are sent to the `BSSE RESULTS` block and get no energy |
| `출력에 조성·범함수·컷오프이(가) 없다(PRINT_LEVEL LOW 등). 입력에서 확인` | composition/functional/cutoff missing from the output | lists only what is missing |
| `좌표의 원자 수(a)와 전체 원자 수(b)가 다르다` | coordinate count differs from the atom count | |
| `읽지 못한 줄이 있다(…행). 그 줄을 직접 확인` | unreadable lines | |

Only GEO_OPT, CELL_OPT, ENERGY, ENERGY_FORCE, WFN_OPT and runs whose type is not printed are judged automatically; every other run type (MD, VIBRATIONAL_ANALYSIS, BSSE, DEBUG, LINEAR_RESPONSE …) is "check".

**Read from CP2K**: version, project, run type, functional (`FUNCTIONAL|`), dispersion (DFT-D2, DFT-D3 (BJ/zero), rVV10 …), cutoff (Hartree → Ry), relative cutoff, method (GPW …), basis, potential and U(eff) per kind, cell, periodicity, Poisson solver, spin (RKS/UKS), multiplicity, charge, DFT+U method, k-point grid, electronic temperature, EPS_SCF, SCF solver, optimiser and its criteria, HFX fraction, SCCS permittivity, periodic electric field, first coordinates, ghost atoms (Z(eff) 0, BSSE), gaps and Fermi levels from the MO levels, number of warnings, reference DOIs. Fixed atoms are counted from `&FIXED_ATOMS` in the input next to GEO_OPT, CELL_OPT and MD outputs.

### 8.3 Quantum ESPRESSO (pw.x)

The ledger energy is the last `!` line (`!!` for hybrids), converted from Ry to Hartree. `Total+Makov-Payne energy` is not used as the energy; a note points to it.

**Unusable**

| Reason | English | Condition |
|---|---|---|
| `SCF 미수렴` | SCF not converged | `convergence NOT achieved` after the last energy |
| `수렴 문구가 있지만 scf 정확도가 conv_thr보다 크다(scf_must_converge=.false.): …` | converged message but accuracy above conv_thr | last `estimated scf accuracy` more than twice conv_thr (not for hybrids) |
| `SCF 발산(…NaN 등, N행)` | SCF diverged | NaN, Infinity, `****` |
| `구조 최적화 미완료(최적화 알고리즘 실패 / 단계 한도에 걸려 끝남 / 완료 문구 없음, 에너지 N개 기록)` | optimisation unfinished (algorithm failed / step limit / no completion line) | relax or vc-relax without `bfgs converged`, `Damped Dynamics: convergence achieved`, `FIRE: convergence achieved` … |
| `하이브리드(EXX) 계산인데 마지막 에너지가 EXX 자기일관 전의 값이다(!! 줄 없음)` | hybrid run whose last energy is before EXX self-consistency | last line is `!`, not `!!` |
| `EXX 반복이 수렴 전에 멈췄다(…)` | EXX loop stopped before converging | `Calculation (EXX) stopped` |
| `최종 에너지 줄이 없다(…)`, `에너지가 한 번도 출력되지 않았다` | no final energy / no energy at all | no `!` line |

**Check**

| Reason | English | Condition |
|---|---|---|
| `정상 종료 문구 없음(…)` | no normal-end line | no `JOB DONE.` |
| `마지막 에너지의 SCF 수렴 문구를 찾지 못했다` | no convergence message after the last energy | |
| `중간 단계 N번에서 SCF 미수렴` | SCF failed at intermediate steps | |
| `MD 실행은 자동 판정하지 않는다`, `VC-MD 실행은 …` | MD / VC-MD not judged | md, vc-md |
| `nscf·bands 계산이라 전체 에너지가 없다. …` | nscf/bands has no total energy; check it matches the preceding scf | nscf, bands |
| `출력에 조성·범함수·컷오프이(가) 없다(…)` | information missing from the output | |
| `좌표의 원자 수(N)와 전체 원자 수(M)가 다르다`, `읽지 못한 줄이 있다(…)` | coordinate count differs; unreadable lines | |

**Read from QE**: version; run type (scf, relax, vc-relax, md, vc-md, nscf; a restarted relax is recognised from BFGS/FIRE lines); `ecutwfc`, `ecutrho`, `conv_thr`; functional and `xc_id` (compared by number); EXX fraction, `ecutfock` and q-point mesh; smearing (type and width, tetrahedra, fixed occupations); number of electrons and total charge (sum of valences − electrons); cell lengths (Å); atoms and elements (element taken from the pseudopotential); pseudopotential files; Hubbard U and J (old and new formats, J0, B/E2/E3, Dudarev/Liechtenstein, projector); fixed atoms (flags in the output's `ATOMIC_POSITIONS`); spin treatment (unpolarised, collinear, noncollinear, spin–orbit); starting magnetisation; magnetisation constraints; external magnetic field; dispersion (DFT-D2, DFT-D3, XDM, MBD, TS-vdW); Berry-phase field; sawtooth and dipole correction; 2D Coulomb cutoff, Martyna–Tuckerman, ESM; gate; GC-SCF; FCP; Makov–Payne; external forces (ATOMIC_FORCES); vc-relax target pressure (computed from the enthalpy); highest occupied and lowest unoccupied levels; Fermi energy.

**QE input files**: pw.x outputs give only the symmetry-reduced k-points (their number, and the list when there are fewer than 100), not the input grid, so `K_POINTS` and `ATOMIC_FORCES` are read from the input next to the output: the name after `Reading input from`, then `<output stem>.in`, then `<output stem>.pwi`. An input is used only if its atom count and `ecutwfc` match the output and it is not more than 1 s newer than the output.

**Not read**: the V values of DFT+U+V and orbital-resolved U (only their presence, which makes comparisons "check"), final magnetic moments, Environ solvation, sawtooth position (`emaxpos`, `eopreg`).

### 8.4 Notes

Notes inform without changing the status.

| Note | English |
|---|---|
| `rN와(과) 시작 구조·설정이 같음: 독립된 계산이 아닐 수 있음` | same starting coordinates (translation ignored), run type and settings (except optimiser settings) as rN: may not be an independent run |
| `한 파일에 실행 N개가 이어져 있음(k번째, L행부터)` | N runs in one file (k-th, from line L) |
| `출력 안의 프로젝트 이름(…)이 파일·폴더 이름과 다름: 어떤 계산인지 확인` | project name differs from the file/folder name: check which calculation this is |
| `유령 원자 N개는 조성에서 뺐다` | N ghost atoms left out of the composition |
| `프로그램 경고 N개` | N program warnings |
| `입력 파일 …이(가) 출력보다 나중에 바뀌었다: …` | (CP2K) input changed after the output: its fixed-atom count is not used |
| `입력 …이(가) 출력보다 나중에 바뀌어 입력의 K_POINTS·ATOMIC_FORCES를 읽지 않았다` | (QE) input changed after the output: its K_POINTS and ATOMIC_FORCES were not read |
| `장부 에너지는 Makov-Payne 보정 전 '!' 값이다. …` | the ledger energy is the uncorrected `!` value |
| `목표 압력 X kbar(엔탈피에서 구함). 장부 에너지는 E이고 엔탈피 H = E + PV가 아니다` | target pressure X kbar; the ledger holds E, not H = E + PV |
| `'!' 에너지에 외력(ATOMIC_FORCES)이 한 일이 들어 있다(External forces energy … Ry, N행)` | (QE) the `!` energy, and so the ledger energy, includes the work done by the external forces (ATOMIC_FORCES) |
| `… 구속(…). QE는 구속 에너지(… Ry)를 '!' 에너지에 더하지 않는다. 구속한 상태의 에너지다` | (QE) magnetisation constraint: QE does not add the constraint energy to `!`; the ledger energy is that of the constrained state (the `(… Ry)` part appears only when the output prints the constraint energy) |
| `FCP·GC-SCF는 계산 중 전자 수가 바뀐다. 전하는 비교하지 않는다` | (QE) FCP/GC-SCF change the number of electrons during the run; charge is not compared |
| `원자 종류별 합과 전체 원자 수가 다름` | the per-kind atom counts do not add up to the total number of atoms |
| `k점 갭은 모든 k점 고유값의 (최저 빈 준위 − 최고 찬 준위)` | (CP2K) the k-point gap is (lowest empty level − highest filled level) over the eigenvalues of all k-points |
| `전체 갭은 두 스핀을 합친 (최저 빈 준위 − 최고 찬 준위)` | (CP2K) the total gap is (lowest empty level − highest filled level) over both spins together |

The "same starting structure and settings" note (first row) is the only one not stored in the ledger's `notes`: `scan` and `show` work it out each time they print the table. With several such runs it lists them all (`r5, r11, r12와(과) …`).

### 8.5 Outputs changed after scanning

Every command that loads the ledger (`show`, `derive`, `drop`, `settings`, `audit`) compares each output's modification time and size with those at scan time. If they changed, it warns on standard error, treats the run as "check" (an unusable run stays unusable) and re-evaluates derived values:

```text
주의: r4: 장부를 만든 뒤 원본 파일이 바뀌었다. scan 을 다시 실행(frag_b.out)
```

("Warning: r4: the output changed after the ledger was built. Run scan again.") Scanning again clears it. Time and size are compared, not a content hash, so a same-size edit with the time restored is not noticed until the next scan, which always rereads.

**Deleted or moved outputs.** These commands do not notice an output that was deleted or moved: there is no warning, and the run keeps its status (usable runs stay usable), as do the derived values built on it. Only the next `scan` notices, and it checks every run in the ledger for a missing output, whatever paths it was given. Runs are identified by the absolute path of their output, so:

- A deleted output: the next scan keeps its run and adds `원본 파일이 없다` ("source file missing"). A usable run becomes "check" (an unusable one stays unusable), and so do the derived values that use it.
- A moved or renamed folder (for example outputs copied from a cluster to a laptop and scanned there with the same ledger): scanning the new place gives every run a new ID. The old IDs stay in the ledger with `원본 파일이 없다` (usable runs become "check"; unusable ones such as `r6` stay unusable), and old and new runs carry the "same starting structure and settings" note pointing at each other (every matching run is listed, e.g. `r5, r6, r12와(과) …` for a moved water_opt.out). Derived values keep the old IDs, so they keep the old values and become "check" (or stay unusable). Derive them again with the new IDs, or start a new ledger in the new place and derive there.

`E_int` of the walkthrough after its folder was moved and scanned again (derived-value table printed by `scan`):

```text
| E_int | interaction | r2 - r3 - r4 | -0.227139 | -21.916 | 확인 필요 | r2 확인 필요(원본 파일이 없다); r3 확인 필요(원본 파일이 없다); … |
```

---

## 9. Derived values and premise checks

### 9.1 Formula syntax

```text
r2 - r3 - r4
r1 - 2*r5
r3 + r4 - 2*r5
0.5*r7 - r2
```

- Terms are `[+|-] [coefficient*] rN`. A coefficient is an unsigned integer or decimal (`2`, `0.5`) followed by `*`.
- Spaces are free.
- No parentheses, division, exponents or Unicode minus (`−`). Use `--per` to divide.
- An unreadable formula stops with `식을 읽지 못했다: 'r1 - 2r5' (예: 'r3 - r1 - 2*r2')`.

Careful: `r1 r5` with no operator is read as `r1 + r5`; a repeated ID (`r1 - r5 - r5`) is kept as two terms.

The value is `Σ coefficient × energy (Ha) × 27.211386245988 / per` eV; kJ/mol multiplies that by 96.48533212331.

### 9.2 Choosing `--kind`

Choose by **what was subtracted**, never to silence a warning.

| `--kind` | Use for | Shape |
|---|---|---|
| `interaction` | fragments cut out of the complex geometry, not relaxed | E(AB) − E(A@AB) − E(B@AB) |
| `adsorption` | molecule on a surface, with separately relaxed surface and molecule | E(surface+molecule) − E(surface) − E(molecule) |
| `binding` | molecule–molecule, with separately relaxed monomers | E(AB) − E(A) − E(B) |
| `deformation` | frozen fragments minus relaxed fragments | E(A@AB) + E(B@AB) − E(A) − E(B) |
| `relative` | other structures or configurations of the same composition | E(structure 2) − E(structure 1) |
| `other` | anything else (reaction energies …) | free |

Definitions and common mistakes: [`references/energy-definitions.md`](references/energy-definitions.md) (Korean).

### 9.3 Checks for every kind

**Run status.** An unusable or check run passes its status to the derived value (`r6 사용 불가(…)`).

**Unusable**

| Reason | Condition |
|---|---|
| `서로 다른 프로그램의 전체 에너지를 뺐다` | CP2K and QE mixed |
| `설정이 다른 계산끼리 뺐다: <item>(value / value)` ("runs with different settings were subtracted") | one of the settings below differs; a setting missing from one output counts as different (`없음`) |
| `설정이 다른 계산끼리 뺐다: <El> 기저(…)` / `퍼텐셜` / `U` / `J` | basis / pseudopotential / U / J of the same element differs; a run without U or J counts as 0 |
| `원자 수가 맞지 않는다: O +1, H +2` ("atoms do not balance") | coefficient-weighted atoms per element do not cancel (`other`: check, worded `원자 수가 상쇄되지 않는다: …`, "atoms do not cancel") |
| `전체 원자 수가 맞지 않는다(rN n개, …)` ("total atom counts do not balance") | the composition of a run is unknown (see the check row `<ids>의 조성을 출력에서 읽지 못해 …` below) and the coefficient-weighted total atom counts do not cancel; not for `other` |
| `전체 전하가 맞지 않는다` ("total charge does not balance") | coefficient-weighted charges do not cancel (`other`: check) |

Settings whose difference makes a value unusable: functional (QE by `xc_id`), dispersion, CUTOFF, REL_CUTOFF, ecutwfc, ecutrho, method, HF fraction and potential, solvent permittivity, electric field (CP2K periodic field, QE Berry phase), sawtooth and dipole correction, isolated-system and boundary corrections, gate, GC-SCF, FCP, ecutfock, spin–orbit coupling, Hubbard J0 and B/E2/E3, modified kinetic energy (qcutz), external forces, external magnetic field, target pressure, DFT+U method and projector.

**Check**

| Reason | Condition |
|---|---|
| `다른 설정이 있다: <items>` ("some settings differ") | k-point grid, electronic temperature, smearing/occupations, cell lengths (not angles), periodicity, Poisson solver, eps_scf, conv_thr, spin treatment (QE), magnetisation constraint, EXX q mesh |
| `출력에 없어 같은지 비교하지 못한 설정: …` ("could not compare, missing from the output") | functional, cutoff, basis or pseudopotential missing from an output. A functional or cutoff present in another term makes the value unusable by the rule above (`없음` differs), with this reason added; a missing basis or pseudopotential is left out of the comparison and only gives check |
| `<El> 기저(… · …): 원소 하나에 값이 둘 이상이고 종류 이름이 계산마다 달라, 같은 원자에 같은 값을 썼는지 출력으로 확인하지 못했다. 입력의 &KIND와 좌표로 확인` (also `퍼텐셜`) | one element carries two or more bases or pseudopotentials under kind names that differ between runs, so the output cannot show that each atom got the same one ("check it from the input's &KIND and coordinates"); for interaction energies the same-site test of [§9.5](#95-fragment-geometry-for-interaction-energies) settles it when it can |
| `QE 출력에서 전하를 구하지 못했다(종별 원자가·전자 수). 입력에서 같은지 확인` | the total charge could not be worked out from a QE output (valences per species, number of electrons); check in the inputs that the charges agree |
| `rX은(는) 파일의 앞선 실행이다. 같은 파일에 뒤 실행 rY이(가) 있다(…)` | rX is an earlier run in a file that has a later run rY (a rerun) |
| `<ids>의 조성을 출력에서 읽지 못해 …` | composition unknown, atom balance not checked |

**Note only**: different program versions (`프로그램 버전이 다르다`).

### 9.4 Checks per kind

| Check | interaction | adsorption, binding | deformation | relative | other |
|---|---|---|---|---|---|
| atom and charge balance | unusable | unusable | unusable | unusable | check |
| references are finished optimisations | relaxed fragments → check | if not → check (isolated atoms exempt) | - | - | - |
| complex is a finished optimisation | - | if not → check | - | - | - |
| fragment coordinates match the complex | yes ([§9.5](#95-fragment-geometry-for-interaction-energies)) | - | - | - | - |
| fragments with and without ghost atoms mixed | unusable | - | - | - | - |
| fixed-atom balance | - | yes ([§9.6](#96-fixed-atoms)) | - | yes | - |
| value ≥ 0 and relaxed fragments finished | - | - | if not → check | - | - |
| two terms with the same start and settings | - | - | - | check | - |
| sign-convention note | yes | yes | - | - | - |
| BSSE note (CP2K) | yes | yes | - | - | - |

- **Sign-convention note**: when the term with the most atoms (the complex) is subtracted, "binding is positive when stable; check that the sign matches the definition in the text".
- **BSSE note**: when the first term is a CP2K run (atom-centred basis), "say whether BSSE was corrected". It appears even for counterpoise sets; it asks you to state the correction in the text.
- **adsorption and binding** run identical checks; only the label differs. A reference that is not a relaxed run gives `기준 rN이(가) 이완 계산이 아니다. …` ("reference rN is not a relaxed run; without evidence it is a single point on a separately relaxed structure, this is an interaction energy, not an adsorption/binding energy").

The §4.2 interaction formula (`E_int`, `r2 - r3 - r4`) built with `--kind binding` by mistake gives the output below. Do not run this on the walkthrough ledger: derive stores the result and there is no delete command, so with `E_wrong` present the §4.5 audit matches −0.227 eV to both `E_int` and `E_wrong` and turns two "match" rows into "check" (`쓸 수 없는 계산과도 같은 값이라 출처를 구분해야 함`, "also equal to a value that is not usable; the source must be told apart"). If you did run it, remove the entry by hand ([§15](#15-faq)).

```text
E_wrong = r2 - r3 - r4 = -0.227139 eV = -227.14 meV = -21.916 kJ/mol
상태: 확인 필요
- 기준 r3, r4이(가) 이완 계산이 아니다. 따로 이완한 구조의 단일점이라는 근거가 없으면 흡착·결합 에너지가 아니라 상호작용 에너지(E_int)다
- 복합체 r2이(가) 이완 계산이 아니다
- (메모) 원자 중심 기저라 BSSE 보정 여부를 밝혀야 한다
```

(Status: check. "References r3, r4 are not relaxed runs …" and "complex r2 is not a relaxed run".)

### 9.5 Fragment geometry for interaction energies

For `--kind interaction` with a single-point complex, each fragment's coordinates must sit inside the complex.

- The whole fragment is moved by **one rigid translation**. The translation is fixed by placing one atom of the fragment (of the element rarest in the complex) exactly on a complex atom of the same element, trying each such complex atom in turn. Every other atom must then land on a complex atom of the same element **within 0.002 Å**, so atoms that are each within 0.002 Å of the complex but displaced in opposite directions can still fail. Equivalently, the vector from the anchor atom to any other atom must match the complex within 0.002 Å, while the vector between two non-anchor atoms may differ by up to 0.004 Å and still pass. Rotations and periodic images are not tried.
- A fragment that does not fit gives "check": `조각 rN의 좌표가 복합체 rM 안의 위치와 맞지 않는다(평행 이동은 허용). …`
- When all fragments fit and the coefficient ratios are integers, the fragments must **cover every atom of the complex exactly once**. A fragment counted twice or a missing part gives "check"; success gives the note seen in the walkthrough.
- When every term lists the same two or more bases or pseudopotentials for one element (different kinds, e.g. O1 and O2 in the complex and in each fragment), the atoms that sit on the same site in a fragment and in the complex are compared once the cover is found. A difference is unusable: `설정이 다른 계산끼리 뺐다: <El> 기저(같은 자리 원자가 rN X / rM Y)` ("runs with different settings were subtracted: the atom on the same site has X in rN and Y in rM"); agreement gives a note. If a term lists only some of those values (a fragment that contains only O1), no site is compared: the per-element rule of [§9.3](#93-checks-for-every-kind) already makes the value unusable, even when every atom has the same basis as its site. Check such values by hand.
- A complex that is a geometry optimisation only has its starting geometry in the output, so the test is skipped with a note. Without coordinates (more than 3000 atoms, PRINT_LEVEL LOW …) it is also skipped with a note.
- If the search grows too large (20,000 placements or 2,000,000 atom selections), the value gets "check" saying the cover could not be verified.

### 9.6 Fixed atoms

For `adsorption`, `binding` and `relative`, over the terms that are finished optimisations, the coefficient-weighted number of fixed atoms must cancel: if you froze the bottom layers of a slab, the complex and the clean slab must freeze the same number of atoms.

- CP2K: `LIST` entries of `&FIXED_ATOMS` in the input next to the output, after expanding `@INCLUDE`, `@SET` and `@IF`. Input names that CP2K truncated at 50 bytes are matched by `PROJECT` and `RUN_TYPE`.
- QE: atoms with a 0 among their `ATOMIC_POSITIONS` flags in the output.
- Unknown count gives "check": `고정 원자 수를 알 수 없다(rN: …). …`. This happens for CP2K when the input is not found (including a truncated input name that matches several candidates), a `COMPONENTS_TO_FIX` block is not XYZ, the input is newer than the output, a preprocessor directive or variable cannot be resolved, or the fixed atoms are not a plain numeric `LIST` (`MOLNAME` …). QE counts an atom as fixed if any of its three flags is 0 (even `1 1 0`), so two QE runs that fix different directions still pass when the counts match. QE flags are read from the output's `ATOMIC_POSITIONS`, so input files play no part; an output without that block gives `고정 원자 수를 알 수 없다(rN: 기록 없음). …` ("check").
- Unequal counts give "check": `고정 원자 수가 맞지 않는다(r13 2개, r15 0개). …`
- Only counts are compared, not which atoms.

### 9.7 QE-only checks

When every term is a QE run, k-points are compared.

- Inputs found, written the same way (e.g. both automatic) but different: check, `k점 격자가 다르다(입력 K_POINTS: 4x4x4, 이동 1 1 1 / 6x6x6)` ("k-point grids differ").
- Written differently: the k-point list printed in the outputs (shortest |k+G| and weight) decides whether the grids are the same.
- An input missing: check if the reduced counts or printed lists differ.
- Outputs that claim to have read the same input but disagree: the input may not be the one actually used.

Also: U+V or orbital-resolved U → check; dispersion that cannot be told apart between TS-vdW and MBD → check; external forces that cannot be compared → check; magnetisation constraints, non-zero target pressure and work of external forces → notes.

### 9.8 Storage and refresh

Each derived value is stored with its formula, kind, per, value, status, reasons and notes. `scan`, `drop` and `drop --restore` re-evaluate every stored value with its stored IDs and formula. `scan` lists values whose value or status changed under `지난 검사 뒤 바뀐 계산:` ("changed since the last scan"), while `drop` only names the values that use the dropped or restored IDs (`영향받은 차이값: …`, "affected derived values").

- A rerun that **overwrote the same output file** keeps the run's ID, so one scan gives every derived value the new energy.
- A rerun **written to a new file** gets a new ID; the derived value keeps the old run's energy and status, so scan reports nothing about it.
- A rerun **appended to the same file** also gets a new ID; scan says `rN: <file>에 새 실행이 생겼다(2번째). 이 파일의 앞 실행을 쓰는 차이값은 새 ID로 고친다` ("a new run appeared in the file; fix derived values that use its earlier run to the new ID"), and the derived value keeps the old energy but becomes "check".

In the last two cases, run `derive` again with the new ID.

---

## 10. Manuscript audit

### 10.1 Input files

- Files ending in `.tex` are read as LaTeX; anything else (`.md`, `.txt` …) as Markdown or plain text.
- Files are read as UTF-8. CRLF is fine; a BOM is usually harmless, but a table on the first line is then not read (only an unread line is reported), so save without a BOM.
- Text in another encoding is not rejected. A Korean manuscript saved as EUC-KR/CP949 (common for HWP or Windows exports) is read without an error, but its Korean words are lost: the numbers are still read, the Korean names disappear, and a wrong name can come out as "match". Convert it to UTF-8 first (`iconv -f CP949 -t UTF-8 paper.md > paper_utf8.md`, or `-f UTF-16` for UTF-16 text). UTF-16 text gives `에너지 단위가 붙은 값을 찾지 못했다.` ([§14](#14-troubleshooting)).
- Convert Word files first; line numbers then refer to the converted file:

```bash
pandoc paper.docx -t markdown -o /tmp/paper.md
python3 scripts/dft_evidence.py audit dft_evidence.json /tmp/paper.md
```

- HTML comments `<!-- -->` are removed in every file type.

### 10.2 LaTeX

- `%` comments (not `\%`), `\begin{comment}…\end{comment}` and `\iffalse…\fi` are removed; line numbers are kept.
- Numbers inside `$…$` and `\(…\)` are read. Spacing (`\,`, `~`) becomes a space; wrappers such as `\mathrm{}` and `\text{}` are dropped.
- Read as minus: `-`, `−` (U+2212), `‐`, `‑`, `‒`, `\textminus`, `$-$`, and `–`/`--` directly before a number.
- siunitx: `\SI{-0.227}{\electronvolt}`, `\qty{…}{…}`, `\num{…}`, `\SIlist`, `\SIrange` and unit macros (`\electronvolt`, `\milli`, `\kilo`, `\joule`, `\per\mole`, `\hartree`, `\rydberg` …).
- Footnotes (`\footnote`) are taken out of the sentence and audited on their own.
- `\approx`, `\sim`, `\le`, `\ge` are compared as if they were equalities.
- **Included files are not followed.** If a file named in `\input`, `\include`, `\subfile`, `\import`, `\subimport` … is not on the command line, the output says `**읽지 않은 포함 파일(함께 넘겨 다시 실행):** sections/methods, …` ("include files not read; pass them too and run again"). Pass every file of a split manuscript:

```bash
python3 scripts/dft_evidence.py audit dft_evidence.json main.tex sections/*.tex
```

### 10.3 Tables

- Markdown pipe tables, pandoc tables (simple, multiline, grid), HTML `<table>`, and LaTeX `tabular`, `tabular*`, `tabularx`, `longtable`, `array`.
- The first row is the header. Units come from the column header (`(eV)`, `[eV]`, `/ eV`, `(kJ/mol)`) or the row-label cell (`E_ads (eV)`). **Numbers in a column with no unit anywhere are not read.**
- A value's name comes from **the text in its cell, then the column header, then the row label**.
- pandoc rows that fit no column layout are reported as unread lines. Tables that count Hangul/CJK characters as two columns and tables that count them as one are both recognised.
- `tblr` (tabularray) and `tabu` are not read as tables.

### 10.4 Which numbers are read

**Only numbers with an energy unit** are audited.

| Unit | Spellings |
|---|---|
| eV, meV | `eV`, `meV` |
| Hartree | `Ha`, `Hartree`, `hartree`, `mHa`, `E_h` |
| Rydberg | `Ry`, `Rydberg`, `mRy` |
| a.u. | read as Hartree. A value that would be "no evidence" or "mismatch" gives "check" instead (`a.u.를 하트리로 보고 대조했지만 맞는 값이 없다(…)`, "compared as Hartree but nothing matches; may not be an energy"), so a wrong a.u. number never fails `--strict`; "wrong name" and "unusable value" still apply |
| kJ/mol, kcal/mol | `kJ/mol`, `kJ mol^-1`, `kJ·mol^-1`, `kJ mol⁻¹` …; `kJ/mole`, `kJ per mole` and `kJ per mol` are not read and appear as unread lines |

- Several numbers sharing one unit (`−0.227 and −0.218 eV`, `−0.227, −0.218, −0.209 eV`) all take that unit.
- A unit-less decimal borrows a unit only when it stands in parallel with a value that has one in the same sentence (the reason then says the unit was borrowed).
- Not read: numbers with other units (%, Å, °, K, D, e, GPa …), figure, table and equation numbers, years, versions, DOIs, sub- and superscripts, and numbers after non-energy words (ratio, coverage, charge, distance, angle …).
- Commas: a number that starts with a non-zero digit, has one to three digits before the first comma and exactly three digits after each comma (`1,227`, `10,227`, `100,227`, `1,234,567`) is read with thousands separators, so a decimal comma in such a number is misread (`-1,227 eV` is read as −1227 eV, usually "no evidence"). Other commas between digits (`0,227`, `1,2270`, `1000,227`) are left as "check" (`숫자 사이 쉼표가 소수점인지 목록 구분인지 모른다. 직접 확인`, "cannot tell whether the comma is a decimal point or a list separator"), split at the comma into two values (`0,227` gives `0` and `227`, `-0,227` gives `-0` and `227`).
- Positive exponents are not read as values. `1.2e3`, `1.2E3`, `\num{1.2e3}`, `\SI{1.2e3}{\electronvolt}` and `1.2×10³` go to the unread lines ([§10.11](#1011-unread-lines-and-include-files)); `1.2e+3` and `1.2 × 10^3` give "check" (`지수 표기는 읽지 못한다. 직접 확인`, "exponent notation is not read; check by hand"), with the exponent shown as the value (`3 eV`).
- Negative exponents (`2.18e-1`, `\num{-2.27e-1}`) are read as decimals. The uncertainty after `±` is left as "check".

### 10.5 Matching against the ledger

- Ledger values (total energies of runs, derived values, Fermi levels, gaps) are converted to the manuscript's unit and **rounded to the digits written**. Tolerance is half of the last written digit: with E_int = −0.227139 eV, `−0.23`, `−0.227` and `−0.2271` all match.
- **Fewer than two significant digits** (`0.009`, `−0.2`) may match by chance, so they never give "match"; it is lowered to "check". A different name still gives "wrong name" (`The binding energy is 0.009 eV.` against E_def = 0.009126 eV), and a match with unusable values only still gives "unusable value"; these too may be coincidences.
- When nothing matches, in order:
  1. same magnitude, opposite sign → mismatch `부호가 반대: …` ("opposite sign"; ≥ 2 significant digits)
  2. within one unit of the last written digit of the unrounded ledger value → mismatch `끝자리가 다름(반올림 확인): …` ("last digit differs, check rounding"; ≥ 2 significant digits). A value one digit off the rounded ledger value but more than one unit from the unrounded value is not caught: with E_int = −0.227139 eV, `−0.228` is a mismatch but `−0.226` is no evidence.
  3. equal after converting to another energy unit → mismatch `단위가 틀린 듯: …` ("unit looks wrong"; ≥ 3 significant digits)
- Otherwise: no evidence, `장부에 같은 값이 없음` ("no such value in the ledger").

### 10.6 Names

The key question is **what the manuscript calls the value**.

| Ledger kind | Names recognised (any case) |
|---|---|
| adsorption, binding | adsorption/physisorption/chemisorption energy, binding energy, E_ads, E_ad, E_b, E_bind, 흡착 에너지, 결합 에너지 |
| interaction | interaction energy, E_int, 상호작용 에너지 |
| deformation | deformation/distortion/strain energy, E_def, 변형 에너지 |
| gap | band gap, HOMO–LUMO gap, E_g, 밴드 갭, 에너지 갭 |
| Fermi level | Fermi level/energy, E_F, 페르미 준위 |
| total energy | total energy, 전체 에너지, 총 에너지 |
| free energy, enthalpy | free energy, Gibbs, ΔG, ΔH, enthalpy, 자유 에너지, 깁스, 엔탈피 |
| other | barrier, activation, formation, reaction, dissociation, cohesive, surface energy, 장벽, 활성화, 형성·반응·해리 에너지 |

- Words without a kind (`relative energy`, `energy difference`) give no name; the number alone is compared.
- A name is attached in this order: parentheses right after the value (`−0.227 eV (E_int)`) → a description after the value (`… is the interaction energy`) → a name directly before the value → the subject of the clause holding the value → earlier clauses → the whole sentence. Parenthetical inserts (`, which …,`, `unlike X`, brackets) are skipped.
- In Korean, the topic marked with `은/는` is the subject of the clause, and clauses break at `-고`, `-며`, `-지만`, `-는데`, `-면서` and similar endings.
- `respectively` / `각각` pair names and values in order; if the counts differ, every value gets "check".
- If several names in a sentence make the value's name ambiguous, the value gets "check".
- A name that differs from the ledger kind is not always a wrong name.
  - An "other" name (barrier, formation …) gives match against a `relative` or `other` derived value, "check" against an adsorption, binding, interaction or deformation value (`… 본문은 다른 이름(장벽·형성·반응 등)으로 부름. 같은 물리량인지 확인`, "the text calls it by another name; check it is the same quantity"), and "no evidence" when the number matches only a total energy, gap or Fermi level (`본문의 물리량(장벽·형성·반응 에너지 등)은 장부에 없다. 숫자만 …와 같다`, "the quantity named in the text is not in the ledger; only the number equals …").
  - An adsorption, binding, interaction or deformation name that matches a `relative` or `other` derived value gives "check", with advice to rebuild it with the right `--kind` (`… 맞으면 derive 의 --kind 를 바꿔 다시 만든다`).

### 10.7 Verdicts and what to do

Verdicts are sorted in this priority order. The first four must be fixed. The "What to do" column is what the agent does ([`SKILL.md`](SKILL.md)).

| Verdict (output) | English | Meaning | What to do |
|---|---|---|---|
| **사용 불가 값** | unusable value | matches only unusable ledger values (unconverged or unfinished runs, or values derived from them) | delete it or replace it with the converged value |
| **이름 틀림** | wrong name | the value matches but the text calls it a different quantity (not every different name gives this; see [§10.6](#106-names)) | fix the term, or run the missing reference calculation; the agent asks the user which |
| **불일치** | mismatch | sign, last digit or unit differs | decide from context whether it is the sign, rounding or the unit. In a sentence that only states a magnitude ("bound by 0.227 eV"), the sign is not a problem |
| **근거 없음** | no evidence | no such value in the ledger, or the quantity the text names is not in the ledger even though the number equals a ledger value ([§10.6](#106-names)) | find the run it came from (the agent asks the user where it came from); never substitute a similar value |
| 확인 필요 | check | too few digits, several candidates, a divided value, or also equal to an unusable value; also a value matching ledger values whose own status is check (its name is then not tested), and an unnamed value matching only a Fermi level or gap | open the candidate runs and decide which it is |
| 문헌값 | literature value | someone else's value with a citation | check it in the cited paper |
| 일치 | match | matches a usable value under the right name | leave it. A matching number does not by itself make the claim right |

### 10.8 Cited values

- Citations recognised: `\cite{…}`, `[12]`, `[1–3]`, `[@key]`, superscript numbers (`$^{12}$`, `<sup>12</sup>`).
- **Cited values are still compared with the ledger first**, so that a misread citation never hides your own value. Every ledger verdict applies to them: unusable value, wrong name, mismatch (sign, last digit or unit), check, match. `A previous study reported -21.9 eV [12].` gives mismatch (`단위가 틀린 듯`: −21.9 is E_int in kJ/mol).
- Only a value that matches nothing can be a literature value. The citation must sit right after the value, or sit close to it (within about 80 characters after the value with no comparison word, `;` or `:` in between, or within about 60 characters before it, with a verb such as `reported` or `found` between the citation and the value and no comma, `;`, `:` or comparison word between them: `Smith et al. [12] reported -0.24 eV.` counts, `In [12], the authors reported -0.24 eV.` does not) while the sentence contains a word such as `reported`, `previous`, `literature`, `experiment`, `보고`, `문헌`, `선행`, `실험`. The sentence must not contain own-work words such as `our`, `we`, `this work`, `본 연구`, `calculated`. So `A previous study reported -0.24 eV, which agrees with the trend in [12].` is "no evidence" (the citation is not attached to the value), while `… -0.24 eV for the larger basis [12], as reported before.` is a literature value.
- A value in a comparison (`Our value is weaker than the −0.24 eV [12] …`) is treated as your own; if it then has no evidence, the reason adds that the citation may be the comparison target.

### 10.9 Divided values and free energies

- **A divisor in the unit** (`eV/atom`, `eV per atom`, `eV f.u.⁻¹`, a header `E (eV/atom)`): not compared with the ledger, left as "check".
- **A divisor before the value** (`interaction energy per molecule`, `원자당 상호작용 에너지`, a row label `per molecule`): a match is lowered to "check", whichever ledger value it matched; other verdicts are kept, with the divisor noted.
- **Values derived with `--per`.** Derive a divided value with `--per` so that it is in the ledger, but even then it stays "check" when the manuscript writes its divisor (`per molecule`, `eV/atom`, `원자당`), because the divisor is not matched against `--per`; compare such values with the `derive --per` output by hand. A `--per` value gives "match" only when the manuscript writes it without a divisor.
- `per default`, `per SCF step`, `one molecule per cell`, and `per mole` before a kJ/mol value (`interaction energy per mole of dimer is −21.9 kJ/mol`) are not divisors. Units spelled `kJ per mole`, `kJ per mol` or `kJ/mole` are not read; such lines appear as unread lines.
- **Free energy or enthalpy**: a value with such a name that matches a derived value is a wrong name, because ledger values are electronic energies without zero-point or thermal corrections. Matching only a total energy gives "check" (it may be the smearing free energy). Negated phrases (`without free-energy corrections`) are not names.

### 10.10 Settings in the text

Methods settings are audited too.

| Setting | Words recognised | Ledger value |
|---|---|---|
| cutoff | cutoff, CUTOFF, REL_CUTOFF, density cutoff, ecutwfc, ecutrho, plane-wave cutoff, ENCUT, 컷오프, 상대 컷오프 | CP2K cutoff and rel_cutoff, QE ecutwfc and ecutrho (compared in Ry) |
| SCF threshold | threshold, criterion, tolerance, EPS_SCF, conv_thr, 수렴 기준 | QE conv_thr (Ry), CP2K EPS_SCF (Ha → Ry) |
| smearing | smearing, broadening, degauss, 스미어링 | QE smearing width (Ry), CP2K electronic temperature (as kT) |
| Hubbard U | U, Hubbard (element from the same sentence: `U(Fe) =`, `U_Fe`, `for Fe`) | U per element (eV) |

- A cutoff that looks like the Hartree value written as Ry is flagged. `A cutoff of 200 Ry was used.` against the example ledger (400 Ry):

  ```text
  | 불일치 | methods.md:1 | 200 Ry | 출력의 a.u.(Hartree) 값을 Ry로 적은 것으로 보임. 실제 400 Ry: cutoff (r1 외 5개) |
  ```

  ("mismatch: looks like the Hartree value of the output written as Ry; actual 400 Ry: cutoff (r1 and 5 more)")
- A relative cutoff that equals the ledger's cutoff is a mismatch when the ledger records a relative cutoff; if it records none (as in the example ledger) it is "check" (`본문과 다른 종류의 컷오프와 같은 값: …`, "equal to a different kind of cutoff than the text names"). The same rule holds whenever the text names one kind of cutoff (relative, density, wavefunction, CP2K `CUTOFF`) and the value equals another kind in the ledger.
- Smearing is audited only when written in an energy unit (eV, Ry …). An electronic temperature written in kelvin (`300 K`) is not read and not listed as an unread line; check it by hand.
- U values swapped between elements (`U(Fe, Co) = 3, 5 eV` with Fe 5, Co 3 in the ledger) are mismatches.
- Force and energy criteria of geometry optimisations are not audited; the output says to check the input.
- Several ledger values of the same setting, or a value found only in unusable runs, give "check".

### 10.11 Unread lines and include files

```text
**에너지 단위가 있지만 일부 숫자를 읽지 못한 줄(직접 확인):** paper.md:31, paper.md:44
```

("Lines with an energy unit where some numbers could not be read (check by hand).") Listed here: energy units not attached to a read number, energy-like decimals that could not borrow a unit, and table rows that fit no column layout. This keeps unread numbers from passing silently, so a sentence such as `All energies are given in eV.` also appears. Positive exponents (`1.2e3 eV`) and values written `kJ/mole` or `kJ per mole` are listed here too. Unit-less numbers that do not look like energies and electronic temperatures written in kelvin (`300 K`) are not listed even here ([§13](#13-limitations)). Check these lines by hand.

### 10.12 Output, `--strict`, JSON

Standard output, in order:

1. The verdict table `| 판정 | 위치 | 값 | 근거·이유 |` (verdict | location | value | evidence), sorted by verdict priority, file, line. With no values: `에너지 단위가 붙은 값을 찾지 못했다.` ("no values with an energy unit were found").
2. The summary `값 N개: …` ("N values: …").
3. Unread lines, if any.
4. Unread include files, if any.
5. The footer `검사하지 않은 것: …` ("not checked: …").

`--strict` exits 1 if there is any unread line, any unread include file, or any unusable value, wrong name, mismatch or no-evidence verdict. Check, literature value and match alone exit 0. An a.u. value that would be "no evidence" or "mismatch" is turned into "check" ([§10.4](#104-which-numbers-are-read)), so a wrong a.u. number never fails `--strict`. A manuscript in which no value was found (a `.docx` passed directly, or UTF-16 text) also exits 0.

```bash
python3 scripts/dft_evidence.py audit dft_evidence.json paper.tex --strict || echo "something to fix"
```

`-o audit.json` writes a JSON array with one object per value:

```json
{
 "file": "paper.md",
 "line": 10,
 "value": "-0.221",
 "unit": "eV",
 "verdict": "사용 불가 값",
 "detail": "E_b_draft = r1 - 2*r6 — r6 사용 불가(구조 최적화 미완료(…)); …",
 "context": "From the first optimisation, the binding energy is -0.221 eV."
}
```

`file` is the path as given on the command line; `context` is the sentence holding the number (first 200 characters, citations shown as `«CITE»`), or `row label | header | cell` for a table cell.

---

## 11. Conservative by design

A "match" from this tool is taken as permission to trust the manuscript, so calling a wrong value a match is treated as the worst failure.

- **When in doubt, check.** Values with fewer than two significant digits, several candidates of different kinds or values, or a divisor never give "match", and neither does a subject that joins two names into one (`the interaction and binding energies are …`, `상호작용 에너지와 흡착 에너지는 모두 …`); a matching value then gets "check". This is about "match" only: a one-digit value can still get "wrong name" or "unusable value" ([§10.5](#105-matching-against-the-ledger)). And some ways of giving a second name are missed, so the value is judged by one name only (`X or Y is V`, `X (Y) is V`, `X, i.e. Y, is V`, `the X energy and the Y energy are V`; see [§13](#13-limitations)).
- **Unread is reported where it can be detected.** Lines with an energy unit whose numbers could not be read, energy-like unit-less decimals and include files not passed are listed, not skipped. A unit-less number that does not look like an energy can still be missed ([§13](#13-limitations)).
- **Ledger first.** Cited values are compared with the ledger too.
- **Only the outputs count.** Every run carries its output file and the line of its energy, and every derived value its formula. Outputs changed after the scan trigger a warning; deleted or moved outputs are noticed only at the next scan ([§8.5](#85-outputs-changed-after-scanning)).
- **Read-only.** Outputs and manuscripts are only opened. The only files written are the ledger and the `audit -o` result, and the ledger is replaced atomically.
- **No network.** Standard library only; no external programs are run.

---

## 12. Validation

| Item | Details |
|---|---|
| Automated tests | 172 tests in `tests/`, building synthetic CP2K and QE outputs and manuscripts to check scan, derive, settings and audit. They pass on macOS with Python 3.9, 3.11, 3.12 and 3.14, and GitHub Actions reruns them on Linux and macOS |
| Real CP2K outputs | 72 outputs of real research calculations with CP2K 2025.2 and 2026.2 (including PRINT_LEVEL LOW, UKS, BSSE and interrupted runs). The convergence verdicts agreed with an independent count in every case. These outputs are not published |
| Official QE outputs | The 108 pw.x benchmark outputs (versions 6.1–7.5) of the official Quantum ESPRESSO test-suite. U, charge, cell and fixed atoms were cross-checked against the inputs; all 8 outputs edited to fail were judged unusable. These outputs are GPL and are not included |
| Manuscript audit | Every change to the audit rules was compared before and after on hand-written sentence sets and tens of thousands of generated English and Korean sentences, checking that no verdict moved towards the less safe side (e.g. check → match). Several rounds of independent review found problems that were then fixed |
| Example | GitHub Actions runs [`examples/water-dimer`](examples/water-dimer) in the order of this README and checks that the summary lines match |
| Speed | On an Apple M4: example scan 0.1 s, audit of an 8000-line manuscript about 0.5–1 s, scan of a 15 MB (190,000-line) CP2K output about 0.5 s |

"Usable" and "match" are mechanical checks of numbers and messages. Before submission, compare important values with the original outputs once more.

---

## 13. Limitations

Detailed notes on open problems are in [`references/known-issues.md`](references/known-issues.md) (Korean, as of 2026-12-22). The list below, which also includes limits not described there, covers the ones you are most likely to meet:

**Programs and run types**

- Only CP2K and QE pw.x. Not VASP, Gaussian, ORCA, or other QE programs (ph.x, projwfc.x …).
- MD, NEB, TDDFT and vibrational analysis are not judged automatically.
- CP2K spin (RKS/UKS) and multiplicity are read but not compared by `derive`; subtracting runs of different multiplicity gives no warning.
- QE DFT+U+V V values, orbital-resolved U, final magnetic moments and Environ solvation are not read.
- Only cell lengths are compared, not angles.
- If a CP2K output has no charge line, the charge balance check is skipped.
- Fixed atoms are compared by count only.

**Manuscript audit**

- Numbers in figures, lengths, angles, charges and claims in words are not checked.
- Two-row headers and `\multicolumn` can shift table columns; `tblr` and `tabu` tables are not read.
- Numbers in tables with no unit anywhere, and values such as `ΔE = 0.95` in a sentence with no unit at all, are skipped silently.
- In a sentence that has a unit, a unit-less number is reported only when it looks like an energy. Others are skipped silently (the −0.25 in `The interaction energy, -0.25, is 0.02 eV below the binding energy.`).
- Inequalities (`<`, `≈`) are compared as equalities.
- A divisor stated in another sentence (`All energies are per atom.`) is missed.
- Positive exponents are not read: `1.2e3`, `1.2E3`, `\num{1.2e3}`, `\SI{1.2e3}{…}` and `1.2×10³` are listed as unread lines, while `1.2e+3` and `1.2 × 10^3` give "check" with the exponent shown as the value. A decimal comma is misread as a thousands separator when the part before it is one to three digits not starting with 0 and exactly three digits follow (`1,227 eV` → 1227 eV, `10,227 eV` → 10227 eV, usually "no evidence"); other decimal commas (`0,227`) are left as "check" ([§10.4](#104-which-numbers-are-read)).
- An a.u. value that would be "no evidence" or "mismatch" is left as "check" (it may not be an energy), so a wrong a.u. number does not fail `--strict`.
- Smearing written as a temperature (`300 K`) is not read and not listed.
- Manuscripts are read as UTF-8. A Korean manuscript in EUC-KR/CP949 is read without an error but loses its Korean words, so a wrong name can come out as "match"; convert it first (`iconv -f CP949 -t UTF-8`). A UTF-16 manuscript gives no values at all ([§14](#14-troubleshooting)).
- A sentence with a unit but no number (`in eV`) is listed as an unread line.
- The location column shows only the file name, so two manuscripts with the same name in different folders cannot be told apart there (the JSON keeps each path as given on the command line).
- The naming rules cannot read every human sentence. They lean to "check" when unsure, but a wrong name can occasionally slip through. Known forms where a second name is missed and the value is judged by one name only: `X or Y is V`, `X (Y) is V`, `X, i.e. Y, is V` (each judged as X), and `the X energy and the Y energy are V` (judged by the name nearer the value). `The interaction energy or binding energy is -0.227 eV.` is a match for E_int, while `The interaction/binding energy is …` and `The interaction and binding energies are …` are caught.

**Use**

- There is no command to delete a derived value ([§15](#15-faq)).
- A wrong ledger or manuscript path ends in a Python error (`FileNotFoundError`) rather than a friendly message.
- Folder scans skip files whose names start with `.` but do read files inside hidden folders. They do not enter subfolders that are symbolic links, and say nothing about it.
- The ledger stores absolute paths. A deleted or moved output is noticed only by the next scan; until then `show`, `derive`, `settings` and `audit` use it as before. Scanning a moved folder adds its files under new IDs and marks the old runs `원본 파일이 없다`; derive again with the new IDs, or start a new ledger ([§8.5](#85-outputs-changed-after-scanning)).

---

## 14. Troubleshooting

| Symptom | Cause and fix |
|---|---|
| `주의: rN: 장부를 만든 뒤 원본 파일이 바뀌었다. scan 을 다시 실행(…)` | the output was replaced or the run continued; scan the folder again |
| `없는 경로: …` | the path given to scan does not exist; check for typos or files not yet copied |
| `CP2K·QE(pw.x) 출력이 아닌 파일 N개는 건너뜀` | the folder has `.out`/`.log` files that are not outputs; harmless |
| `식을 읽지 못했다: …` | missing `*` after a coefficient (`2r5`), or parentheses, division or a Unicode minus; see [§9.1](#91-formula-syntax) |
| `장부에 없는 ID: rN` | check IDs with `show`; a dropped run needs `drop --restore` |
| `FileNotFoundError` | the ledger or manuscript path is wrong |
| `에너지 단위가 붙은 값을 찾지 못했다.` | the manuscript is UTF-16, or a `.docx` was passed directly. Re-save UTF-16 text as UTF-8 (`iconv -f UTF-16 -t UTF-8 paper.md > paper_utf8.md`; pandoc does not fix this, it reads UTF-16 as Latin-1); convert a .docx with `pandoc paper.docx -t markdown -o paper.md`. `--strict` still exits 0 here, because nothing was audited |
| almost every value is `근거 없음` ("no evidence") | the manuscript's energy differences were not derived; the ledger holds only run totals, levels and settings until you `derive` the differences ([§6.6](#66-audit-check-a-manuscript)) |
| values of failed runs show "no evidence" | the failed runs, or the derived values built from them, are not in the ledger; for audits, scan the whole topic folder including failed runs and derive those values too |
| in a Korean manuscript, a value that should be "wrong name" comes out as "match" | the manuscript is CP949 (EUC-KR), so its Korean names were lost; convert it with `iconv -f CP949 -t UTF-8` and audit again |
| fixed atoms show `…판단 못함` ("could not be judged"), `…찾지 못함` ("not found") or `…이 실행의 값인지 모름` ("not known to belong to this run") | the input is not next to the output (`입력 파일 …을(를) 출력 옆에서 찾지 못함`), or no input matches the name CP2K cut at 50 bytes (`…찾지 못함`; with several candidates `…가운데 어느 것인지 모름`, "cannot tell which of the candidates"), an `@INCLUDE` file is missing, a preprocessor line cannot be resolved or the fixed atoms are given by `MOLNAME` and similar (`…판단 못함`), or the input was changed after the output (`입력 파일 …이(가) 출력보다 나중에 바뀌어 이 실행의 값인지 모름`); keep modification times when copying from a cluster (`rsync -a`, `scp -p`, `cp -p`) |
| QE `k_points(입력)` is `기록 없음` ("not recorded") | no input next to the output, or a different name; name it `<output stem>.in` or match the `Reading input from` name. Also when the input is newer than the output (the run then carries the note `입력 …이(가) 출력보다 나중에 바뀌어 입력의 K_POINTS·ATOMIC_FORCES를 읽지 않았다`) or its `nat`/`ecutwfc` differ from the output |
| a one-digit value that agrees with the ledger is "check", not "match" | fewer than two significant digits are never a match; write at least two. A one-digit value that agrees with nothing is "no evidence" |
| `--strict` exits 1 but the table looks clean | there are unread lines or unread include files |

---

## 15. FAQ

**Does "usable" mean I can publish the number?**
It means the run finished properly. Whether cutoff, k-points and slab thickness are converged and the magnetic state and structure are right is a separate judgement.

**How do I delete a derived value?**
There is no command. Deriving the same name again replaces it. To delete it, remove the entry from the `derived` list in the ledger JSON.

**I reran a calculation. How do I update the manuscript?**
Scan the folder again; changed runs and derived values are listed under "changed since the last scan". If the rerun overwrote the same output file, that one scan gives every derived value the new energy. If it was written to a new file or appended to the old one, it gets a new ID and the derived values still use the old run; derive them again with the new ID ([§9.8](#98-storage-and-refresh)). Then run `audit`: places with the old value show up as no evidence or mismatch.

**A rerun was appended to the same output file.**
The new run gets a new ID. Derived values that use the earlier run become "check"; change their formulas to the new ID and derive again.

**Why are cited values compared with the ledger?**
A misread citation would otherwise hide your own value as someone else's. Only a value that is not close to any ledger value (not equal, not opposite in sign, not off by one in the last digit, not a unit slip) becomes a literature value ([§10.8](#108-cited-values)). A genuine literature value close to your own is therefore flagged as a mismatch; check it in the cited paper.

**My adsorption energy says "reference is not a relaxed run".**
The reference (surface or molecule) is a single-point run or an optimisation that did not finish (like `r6` in [§4.2](#42-build-derived-values-derive)). A single point may sit on a separately relaxed structure, but the output cannot show that. Use a finished relaxation as the reference, or, if the fragments really are cut from the complex, call it an interaction energy.

**How do I get rid of the BSSE note?**
You don't. It reminds you that binding and interaction energies from CP2K's atom-centred basis sets need a statement on BSSE correction.

**Can I use VASP outputs?**
The script cannot read them. The agent reads them by the same standard (convergence, normal end, matching settings) and states that the script was not used.

**Where does my data go?**
The script never connects to the network. When an agent runs it, how file contents reach the model is governed by that agent's policy.

**Can I get the output in English?**
No, the output is Korean. English manuscripts are audited the same way. Use the [Glossary](#glossary).

---

## 16. Development

### Layout

| Path | Contents |
|---|---|
| `SKILL.md` | the procedure the agent follows (when to use, order, report format, what not to do) |
| `scripts/dft_evidence.py` | the whole command-line tool (about 4,200 lines, standard library only) |
| `references/energy-definitions.md` | definitions and common mistakes for E_int, E_def, E_ads, E_b, BSSE, relative energies, levels and gaps |
| `references/known-issues.md` | open problems |
| `examples/water-dimer/` | walkthrough example (synthetic outputs, made-up manuscripts) |
| `tests/` | automated tests (unittest) |
| `.github/workflows/tests.yml` | GitHub Actions |
| `CITATION.cff` | citation metadata |

### Tests

```bash
python3 -m unittest discover -s tests                     # all
python3 -m unittest discover -s tests -p "test_round5*"   # some files
```

The tests write synthetic outputs into temporary folders and run the script as a subprocess. The `cp2k()` helper and the QE template in `tests/test_dft_evidence.py` make it easy to build the output you need.

### Principles for changes

- Standard library only.
- New rules come with tests, and lean towards never calling a wrong value a match.
- After changing audit rules, all tests must pass and no verdict may move towards the less safe side.
- Problems found in real outputs become tests built from the minimal lines needed. Research data never goes into the repository.

Bug reports and suggestions go to [Issues](https://github.com/jongsu-king/dft-paper-evidence/issues). A sentence that was judged wrongly, or the relevant part of an output (with anything sensitive removed), gets it fixed fastest.

---

## 17. License

[MIT License](LICENSE). Copyright (c) 2026 jongsu-king.

In short:

- You may use, modify and redistribute it freely, for personal, research or commercial purposes.
- Keep the copyright notice and the license text when you redistribute it.
- There is no warranty. You are responsible for how you use the verdicts.

The outputs and manuscripts in `examples/` are synthetic files made for this project and are under the same MIT license. The official Quantum ESPRESSO test-suite outputs (GPL) and the real CP2K research outputs used in testing are not in the repository.

---

## 18. Citation

To mention the tool in a paper or report, use **Cite this repository** on the GitHub page ([`CITATION.cff`](CITATION.cff)) or:

```bibtex
@software{dft_paper_evidence,
  author  = {jongsu-king},
  title   = {dft-paper-evidence},
  year    = {2026},
  url     = {https://github.com/jongsu-king/dft-paper-evidence},
  license = {MIT}
}
```

---

## Glossary

The program prints Korean. These are the terms you will see.

**Statuses and verdicts**

| Korean | English |
|---|---|
| 사용 가능 | usable |
| 확인 필요 | check (needs a look) |
| 사용 불가 | unusable |
| 사용 불가 값 | unusable value |
| 이름 틀림 | wrong name |
| 불일치 | mismatch |
| 근거 없음 | no evidence |
| 문헌값 | literature value |
| 일치 | match |

**Headings and labels**

| Korean | English |
|---|---|
| 기준 폴더 | base folder |
| 파일:행 | file:line |
| 종류 | run type / kind |
| 조성 | composition |
| 에너지 (Ha) | energy (Hartree) |
| 상태 | status |
| 이유·메모 | reasons and notes |
| 계산 N개 | N runs |
| 차이값 | derived values |
| 이름, 식 | name, formula |
| (메모) | (note) |
| 공통 설정 | common settings |
| 계산마다 다른 설정 | settings that differ between runs |
| 항목, 값 ← 계산 | item, value ← runs |
| 기록 없음 | not recorded |
| 출력만으로 알 수 없어 따로 확인할 것 | not in the outputs; check separately |
| 프로그램이 출력에 적은 참고문헌 DOI | reference DOIs printed by the program |
| 판정, 위치, 값, 근거·이유 | verdict, location, value, evidence and reason |
| 값 N개 | N values |
| 검사하지 않은 것 | not checked |
| 주의 | warning |
| 지난 검사 뒤 바뀐 계산 | changed since the last scan |
| 영향받은 차이값 | affected derived values |
| 값을 낼 수 없음 | no value can be given (a term has no energy) |
| 고정한 원자 | fixed atoms (in the "check separately" list) |
| 없음 | missing (a setting absent from an output, in comparisons) |

**Frequent reasons**

| Korean | English |
|---|---|
| SCF 미수렴 | SCF not converged |
| 구조 최적화 미완료(단계 한도에 걸려 끝남, 에너지 N개 기록) | geometry optimisation unfinished (stopped at the step limit, N energies recorded) |
| 구조 최적화 미완료(완료 문구 없음, …) | geometry optimisation unfinished (no completion line) |
| 정상 종료 문구 없음(실행 중이거나 중간에 끊김) | no normal-termination line (still running or cut off) |
| 시작 구조·설정이 같음: 독립된 계산이 아닐 수 있음 | same starting structure and settings: may not be independent runs |
| 장부를 만든 뒤 원본 파일이 바뀌었다. scan 을 다시 실행 | the output changed after the ledger was built; run scan again |
| 원본 파일이 없다 | source file missing |
| 원자 중심 기저라 BSSE 보정 여부를 밝혀야 한다 | atom-centred basis: state whether BSSE was corrected |
| 부호 약속: … 결합이 안정하면 양수다 | sign convention: positive when binding is favourable |
| 설정이 다른 계산끼리 뺐다 | runs with different settings were subtracted |
| 다른 설정이 있다 | some settings differ |
| 원자 수가 맞지 않는다 | atoms do not balance |
| 전체 전하가 맞지 않는다 | total charge does not balance |
| 기준 rN이(가) 이완 계산이 아니다 | reference rN is not a relaxed run |
| 복합체 rN이(가) 이완 계산이 아니다 | complex rN is not a relaxed run |
| 고정 원자 수를 알 수 없다 / 고정 원자 수가 맞지 않는다 | number of fixed atoms unknown / unequal |
| k점 격자가 다르다 | k-point grids differ |
| 장부에서는 상호작용 에너지인데 본문은 흡착·결합 에너지(이)라고 부름 | the ledger has an interaction energy but the text calls it an adsorption/binding energy |
| 장부 값은 전자 에너지(영점·열 보정 없음)인데 본문은 자유 에너지·엔탈피라고 부름 | the ledger value is an electronic energy (no zero-point or thermal correction) but the text calls it a free energy or enthalpy |
| 부호가 반대 | opposite sign |
| 끝자리가 다름(반올림 확인) | last digit differs (check rounding) |
| 단위가 틀린 듯 | unit looks wrong |
| 장부에 같은 값이 없음 | no such value in the ledger |
| 자릿수가 적거나 후보가 여럿이라 출처를 단정할 수 없음 | too few digits or several candidates; cannot tell the source |
| 값 앞에 나눈 기준이 있다 | a divisor precedes the value |
| 인용이 붙은 값. 장부가 아니라 인용한 논문에서 확인 | cited value; check it in the cited paper, not the ledger |
| 컷오프 | cutoff |
| 에너지 단위가 있지만 일부 숫자를 읽지 못한 줄(직접 확인) | lines with an energy unit where some numbers could not be read (check by hand) |
| 읽지 않은 포함 파일(함께 넘겨 다시 실행) | include files not read (pass them too and run again) |

**More reasons and notes**

| Korean | English |
|---|---|
| 에너지가 한 번도 출력되지 않았다 | no energy was ever printed |
| 결과로 쓸 수 있는 상태가 아니다 | not in a state to be used as a result |
| 새 실행이 생겼다 … 이 파일의 앞 실행을 쓰는 차이값은 새 ID로 고친다 | a new run appeared in the file; fix derived values that use its earlier run to the new ID |
| 판단 못함 | could not be judged |
| 찾지 못함 | not found |
| 출력 옆에서 찾지 못함 | not found next to the output |
| 이 실행의 값인지 모름 | not known to belong to this run |
| 출력보다 나중에 바뀌어 입력의 K_POINTS·ATOMIC_FORCES를 읽지 않았다 | changed after the output, so the input's K_POINTS and ATOMIC_FORCES were not read |
| '!' 에너지에 외력(ATOMIC_FORCES)이 한 일이 들어 있다 | the `!` energy includes the work done by the external forces |
| QE는 구속 에너지를 '!' 에너지에 더하지 않는다. 구속한 상태의 에너지다 | QE does not add the constraint energy to `!`; this is the energy of the constrained state |
| FCP·GC-SCF는 계산 중 전자 수가 바뀐다. 전하는 비교하지 않는다 | FCP/GC-SCF change the number of electrons during the run; charge is not compared |
| 원자 종류별 합과 전체 원자 수가 다름 | the per-kind atom counts do not add up to the total |
| k점 갭은 … / 전체 갭은 … (최저 빈 준위 − 최고 찬 준위) | the k-point gap / total gap is (lowest empty level − highest filled level) over … |
| 원자 수가 상쇄되지 않는다 | atoms do not cancel (`--kind other`) |
| 전체 원자 수가 맞지 않는다 | total atom counts do not balance |
| 출력에 없어 같은지 비교하지 못한 설정 | settings that could not be compared because an output lacks them |
| 원소 하나에 값이 둘 이상이고 종류 이름이 계산마다 달라 … | one element has two or more values under kind names that differ between runs … |
| 같은 자리 원자가 | the atom on the same site has |
| QE 출력에서 전하를 구하지 못했다 | the total charge could not be worked out from the QE output |
| 쓸 수 없는 계산과도 같은 값이라 출처를 구분해야 함 | also equal to a value that is not usable; the source must be told apart |
| 본문은 다른 이름(장벽·형성·반응 등)으로 부름. 같은 물리량인지 확인 | the text calls it by another name (barrier, formation, reaction …); check it is the same quantity |
| 본문의 물리량(장벽·형성·반응 에너지 등)은 장부에 없다 | the quantity named in the text is not in the ledger |
| 맞으면 derive 의 --kind 를 바꿔 다시 만든다 | if it is that quantity, rebuild it with derive and the right --kind |
| 지수 표기는 읽지 못한다. 직접 확인 | exponent notation is not read; check by hand |
| 숫자 사이 쉼표가 소수점인지 목록 구분인지 모른다 | cannot tell whether the comma is a decimal point or a list separator |
| a.u.를 하트리로 보고 대조했지만 맞는 값이 없다(에너지가 아닌 값일 수 있음) | compared as Hartree but nothing matches (may not be an energy) |
| 본문과 다른 종류의 컷오프와 같은 값 | equal to a different kind of cutoff than the text names |
| 에너지 단위가 붙은 값을 찾지 못했다 | no values with an energy unit were found |
| CP2K·QE(pw.x) 출력이 아닌 파일 N개는 건너뜀 | N files that are not CP2K or QE (pw.x) outputs were skipped |
| 없는 경로 | no such path |
| 식을 읽지 못했다 (예: …) | could not read the formula (e.g. …) |
| 장부에 없는 ID | ID not in the ledger |
| 서로 다른 프로그램의 전체 에너지를 뺐다 | total energies from different programs were subtracted |
| k_points(입력) / 입력 | k-points (input): the grid read from the input file / input |
| 이동 | shift (of the k-point grid) |
| 기저 | basis set |
| 퍼텐셜 | pseudopotential |
| 조각 rN의 좌표가 복합체 rM 안의 위치와 맞지 않는다(평행 이동은 허용) | the coordinates of fragment rN do not match positions inside complex rM (translation allowed) |
| 나눈 기준(원자·분자·셀)을 직접 확인 | check the divisor (atom, molecule, cell) by hand |
| rN 외 M개 | rN and M more |
| 가운데 어느 것인지 모름 | cannot tell which of the candidates |
