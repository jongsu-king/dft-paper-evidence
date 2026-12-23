#!/usr/bin/env python3
"""CP2K·Quantum ESPRESSO 출력을 논문 근거 장부로 바꾸고, 원고의 에너지 값을 장부와 대조한다.

  scan      출력 파일을 읽어 에너지, 수렴 상태, 설정을 장부(JSON)에 적는다
  show      장부의 계산과 차이값을 표로 보여 준다
  drop      잘못 넣은 계산을 장부에서 뺀다(--restore 로 되살림)
  derive    장부의 계산들로 차이값(상호작용·흡착·상대 에너지 등)을 만들고 전제를 검사한다
  settings  Methods 문단에 쓸 공통 설정과 서로 다른 설정을 보여 준다
  audit     원고(.tex/.md/.txt)의 에너지 값을 장부와 대조한다

출력 파일과 원고는 읽기만 한다. 쓰는 파일은 장부(scan·derive·drop)와 audit -o 결과 파일뿐이다.
표준 라이브러리만 쓰고 네트워크에 접속하지 않는다.
"""
from __future__ import annotations

import argparse
import codecs
import errno
import hashlib
import json
import os
import re
import stat
import sys
from datetime import datetime
from decimal import Decimal
from pathlib import Path

HA_EV = 27.211386245988
RY_EV = HA_EV / 2
KJMOL_EV = 1 / 96.48533212331
KCAL_EV = 4.184 * KJMOL_EV
UNIT_EV = {"eV": 1.0, "meV": 1e-3, "Ha": HA_EV, "mHa": HA_EV * 1e-3, "Ry": RY_EV,
           "mRy": RY_EV * 1e-3, "kJ/mol": KJMOL_EV, "kcal/mol": KCAL_EV, "a.u.": HA_EV}
OPT_TYPES = ("GEO_OPT", "CELL_OPT", "RELAX", "VC-RELAX")
KINDS = ("interaction", "adsorption", "binding", "deformation", "relative", "other")
RANK = {"usable": 0, "check": 1, "unusable": 2}
LABEL = {"usable": "사용 가능", "check": "확인 필요", "unusable": "사용 불가"}
NUM = r"[-+]?\d+(?:\.\d*)?(?:[EeDd][-+]?\d+)?"


def fl(s):
    return float(s.replace("D", "E").replace("d", "e"))


def worst(*states):
    return max(states, key=lambda s: RANK[s])


# ---------------------------------------------------------------- 출력 읽기

def new_run(code, path, line):
    return {"code": code, "file": str(path), "start_line": line, "version": None, "project": None,
            "run_type": None, "started": None, "ended": None, "natoms": None, "elements": {},
            "settings": {}, "energy_Ha": None, "energy_line": None, "fermi_eV": None, "gaps_eV": {},
            "n_energies": 0, "n_scf_bad": 0, "warnings": None, "start_key": None, "dois": [],
            "_scf": None, "_escf": None, "_opt": None, "_last_total": None, "_last_total_line": None,
            "_kind": None, "_labels": {}, "_aborted": False, "_spin": "전체", "_xyz": [], "_in_xyz": False,
            "fermi_by_spin_eV": {}, "_kev": None, "_inp": None, "_blk": None, "_qsp": {}, "_qU_idx": {}, "_uorb": {},
            "_umeth": None, "_uproj": None, "_nelec": None, "_alat": None, "_axes": [], "_acc": None, "_thr": None,
            "_forced": [], "_fixed": None, "_xcnext": False, "kind_element": {}, "_kidx": {}, "_hlbuf": [],
            "_uks": False, "_edge": {}, "_otspin": None, "_otu": None, "_abmsg": [], "_inab": False,
            "_pp": {}, "_ppnext": None, "_bang2": False, "_exxgo": False, "_exxstop": False, "_tef": []}


def element_of(label):
    m = re.match(r"([A-Z][a-z]?)", label)
    return m.group(1) if m else label


def elem(r, label):
    """종류 이름의 원소. 출력에서 짝지은 것이 있으면 그것을 쓴다(Ow → O)."""
    return r.get("kind_element", {}).get(label) or element_of(label)


OPT_LIMIT = {"maximum step size": "max_step_bohr", "RMS step size": "rms_step_bohr",
             "maximum gradient": "max_grad_Ha_bohr", "RMS gradient": "rms_grad_Ha_bohr"}
MO_ROW = re.compile(r" MO\|\s+\d+\s+" + NUM + r"\s+(" + NUM + r")\s+(" + NUM + r")\s*$")
ATOM = re.compile(r"\s+\d+\s+(\d+)\s+([A-Z][a-z]?)\s+\d+((?:\s+-?\d+\.\d+){3})\s+(-?\d+\.\d+)")


def cp2k_line(r, line, n):
    """CP2K 출력 한 줄. 읽다 실패한 줄은 적어 두고 넘어간다. 숫자 칸이 ***로 넘쳤으면 값이 발산한 것이다."""
    try:
        cp2k_read(r, line, n)
    except (ValueError, IndexError, AttributeError, TypeError, KeyError, ZeroDivisionError):
        if re.search(r"(?<![*\w])\*{6,}\s*$", line) and re.search(r"[A-Za-z]", line):
            r["_nan"] = r.get("_nan") or n
        else:
            r.setdefault("_unread", []).append(n)


def cp2k_read(r, line, n):
    s = r["settings"]
    if r["_inab"]:                                              # [ABORT] 상자 안의 문구
        if line.strip().startswith("****"):
            r["_inab"] = False
        else:
            r["_abmsg"].append(line)
            if "SCF run NOT converged" in line:
                r["_scf"] = False
        return
    if r["_hlbuf"] and "HOMO - LUMO gap [eV]" not in line:
        flush_hl(r)
    if r["_otu"] and (v := re.fullmatch(r"(?:\s+" + NUM + r")+\s*", line)):
        r["_edge"].setdefault(r["_otu"], [None, None])[1] = fl(line.split()[0]) * HA_EV   # OT 빈 궤도(a.u.)
        r["_otu"] = None
        return
    if r["_in_xyz"]:
        m = ATOM.match(line)
        if m:
            r["_xyz"].append((m.group(1), m.group(2), [fl(x) for x in m.group(3).split()], fl(m.group(4))))
            return
        if r["_xyz"] and not line.strip():
            r["_in_xyz"] = False
    if "ATOMIC COORDINATES IN ANGSTROM" in line and not r["_xyz"]:
        r["_in_xyz"] = True
        return
    if line.startswith(" CP2K| Input file name"):
        r["_inp"] = line.split("Input file name", 1)[1].strip()
    elif line.startswith(" CP2K| version string:"):
        r["version"] = line.split("CP2K version")[-1].strip()
    elif line.startswith(" GLOBAL| Project name"):
        r["project"] = line.split("Project name", 1)[1].strip()
    elif line.startswith(" GLOBAL| Run type"):
        r["run_type"] = line.split()[-1]
    elif line.startswith(" FUNCTIONAL|"):
        m = re.match(r" FUNCTIONAL\| ([A-Za-z0-9_+\-]+)\s*:", line)
        fs = s["functional"].split("+") if s.get("functional") else []
        if m:
            if m.group(1) not in fs:
                fs.append(m.group(1))
        elif fs:                                                # 이름은 PBE로 같고 변형은 다음 줄에만 나온다
            v = re.search(r"\| (revPBE|RPBE|PBEsol)\b", line)
            if v and fs[-1] == "PBE":
                fs[-1] = v.group(1)
            v = re.search(r"sx=\s*([\d.]+?)\s*sc=\s*(\d\.\d+)", line) or re.search(r"\{scale=(\d\.\d+)", line)
            if v and any(fl(x) != 1 for x in v.groups()) and "(" not in fs[-1]:
                fs[-1] += "(scale " + "/".join(v.groups()) + ")"
        s["functional"] = "+".join(fs)
    elif "HFX_INFO| FRACTION:" in line:
        s["hf_fraction"] = fl(line.split()[-1])
    elif "HFX_INFO| Interaction Potential:" in line:
        s["hf_potential"] = line.split()[-1]
    elif line.startswith(" SCCS| Relative permittivity"):
        s["solvent_permittivity"] = fl(line.split()[-1])
    elif line.startswith(" PERIODIC_EFIELD| Intensity"):
        s["efield_au"] = fl(line.split()[-1])
    elif line.startswith(" vdW POTENTIAL|"):
        v = re.search(r"\bDFT-D\d", line)
        w = re.search(r"\b(DRSLL|LMKLL|RVV10) Functional", line)
        if v:
            s["dispersion"] = v.group(0)
        elif w:
            s["dispersion"] = w.group(1)
        elif "dispersion" not in s:
            s["dispersion"] = "종류를 읽지 못함"
        elif s["dispersion"] == "DFT-D3" and "Damping" in line and "Factor" not in line:
            s["dispersion"] += "(BJ)" if "BJ" in line else "(zero)"
    elif line.startswith(" QS| Density cutoff [a.u.]:"):
        s["cutoff_Ry"] = round(2 * fl(line.split()[-1]), 4)       # 출력은 Hartree, 입력과 논문은 Ry
    elif line.startswith(" QS| Relative density cutoff [a.u.]:"):
        s["rel_cutoff_Ry"] = round(2 * fl(line.split()[-1]), 4)
    elif line.startswith(" QS| Method:"):
        s["method"] = line.split()[-1]
    elif line.startswith(" CELL| Vector"):
        v = re.search(r"\|([abc])\| =\s*(" + NUM + ")", line)
        if v:
            s.setdefault("cell_A", {})[v.group(1)] = fl(v.group(2))
    elif line.startswith(" CELL| Angle"):
        v = re.search(r"(alpha|beta|gamma)\s*\[degree\]:\s*(" + NUM + ")", line)
        if v:
            s.setdefault("cell_deg", {})[v.group(1)] = fl(v.group(2))
    elif line.startswith(" CELL| Periodicity"):
        s["periodicity"] = line.split()[-1]
    elif line.startswith(" POISSON| Solver"):
        s["poisson"] = line.split()[-1]
    elif line.startswith(" DFT| Multiplicity"):
        s["multiplicity"] = int(line.split()[-1])
    elif line.startswith(" DFT| Charge"):
        s["charge"] = int(line.split()[-1])
    elif line.startswith(" DFT| Spin"):
        if "Number" not in line:
            s["spin"] = line.split()[-1]
    elif line.startswith(" DFT+U| Method"):
        s["plus_u_method"] = line.split()[-1]
    elif line.startswith(" BRILLOUIN| K-point scheme"):
        s["k_scheme"] = line.split("scheme")[1].strip()
    elif line.startswith(" BRILLOUIN| K-Point grid"):
        s["k_grid"] = "x".join(line.split()[-3:])
    elif "Atomic kind:" in line:
        m = re.search(r"(?:(\d+)\.\s+)?Atomic kind:\s+(\S+)\s+Number of atoms:\s+(\d+)", line)
        if m:
            r["_kind"] = m.group(2)
            r["_labels"][m.group(2)] = int(m.group(3))
            if m.group(1):
                r["_kidx"].setdefault(int(m.group(1)), m.group(2))
    elif r["_kind"] and line.startswith("     Orbital Basis Set "):
        s.setdefault("basis", {})[r["_kind"]] = line.split()[-1]
    elif r["_kind"] and "Potential information for" in line:
        s.setdefault("potential", {})[r["_kind"]] = line.split()[-1]
    elif r["_kind"] and "U(eff)" in line and "[eV]" in line:
        s.setdefault("U_eV", {})[r["_kind"]] = fl(line.split()[-1])
    elif "Electronic temperature [K]:" in line:
        s["smearing_K"] = fl(line.split()[-1])
    elif re.match(r"\s+eps_scf:\s", line):
        s["eps_scf"] = fl(line.split()[-1])
    elif line.startswith(" OPT| Convergence limit for"):
        k = OPT_LIMIT.get(re.split(r"\s{2,}", line.split("limit for ", 1)[1])[0].strip())
        if k:
            s.setdefault("opt_limits", {})[k] = fl(line.split()[-1])
    elif line.startswith(" OPT| Optimization method"):
        s["optimizer"] = line.split()[-1]
    elif line.startswith("  Minimizer") and ":" in line:
        s["scf_solver"] = "OT/" + line.split(":")[1].strip()
    elif re.match(r"\s+Mixing method:", line):
        s["scf_solver"] = "diagonalization/" + line.split()[-1]
    elif line.startswith("https://doi.org/") or line.startswith(" https://doi.org/"):
        r["dois"].append(line.strip()[len("https://doi.org/"):])
    elif re.match(r"\s+- Atoms:\s+\d+", line):
        r["natoms"] = int(line.split()[-1])
    elif "SCF run converged in" in line or "outer SCF loop converged in" in line:
        r["_scf"] = True
    elif ("SCF run NOT converged" in line or "outer SCF loop FAILED" in line
          or "Leaving inner SCF loop after reaching" in line):
        r["_scf"] = False
        if "To continue the calculation regardless" in line:
            r["_aborted"] = True
    elif line.startswith("  Total energy:"):
        r["_last_total"], r["_last_total_line"] = fl(line.split()[-1]), n
    elif "Fermi energy:" in line:
        v = re.search(r"Fermi energy:\s+(" + NUM + r")\s*$", line)
        if v:
            r["fermi_eV"] = fl(v.group(1)) * HA_EV
    elif line.startswith(" MO|"):
        if "EIGENVALUES" in line:
            r["_kp"] = "K POINT" in line
            r["_spin"] = "알파" if "ALPHA" in line else "베타" if "BETA" in line else "전체"
            r["_uks"] |= r["_spin"] != "전체"
            if (not r["_kp"] or line.split()[-1] == "1") and r["_spin"] != "베타":   # 새 고유값 표 묶음의 시작
                r["_kev"] = {}
            if r["_kev"] is not None:
                r["_kev"].setdefault(r["_spin"], [])
        elif r["_kev"] is not None and r["_spin"] in r["_kev"] and (v := MO_ROW.match(line)):
            r["_kev"][r["_spin"]].append((fl(v.group(1)), fl(v.group(2))))
        elif "E(Fermi)" in line and line.rstrip().endswith("eV"):
            r["fermi_eV"] = fl(line.split()[-2])
            r["fermi_by_spin_eV"][r["_spin"]] = r["fermi_eV"]
        elif "Band gap" in line and line.rstrip().endswith("eV") and not r.get("_kp"):   # k점별 직접 갭은 전체 갭이 아니다
            r["gaps_eV"][r["_spin"]] = fl(line.split()[-2])
    elif "HOMO - LUMO gap [eV]" in line:
        v = re.search(r":\s*(" + NUM + r")\s*$", line)
        if v:
            r["_hlbuf"].append(fl(v.group(1)))                 # 스핀 분극이면 알파, 베타 두 줄이 이어서 나온다
    elif "Eigenvalues of the occupied subspace spin" in line:
        r["_otspin"] = int(line.split()[-1])
        r["_uks"] |= r["_otspin"] == 2
    elif line.startswith(" Fermi Energy [eV] :") and r["_otspin"]:
        r["_edge"].setdefault(r["_otspin"], [None, None])[0] = fl(line.split()[-1])   # OT: 찬 궤도 맨 위
    elif "Lowest Eigenvalues of the unoccupied subspace spin" in line:
        r["_otu"] = int(line.split()[-1])
    elif line.startswith(" ENERGY| Total FORCE_EVAL"):
        r["energy_Ha"], r["energy_line"] = fl(line.split()[-1]), n
        r["_escf"] = r["_scf"]
        r["n_energies"] += 1
        if r["_scf"] is False:
            r["n_scf_bad"] += 1
        r["_scf"] = None
    elif re.search(r"(GEOMETRY|CELL) OPTIMIZATION COMPLETED", line):
        r["_opt"] = "done"
    elif "MAXIMUM NUMBER OF OPTIMIZATION STEPS REACHED" in line:
        r["_opt"] = "max_steps"
    elif "The number of warnings for this run is" in line:
        r["warnings"] = int(line.split()[-1])
    elif "PROGRAM ENDED AT" in line:
        r["ended"] = line.split("ENDED AT")[1].strip()
    elif "[ABORT]" in line:
        r["_aborted"], r["_inab"] = True, True
        r["_abmsg"] = [line.split("[ABORT]", 1)[1]]


BOHR_A = 0.529177210903
XC_NAME = {"1 4 3 4 0 0": "PBE", "1 1 0 0 0 0": "LDA(PZ)", "7 12 9 7 0 0": "B3LYP", "9 14 28 13 0 0": "X3LYP"}
SPECIES = re.compile(r"\s+(\S+)\s+(\d+\.\d+)\s+(\d+\.\d+)\s+([A-Z][a-z]?)\s*\(\s*\d")
TAU = re.compile(r"\s+[\d*]+\s+(\S+)\s+tau\(\s*[\d*]+\)\s*=\s*\(\s*(" + NUM + r")\s+(" + NUM + r")\s+(" + NUM + r")")   # 원자 1만 개부터 번호 칸이 ****로 찍힌다
HUB = re.compile(r"\s+(U|J0|J|B|E2|E3)\((\S+?)-(\d[spdf](?:-\d[spdf])*)\)\s*=\s*(" + NUM + ")")
RY_KBAR = HA_EV / 2 * 1.602176634e-19 / (BOHR_A * 1e-10) ** 3 / 1e8   # Ry/bohr^3 → kbar (147105.08)
QE_OPT = (("bfgs converged in", "done"), ("Damped Dynamics: convergence achieved", "done"),
          ("FIRE: convergence achieved", "done"), ("convergence achieved, Efinal=", "done"),
          ("bfgs failed after", "failed"), ("history already reset at previous step: stopping", "failed"),
          ("The maximum number of steps has been reached", "max_steps"),
          ("Maximum number of iterations reached, stopping", "max_steps"))
QE_RUN = (("Band Structure Calculation", "nscf"), ("BFGS Geometry Optimization", "relax"),
          ("Damped Dynamics Calculation", "relax"), ("Minimization using the FIRE algorithm", "relax"),
          ("Wentzcovitch Damped Cell Dynamics Minimization", "vc-relax"),
          ("Parrinello-Rahman Damped Cell Dynamics Minimization", "vc-relax"),
          ("Beeman Damped Dynamics Minimization", "vc-relax"), ("Molecular Dynamics Calculation", "md"),
          ("Langevin Dynamics Calculation", "md"))


def num_after(line, sep="="):
    """sep 뒤 첫 숫자. sep이 없거나 숫자가 아니면(NaN, Infinity, *****) None."""
    m = re.search(NUM, line.split(sep, 1)[1]) if sep in line else None
    return fl(m.group(0)) if m else None


def qe_press(r, h):
    """셀 최적화의 목표 압력(kbar) = (H − E) / V. E는 앞선 '!' 에너지, V는 그 에너지를 계산한 셀 부피."""
    e, v = r.get("_eRy"), r.get("_evol")
    if None not in (h, e, v) and v > 0:
        r["_press"] = (h - e) / v * RY_KBAR


def qe_block(r, line):
    """여러 줄 표. 처리했으면 True."""
    s, blk = r["settings"], r["_blk"]
    if not line.strip():
        r["_blk"] = None
        return True
    p = line.split()
    if blk == "species" and (m := SPECIES.match(line)):
        r["_qsp"][m.group(1)] = (fl(m.group(2)), m.group(4))
    elif blk == "mag" and len(p) == 2 and re.fullmatch(NUM, p[1]):
        s.setdefault("start_mag", {})[p[0]] = fl(p[1])
    elif blk == "tau" and (m := TAU.match(line)):
        r["_xyz"].append((m.group(1), None, [fl(x) for x in m.group(2, 3, 4)], 1.0))
    elif blk == "hubtab" and len(p) >= 5 and re.fullmatch(NUM, p[2]):
        if fl(p[2]):
            s.setdefault("U_eV", {})[p[0]] = fl(p[2])
        if fl(p[4]):                                            # 옛 표의 J0 칸은 Dudarev J0이다(J가 아님)
            r.setdefault("_hubx", {}).setdefault(p[0], {})["J0"] = fl(p[4])
    elif blk == "pos" and len(p) >= 4 and re.match(r"[A-Za-z]", p[0]):
        r["_fixed"] += len(p) >= 7 and "0" in p[4:7]
    else:
        r["_blk"] = None
        return False
    return True


SMEAR_NAME = {"gaussian": "Gaussian", "methfessel-paxton": "Methfessel-Paxton", "marzari-vanderbilt": "Marzari-Vanderbilt",
              "fermi-dirac": "Fermi-Dirac", "cold": "Marzari-Vanderbilt", "m-p": "Methfessel-Paxton"}
BFGS_MARK = re.compile(r"number of bfgs steps|End of BFGS Geometry Optimization|Energy error\s+=|bfgs converged in|"
                       r"bfgs failed after|Entering FIRE :|End of FIRE minimization|"
                       r"FIRE: convergence achieved|Damped Dynamics: convergence achieved")
TS_MBD = "TS-vdW 또는 MBD(출력으로 구분 못함)"
KPT = re.compile(r"\s+k\(\s*\d+\) = \(\s*(" + NUM + r")\s*(" + NUM + r")\s*(" + NUM + r")\), wk =\s*(" + NUM + ")")


def qe_line(r, line, n):
    """QE 출력 한 줄. 뜻밖의 형식 때문에 scan 전체가 멈추지 않게, 읽다 실패한 줄은 적어 두고 넘어간다."""
    try:
        qe_read(r, line, n)
    except (ValueError, IndexError, AttributeError, TypeError, KeyError, ZeroDivisionError):
        r.setdefault("_unread", []).append(n)


def qe_read(r, line, n):
    s = r["settings"]
    if r["_ppnext"] and line.strip():                           # PseudoPot. # 줄 다음 줄이 파일 경로다
        r["_pp"][r["_ppnext"][0]] = (r["_ppnext"][1], os.path.basename(line.strip()))
        r["_ppnext"] = None
        return
    if r["_blk"] and qe_block(r, line):
        return
    if r["_xcnext"]:
        r["_xcnext"] = False
        if (m := re.fullmatch(r"\s+\(([\d\s]+)\)\s*", line)):
            s["xc_id"] = " ".join(m.group(1).split()[:6])
            return
    if "atomic species   valence    mass" in line:
        r["_blk"] = "species"
    elif "atomic species   magnetization" in line:
        r["_blk"] = "mag"
    elif "positions (alat units)" in line and not r["_xyz"]:
        r["_blk"] = "tau"
    elif re.search(r"atomic species\s+L\s+U\s+alpha\s+J0", line):
        r["_blk"] = "hubtab"
    elif line.startswith("ATOMIC_POSITIONS") and r["_fixed"] is None:
        r["_blk"], r["_fixed"] = "pos", 0
    elif "number of atoms/cell" in line:
        r["natoms"] = int(line.split("=")[1])
    elif "lattice parameter (alat)" in line:
        r["_alat"] = num_after(line)
    elif re.search(r"unit-cell volume\s*=", line):               # 처음 셀과 셀 최적화의 새 셀(압력 계산용)
        r["_vol"] = num_after(line)
    elif line.startswith("     Reading input from "):
        r["_qin"] = line.split("Reading input from", 1)[1].strip()
    elif re.match(r"\s+a\([123]\) = \(", line) and len(r["_axes"]) < 3:
        r["_axes"].append([fl(x) for x in re.findall(NUM, line.split("=", 1)[1])[:3]])
    elif re.match(r"\s+b\([123]\) = \(", line) and len(r.setdefault("_baxes", [])) < 3:   # 역격자(2π/alat)
        r["_baxes"].append([fl(x) for x in re.findall(NUM, line.split("=", 1)[1])[:3]])
    elif "number of electrons" in line and "=" in line:
        r["_nelec"] = num_after(line)
        if (m := re.search(r"\(up:\s*(" + NUM + r"),\s*down:\s*(" + NUM + r")\)", line)):
            r["_updw"] = (fl(m.group(1)), fl(m.group(2)))      # tot_magnetization 등으로 자화를 고정했다
    elif "Exchange-correlation" in line and "=" in line:
        s["functional"] = re.sub(r"[\s-]+", " ", line.split("=", 1)[1].split("(")[0]).strip()
        m = re.search(r"\(([\d\s]+)\)", line)
        if m:
            s["xc_id"] = " ".join(m.group(1).split()[:6])
        r["_xcnext"] = not m
    elif "EXX-fraction" in line:
        s["hf_fraction"] = num_after(line)
    elif re.match(r"\s+kinetic-energy cutoff\s+=", line):
        s["ecutwfc_Ry"] = num_after(line)
    elif "A smooth kinetic-energy cutoff is imposed at" in line:  # qcutz > 0: 운동 에너지 함수를 바꾼다
        r["_qcutz"] = [num_after(line, "imposed at")]
    elif r.get("_qcutz") and re.match(r"\s+(?:height|width) of the smooth step-function", line):
        r["_qcutz"].append(num_after(line))
    elif "cutoff for Fock operator" in line:
        s["ecutfock_Ry"] = num_after(line)
    elif "EXX: q-point mesh:" in line:
        s["exx_qmesh"] = "x".join(line.split(":")[-1].split())
    elif "EXX: grid of k+q points same as grid of k-points" in line:   # k+q점이 하나뿐이다: q 격자는 1x1x1
        s.setdefault("exx_qmesh", "1x1x1")
    elif (m := re.search(r"EXX: setup a grid of (\d+) q-points centered on each k-point", line)):
        s.setdefault("exx_qmesh", f"k+q점 {m.group(1)}개(q 격자는 출력에 없음)")   # 옛 버전은 격자 줄이 없다
    elif "energy convergence thresh." in line:                  # relax·vc-relax는 0보다 크고 md·vc-md는 0이다
        r["_epse"] = num_after(line)
    elif "charge density cutoff" in line:
        s["ecutrho_Ry"] = num_after(line)
    elif "convergence threshold" in line and "conv_thr_Ry" not in s:
        s["conv_thr_Ry"] = r["_thr"] = num_after(line)
    elif "new conv_thr" in line:
        r["_thr"] = num_after(line)
    elif "estimated scf accuracy" in line:
        if (v := num_after(line, "<")) is None:                 # NaN·Infinity: SCF가 발산했다
            r["_nan"] = r.get("_nan") or n
        else:
            r["_acc"] = v
    elif re.match(r"\s*(\d+) Sym\. Ops\.", line) or line.strip() == "No symmetry found":
        if "_nsym" not in r:                                    # 처음 것만(셀 최적화 끝의 scf는 다시 적는다)
            m = re.match(r"\s*(\d+)", line)
            r["_nsym"] = int(m.group(1)) if m else 1
    elif "number of k points=" in line:
        s["n_kpoints"] = int(re.search(r"=\s*(\d+)", line).group(1))   # 대칭으로 줄인 수라 격자 비교에 쓰지 않는다
        if "_kexp" not in r:                                    # 처음 목록만 쓴다(셀 최적화 끝의 scf는 셀이 다르다)
            r["_kexp"], r["_klist"] = s["n_kpoints"], []
        m = re.search(r"(\S+) smearing.*?width \(Ry\)=\s*(" + NUM + ")", line)
        if m:                                                   # 버전마다 대소문자가 다르다(gaussian/Gaussian)
            s["smearing"] = f"{SMEAR_NAME.get(m.group(1).lower(), m.group(1))} smearing {fl(m.group(2)):g} Ry"
        elif "(tetrahedron method)" in line:
            s["smearing"] = f"사면체법({r.get('_tetra', 'Blöchl')})"
        elif "smearing" not in line:
            s["smearing"] = "고정 점유"
    elif (m := KPT.match(line)) and len(r.get("_klist") or ()) < (r.get("_kexp") or 0):
        r["_klist"].append(([fl(x) for x in m.group(1, 2, 3)], fl(m.group(4))))   # 데카르트(2π/alat) 목록이 먼저 나온다
    elif "[opt_tetra]" in line and "tetrahedron method is used" in line:
        r["_tetra"] = "linear" if "Linear" in line else "optimized"
    elif re.match(r"\s+(?:Noncollinear|Non magnetic) calculation with(?:out)? spin-orbit", line):
        s["spin_treatment"] = "비자성(스피너)" if "Non magnetic" in line else "비공선 스핀"
        if "without" not in line:
            s["spin_orbit"] = "스핀-궤도 결합"
    elif "Starting magnetic structure" in line:
        s["spin_treatment"] = "스핀 분극(공선)"
    elif "Dispersion (Grimme-D2)" in line:
        s["dispersion"] = "DFT-D2"
    elif "DFT-D3" in line or "Grimme-D3" in line:
        s["dispersion"] = "DFT-D3"
    elif "XDM dispersion" in line:
        s["dispersion"] = "XDM"
    elif re.search(r"\bMBD\b", line):
        s["dispersion"] = "MBD"
    elif "Dispersion T-S Correction" in line and s.get("dispersion") != "MBD":
        s["dispersion"] = "TS-vdW"                              # 옛 버전은 TS만 이 이름으로 적는다
    elif "TS-vdW initialization" in line and s.get("dispersion") not in ("MBD", "TS-vdW"):
        s["dispersion"] = TS_MBD                                # 새 버전은 TS와 MBD가 같은 문구를 쓴다
    elif "PseudoPot. #" in line:
        m = re.search(r"#\s*(\d+)\s+for\s+(\S+)\s+read from file:?\s*(\S*)", line)
        if m and m.group(3):
            r["_pp"][int(m.group(1))] = (m.group(2), os.path.basename(m.group(3)))
        elif m:
            r["_ppnext"] = (int(m.group(1)), m.group(2))
    elif "Using Berry phase electric field" in line:
        s["efield_berry"] = "Berry 위상"
    elif "efield_berry" in s and re.match(r"\s+(?:Direction :|Intensity \(Ry a\.u\.\) :)", line):
        s["efield_berry"] += ", " + ("방향 " + line.split(":")[1].strip() if "Direction" in line
                                     else f"{fl(line.split(':')[1]):g} Ry a.u.")
    elif "Adding external electric field" in line:
        r["_tef"] = r["_tef"] or ["톱니 퍼텐셜"]
    elif "Computed dipole along edir" in line:
        x = "쌍극자 보정(edir " + re.search(r"edir\(\s*(\d)", line).group(1) + ")"
        r["_tef"] += [] if x in r["_tef"] else [x]
    elif "E field amplitude [Ha a.u.]" in line:
        x = f"진폭 {fl(line.split(':')[1]):g} Ha a.u."
        r["_tef"] += [] if x in r["_tef"] else [x]
    elif "The code is running with the 2D cutoff" in line:
        s["isolated"] = "2D 쿨롱 절단"
    elif "Assuming isolated system, Martyna-Tuckerman" in line:
        s["isolated"] = "Martyna-Tuckerman"
    elif "MAKOV-PAYNE CORRECTION" in line:                       # 보정값을 따로 출력할 뿐 '!' 에너지는 그대로다
        s["makov_payne"] = "Makov-Payne(장부 에너지는 보정 전 값)"
    elif line.startswith("!") and "Makov-Payne energy" in line:
        if (v := num_after(line)) is not None:
            r["_mp"] = (v if line.rstrip().endswith("Ha") else v / 2, n)
    elif "Effective Screening Medium Method" in line:
        s["isolated"] = "ESM"
    elif s.get("isolated") == "ESM" and "Boundary Conditions:" in line:
        s["isolated"] = "ESM " + line.split(":", 1)[1].strip()
    elif "gate field correction" in line:
        s["gate"] = "게이트"
    elif "Grand-Canonical SCF is activated" in line:
        s["gcscf"] = "GC-SCF"
    elif "gcscf" in s and "Target Fermi Energy" in line:
        s["gcscf"] = f"GC-SCF, 목표 페르미 준위 {fl(line.split('=')[1].split()[0]):g} eV"
    elif re.search(r"FCP (?:Dynamics|Relaxation) is activated", line):
        s["fcp"] = "FCP"
    elif "fcp" in s and "Target Fermi Energy" in line and line.rstrip().endswith("Ry"):
        s["fcp"] = f"FCP, 목표 페르미 준위 {round(num_after(line) * RY_EV, 6):g} eV"   # FCP는 Ry, GC-SCF는 eV로 적는다
    elif "External forces energy" in line:                      # 외력이 한 일이 '!' 에너지에 들어간다
        s["external_forces"] = "ATOMIC_FORCES 외력"
        r["_eext"] = (num_after(line), n)
    elif re.match(r"\s+lambda\s+=", line):
        r["_lam"] = num_after(line)
    elif "constraint energy (Ry)" in line:                      # 원자 모멘트(i_cons 1)와 방향(2)이 같은 줄을 쓴다
        r["_conse"] = num_after(line)
    elif re.match(r"\s+constrained moment :", line):            # report_mag: 원자마다 목표 모멘트
        r["_cons"] = "원자 자기 모멘트"
        x = " ".join(f"{round(fl(v), 3) + 0.0:g}" for v in re.findall(NUM, line.split(":", 1)[1])[:3])
        r.setdefault("_ctgt", []).extend([] if x in r["_ctgt"] else [x])
    elif re.match(r"\s+constrained theta \[deg\] :", line):
        r["_cons"] = "원자 자화 방향"
        x = f"극각 {round(num_after(line, ':'), 2) + 0.0:g}°"
        r.setdefault("_ctgt", []).extend([] if x in r["_ctgt"] else [x])
    elif (m := re.match(r"\s+atom\s+\d+ \(R=.*charge=.*magn=.*constr=\s*(" + NUM + ")", line)):
        x = f"{round(fl(m.group(1)), 3) + 0.0:g}"               # 공선 스핀의 원자 모멘트 구속(B_field도 이 칸을 쓴다)
        r.setdefault("_ctgtc", []).extend([] if x in r["_ctgtc"] else [x])
    elif "Constraint on the polar angle of the magnetization" in line:
        r["_cons"] = "총 자화 극각"
    elif r.get("_cons") == "총 자화 극각" and re.match(r"\s+theta \(target\):", line):
        x = f"극각 {round(fl(re.findall(NUM, line)[-1]), 2) + 0.0:g}°"
        r["_ctgt"] = [x]
    elif r.get("_cons") == "총 자화 극각" and re.match(r"\s+E_constraint:", line):
        r["_conse"], r["_lam"] = num_after(line, ":"), num_after(line, "lambda:")
    elif re.match(r"\s+Magnetic field\s+=", line):
        r["_bfld"] = " ".join(f"{fl(x):g}" for x in re.findall(NUM, line.split("=", 1)[1])[:3])
    elif "Simplified LDA+U calculation" in line or "(Dudarev formulation)" in line:
        r["_umeth"] = "U+V" if "U+V" in line else "Dudarev"
    elif "Full LDA+U calculation" in line or "(Liechtenstein formulation)" in line:
        r["_umeth"] = "Liechtenstein"
    elif "Reading Hubbard V parameters" in line or "lda_plus_u_kind = 2" in line:
        r["_umeth"], s["hubbard_V"] = "U+V", True
    elif "Orbital-resolved Hubbard parameters" in line:
        s["hubbard_orbital_resolved"] = True
    elif (m := HUB.match(line)):
        lab, orb = m.group(2), m.group(3)
        first = r["_uorb"].setdefault(lab, orb)
        if m.group(1) in ("U", "J") and abs(fl(m.group(4))) >= 1e-4:
            key = "U_eV" if m.group(1) == "U" else "J_eV"
            s.setdefault(key, {})[lab if orb == first else f"{lab}-{orb}"] = fl(m.group(4))
        elif abs(fl(m.group(4))) >= 1e-4:                       # J0(Dudarev), B·E2·E3(Liechtenstein)
            r.setdefault("_hubx", {}).setdefault(lab, {})[m.group(1)] = fl(m.group(4))
    elif re.match(r"\s*U\(\s*\d+\)\s*=", line):
        for k, i, v in re.findall(r"([UJB])\(\s*(\d+)\)\s*=\s*(" + NUM + ")", line):
            r["_qU_idx"].setdefault(k, {})[int(i)] = fl(v)
    elif "Hubbard projectors:" in line:
        r["_uproj"] = line.split(":", 1)[1].strip()
    elif re.search(r"Atomic wfc used for (?:LDA\+U|Hubbard) [Pp]rojector", line) and not r["_uproj"]:
        r["_uproj"] = "atomic" if "NOT" in line else "ortho-atomic"
    elif "Entering Dynamics;" in line:                         # 셀 동역학(vcsmd). 최적화인지 MD인지는 끝에서 정한다
        r["_dyn"] = "cell"
    elif re.match(r"\s+Entering Dynamics:", line):              # 셀 고정 감쇠 relax·MD. 다시 시작하면 머리 문구가 없다
        r["_dyn"] = r.get("_dyn") or "ions"
    elif r.get("_dyn") == "ions" and re.match(r"\s+time\s+=\s*" + NUM + r"\s+pico-seconds", line):
        r["_dyn"] = "md"                                        # Verlet MD만 단계마다 시간을 적는다
    elif re.search(r"enthalpy\s+new\s*=|Final enthalpy", line):
        if r["run_type"] == "relax":
            r["run_type"] = "vc-relax"                          # 셀 부피·CELL_PARAMETERS 는 셀 고정 relax에도 나온다
        qe_press(r, num_after(line))
    elif (m := re.match(r"\s+Ekin =\s*(" + NUM + r") Ry.*Etot =\s*(" + NUM + ")", line)):
        qe_press(r, fl(m.group(2)) - fl(m.group(1)))            # vcsmd: Etot − Ekin = E + PV
    elif any(k in line for k, _ in QE_RUN) and "End of" not in line:
        r["run_type"] = next(v for k, v in QE_RUN if k in line)
    elif "EXX: now go back to refine" in line:
        r["_exxgo"] = True
    elif "Calculation (EXX) stopped" in line:
        r["_exxstop"] = True
    elif "convergence has been achieved in" in line or "EXX self-consistency reached" in line:
        r["_scf"] = True
        if (r["_acc"] is not None and r["_thr"] and "hf_fraction" not in s and "EXX" not in line
                and r["_acc"] > 2 * r["_thr"]):                 # scf_must_converge=.false. 는 미수렴에도 이 문구를 쓴다
            r["_scf"] = False
            r["n_scf_bad"] += 1
            r["_forced"].append(f"{r['_acc']:g} > {r['_thr']:g} Ry")
    elif "convergence NOT achieved after" in line:
        r["_scf"] = False
        r["n_scf_bad"] += 1
    elif line.startswith("!") and "total energy" in line:
        if (v := num_after(line)) is None:                      # NaN·Infinity: SCF가 발산했다
            r["_nan"] = r.get("_nan") or n
            return
        r["energy_Ha"], r["energy_line"] = v / 2, n
        r["_eRy"], r["_evol"] = v, r.get("_vol")
        r["_bang2"] = line.startswith("!!")                     # 하이브리드는 EXX까지 수렴한 값만 !! 로 적는다
        r["n_energies"] += 1
        r["_escf"] = None                                       # QE는 수렴 문구가 에너지 뒤에 나온다
    elif re.match(r"\s+total energy\s+=", line):
        if (v := num_after(line)) is None:
            r["_nan"] = r.get("_nan") or n
        else:
            r["_last_total"], r["_last_total_line"] = v / 2, n
    elif "the Fermi energy is" in line:
        r["fermi_eV"] = fl(re.search(r"is\s+(" + NUM + ")", line).group(1))
    elif "the spin up/dw Fermi energies are" in line:
        up, dw = re.findall(NUM, line.split("are", 1)[1])[:2]
        r["fermi_by_spin_eV"] = {"알파": fl(up), "베타": fl(dw)}
    elif "highest occupied, lowest unoccupied level" in line:
        a, b = re.findall(NUM, line.split(":")[1])[:2]
        r["gaps_eV"]["전체"] = round(fl(b) - fl(a), 6)
    elif any(k in line for k, _ in QE_OPT):
        r["_opt"] = next(v for k, v in QE_OPT if k in line)
    elif "JOB DONE." in line:
        r["ended"] = "JOB DONE"
    if r["run_type"] is None and BFGS_MARK.search(line):        # 다시 시작한 relax는 머리 문구가 없다
        r["run_type"] = "relax"
    if r["_scf"] is not None and r["energy_line"] and r["_escf"] is None:
        r["_escf"] = r["_scf"]
        r["_scf"] = None


def qe_finish(r):
    """QE 출력의 표를 원자·전하·셀·U로 정리한다."""
    s, sp = r["settings"], r["_qsp"]
    scale = (r["_alat"] or 0) * BOHR_A
    r["_xyz"] = [(lab, sp[lab][1] if lab in sp else element_of(lab), [x * scale for x in xyz] if scale else xyz, 1.0)
                 for lab, _, xyz, _ in r["_xyz"]]
    if r["_nelec"] is not None and r["_xyz"] and all(lab in sp for lab, *_ in r["_xyz"]):
        s["charge"] = round(sum(sp[lab][0] for lab, *_ in r["_xyz"]) - r["_nelec"], 4) + 0.0
    if scale and len(r["_axes"]) == 3:
        s["cell_A"] = {k: round(scale * sum(x * x for x in v) ** 0.5, 4) for k, v in zip("abc", r["_axes"])}
    r["kind_element"] = {lab: v[1] for lab, v in sp.items()}
    order = list(sp)
    for i, (el, f) in sorted(r["_pp"].items()):                # PseudoPot. # n 은 n번째 종이다(Fe1, Fe2 ...)
        s.setdefault("potential", {})[order[i - 1] if 0 < i <= len(order) else el] = f
    if r["_tef"]:
        s["tefield"] = ", ".join(r["_tef"])
    if s.get("efield_berry", "").endswith(", 0 Ry a.u."):        # 세기가 0이면 전기장이 없는 계산과 같다
        del s["efield_berry"]
    for key, tab in (("U_eV", r["_qU_idx"].get("U", {})), ("J_eV", r["_qU_idx"].get("J", {}))):
        for i, v in tab.items():                                # 'U(  2) =' 는 종 번호로 나온다
            if abs(v) >= 1e-4 and 0 < i <= len(order) and order[i - 1] not in s.get(key, {}):
                s.setdefault(key, {})[order[i - 1]] = v
    if s.get("U_eV") or s.get("hubbard_V"):
        s["plus_u_method"] = "/".join(x for x in (r["_umeth"], r["_uproj"]) if x) or "읽지 못함"
    if "xc_id" in s:
        s["functional"] = XC_NAME.get(s["xc_id"], s.get("functional"))
    if r["_fixed"] is not None:
        s["fixed_atoms"] = r["_fixed"]
    for i, v in r["_qU_idx"].get("B", {}).items():             # 옛 Liechtenstein 줄의 B(  1) =
        if abs(v) >= 1e-4 and 0 < i <= len(order):
            r.setdefault("_hubx", {}).setdefault(order[i - 1], {})["B"] = v
    j0, bx = {}, {}
    for lab in set(r.get("_hubx", {})) | {k for k in s.get("U_eV", {}) if k in sp}:
        d, el = r.get("_hubx", {}).get(lab, {}), sp[lab][1] if lab in sp else element_of(lab)
        j0.setdefault(el, set()).add(d.get("J0", 0.0))         # J0는 U를 건 종마다 본다(없으면 0)
        if (x := ", ".join(f"{k} {d[k]:g}" for k in ("B", "E2", "E3") if k in d)):
            bx.setdefault(el, set()).add(x)
    if any(v != {0.0} for v in j0.values()):                   # J0는 J와 다른 항이라 따로 적는다(원소별)
        s["J0_eV"] = {el: next(iter(v)) if len(v) == 1 else " · ".join(f"{x:g}" for x in sorted(v))
                      for el, v in sorted(j0.items())}
    if bx:
        s["hubbard_BE_eV"] = {el: " · ".join(sorted(v)) for el, v in sorted(bx.items())}
    if r.get("_qcutz"):
        q = zip(("ecfixed", "qcutz", "q2sigma"), r["_qcutz"])
        s["modified_ekin"] = ", ".join(f"{k} {v:g} Ry" for k, v in q if v is not None)
    if "n_kpoints" in s and "spin_treatment" not in s:          # 요약을 읽었는데 스핀 문구가 없다
        s["spin_treatment"] = "스핀 비편극"
    if r.get("_updw") and s.get("spin_treatment") == "스핀 분극(공선)":
        s["spin_treatment"] += f", 총 자화 {r['_updw'][0] - r['_updw'][1]:g} 고정"
    what = r.get("_cons")
    if what is None and r.get("_conse") is not None:            # 목표 줄이 없으면 공선 스핀일 때만 원자 모멘트로 안다
        what = "원자 자기 모멘트" if s.get("spin_treatment", "").startswith("스핀 분극") else "원자 자기 모멘트 또는 방향(구분 못함)"
    if what is None and r.get("_lam") is not None:
        what = "총 자화" if r.get("_bfld") else "자화"
    if what:
        tg = r.get("_ctgt") or (r.get("_ctgtc") if r.get("_conse") is not None else None)
        s["mag_constraint"] = (f"{what} 구속" + (f"(목표 {'; '.join(tg)})" if tg else "")
                               + (f", λ = {r['_lam']:g} Ry" if r.get("_lam") is not None else ""))
    elif r.get("_bfld"):                                        # λ 없이 자기장만 있으면 입력의 B_field다
        s["bfield"] = f"외부 자기장 ({r['_bfld']}) Ry"
    if r.get("_press") is not None and abs(r["_press"]) >= 0.05:  # 0 kbar는 적지 않는다(셀 고정 계산과 같은 조건)
        s["press_kbar"] = round(r["_press"], 1) + 0.0
    if "fcp" in s or "gcscf" in s:                              # 전자 수가 계산 중에 바뀐다: 전하를 비교하지 않는다
        s["charge"] = None
    x = qe_input(r)                                             # 비교용(설정 표에는 넣지 않는다): 입력·k점 목록·외력·구속
    kl, bx = r.get("_klist") or [], r.get("_baxes") or []
    if kl and len(kl) == r.get("_kexp") and len(bx) == 3 and len(kl) <= 3000:
        x["k_list_sig"] = qe_ksig(kl, bx)
    if len(bx) == 3 and r.get("_nsym"):                         # 입력과 출력이 맞는지 볼 때 쓴다(격자·대칭이 같은가)
        x["k_cell"] = [[round(v, 4) + 0.0 for v in b] for b in bx] + [r["_nsym"]]
    if x.get("input_file") and r.get("_kexp"):                  # 처음 k점 수(셀 최적화 끝의 scf 것이 아니다)
        x["k_n"] = r["_kexp"]
    if r.get("_eext") and r["_eext"][0] is not None:
        x["ext_work_Ry"] = r["_eext"][0]
    if r.get("_conse") is not None and "mag_constraint" in s:
        x["cons_Ry"] = r["_conse"]
    if x:
        r["qe_extra"] = x
    if r["run_type"] is None and r.get("_dyn"):                 # 다시 시작한 감쇠·셀 동역학은 머리 문구가 없다
        e = r.get("_epse")                                      # 최적화는 수렴 기준이 0보다 크고 MD는 0이다
        if r["_dyn"] == "cell":
            r["run_type"] = "vc-relax" if e else "vc-md"
        elif e is not None:
            r["run_type"] = "relax" if e else "md"
        else:                                                   # 옛 버전: Verlet MD만 단계마다 시간을 적는다
            r["run_type"] = "md" if r["_dyn"] == "md" else "relax"


def qe_input(r):
    """출력 옆 입력에서 K_POINTS와 ATOMIC_FORCES를 읽는다. nat·ecutwfc가 출력과 같아야 같은 계산의 입력으로 본다."""
    out = Path(r["file"])
    name = r.get("_qin") or ""
    cand = [] if name in ("", "standard input") else [p for p in (Path(name),) if p.is_absolute()] + [
        out.parent / Path(name).name]                           # 상대 이름은 출력 폴더 기준으로만 찾는다
    for p in cand + [out.with_suffix(".in"), out.with_suffix(".pwi")]:
        try:
            if not os.path.isfile(p) or p.resolve() == out.resolve():
                continue
            txt = re.sub(r"[!#].*", "", p.read_text(encoding="utf-8", errors="replace"))
            newer = os.path.getmtime(p) > os.path.getmtime(out) + 1
        except OSError:
            continue
        nat = re.search(r"\bnat\s*=\s*(\d+)", txt, re.I)
        ec = re.search(r"\becutwfc\s*=\s*(" + NUM + ")", txt, re.I)
        if not (nat and ec and int(nat.group(1)) == r["natoms"]
                and abs(fl(ec.group(1)) - (r["settings"].get("ecutwfc_Ry") or -1)) < 1e-3):
            continue
        if newer:
            r["_qin_new"] = p.name
            return {}
        return dict(qe_cards(txt, r["natoms"]), input_file=str(p.resolve()))   # 같은 입력을 읽은 출력끼리 견준다
    return {}


def qe_cards(txt, nat):
    """입력의 K_POINTS(보일 글과 비교용 지문)와 ATOMIC_FORCES(지문)."""
    sig = lambda x: hashlib.sha1(x.encode()).hexdigest()[:12]
    num = lambda xs: all(re.fullmatch(NUM, v) for v in xs)
    x = {}
    m = re.search(r"^\s*K_POINTS\b[ \t]*[{(]?[ \t]*(\w*)", txt, re.I | re.M)
    if m:
        opt, rest = (m.group(1) or "tpiba").lower(), txt[m.end():].split("\n", 1)[-1].split()
        if opt == "gamma":
            x["k_input"], x["k_input_sig"] = "Γ점(gamma)", "gamma:"
        elif opt == "automatic" and len(rest) >= 6 and all(v.isdigit() for v in rest[:6]):
            x["k_input"] = "x".join(rest[:3]) + ("" if rest[3:6] == ["0", "0", "0"] else f", 이동 {' '.join(rest[3:6])}")
            x["k_input_sig"] = "automatic:" + sig(" ".join(str(int(v)) for v in rest[:6]))
        elif rest and rest[0].isdigit():
            n, v = int(rest[0]), rest[1:1 + 4 * int(rest[0])]
            x["k_input"] = f"{n}점 목록({opt})"
            if len(v) == 4 * n and num(v):                      # 점 수가 같아도 목록 내용으로 비교한다
                x["k_input_sig"] = f"{opt}:" + sig(" ".join(f"{fl(a):.6g}" for a in v))   # 적는 방식:내용
    m = re.search(r"^\s*ATOMIC_FORCES\b.*$", txt, re.I | re.M)
    if m and nat:
        v = [ln.split()[1:4] for ln in txt[m.end():].strip().splitlines()[:nat]]
        if len(v) == nat and all(len(a) == 3 and num(a) for a in v):
            x["forces_sig"] = sig(" ".join(f"{fl(a):.6g}" for b in v for a in b))
    return x


def qe_ksig(kl, bx):
    """대칭으로 줄인 k점 목록의 지문. 점마다 가장 짧은 k+G의 길이와 무게만 쓴다.
    같은 격자를 다르게 적은 목록(automatic·crystal·tpiba)은 회전·역격자 이동으로 겹쳐 같은 지문이 된다."""
    rg = range(-2, 3)
    gs = [[a * bx[0][j] + b * bx[1][j] + c * bx[2][j] for j in range(3)] for a in rg for b in rg for c in rg]
    tot = sum(w for _, w in kl) or 1.0
    key = sorted((round(min(sum((k[j] + g[j]) ** 2 for j in range(3)) for g in gs), 4) + 0.0, round(w / tot, 5) + 0.0)
                 for k, w in kl)
    lat = [[round(v, 4) + 0.0 for v in b] for b in bx]
    return hashlib.sha1(json.dumps([lat, key]).encode()).hexdigest()[:12]


def qe_checks(r, reasons, notes):
    """QE만 보는 것: SCF 발산(NaN), 읽지 못한 줄, 압력·Makov-Payne·FCP 메모. 상태를 돌려준다."""
    status, s = "usable", r["settings"]
    if r.get("_nan"):
        status = "unusable"
        reasons.append(f"SCF 발산(에너지나 scf 정확도가 숫자가 아니다: NaN 등, {r['_nan']}행)")
    if r.get("_unread"):
        status = worst(status, "check")
        bad = r["_unread"]
        reasons.append(f"읽지 못한 줄이 있다({', '.join(map(str, bad[:5]))}{' 등' if len(bad) > 5 else ''}행). "
                       "그 줄을 직접 확인")
    if s.get("press_kbar"):
        notes.append(f"목표 압력 {s['press_kbar']:g} kbar(엔탈피에서 구함). 장부 에너지는 E이고 엔탈피 H = E + PV가 아니다")
    mp = r.get("_mp")
    if mp and r["energy_Ha"] is not None and mp[1] > (r["energy_line"] or 0) and abs(mp[0] - r["energy_Ha"]) > 5e-7:
        notes.append(f"장부 에너지는 Makov-Payne 보정 전 '!' 값이다. 보정한 값은 {mp[1]}행 {mp[0]:.8f} Ha")
    if "fcp" in s or "gcscf" in s:
        notes.append("FCP·GC-SCF는 계산 중 전자 수가 바뀐다. 전하는 비교하지 않는다")
    if r.get("_qin_new"):
        notes.append(f"입력 {r['_qin_new']}이(가) 출력보다 나중에 바뀌어 입력의 K_POINTS·ATOMIC_FORCES를 읽지 않았다")
    x = r.get("qe_extra", {})
    if "ext_work_Ry" in x:
        notes.append(f"'!' 에너지에 외력(ATOMIC_FORCES)이 한 일이 들어 있다(External forces energy {x['ext_work_Ry']:.8f} Ry, "
                     f"{r['_eext'][1]}행)")
    if "mag_constraint" in s:
        notes.append(f"{s['mag_constraint']}. QE는 구속 에너지" + (f"({x['cons_Ry']:g} Ry)" if "cons_Ry" in x else "")
                     + "를 '!' 에너지에 더하지 않는다. 구속한 상태의 에너지다")
    return status


def qe_compare(rs, reasons, notes):
    """derive에서 QE 계산끼리 따로 견줄 것: k점, 외력, 자화 구속, 목표 압력. 상태를 돌려준다."""
    status, qs = "usable", [r for _, r in rs if r["code"] == "QE"]
    xs = [r.get("qe_extra", {}) for r in qs]
    one = lambda k: None not in (v := [x.get(k) for x in xs]) and len(set(v)) == 1
    shared, grp = False, {}                                     # 같은 입력 파일을 읽은 출력은 구조와 k점이 같아야 한다
    for r, x in zip(qs, xs):
        if x.get("input_file"):
            grp.setdefault(x["input_file"], []).append((r, x))
    for path, g in grp.items():
        if len(g) < 2:
            continue
        what, det, vals = [], [], []
        for lab, get in (("k점 수", lambda x: x.get("k_n")),
                         ("대칭 연산 수", lambda x: x["k_cell"][3] if x.get("k_cell") else None),
                         ("격자", lambda x: x["k_cell"][:3] if x.get("k_cell") else None),
                         ("k점 목록", lambda x: x.get("k_list_sig"))):
            v = [get(x) for _, x in g]
            if None not in v and any(a != v[0] for a in v):
                what.append(lab)
                vals.append(v)
                if lab in ("k점 수", "대칭 연산 수"):
                    det.append(f"{lab} " + " / ".join(f"{r['id']} {a}개" for (r, _), a in zip(g, v)))
        vs = [r.get("version") for r, _ in g]                   # QE 버전에 따라 분수 병진 대칭을 달리 찾는다
        ver = " / ".join(dict.fromkeys(vs)) if None not in vs and len(set(vs)) > 1 else ""
        same = [(i, j) for i in range(len(g)) for j in range(i + 1, len(g))   # 버전이 같은데 다른 쌍은 버전 탓이 아니다
                if ver and vs[i] == vs[j] and any(v[i] != v[j] for v in vals)]
        pin = "; ".join(f"{g[i][0]['id']}·{g[j][0]['id']} {vs[i]}" for i, j in same[:3]) + (" 등" if len(same) > 3 else "")
        head = f"같은 입력 파일({Path(path).name})을 읽은 {', '.join(r['id'] for r, _ in g)}의 출력에서 "
        if (what == ["대칭 연산 수"] and ver and not same
                and all(x.get("k_n") and x.get("k_list_sig") and x.get("k_cell") for _, x in g)):
            notes.append(head + f"대칭 연산 수만 다르다({det[0][len('대칭 연산 수 '):]}). QE 버전({ver})이 달라 그럴 수 있고, "
                         "k점 수·목록과 격자는 같다")
            continue
        if what:
            shared, status = True, "check"
            reasons.append(head + "·".join(what) + ("이" if what[-1] == "k점 목록" else "가") + " 다르다"
                           + (f"({'; '.join(det)})" if det else "")
                           + ". 같은 입력에서 나온 출력이면 같아야 한다. "
                           + (f"QE 버전({ver})이 달라 대칭을 달리 찾았을 수도 있지만, "
                              if ver and not same and "격자" not in what else
                              f"QE 버전이 같은 쌍도 다르다({pin}). " if same and "격자" not in what else "")
                           + "입력 파일이 이 계산의 것이 아닐 수 있으니 실제로 쓴 입력과 k점 격자를 확인")
    kind = {}                                                   # 같은 방식(automatic끼리 등)으로 적은 입력이 다르면 다른 격자다
    for x in xs:
        if x.get("k_input_sig"):
            kind.setdefault(x["k_input_sig"].split(":")[0], set()).add(x["k_input_sig"])
    clash = any(len(v) > 1 for v in kind.values())
    nk = [r["settings"].get("n_kpoints") for r in qs]
    c = [x.get("k_cell") for x in xs]
    cell = None not in c and all(v == c[0] for v in c)          # 격자와 대칭 연산 수가 같다
    kdiff = all(x.get("k_list_sig") for x in xs) and not one("k_list_sig")   # 출력 k점 목록이 서로 다르다
    if (not shared and 1 < len(qs) == len(rs) and one("k_input_sig") and cell and (len(set(nk)) > 1 or kdiff)):
        status = "check"                                        # 같은 입력, 같은 격자·대칭인데 출력 k점이 다르다
        reasons.append("출력 옆 입력의 K_POINTS는 같은데 출력의 k점이 다르다(격자와 대칭 연산 수도 같다: "
                       + " / ".join(f"{r['id']} {'?' if n is None else n}개" for r, n in zip(qs, nk))
                       + "). 입력 파일이 이 계산의 것이 아닐 수 있으니 실제로 쓴 k점 격자를 확인")
    elif 1 < len(qs) == len(rs) and not (one("k_input_sig") or (one("k_list_sig") and not clash)):
        miss = [r["id"] for r, x in zip(qs, xs) if not x.get("k_input_sig")]   # 출력 목록이 겹치면 적는 방식만 다른 같은 격자다
        if clash or not miss:
            status = "check"
            kin = list(dict.fromkeys(x["k_input"] for x in xs if x.get("k_input_sig")))
            ins = (" / ".join(kin) + (", 목록 내용이 다르다" if len(kin) == 1 else "")
                   + (f"; {', '.join(miss)}의 입력은 찾지 못함" if miss else ""))
            if len(kind.get("automatic", ())) > 1:              # automatic끼리 숫자가 다르면 격자가 다르다
                reasons.append(f"k점 격자가 다르다(입력 K_POINTS: {ins})")
            elif cell and kdiff:                                # 격자·대칭이 같으면 같은 격자의 출력 목록은 겹친다
                reasons.append(f"k점 격자가 다르다(입력 K_POINTS: {ins}; 격자와 대칭 연산 수가 같은데 출력 k점 목록이 다르다)")
            elif clash:                                         # 같은 방식의 목록(tpiba·crystal)인데 내용이 다르다
                reasons.append(f"k점 목록이 다르다(입력 K_POINTS: {ins}). " + (
                    "격자와 대칭 연산 수가 같고 출력의 k점 목록도 같으니 같은 점을 달리 적은 것인지 확인" if cell and one("k_list_sig")
                    else "출력에 k점 목록이 없어 같은 격자인지 확인하지 못했다" if cell
                    else "대칭이 달라 줄인 목록일 수 있으니 같은 격자인지 확인" if None not in c and len({v[3] for v in c}) > 1
                    else "셀 모양이 달라 출력 목록으로 같은 격자인지 견주지 못했다. 입력에서 확인" if None not in c
                    else "대칭이 다르면 같은 격자도 줄인 목록이 다르니 같은 격자인지 확인"))
            else:
                reasons.append(f"k점을 다른 방식으로 적었다(입력 K_POINTS: {ins}). "
                               + ("출력의 k점 목록도 서로 달라 같은 격자인지 확인하지 못했다(대칭이 다르면 같은 격자도 "
                                  "목록이 다르다)" if all(x.get("k_list_sig") for x in xs) else
                                  "출력에 k점 목록이 없어(100개 이상) 같은 격자인지 확인하지 못했다"))
        elif len(set(nk)) > 1 or all(x.get("k_list_sig") for x in xs):
            status = "check"
            reasons.append(f"k점 격자를 비교하지 못했다({', '.join(miss)}의 입력 K_POINTS를 찾지 못함). "
                           + ("대칭으로 줄인 k점 수가 다르다(" + " / ".join(f"{r['id']} {'?' if n is None else n}개"
                                                                  for r, n in zip(qs, nk)) + ")"
                              if len(set(nk)) > 1 else "출력의 k점 목록이 다르다")
                           + ". 대칭만 달라도 수와 목록이 달라지니 입력에서 같은 격자인지 확인")
    ext = [(r, x) for r, x in zip(qs, xs) if "external_forces" in r["settings"]]
    if ext:
        if len(ext) == len(rs) and not one("forces_sig"):
            status = "check"
            reasons.append("외력(ATOMIC_FORCES) 값은 출력에 없어 같은지 비교하지 못했다. 입력에서 확인")
        w = [f"{r['id']} {x['ext_work_Ry']:.6f} Ry" for r, x in ext if "ext_work_Ry" in x]
        notes.append("에너지에 외력이 한 일이 들어 있어 값에 그 차이도 들어간다"
                     + (f"(External forces energy: {', '.join(w)})" if w else ""))
    con = [(r, x) for r, x in zip(qs, xs) if "mag_constraint" in r["settings"]]
    if con:
        e = [f"{r['id']} {x['cons_Ry']:g} Ry" for r, x in con if "cons_Ry" in x]
        notes.append("자화 구속 계산이 있다" + (f"(구속 에너지 {', '.join(e)})" if e else "") + ". QE는 구속 에너지를 "
                     "'!' 에너지에 더하지 않는다. 값은 구속한 상태의 에너지 차이이고 구속 없는 바닥 상태의 차이가 아니다")
    if any(r["settings"].get("press_kbar") for _, r in rs):    # QE 셀 최적화의 목표 압력
        notes.append("목표 압력이 0이 아닌 셀 최적화가 있다. 값은 ΔE이고 ΔH(= ΔE + PΔV)가 아니다")
    return status


def finish(r, n_runs, idx):
    """상태를 정한다. 근거 없는 낙관을 피하려고, 모르는 것은 모두 check 로 둔다."""
    reasons, notes = [], []
    status = "usable"
    labels = dict(r["_labels"])
    if r["code"] == "QE":
        qe_finish(r)
    else:
        cp2k_finish(r, notes)
    part = r["_in_xyz"] or r["_blk"] == "tau" or (r["code"] == "QE" and (r["natoms"] or 0) > len(r["_xyz"]))
    if r["_xyz"]:                                               # 좌표 블록의 원소 칸이 종류 이름보다 믿을 만하다
        real = [a for a in r["_xyz"] if a[3] > 0]
        ghosts = len(r["_xyz"]) - len(real)
        r["ghosts"] = ghosts
        if ghosts:
            notes.append(f"유령 원자 {ghosts}개는 조성에서 뺐다")
        for _, el, _, _ in real:
            r["elements"][el] = r["elements"].get(el, 0) + 1
        o = r["_xyz"][0][2]
        key = ";".join(f"{k}{el}" + ",".join(f"{round(x - y, 4) + 0.0:.4f}" for x, y in zip(xyz, o)) + f",{z:g}"
                       for k, el, xyz, z in r["_xyz"])
        if not part:                                            # 덜 찍힌 좌표 블록(돌던 출력)으로는 시작 구조를 정하지 않는다
            r["start_key"] = hashlib.sha1(key.encode()).hexdigest()[:12]
        if len(r["_xyz"]) <= 3000:                              # 조각 좌표 검사용(처음 구조, Å)
            r["xyz"] = [[el, *(round(x, 4) + 0.0 for x in xyz), int(z <= 0)] for _, el, xyz, z in r["_xyz"]]
    else:
        for k, v in labels.items():
            r["elements"][element_of(k)] = r["elements"].get(element_of(k), 0) + v
    if r["code"] == "QE" and r["run_type"] is None:
        r["run_type"] = "relax" if r["_opt"] else "scf"
    rt = (r["run_type"] or "").upper()
    is_opt = rt in OPT_TYPES
    judged = is_opt or rt in ("ENERGY", "ENERGY_FORCE", "WFN_OPT", "SCF", "NSCF", "")

    if r["energy_Ha"] is None and rt == "NSCF":
        status = "check"
        reasons.append("nscf·bands 계산이라 전체 에너지가 없다. 준위·갭은 앞선 scf와 같은 설정인지 확인")
    elif r["energy_Ha"] is None and not judged:
        status = "check"                                        # BSSE 등: 최종 에너지 줄이 원래 없다
    elif r["energy_Ha"] is None:
        if r["_last_total"] is not None:
            r["energy_Ha"], r["energy_line"] = r["_last_total"], r["_last_total_line"]
            reasons.append("최종 에너지 줄이 없다(값은 " + ("마지막 SCF가 수렴한 뒤의 Total energy)" if r["_scf"]
                                                           else "수렴하지 않은 SCF의 마지막 값)"))
        else:
            reasons.append("에너지가 한 번도 출력되지 않았다")
        status = "unusable"
    elif r["_escf"] is False:
        status = "unusable"
    elif r["_escf"] is None:
        status = worst(status, "check")
        reasons.append("마지막 에너지의 SCF 수렴 문구를 찾지 못했다")
    if r["_exxstop"]:
        status = "unusable"
        reasons.append("EXX 반복이 수렴 전에 멈췄다(Calculation (EXX) stopped: exx_maxstep 한도 등)")
    elif (r["code"] == "QE" and r["energy_line"] and not r["_bang2"]
          and (r["_exxgo"] or (r["settings"].get("hf_fraction") or 0) > 0)):
        status = "unusable"
        reasons.append("하이브리드(EXX) 계산인데 마지막 에너지가 EXX 자기일관 전의 값이다(!! 줄 없음)")
    if r["code"] == "QE":
        status = worst(status, qe_checks(r, reasons, notes))
    else:
        if r.get("_nan"):
            status = "unusable"
            reasons.append(f"값이 발산했다(숫자 칸이 ***로 넘침, {r['_nan']}행)")
        if r.get("_unread"):
            status = worst(status, "check")
            bad = r["_unread"]
            reasons.append(f"읽지 못한 줄이 있다({', '.join(map(str, bad[:5]))}{' 등' if len(bad) > 5 else ''}행). "
                           "그 줄을 직접 확인")
    if r["_aborted"]:
        status = "unusable"
        msg = abort_text(r["_abmsg"])
        reasons.append("프로그램이 중단됨([ABORT]" + (f": {msg}" if msg else "") + ")")
    if r["_escf"] is False or (r["_scf"] is False and (r["energy_Ha"] is not None or not judged)):
        status = "unusable"
        reasons.append("SCF 미수렴")
        if r["_forced"]:
            reasons.append("수렴 문구가 있지만 scf 정확도가 conv_thr보다 크다(scf_must_converge=.false.): "
                           + r["_forced"][-1])
    elif r["n_scf_bad"]:
        status = worst(status, "check")
        reasons.append(f"중간 단계 {r['n_scf_bad']}번에서 SCF 미수렴")
    if is_opt:
        if r["_opt"] == "done":
            pass
        else:
            status = "unusable"
            why = {"max_steps": "단계 한도에 걸려 끝남", "failed": "최적화 알고리즘 실패"}.get(
                r["_opt"], "완료 문구 없음")
            reasons.append(f"구조 최적화 미완료({why}, 에너지 {r['n_energies']}개 기록)")
    elif not judged:
        status = worst(status, "check")
        reasons.append(f"{rt} 실행은 자동 판정하지 않는다" + (": 출력의 BSSE RESULTS 블록을 직접 확인" if rt == "BSSE" else ""))
        if rt == "BSSE":
            r["energy_Ha"] = None                               # 마지막 부분 계산의 에너지일 뿐이다
    s = r["settings"]
    if r["code"] == "CP2K" and s.get("method", "GPW") in ("GPW", "GAPW", "GAPW_XC"):
        miss = [x for x, ok in (("조성", r["elements"]), ("범함수", s.get("functional")), ("컷오프", "cutoff_Ry" in s))
                if not ok]
    elif r["code"] == "QE":
        miss = [x for x, ok in (("조성", r["elements"]), ("범함수", s.get("functional")), ("컷오프", "ecutwfc_Ry" in s))
                if not ok]
    else:
        miss = [] if r["elements"] else ["조성"]
    if miss:
        status = worst(status, "check")
        reasons.append(f"출력에 {'·'.join(miss)}이(가) 없다(PRINT_LEVEL LOW 등). 입력에서 확인")
    if r["_xyz"] and r["natoms"] and len(r["_xyz"]) != r["natoms"] and rt != "BSSE":
        status = worst(status, "check")
        reasons.append(f"좌표의 원자 수({len(r['_xyz'])})와 전체 원자 수({r['natoms']})가 다르다")
    if not r["ended"]:
        status = worst(status, "check")
        reasons.append("정상 종료 문구 없음(실행 중이거나 중간에 끊김)")
    if n_runs > 1:
        notes.append(f"한 파일에 실행 {n_runs}개가 이어져 있음({idx + 1}번째, {r['start_line']}행부터)")
    if r["warnings"]:
        notes.append(f"프로그램 경고 {r['warnings']}개")
    p, path = r["project"], Path(r["file"])
    if p and p != "PROJECT":
        key = p.lower()[:30]
        if not any(key in x.lower() or x.lower() in p.lower() for x in (path.stem, path.parent.name) if x):
            notes.append(f"출력 안의 프로젝트 이름({p})이 파일·폴더 이름과 다름: 어떤 계산인지 확인")
    if r["elements"] and r["natoms"] and labels and sum(labels.values()) != r["natoms"] and rt != "BSSE":
        notes.append("원자 종류별 합과 전체 원자 수가 다름")
    r["optimized"] = bool(is_opt and r["_opt"] == "done")
    fs = r["fermi_by_spin_eV"]
    if len(fs) > 1 and max(fs.values()) - min(fs.values()) > 1e-6:
        r["fermi_eV"] = None                                    # 스핀마다 다르면 하나의 페르미 준위가 아니다
    else:
        r["fermi_by_spin_eV"] = {}
    r["status"], r["reasons"], r["notes"] = status, reasons, notes
    r["energy_eV"] = None if r["energy_Ha"] is None else r["energy_Ha"] * HA_EV
    for k in [k for k in r if k.startswith("_")]:
        del r[k]
    return r


def flush_hl(r):
    buf, r["_hlbuf"] = r["_hlbuf"], []
    if len(buf) == 2 or (r["_uks"] or r["settings"].get("spin") == "UKS"):
        if len(buf) == 2:
            r["gaps_eV"]["알파"], r["gaps_eV"]["베타"] = buf
    elif len(buf) == 1:
        r["gaps_eV"]["전체"] = buf[0]


def abort_text(lines):
    t = " ".join(re.sub(r"^\s*\*?\s*(?:\\___/|O/\||/\| \||/ \\|\|)?\s*|\s*\*\s*$", "", x) for x in lines)
    t = re.sub(r"\S+\.F:\d+|Current working directory:.*", "", t)
    return re.sub(r"\s+", " ", t).strip()[:160]


VARNAME = re.compile(r"[A-Za-z_]\w*")


class Unsure(str):
    """${VAR-기본값}의 기본값에 기댄 줄. 실행할 때 cp2k -E VAR=... 로 다른 값을 줬을 수 있다(출력에 남지 않는다)."""


def cp2k_vars(line, var, taint=()):
    """CP2K 전처리기처럼 ${VAR}, ${VAR-기본값}, $VAR 를 바꾼다. 정의되지 않은 변수가 있으면 None.
    기본값을 쓰거나 taint 안의 변수(기본값에서 온 값)를 쓴 줄은 Unsure 로 돌려준다."""
    unsure = False
    for _ in range(200):
        i = line.find("${")
        if i < 0:
            break
        j = line.find("}", i)
        if j < 0:
            return None
        name, dash, default = line[i + 2:j].partition("-")
        if not VARNAME.fullmatch(name) or (name not in var and not dash):
            return None
        unsure = unsure or name not in var or name in taint
        line = line[:i] + var.get(name, default) + line[j + 1:]
    else:
        return None
    for _ in range(200):
        i = line.find("$")
        if i < 0:
            return Unsure(line) if unsure else line
        name = re.match(r"\S*", line[i + 1:]).group()           # CP2K: $ 뒤 이름은 빈칸까지
        if not VARNAME.fullmatch(name) or name not in var:
            return None
        unsure = unsure or name in taint
        line = line[:i] + var[name] + line[i + 1 + len(name):]
    return None


def cp2k_expand(path, cwd, var, used, stack=(), taint=None, unsure=False):
    """CP2K 입력 전처리(@INCLUDE, @SET, @IF/@ENDIF, ${VAR}). 펼친 줄 목록, 해석하지 못하면 이유 문자열.
    CP2K는 @INCLUDE 상대 경로를 실행한 폴더(cwd)에서만 찾는다. cwd 가 False 면 실행 폴더를 모른다.
    ${VAR-기본값}의 기본값에 기댄 줄은 Unsure 로 남긴다(unsure 면 이 파일의 모든 줄)."""
    taint = set() if taint is None else taint                  # 기본값에서 온(cp2k -E 로 바뀌었을 수 있는) 변수
    try:
        lines = Path(path).read_text(encoding="utf-8", errors="replace").splitlines()
    except OSError:
        return None
    used.append(Path(path))
    out, skip, hidden, guess = [], False, None, False           # hidden: 기본값에 기댄 거짓 @IF 가 건너뛴 줄
    for ln in lines:
        t = ln.strip()
        if not t or t[0] in "!#":                               # 주석 줄은 전처리하지 않는다
            continue
        if skip:                                                # 거짓인 @IF: 첫 @ENDIF 까지 건너뛴다(CP2K는 중첩 없음)
            skip = "@ENDIF" not in t.upper()
            if skip and hidden is not None:
                hidden.append(t)
            elif not skip and hidden:                           # -E 값에 따라 들어갔을 수 있는 줄
                body = "\n".join(re.sub(r"[!#].*", "", x) for x in hidden)
                if re.search(r"FIXED_ATOMS|@INCLUDE", body, re.I):
                    return f"{Path(path).name}의 @IF가 기본값 ${{...-...}}에 기대어(cp2k -E 로 바뀌었을 수 있다) 판단 못함"
                taint.update(re.findall(r"^\s*@SET\s+(\S+)", body, re.I | re.M))
                out.append(Unsure(""))                          # FIXED_ATOMS 안이었다면 cp2k_fixed 가 판단하지 않는다
            if not skip:
                hidden = None
            continue
        if "$" in t:
            t = cp2k_vars(t, var, taint)
            if t is None:
                return f"{Path(path).name}의 변수({ln.strip()[:40]})를 풀지 못해 판단 못함"
        dflt = isinstance(t, Unsure)
        u = unsure or guess or dflt
        if "@" not in t:
            out.append(Unsure(t) if u else t)
            continue
        if not t.startswith("@"):
            return f"줄 중간의 @({t[:40]})를 해석하지 못해 판단 못함"
        tag, rest = (t.split(None, 1) + [""])[:2]
        tag, rest = tag.upper(), rest.strip()
        if tag == "@SET":
            name, value = (rest.split(None, 1) + [""])[:2]
            if not VARNAME.fullmatch(name) or not value.strip():
                return f"@SET {rest[:30]}을(를) 해석하지 못해 판단 못함"
            var[name] = value.strip()                           # CP2K처럼 줄 끝 주석도 값에 남는다
            (taint.add if u else taint.discard)(name)
        elif tag == "@IF":
            if "==" in rest and "/=" in rest or rest.count("==") > 1 or rest.count("/=") > 1:
                return f"@IF {rest[:30]}을(를) 해석하지 못해 판단 못함"
            op = "==" if "==" in rest else "/=" if "/=" in rest else None
            if op:
                a, _, b = rest.partition(op)
                a, b = a.split("(", 1)[-1].strip(), b.split(")", 1)[0].strip()
                skip = (a == b) != (op == "==")
            else:
                skip = rest in ("", "0")
            if dflt or guess:                                   # 조건이 -E 값에 따라 달라질 수 있다
                hidden, guess = ([] if skip else None), not skip
        elif tag == "@ENDIF":
            guess = False
        elif tag == "@INCLUDE":
            q = re.match(r"""\s*(["'])(.*?)\1""", rest)
            name = q.group(2) if q else rest
            if not q and re.search(r"[\"']", name):
                return f"@INCLUDE {rest[:40]}을(를) 해석하지 못해 판단 못함"
            if dflt:
                return f"@INCLUDE {name}이(가) 기본값 ${{...-...}}에 기대어(cp2k -E 로 바뀌었을 수 있다) 판단 못함"
            if not Path(name).is_absolute() and cwd is False:
                return f"실행 폴더를 몰라 @INCLUDE {name}이(가) 어느 파일인지 판단 못함"
            inc = Path(name) if Path(name).is_absolute() else cwd / name
            if not os.path.isfile(inc):
                return f"@INCLUDE 파일 {name}을(를) 실행 폴더에서 찾지 못해 판단 못함"
            if len(stack) > 20 or inc.resolve() in stack or inc.resolve() == Path(path).resolve():
                return f"@INCLUDE {name}이(가) 되풀이되어 판단 못함"
            sub = cp2k_expand(inc, cwd, var, used, stack + (Path(path).resolve(),), taint, u)
            if not isinstance(sub, list):
                return sub or f"@INCLUDE 파일 {name}을(를) 읽지 못해 판단 못함"
            out += sub
        elif tag not in ("@PRINT", "@XCTYPE", "@FFTYPE"):       # XC·역장 절 파일은 고정 원자와 상관없다
            return f"전처리 지시문 {tag}을(를) 해석하지 못해 판단 못함"
    if skip:
        return f"{Path(path).name}의 @IF에 @ENDIF가 없어 판단 못함"
    return out


def cp2k_fixed(path, cwd=None, used=None):
    """CP2K 입력의 &FIXED_ATOMS 원자 수. 읽을 수 없으면 None, 판단할 수 없으면 문자열.
    cwd 는 CP2K를 실행한 폴더(None 이면 입력 폴더, False 면 모름). used 를 주면 읽은 파일(입력과 @INCLUDE 파일)을 담는다."""
    used = [] if used is None else used
    lines = cp2k_expand(path, Path(path).parent if cwd is None else Path(cwd) if cwd else False, {}, used)
    if not isinstance(lines, list):
        return lines
    blocks, stack = [], []                                     # 맨 &END 도 가장 안쪽 절을 닫는다
    for ln in lines:
        u, t = isinstance(ln, Unsure), re.sub(r"[!#].*", "", ln).strip()
        if re.match(r"&END\b", t, re.I):
            if stack:
                name, body, bu = stack.pop()
                if name == "FIXED_ATOMS":
                    if bu or u:
                        return "FIXED_ATOMS가 기본값 ${...-...}에 기대어(cp2k -E 로 바뀌었을 수 있다) 판단 못함"
                    blocks.append("\n".join(body))
        elif t.startswith("&"):
            stack.append([t[1:].split()[0].upper() if len(t) > 1 else "", [], u])
        elif stack:
            stack[-1][1].append(t)
            stack[-1][2] = stack[-1][2] or u
    if any(name == "FIXED_ATOMS" and bu for name, _, bu in stack):   # 닫히지 않은 절
        return "FIXED_ATOMS가 기본값 ${...-...}에 기대어(cp2k -E 로 바뀌었을 수 있다) 판단 못함"
    if not blocks:
        return 0
    atoms, part = set(), set()
    for b in blocks:
        comp = re.search(r"^\s*COMPONENTS_TO_FIX\s+(\S+)", b, re.I | re.M)
        if comp and comp.group(1).upper() != "XYZ":             # 일부 방향만 고정
            part.add(comp.group(1).upper())
        for lst in re.findall(r"^\s*LIST\s+(.+)$", b, re.I | re.M):
            for t in lst.split():
                m = re.fullmatch(r"(\d+)(?:\.\.(\d+))?", t)
                if not m:
                    return f"LIST를 읽지 못함({t})"
                atoms.update(range(int(m.group(1)), int(m.group(2) or m.group(1)) + 1))
        if re.search(r"^\s*(MOLNAME|MM_SUBSYS|QM_SUBSYS)", b, re.I | re.M):
            return "MOLNAME 등으로 지정해 판단 못함"
    if part:
        return f"{len(atoms)}개를 고정했지만 {'·'.join(sorted(part))} 방향만 고정한 블록이 있어(COMPONENTS_TO_FIX) 개수로 비교 못함"
    return len(atoms)


RUN_ALIAS = {"GEOMETRY_OPTIMIZATION": "GEO_OPT", "MOLECULAR_DYNAMICS": "MD"}     # CP2K RUN_TYPE 의 다른 이름


GLOBALS = {}                                                    # 입력 파일 → (PROJECT, RUN_TYPE). 한 번만 읽는다


def inp_global(path):
    """입력 &GLOBAL 의 (PROJECT, RUN_TYPE). 적지 않았으면 CP2K 기본값(PROJECT, ENERGY_FORCE)."""
    try:
        st = os.stat(path)
    except OSError:
        return None
    key = (str(path), st.st_mtime_ns, st.st_size)
    if key not in GLOBALS:
        GLOBALS[key] = read_global(path)
    return GLOBALS[key]


def read_global(path):
    lines = cp2k_expand(path, Path(path).parent, {}, [])
    if not isinstance(lines, list):                             # 전처리하지 못하면 적힌 그대로 읽는다
        try:
            lines = Path(path).read_text(encoding="utf-8", errors="replace").splitlines()
        except OSError:
            return None
    sec, got = [], {"PROJECT": "PROJECT", "RUN_TYPE": "ENERGY_FORCE"}
    for ln in lines:
        t = re.sub(r"[!#].*", "", ln).strip()
        if re.match(r"&END\b", t, re.I):
            sec = sec[:-1]
        elif t.startswith("&"):
            sec.append(t[1:].split()[0].upper() if len(t) > 1 else "")
        elif sec == ["GLOBAL"] and len(t.split(None, 1)) == 2:
            k, v = t.split(None, 1)
            k = "PROJECT" if k.upper() == "PROJECT_NAME" else k.upper()
            if k in got:
                got[k] = v.strip().strip("\"'")
    rt = got["RUN_TYPE"].upper()
    return got["PROJECT"], RUN_ALIAS.get(rt, rt)


FOLDERS = {}                                                    # (폴더, 바뀐 시각) → 입력 찾아보기. 출력마다 폴더를 다시 읽지 않는다


def folder_inps(here, who=None):
    """폴더에 있는 CP2K 입력 후보를 (PROJECT, RUN_TYPE)으로 찾아보는 표 둘: {(PROJECT, RUN_TYPE): [파일]}, {RUN_TYPE: [(파일, 값)]}.
    파일 이름 순서. 폴더를 한 번만 읽는다. 파일이 생기거나 지워지면, 또 같은 출력(who)이 다시 찾으면(새 검사) 다시 읽는다.
    폴더를 읽지 못하면 None."""
    try:
        st = os.stat(here)
        key = (str(here), st.st_ino, st.st_mtime_ns)
        if key not in FOLDERS or who in FOLDERS[key][2]:       # 입력을 그 자리에서 고쳐도 폴더 시각은 그대로다
            files = sorted(x for x in here.iterdir() if x.suffix.lower() in (".inp", ".in", ".cp2k") and os.path.isfile(x))
            by, rts = {}, {}
            for x in files:
                g = inp_global(x)
                if g:
                    by.setdefault(g, []).append(x)
                    rts.setdefault(g[1], []).append((x, g))
            FOLDERS[key] = (by, rts, set())
    except OSError:
        return None
    FOLDERS[key][2].add(who)
    return FOLDERS[key]


def find_inp(r):
    """출력이 적은 입력 파일. 못 찾으면 None, 후보 가운데 고를 수 없으면 이유 문자열.
    CP2K는 입력 이름을 앞 50바이트만 적는다(한글은 한 글자가 3바이트). 잘렸으면 출력 폴더의 입력 가운데 PROJECT·RUN_TYPE이 출력과 같은 것을 찾는다.
    출력 폴더가 실행한 자리 그대로면 경로 앞 50자까지 맞아야 한다. 하나로 정해질 때만 그것으로 본다."""
    here, head = Path(r["file"]).parent, r["_inp"]
    for x in (here / head, here / Path(head).name):
        if os.path.isfile(x):                                   # Path.is_file 은 3.9에서 권한 오류를 던진다
            return x
    if not r.get("_inpcut", len(head) >= 50):                   # 잘리지 않은 이름인데 그 파일이 없다
        return None
    got = folder_inps(here, (r["file"], r["start_line"]))
    if got is None:
        return None
    proj, rt = r["project"] or "PROJECT", (r["run_type"] or "").upper()   # 출력은 PROJECT 도 앞 40자만 적는다
    p0 = proj.rstrip("\ufffd")                                 # 40바이트에서 잘려 깨진 끝 글자
    cut = p0 != proj or len(proj.encode()) >= 40                # 잘린 PROJECT: 앞부분이 같은 입력
    match = [x for x, g in got[1].get(rt, ()) if g[0].startswith(p0)] if cut else got[0].get((proj, rt), ())
    match = [x for x in match                                   # 표로 고른 후보만 다시 읽는다(그 사이 고친 파일)
             if (g := inp_global(x)) and g[1] == rt and (g[0] == proj or cut and g[0].startswith(p0))]
    if Path(head).is_absolute():
        heads = {head, os.path.realpath(head) + ("/" if head.endswith("/") else "")}
    else:
        run = started_in(r)
        heads = {f"{run.rstrip('/')}/{head}"} if run else set()
    spots = {str(here) + "/", os.path.realpath(here) + "/"}
    if any(h.startswith(s) or s.startswith(h) for h in heads for s in spots):   # 실행한 자리 그대로다
        match = [x for x in match if any(p.startswith(h) for p in (str(x), os.path.realpath(x)) for h in heads)]
    if len(match) == 1:
        return match[0]
    if match:
        return f"입력 파일 이름이 잘려({head}…) 후보 {', '.join(x.name for x in match)} 가운데 어느 것인지 모름"
    return f"입력 파일 이름이 잘려({head}…) 출력 옆에서 PROJECT {proj}, RUN_TYPE {rt}인 입력을 찾지 못함"


def raw_top(r, n=60):
    """출력 머리 n줄을 바이트 그대로. CP2K는 경로를 바이트 수로 끊어 적어서, 한글 경로는 글자 중간에서 잘린다."""
    try:
        with open(r["file"], "rb") as fh:
            return [ln.rstrip(b"\r\n") for _, ln in zip(range(r["start_line"] + n), fh)][r["start_line"] - 1:]
    except OSError:
        return []


def inp_head(r):
    """CP2K| Input file name 칸을 바이트로 다시 읽어 (이름, 잘렸는지). 50바이트에서 잘려 깨진 끝 글자는 버린다."""
    for ln in raw_top(r):
        if ln.startswith(b" CP2K| Input file name"):
            b = ln.split(b"Input file name", 1)[1].strip()
            return b.decode("utf-8", errors="ignore"), len(b) >= 50
    return (r["_inp"] or "").rstrip("\ufffd"), len((r["_inp"] or "").encode()) >= 50


def started_in(r):
    """출력 머리의 PROGRAM STARTED IN(CP2K를 실행한 폴더, 실행할 때의 경로). 없으면 None.
    CP2K는 경로를 37바이트씩 끊어 44열부터 적고, 첫 조각은 오른쪽에 붙인다(조각 끝 빈칸이 앞으로 간다)."""
    top = raw_top(r, 30)
    for i, ln in enumerate(top):
        if b"PROGRAM STARTED IN" in ln:
            first, more = ln.split(b"PROGRAM STARTED IN", 1)[1].strip(), []
            for x in top[i + 1:]:
                if len(x) <= 43 or x[:43].strip():
                    break
                more.append(x[43:80])
            if not more:
                path = first
            else:
                path = first.ljust(37) + b"".join(m.ljust(37) for m in more[:-1]) + more[-1].rstrip()
            return path.decode("utf-8", errors="replace") or None
    return None


def run_dir(r, inp):
    """CP2K를 실행한 폴더의 지금 위치(@INCLUDE 상대 경로의 기준). 모르면 False.
    PROGRAM STARTED IN 폴더가 지금도 있으면 그것, 옮긴 자료면 입력 이름(실행 폴더 기준 경로)을 입력 위치에서 거꾸로 짚는다."""
    head, run = r["_inp"], started_in(r)
    cut = r.get("_inpcut", len(head) >= 50)
    rel = None
    if not Path(head).is_absolute():
        rel = os.path.normpath(head)
    elif run:
        for a in {head, os.path.realpath(head)}:
            for b in {run.rstrip("/"), os.path.realpath(run)}:
                if a.startswith(b + "/"):
                    rel = a[len(b) + 1:]
    found = []
    for k in range(1, len(inp.parts)) if rel else ():
        tail = "/".join(inp.parts[-k:])
        if tail == rel or cut and tail.startswith(rel):
            found.append(Path(*inp.parts[:-k]))
    if run and os.path.isdir(run) and (not found or any(os.path.realpath(f) == os.path.realpath(run) for f in found)):
        return Path(run)
    return found[0] if len(found) == 1 else False


def cp2k_finish(r, notes):
    s = r["settings"]
    rt = (r["run_type"] or "").upper()
    if rt in ("GEO_OPT", "CELL_OPT", "MD") and r["_inp"]:
        r["_inp"], r["_inpcut"] = inp_head(r)
        inp, used = find_inp(r), []
        fixed = inp if not isinstance(inp, Path) else cp2k_fixed(inp, run_dir(r, inp), used)
        if fixed is None:
            s["fixed_atoms"] = f"입력 파일 {r['_inp']}을(를) 출력 옆에서 찾지 못함"
        else:
            s["fixed_atoms"] = fixed
            late = [u for u in used if os.path.getmtime(u) > os.path.getmtime(r["file"]) + 1]
            if late:                                            # 지금 입력은 이 실행의 입력이 아닐 수 있다
                notes.append(f"입력 파일 {late[0].name}이(가) 출력보다 나중에 바뀌었다: 고정 원자 수를 이 실행의 값으로 "
                             "쓰지 않는다")
                if isinstance(fixed, int):
                    s["fixed_atoms"] = (f"입력 파일 {late[0].name}이(가) 출력보다 나중에 바뀌어 이 실행의 값인지 모름"
                                        f"(지금 입력 {fixed}개)")
    if r["_hlbuf"]:
        flush_hl(r)
    for k, v in r["_kidx"].items():                              # 종류 이름 → 원소(좌표 블록의 원소 칸)
        el = next((a[1] for a in r["_xyz"] if a[0] == str(k)), None)
        if el:
            r["kind_element"][v] = el
        zs = [a[3] for a in r["_xyz"] if a[0] == str(k)]
        if zs and all(z <= 0 for z in zs):                      # 유령 종류(GHOST): 퍼텐셜이 없다
            r.setdefault("ghost_kinds", []).append(v)
    els = [r["kind_element"][v] for v in r["_kidx"].values() if v in r["kind_element"]]
    if len(set(els)) < len(els) and len(r["_xyz"]) <= 3000 and all(int(a[0]) in r["_kidx"] for a in r["_xyz"]):
        r["xyz_kind"] = [r["_kidx"][int(a[0])] for a in r["_xyz"]]   # 한 원소에 종류가 둘 이상: 원자마다 종류(같은 자리 기저 비교)
    edges = {}
    for spin, rows in (r["_kev"] or {}).items():               # 고유값 표(Γ·k점)로 띠 끝을 구한다
        if not rows:
            continue
        top = max(o for _, o in rows)
        occ = [e for e, o in rows if o >= top - 1e-3]
        emp = [e for e, o in rows if o <= 1e-3]
        if top <= 0 or len(occ) + len(emp) < len(rows) or not occ or not emp:
            continue                                            # 부분 점유(금속·스미어링)거나 빈 궤도가 없다
        edges[spin] = (max(occ), min(emp))
        if spin not in r["gaps_eV"] and min(emp) > max(occ):
            r["gaps_eV"][spin] = round(min(emp) - max(occ), 6)
            if r.get("_kp") and "k점 갭은 모든 k점 고유값의 (최저 빈 준위 − 최고 찬 준위)" not in notes:
                notes.append("k점 갭은 모든 k점 고유값의 (최저 빈 준위 − 최고 찬 준위)")
    for i, (h, l) in r["_edge"].items():                        # OT 출력의 찬·빈 궤도 끝
        if h is not None and l is not None:
            edges.setdefault("전체" if 2 not in r["_edge"] else ("알파", "베타")[i - 1], (h, l))
    if "알파" in edges and "베타" in edges:
        g = min(edges["알파"][1], edges["베타"][1]) - max(edges["알파"][0], edges["베타"][0])
        if g > 0:
            r["gaps_eV"]["전체"] = round(g, 6)
            notes.append("전체 갭은 두 스핀을 합친 (최저 빈 준위 − 최고 찬 준위)")


def parse_file(path):
    runs, cur = [], None
    with open(path, encoding="utf-8", errors="replace") as fh:
        for n, line in enumerate(fh, 1):
            line = line.rstrip("\n")
            if "PROGRAM STARTED AT" in line:
                cur = new_run("CP2K", path, n)
                cur["started"] = line.split("STARTED AT")[1].strip()
                runs.append(cur)
            elif "Program PWSCF" in line and "starts on" in line:
                cur = new_run("QE", path, n)
                cur["version"] = re.search(r"PWSCF\s+(\S+)", line).group(1)
                cur["started"] = line.split("starts on")[1].strip()
                runs.append(cur)
            elif cur is not None:
                (cp2k_line if cur["code"] == "CP2K" else qe_line)(cur, line, n)
    return [finish(r, len(runs), i) for i, r in enumerate(runs)]


OUT_EXT = (".out", ".log", ".pwo")
GONE = (errno.ENOENT, errno.ENOTDIR, errno.ELOOP)               # 대상이 없다(권한 문제와 가른다)


def inside(link, root):
    """link 가 root 자신이나 그 위 폴더(조상)를 가리키는가. 경로 철자(대소문자, firmlink)가 아니라 파일 번호로 본다."""
    try:
        t = os.stat(link)
    except OSError:
        return False
    a = os.path.realpath(root)
    while True:
        try:
            s = os.stat(a)
        except OSError:
            return False
        if (s.st_dev, s.st_ino) == (t.st_dev, t.st_ino):
            return True
        if os.path.dirname(a) == a:
            return False
        a = os.path.dirname(a)


def find_outputs(paths):
    """(출력 파일, 문제 목록). 심볼릭 링크인 하위 폴더도 따라 들어가되(링크 대상의 실제 경로에서 따로 훑어 경로가 길어지지
    않는다), 같은 폴더·파일은 이름 철자와 상관없이 한 번만 읽고, 자기를 품은 폴더(조상)를 가리키는 링크는 따라가지 않는다.
    문제 목록: broken(이름이 출력인데 대상이 없는 링크), dangling(그 밖에 대상이 없는 링크, 폴더 링크일 수 있다),
    unreadable(권한 등으로 열지 못한 파일·폴더), loops(따라가지 않은 링크). 명령줄에 준 경로가 없거나 열 수 없거나
    일반 파일이 아니면 멈춘다."""
    out, dirs_seen, files_seen, bad_seen = [], set(), set(), set()
    bad = {"broken": [], "dangling": [], "unreadable": [], "loops": []}

    def no(q, e):                                               # 같은 곳을 링크·다른 철자로 여러 번 만나도 한 번만
        try:
            st = os.stat(q)
            k = (st.st_dev, st.st_ino)
        except OSError:
            k = os.path.realpath(q)
        if k not in bad_seen:
            bad_seen.add(k)
            bad["unreadable"].append(f"{q} ({e.strerror})")

    def add(q):
        try:
            st = os.stat(q)
        except OSError as e:
            if os.path.islink(q) and e.errno in GONE:
                bad["broken"].append(str(q))
            else:
                no(q, e)
            return
        if not stat.S_ISREG(st.st_mode):
            return
        if not os.access(q, os.R_OK):
            no(q, PermissionError(errno.EACCES, os.strerror(errno.EACCES)))
            return
        if (st.st_dev, st.st_ino) not in files_seen:
            files_seen.add((st.st_dev, st.st_ino))
            out.append(Path(q).resolve())

    def walk(top):
        todo = [top]
        while todo:
            for root, dirs, files in os.walk(todo.pop(0), onerror=lambda e: no(e.filename, e)):
                try:
                    st = os.stat(root)
                except OSError as e:
                    no(root, e)
                    dirs[:] = []
                    continue
                if (st.st_dev, st.st_ino) in dirs_seen:
                    dirs[:] = []
                    continue
                dirs_seen.add((st.st_dev, st.st_ino))
                keep = []
                for d in sorted(dirs):
                    q = os.path.join(root, d)
                    if not os.path.islink(q):
                        keep.append(d)
                    elif inside(q, root):
                        bad["loops"].append(q)
                    else:
                        todo.append(os.path.realpath(q))
                dirs[:] = keep
                for f in sorted(files):
                    if f.startswith("."):
                        continue
                    q = os.path.join(root, f)
                    if f.lower().endswith(OUT_EXT):
                        add(q)
                    elif os.path.islink(q):
                        try:
                            os.stat(q)
                        except OSError as e:
                            if e.errno in GONE:
                                bad["dangling"].append(q)
                            else:
                                no(q, e)

    for p in paths:
        try:
            st = os.stat(p)
        except OSError as e:
            if e.errno in GONE:
                sys.exit(f"깨진 링크: {p}" if os.path.islink(p) else f"없는 경로: {p}")
            sys.exit(f"열지 못한 경로: {p} ({e.strerror})")
        if not os.access(p, os.R_OK | (os.X_OK if stat.S_ISDIR(st.st_mode) else 0)):
            sys.exit(f"열지 못한 경로: {p} ({os.strerror(errno.EACCES)})")
        if stat.S_ISDIR(st.st_mode):
            walk(p)
        elif stat.S_ISREG(st.st_mode):
            add(p)
        else:
            sys.exit(f"일반 파일이 아니다: {p}")
    return sorted(out), bad


def run_sig(rs):
    """출력 내용의 표지: 실행마다 시작 시각·에너지·시작 구조."""
    return tuple((r.get("started"), r.get("energy_Ha"), r.get("start_key")) for r in rs)


def printed(a, b):
    """a 에 이미 찍힌 값이 b 에도 그대로 있는가. 뒤에 더 찍힌 것(원소별 기저 등)은 상관없다."""
    if isinstance(a, dict):
        return isinstance(b, dict) and all(printed(v, b.get(k)) for k, v in a.items() if v is not None)
    if isinstance(a, list):
        return isinstance(b, list) and len(b) >= len(a) and all(printed(v, w) for v, w in zip(a, b))
    return a == b


def continues(old, new):
    """new 가 old 를 제자리에서 이어 쓴 것인가. 지난 scan 때 돌던 마지막 실행(끝 문구 없음)은 시작 시각이 같고 시작 구조가
    같거나 아직 없었고 이미 찍힌 원자 수와 계산 설정(범함수·컷오프·기저 등. 셀과 고정 원자처럼 도는 동안 바뀌거나 입력
    파일에서 읽는 것은 빼고)이 같으면 같은 실행이 끝난 것으로 본다(중간 에너지가 바뀌어도)."""
    if not old or len(new) < len(old) or run_sig(new[:len(old) - 1]) != run_sig(old[:-1]):
        return False
    a, b = old[-1], new[len(old) - 1]
    core = lambda r: {k: v for k, v in (r.get("settings") or {}).items() if k in CORE}
    return run_sig([a]) == run_sig([b]) or (not a.get("ended") and a.get("started") is not None
                                            and a.get("started") == b.get("started")
                                            and a.get("start_key") in (None, b.get("start_key"))
                                            and a.get("natoms") in (None, b.get("natoms"))
                                            and printed(core(a), core(b)))   # 이미 찍힌 계산 설정이 같다


def first_start(path, limit=20000):
    """출력 첫 실행의 시작 시각(parse_file 과 같은 글자). 앞부분만 읽는다."""
    try:
        with open(path, encoding="utf-8", errors="replace") as fh:
            for n, line in enumerate(fh):
                if n >= limit:
                    break
                if "PROGRAM STARTED AT" in line:
                    return line.rstrip("\n").split("STARTED AT")[1].strip()
                if "Program PWSCF" in line and "starts on" in line:
                    return line.rstrip("\n").split("starts on")[1].strip()
    except OSError:
        pass
    return None


def related_changes(led, parsed):
    """지정한 경로 밖의 장부 출력 가운데 함께 다시 읽을 것 {경로: 실행}. 장부를 만든 뒤 바뀐 출력만 본다. 이번에 읽은 바뀐
    출력의 내용 전체나 앞 실행이 그 출력의 옛 내용과 같으면 그 내용이 이리로 왔을 수 있고, 이번에 읽은 출력의 옛 내용이 그
    출력의 지금 내용(이나 그 앞 실행)과 같으면 그리로 갔을 수 있으므로 다시 읽는다. 다시 읽은 출력도 같은 식으로 사슬을
    따라간다. 제 옛 내용과 같은 앞 실행(제자리에서 이어 돌거나 고친 것)으로는 찾지 않는다. 지금 내용이 이번에 읽은 출력과 꼭
    같은 출력(사본이나 그 원본)도 읽는다. 빈 출력도 내용이 떠난 곳을 찾는다. 갔을 곳과 같은 내용은 첫 실행의 시작 시각이 같은
    파일만 끝까지 읽는다. 함께 읽어야 한 폴더씩 scan해도 함께 scan한 것과 같아진다."""
    groups = {}
    for r in led["records"] + led.get("dropped", []):
        groups.setdefault(r["file"], []).append(r)
    for rs in groups.values():
        rs.sort(key=lambda r: r["run_index"])
    whole = {o for o, rs in groups.items() if [r["run_index"] for r in rs] == list(range(len(rs)))}
    by_sig = {}
    for o in sorted(whole):
        by_sig.setdefault(run_sig(groups[o]), []).append(o)
    lens = sorted({len(groups[o]) for o in whole})
    changed = lambda f, runs: f not in groups or run_sig(runs) != run_sig(groups[f])
    out, seen, cache, heads = {}, set(parsed), {}, {}

    def head(start):                                            # 첫 실행의 시작 시각이 start 인, 바뀐 장부 출력
        if not heads:
            heads[None] = []
            for o in sorted(groups):
                if o not in parsed and absent(o) is None and stale(groups[o][0]):
                    heads.setdefault(first_start(o), []).append(o)
        return heads.get(start, ())

    def now(o):                                                 # 바뀐 장부 출력의 지금 내용(아니면 None)
        if o not in cache:
            cache[o] = None
            if absent(o) is None and stale(groups[o][0]):
                try:
                    cache[o] = parse_file(Path(o))
                except OSError:
                    pass
        return cache[o]

    def take(o, runs):
        out[o] = runs
        todo.append((o, runs))

    elsewhere = lambda o, x: any(p != o for m in lens if m <= len(x) and run_sig(groups[o][:m]) != run_sig(x[:m])
                                 for p in by_sig.get(run_sig(x[:m]), ()))   # 다른 옛 기록(뒤에 실행이 더 붙었어도)을 담았다
    todo = [(f, runs) for f, runs in sorted(parsed.items(), reverse=True) if (runs or f in groups) and changed(f, runs)]
    while todo:
        f, runs = todo.pop()
        own = groups.get(f, [])
        on = continues(own, runs)
        for n in lens:                                          # 이리로 왔을 곳: 옛 기록이 이 내용(앞 실행)과 같은 출력
            if n > len(runs) or n < len(runs) and (on or run_sig(own[:n]) == run_sig(runs[:n])):
                continue                                        # 잘라 낸 출력은 꼭 같은 다른 출력을 본다
            cut = n == len(runs) and run_sig(own[:n]) == run_sig(runs)
            for o in by_sig.get(run_sig(runs[:n]), ()):
                if o not in seen:
                    x = now(o)
                    if cut and x and not elsewhere(o, x):
                        continue                                # 잘라 낸 출력에는 비었거나 다른 기록을 담게 된 쌍둥이만 상관있다
                    seen.add(o)
                    if x is not None and changed(o, x):         # 비었으면 그 내용이 이리로 왔을 수 있다. 시각만 바뀐 파일은 표시만
                        take(o, x)
        if runs and runs[0].get("started"):                     # 지금 내용이 이것과 꼭 같은 바뀐 출력(사본이나 그 원본)도 함께 본다
            for o in head(runs[0]["started"]):
                x = None if o in seen or o in out else now(o)
                if x and run_sig(x) == run_sig(runs) and changed(o, x):
                    seen.add(o)
                    take(o, x)
        n = len(own)                                            # 그리로 갔을 곳: 지금 내용이 이 옛 내용으로 시작하는 출력
        if not n or f not in whole or not own[0].get("started"):    # 제자리에서 이어 돌았어도 사본이 그리로 갔을 수 있다
            continue
        for o in head(own[0]["started"]):
            if o in seen or o in out:
                continue
            x = now(o)                                          # 돌던 마지막 실행이 그리로 가서 끝났어도 따라간다
            if x and continues(own, x) and changed(o, x) and (len(x) == n or run_sig(groups[o][:n]) != run_sig(own)):
                seen.add(o)
                take(o, x)
    return out


def relink(led, parsed, known):
    """옮기거나 이름을 바꾼 출력을 찾는다. ({새 경로: 옛 경로}, {새 ID를 붙일 장부 경로: ("same"|"grown", 내용이 온 옛 경로)}).
    크기와 모든 실행의 시작 시각·에너지·시작 구조가 옛 기록과 같은 파일만 그 기록의 ID를 잇는다(그런 기록이 없으면 마지막
    실행이 돌던 옛 기록 가운데 그 실행이 끝난 내용인 것: 돌던 출력을 옮긴 뒤 끝난 경우). 옛 기록은 그 내용이
    제자리를 떠났을 때만 내준다: 파일이 없어졌거나, 실행이 하나도 없거나, 다른 내용으로 바뀐 경우.
    장부에 있던 경로의 내용이 다른 옛 기록과 꼭 같게 바뀌었으면 같은 자리에서 다시 돌린 계산일 수 없다(첫 실행이 그대로이고
    그 기록과 제 옛 내용이 다른 데로 가지 않았으면 뒤 실행을 고친 것이고, 같은 기록은 그 새 출력의 백업이다). 그 경로는 그 기록을
    잇고, 이을 수 없으면(그 내용이 제자리에 그대로 있거나 다른 파일이 이었으면) 사본으로 보고 새 ID를 붙인다. 어느 쪽이든
    그 경로의 옛 내용은 자리를 내준 것이라 꼭 같은 다른 파일이 잇는다(옛 폴더를 비켜 두고 새 폴더를 그 이름으로 옮긴 경우,
    맞바꾼 경우). 제 옛 내용 뒤에 실행이 더 붙은 경로는 그런 기록과 이을 때만 옛 내용을 내주고, 아니면 제자리에서 이어 돈
    것으로 보고 ID를 둔다(그런 경로가 정해질 때까지 그 옛 내용을 원할 수 있는 다른 경로는 기다린다). 돌던 마지막 실행이 끝난
    것도 이어 돈 것이다. 다른 옛 기록 뒤에 실행이 더 붙은 내용으로 바뀐 경로는 다른 계산을 가져와 이어 돈 것이라 새 ID를
    붙이고 옛 내용을 내준다(맞바꾸거나 복사해 덮어쓴 뒤 이어 돌린 경우). 다만 제 옛 내용도 그 앞부분과 같으면 뒷 실행만 다시
    돌린 것이다. 제 옛 내용의 앞부분만 남은(뒤 실행을 잘라 낸) 경로는 그 내용과 꼭 같은 다른 출력이 없어지거나 다른 옛 기록과
    꼭 같게 바뀌었으면 그 출력이 수정 시각까지 같은 채로 다른 곳에 옮겨 가 있고(이 파일의 시각은 그 기록과 다르고), 옛 내용
    전체는 그렇게 다른 곳에 옮겨 가 있지 않으면(같은 내용의 쌍둥이가 옮겨 간 것은 빼고) ID를 둔다. 그 밖에 어느 옛 기록과도 같지 않게 바뀐 경로는 다시 돌린 계산으로
    보고 ID를 그대로 두며, 그 옛 내용은 아무도 가져가지 않는다(사본을 두고 다시 돌린 경우).
    내용이 같은 후보가 여럿이면 차례로 가린다: 파일 이름이 같은 것, 자리를 내준 옛 내용(없어진 파일보다 먼저), 끝에서부터
    경로 조각(폴더 이름)이 더 많이 같은 것, 이번에 이은 다른 파일들과 같은 폴더 짝(proj → proj_laptop)인 것, 수정 시각이
    기록과 같은 것. 장부 경로가 새 파일보다 먼저이고, 장부 경로가 아직 고를 수 있는 후보는 새 파일이 가져가지 못한다.
    그래도 가리지 못하면 장부 경로와, 잇지 않으면 장부에서 빠질 옛 내용은 경로 이름 차례로 앞선 짝과 잇는다(내용이 같으니
    값은 같다). 그런 옛 내용은 꼭 같은 내용의 새 파일이 가장 나은 후보가 아니어도 잇는다. 없어진 파일 사이에서 가리지 못한
    새 파일은 잇지 않는다."""
    sig = run_sig
    groups = {}
    for r in led["records"] + led.get("dropped", []):
        groups.setdefault(r["file"], []).append(r)
    for rs in groups.values():
        rs.sort(key=lambda r: r["run_index"])
    whole = {o for o, rs in groups.items() if [r["run_index"] for r in rs] == list(range(len(rs)))}
    by_sig = {}
    for o in sorted(whole):
        by_sig.setdefault(sig(groups[o]), []).append(o)
    left = {f for f, runs in parsed.items() if runs and f in known and sig(groups[f]) != sig(runs)}
    grew = {f for f in left if continues(groups[f], parsed[f])}   # 제자리에서 이어 돈 듯한 출력: 잇지 못하면 ID를 둔다
    fresh = {f for f, runs in parsed.items() if runs and f not in known}
    st = {f: os.stat(f) for f in left | fresh}
    missing = {o for o in whole if o not in parsed and absent(o) == MISSING}
    emptied = {o for o in whole if o in parsed and not parsed[o]}
    exact = lambda f: [o for o in by_sig.get(sig(parsed[f]), []) if o != f and groups[o][0].get("size") in (None, st[f].st_size)]
    by_run = {}                                                 # 마지막 실행이 돌던 옛 기록: (앞 실행, 마지막 실행의 시작 시각) → 경로
    for o in sorted(whole):
        if not groups[o][-1].get("ended") and groups[o][-1].get("started") is not None:
            by_run.setdefault((sig(groups[o][:-1]), groups[o][-1]["started"]), []).append(o)
    fin = lambda f: [o for o in by_run.get((sig(parsed[f][:-1]), parsed[f][-1].get("started")), [])   # 그 실행이 끝난 내용
                     if o != f and len(groups[o]) == len(parsed[f]) and continues(groups[o], parsed[f])]
    moved_in = lambda o: o in left and any(p != o for p in by_sig.get(sig(parsed[o]), []))   # 다른 옛 기록과 꼭 같게 바뀌었다
    hold = {}                                                   # 지금 내용마다 그 내용을 가진 바뀐 출력과 새 출력
    for f in sorted(left | fresh):
        hold.setdefault(sig(parsed[f]), []).append(f)
    out = lambda o: o in missing or o in emptied or moved_in(o)   # 기록한 내용이 자리를 떠났다
    tm = lambda o: groups[o][0].get("mtime_ns")
    held = lambda f, s, t: sum(g != f and (t is None or st[g].st_mtime_ns == t) for g in hold.get(s, ()))   # 내용 s 를 기록 시각 t 그대로
    gone_at = lambda f, s, t: sum(o != f and out(o) and tm(o) == t for o in by_sig.get(s, ()))             # 가진 출력, 그렇게 떠난 기록
    went = lambda f, o: out(o) and (st[f].st_mtime_ns == tm(o)                 # 떠난 쌍둥이가 이리로 왔다: 시각이 같거나, 시각까지
                                    or held(f, sig(groups[o]), tm(o)) < gone_at(f, sig(groups[o]), tm(o)))   # 같은 채로 간 곳이 모자란다
    away = lambda f: held(f, sig(groups[f]), tm(f)) > gone_at(f, sig(groups[f]), tm(f))   # 옛 내용 전체가 시각까지 같은 채로 다른 곳에 있다
    cut = {f for f in left - grew if sig(groups[f][:len(parsed[f])]) == sig(parsed[f])   # 제자리에서 뒤 실행을 잘라 냈다: 꼭 같은
           and not any(went(f, o) for o in exact(f)) and not away(f)}                  # 쌍둥이가 이리로 오지 않았고 옛 내용이 옮겨 가지 않았으면 ID를 둔다
    parts = {}
    want, fixed, users, root_users = {}, {}, {}, {}             # 후보, 짝마다 변하지 않는 점수, 거꾸로 찾기
    ranks = {}                                                  # 대상마다 후보를 변하지 않는 점수 무리로 나눠 높은 차례로
    for f in sorted((left - cut) | fresh):
        cs = exact(f) or ([] if f in grew else fin(f))           # 꼭 같은 옛 기록, 없으면 돌던 실행이 끝난 옛 기록
        if not cs:
            continue
        want[f] = cs
        b = parts[f] if f in parts else parts.setdefault(f, Path(f).parts)
        rank = {}
        for o in cs:
            a = parts[o] if o in parts else parts.setdefault(o, Path(o).parts)
            k = 0
            while k < min(len(a), len(b)) and a[-1 - k] == b[-1 - k]:
                k += 1
            root = (a[:len(a) - k], b[:len(b) - k])            # 끝에서부터 같은 조각 앞의 두 폴더
            fixed[o, f] = (k > 0, k, root)
            rank.setdefault((k > 0, o in left, k), []).append(o)
            users.setdefault(o, set()).add(f)
            root_users.setdefault(root, set()).add(f)
        ranks[f] = sorted(rank.items(), reverse=True)
    same_time = lambda f, o: st[f].st_mtime_ns == groups[o][0].get("mtime_ns")
    gone = missing | emptied | left                             # 기록한 내용이 제자리에 없을 수 있는 경로
    lens = sorted({len(groups[o]) for o in whole}, reverse=True)
    redo = lambda f: (groups[f][0].get("started") is not None and sig(groups[f][:1]) == sig(parsed[f][:1])
                      and not any(o in gone for o in want[f])   # 첫 실행은 그대로이고 같은 내용의 출력도 제자리에 있으며
                      and not any(g != f for g in hold.get(sig(groups[f]), ())))   # 옛 내용이 다른 곳에 가지 않았다: 뒤를 고쳤다
    copied = {f: ("same", next((o for o in want[f] if o not in gone), want[f][0]))
              for f in sorted((left - grew) & set(want)) if not redo(f)}   # 다른 옛 기록과 꼭 같게 바뀐 경로: 다시 돌린 계산이 아니다
    for f in sorted(left - grew - cut - set(want)):                   # 다른 옛 기록 뒤에 실행이 더 붙은 경로: 옮기거나 복사한 뒤 이어 돌렸다
        runs, own = parsed[f], groups[f]
        for n in (n for n in lens if n < len(runs)):             # 장부에 있는 기록 길이만 본다
            p = sorted((o for o in by_sig.get(sig(runs[:n]), []) if o != f), key=lambda o: (o not in gone, o))
            if p:                                               # 제 옛 내용도 그 앞부분과 같으면 제자리에서 뒷 실행만 다시 돌린 것이다
                if sig(own[:n]) != sig(runs[:n]) and any(r.get("started") is not None for r in runs[:n]):
                    copied[f] = ("grown", p[0])
                break
    spill = emptied | set(copied)                               # 잇지 않으면 장부에서 빠질 옛 내용
    moved, taken, roots = {}, set(), {}
    usable = lambda f, o: o not in taken and (o in missing or o in spill)

    def fit(f, o):
        same_name, k, root = fixed[o, f]
        return same_name, o in left, k, roots.get(root, 0)

    def link(f, o):
        moved[f] = o
        taken.add(o)
        r = fixed[o, f][2]
        roots[r] = roots.get(r, 0) + 1
        new_roots.add(r)

    def pick(fs, o):                                            # 가장 나은 대상, 같으면 경로 이름 차례로 앞선 것
        key = lambda f: (f in left, fit(f, o), same_time(f, o))
        top = max(map(key, fs))
        return min(f for f in fs if key(f) == top)
    def waiting(wait):                                          # 기다려야 하는 대상: wait 의 경로를 후보로 둔 것
        return {f for f in open_ if not wait.isdisjoint(want[f])} if wait else set()

    def step(wait, only=None):                                  # 한 차례 잇기. wait 의 경로가 정해질 때까지 그 옛 내용을 원하는 쪽은 기다린다
        held = {o for f, cs in open_.items() if f in left for o in cs if o not in taken}   # 새 파일이 아직 가져가지 못하는 후보
        waits = waiting(wait) if only is None else set(open_) - only
        waits = waits.__contains__
        claims, add = {}, {}
        for f, w in best.items():
            if len(w) == 1 and not waits(f) and (f in left or w[0] not in held):
                claims.setdefault(w[0], []).append(f)
        for o, fs in claims.items():
            key = lambda f: (f in left, score[f], same_time(f, o))
            top = max(map(key, fs))
            w = [f for f in fs if key(f) == top]
            if len(w) == 1:
                add[w[0]] = o
        for f, o in add.items():
            link(f, o)
        if not add:                                             # 장부 경로는 다시 돌린 계산일 수 없으니 가리지 못해도 잇는다
            pairs = sorted((len(best[f]), f, o) for f in best if f in left and not waits(f) for o in best[f])
            pairs.sort(key=lambda p: (score[p[1]], same_time(p[1], p[2])), reverse=True)
            for _, f, o in pairs:
                if f not in moved and o not in taken:
                    add[f] = o
                    link(f, o)
        for wide in (False, True):                              # 잇지 않으면 빠질 옛 내용: 가장 나은 후보인 파일, 그다음 후보인 파일
            if add:
                break
            for o in sorted(spill - taken):
                fs = [f for f, cs in (open_ if wide else best).items()
                      if o in cs and f not in moved and not waits(f) and (f in left or o not in held)]
                if fs:
                    f = pick(fs, o)
                    add[f] = o
                    link(f, o)
        return add

    open_, best, score, dirty, new_roots = {}, {}, {}, set(want), set()
    while True:
        avail = (missing | spill) - taken                       # usable 과 같다
        for f in sorted(dirty):                                 # 후보나 점수가 바뀐 대상만 다시 본다
            cs = [o for o in want[f] if o in avail] if f not in moved else []
            if cs:                                              # 점수는 앞 세 자리가 가장 높은 무리 안에서 같은 폴더 짝 수로 가린다
                top, fixed3 = next(([o for o in os_ if o in avail], k3) for k3, os_ in ranks[f] if any(o in avail for o in os_))
                rs = [roots.get(fixed[o, f][2], 0) for o in top]
                score[f] = fixed3 + (max(rs),)
                open_[f], best[f] = cs, [o for o, r in zip(top, rs) if r == score[f][3]]
            else:
                open_.pop(f, None)
                best.pop(f, None)
        wait = {p for p in grew if p in want and p not in moved                  # 아직 내줄 수 있는 후보가 있는 경로만
                and any(o not in taken and (o in missing or o in spill or o in grew) for o in want[p])}
        new_roots.clear()
        add = step(wait)                                        # wait: 정해지면 옛 내용을 내줄 수 있는 경로
        if not add and waiting(wait):                           # 기다리기만 하고 아무도 잇지 못하면 기다림을 받는 경로부터,
            add = step(set(), only=wait) or step(set())         # 그래도 없으면 모두 기다리지 않고 한 번 더 본다
        if not add:                                             # 뒤 실행만 잘라 낸 듯하고 아무도 옛 내용을 가져가지 않은 경로는 ID를 둔다
            return moved, {f: v for f, v in copied.items() if f not in moved
                           and not (f not in taken and sig(groups[f][:len(parsed[f])]) == sig(parsed[f]))}
        spill |= set(add) & grew                                # 이어 돈 듯했지만 다른 출력을 이었다: 옛 내용이 자리를 내줬다
        gone_now = set(add.values())                            # 가장 나은 후보를 잃은 대상만 다시 본다(나머지는 점수가 그대로다)
        dirty = (set(add) | {g for o in gone_now for g in users.get(o, ()) if o in best.get(g, ())}
                 | {g for o in set(add) & grew for g in users.get(o, ())}
                 | {g for r in new_roots for g in root_users.get(r, ())})


# ---------------------------------------------------------------- 장부

def load(path, check=True):
    try:
        with open(path, encoding="utf-8") as fh:
            led = json.load(fh)
    except FileNotFoundError:
        sys.exit(f"장부가 없다: {path} (먼저 scan 으로 만든다)")
    except OSError as e:
        sys.exit(f"장부를 읽지 못했다: {path} ({e.strerror})")
    except ValueError:                                          # JSON이 아니거나 UTF-8이 아니다
        led = None
    if not (isinstance(led, dict) and isinstance(led.get("records"), list) and isinstance(led.get("derived"), list)):
        sys.exit(f"장부가 아니다: {path} (scan 으로 만든 JSON 장부를 넘긴다. 인자 순서를 확인)")
    if check and (msg := mark_stale(led)):
        refresh(led)
        print("주의: " + "; ".join(msg) + "\n", file=sys.stderr)
    return led


def save(led, path):
    tmp = f"{path}.tmp"
    try:
        with open(tmp, "w", encoding="utf-8") as fh:
            json.dump(led, fh, ensure_ascii=False, indent=1)
        os.replace(tmp, path)
    except OSError as e:
        sys.exit(f"장부를 쓰지 못했다: {path} ({e.strerror})")


def table(head, rows):
    esc = lambda x: str(x).replace("|", "\\|").replace("\n", " ")
    return "\n".join(["| " + " | ".join(head) + " |", "|" + "---|" * len(head)]
                     + ["| " + " | ".join(map(esc, r)) + " |" for r in rows])


def cmd_scan(a):
    led = load(a.ledger, check=False) if os.path.exists(a.ledger) else {"records": [], "derived": []}
    pre = json.loads(json.dumps(led))                           # 바뀐 차이값을 알릴 때 비교할 scan 전 장부
    old = {(r["file"], r["run_index"]): r for r in led["records"]}
    dropped = {(r["file"], r["run_index"]): r for r in led.get("dropped", [])}
    nxt = max([led.get("next_id", 1)] + [1 + int(r["id"][1:]) for r in led["records"] + led.get("dropped", [])]
              + [1 + int(t["id"][1:]) for d in led["derived"] for t in d["terms"]])
    inode = {}                                                  # 같은 파일을 다른 철자(대소문자·링크)로 부를 때
    for r in led["records"] + led.get("dropped", []):
        try:
            st = os.stat(r["file"])
            inode.setdefault((st.st_dev, st.st_ino), r["file"])
        except OSError:
            pass
    known = {r["file"] for r in led["records"] + led.get("dropped", [])}
    files = []
    found, bad = find_outputs(a.paths)
    for f in found:
        if str(f) not in known:
            st = f.stat()
            f = Path(inode.get((st.st_dev, st.st_ino), f))
        files.append(f)
    files = sorted(set(files))
    parsed = {}
    for f in files:
        try:
            parsed[str(f)] = parse_file(f)
        except OSError as e:
            bad["unreadable"].append(f"{e.filename or f} ({e.strerror})")
    files = [f for f in files if str(f) in parsed]
    more = related_changes(led, parsed)                         # 지정한 경로 밖에서 바뀐, 이어질 수 있는 장부 출력
    parsed.update(more)
    files = sorted(set(files) | {Path(o) for o in more})
    moved, copied = relink(led, parsed, known)                  # {새 경로: 옛 경로}, {새 ID를 붙일 장부 경로: 같은 내용의 옛 경로}
    replaced = {f for f in moved if f in known} | set(copied)   # 다른 계산이 들어온 경로: 옛 내용을 다른 데서 찾지 못하면 빠진다
    lost = {r["id"]: r["file"] for r in led["records"] + led.get("dropped", [])
            if r["file"] in replaced and r["file"] not in moved.values()}
    srcs = {moved.get(str(f), str(f)) for f in files if str(f) not in copied}
    at = {}                                                     # 고치기 전 장부의 {경로: ID}
    for r in led["records"] + led.get("dropped", []):
        at.setdefault(r["file"], []).append(r["id"])
    rescanned = set(parsed) | set(moved.values())
    recs = [r for r in led["records"] if r["file"] not in rescanned]
    skipped, changed, held, kept = 0, [], 0, set()
    had = {r["file"] for r in led["records"]}
    for f in files:
        runs = parsed[str(f)]
        src = moved.get(str(f), str(f))                         # 옮긴 출력은 옛 경로의 ID를 이어받는다
        how, twin = copied.get(str(f), (None, None))
        if how:                                                 # 사본이거나 옮기면서 바뀐 출력: 새 ID
            src = None
        came = f"장부의 {twin}와(과) 같은 출력" if how == "same" else f"옛 {twin}의 출력 뒤에 실행이 더 붙은 것"
        ids = sorted((i for i, x in lost.items() if x == str(f)), key=lambda x: int(x[1:]))
        if ids:
            what = f"옛 {src}의 출력" if src else came
            changed.append(f"{', '.join(ids)}: {f.name}에 다른 계산({what})이 들어와 이 실행은 장부에서 빠진다")
        if src is not None and src != str(f):
            changed.append(f"{', '.join(sorted(at.get(src, []), key=lambda x: int(x[1:])))}: 출력을 옮긴 것으로 보고 ID를 "
                           f"그대로 둔다({src} → {f})")
        skipped += not runs
        fresh_ids = []
        for i, r in enumerate(runs):
            r["file"] = str(f)
            r["run_index"] = i
            if (src, i) in dropped:                             # drop 으로 뺀 계산은 다시 넣지 않는다
                held += 1
                was = dropped[(src, i)]
                kept.add(was["id"])
                if not same_run(was, r, key=True):
                    changed.append(f"{was['id']}: drop 으로 뺀 뒤 {f.name}의 이 실행이 바뀌었다({LABEL[base(was)]} "
                                   f"{was['energy_Ha']} → {LABEL[r['status']]} {r['energy_Ha']}). 새 계산을 쓰려면 "
                                   f"drop --restore {was['id']}")
                r["id"] = was["id"]                             # 되살리면 지금 파일의 값이 돌아온다
                r["mtime"] = datetime.fromtimestamp(f.stat().st_mtime).isoformat(timespec="seconds")
                r.update(stamp(f))
                was.clear()
                was.update(r)
                continue
            prev = old.get((src, i))
            if prev:
                r["id"] = prev["id"]
                if not same_run(prev, r):
                    changed.append(f"{r['id']}: {LABEL[base(prev)]} {prev['energy_Ha']} → "
                                   f"{LABEL[r['status']]} {r['energy_Ha']}")
            else:
                r["id"] = f"r{nxt}"
                nxt += 1
                fresh_ids.append(r["id"])
                if src in had:
                    changed.append(f"{r['id']}: {f.name}에 새 실행이 생겼다({i + 1}번째). 이 파일의 앞 실행을 쓰는 "
                                   "차이값은 새 ID로 고친다")
            r["mtime"] = datetime.fromtimestamp(f.stat().st_mtime).isoformat(timespec="seconds")
            r.update(stamp(f))
            recs.append(r)
        if how and fresh_ids:
            changed.append(f"{', '.join(fresh_ids)}: {f.name}에 {came}이 들어와 새 ID를 붙인다")
    vanished = {r["id"] for r in led.get("dropped", []) if r["id"] not in kept and r["file"] in srcs}  # 다시 읽은 파일에 없는 뺀 실행
    gone = ({r["id"] for r in led["records"]} - {r["id"] for r in recs} - set(lost)) | vanished
    changed += [f"{i}: 파일에서 이 실행이 사라졌다" for i in sorted(gone, key=lambda x: int(x[1:]))]
    if "dropped" in led:
        led["dropped"] = [r for r in led["dropped"] if r["id"] not in lost and r["id"] not in vanished]
    led["next_id"] = nxt                                        # 사라진 ID를 다른 계산에 다시 주지 않는다
    led["records"] = sorted(recs, key=lambda r: int(r["id"][1:]))
    led["updated"] = datetime.now().isoformat(timespec="seconds")
    changed += mark_stale({"records": [r for r in led["records"] if r["file"] not in rescanned]})
    changed += refresh(led, judged(pre, rescanned))             # 다시 읽은 계산은 표시가 붙기 전과 비교한다
    save(led, a.ledger)
    print_ledger(led, only=None)
    if skipped:
        print(f"\nCP2K·QE(pw.x) 출력이 아닌 파일 {skipped}개는 건너뜀")
    few = lambda xs: ", ".join(xs[:10]) + (f" 외 {len(xs) - 10}개" if len(xs) > 10 else "")
    bad = {k: list(dict.fromkeys(v)) for k, v in bad.items()}  # 링크 여럿으로 같은 곳에 닿았을 때
    if bad["unreadable"]:
        print(f"\n**열지 못한 파일·폴더 {len(bad['unreadable'])}개(장부에 넣지 못했다):** " + few(bad["unreadable"]))
    if bad["broken"]:
        print(f"\n가리키는 파일이 없는 링크 {len(bad['broken'])}개는 읽지 못함: " + few(bad["broken"]))
    if bad["dangling"]:
        print(f"\n그 밖에 가리키는 곳이 없는 링크 {len(bad['dangling'])}개(폴더 링크였다면 그 아래 출력은 읽지 못했다): "
              + few(bad["dangling"]))
    if bad["loops"]:
        print(f"\n자기를 품은 폴더를 가리키는 링크 {len(bad['loops'])}개는 따라가지 않음: " + few(bad["loops"]))
    if held:
        print(f"\ndrop 으로 뺀 계산 {held}개는 다시 넣지 않음(되살리기: drop --restore)")
    if more:
        print(f"\n지정한 경로 밖에서 장부를 만든 뒤 바뀐 출력 {len(more)}개도 다시 읽었다(이번 출력과 내용이 이어진다): "
              + few(sorted(more)))
    if changed:
        print("\n지난 검사 뒤 바뀐 계산:\n- " + "\n- ".join(changed))


def judged(led, plain=()):
    """장부의 차이값마다 (값, 상태). plain 에 든 경로의 계산은 잠깐의 표시를 걷어 낸 상태로 본다."""
    ids = {}
    for r in led["records"]:
        if r["file"] in plain:
            r = dict(r, status=base(r), reasons=[x for x in r["reasons"] if x not in TRANSIENT])
        ids[r["id"]] = r
    out = {}
    for d in led["derived"]:
        if all(t["id"] in ids for t in d["terms"]):
            e = evaluate(d["name"], d["kind"], d["terms"], d["per"], ids)
            out[d["name"]] = (e["value_eV"], e["status"])
        else:
            out[d["name"]] = (None, "unusable")
    return out


def refresh(led, prior=None):
    """차이값을 지금 장부로 다시 판정한다. 값이나 상태가 바뀐 차이값을 돌려준다(prior 가 있으면 그것과 비교)."""
    ids = {r["id"]: r for r in led["records"]}
    changed = []
    for d in led["derived"]:
        before = (d.get("value_eV"), d.get("status"))
        if prior and d["name"] in prior:
            before = prior[d["name"]]
        gone = [t["id"] for t in d["terms"] if t["id"] not in ids]
        if gone:
            d.update(value_eV=None, status="unusable", reasons=[f"재료가 된 계산 {', '.join(gone)}이(가) 장부에 없다"],
                     notes=[])
        else:
            d.update(evaluate(d["name"], d["kind"], d["terms"], d["per"], ids))
        if d["value_eV"] is None and before[0] is not None:
            d["last_value_eV"] = before[0]
        elif d["value_eV"] is not None:
            d.pop("last_value_eV", None)
        v0, v1 = before[0], d["value_eV"]
        if before[1] != d["status"] or (v0 is None) != (v1 is None) or (v0 is not None and abs(v0 - v1) > 1e-9):
            f = lambda v: "값 없음" if v is None else f"{v:.6f} eV"
            changed.append(f"{d['name']}: {LABEL.get(before[1], before[1])} {f(v0)} → {LABEL[d['status']]} {f(v1)}")
    return changed


def stamp(path):
    st = os.stat(path)
    return {"mtime_ns": st.st_mtime_ns, "size": st.st_size}


def stale(r):
    """장부를 만든 뒤 원본 파일이 바뀌었는가."""
    try:
        now = stamp(r["file"])
    except OSError:
        return False
    if "mtime_ns" in r:
        return (r["mtime_ns"], r.get("size")) != (now["mtime_ns"], now["size"])
    return r.get("mtime") != datetime.fromtimestamp(now["mtime_ns"] / 1e9).isoformat(timespec="seconds")


STALE = "장부를 만든 뒤 원본 파일이 바뀌었다. scan 을 다시 실행"
MISSING = "원본 파일이 없다"
NOREAD = "원본 파일을 열지 못한다"
BACK = "원본 파일이 다시 있다. scan 을 다시 실행"
TRANSIENT = (MISSING, NOREAD, BACK, STALE)                     # 다시 scan하면 거두는 표시


def absent(path):
    """원본 파일을 확인할 수 없는 까닭(MISSING, NOREAD). 있으면 None."""
    try:
        st = os.stat(path)
    except OSError as e:
        return MISSING if e.errno in GONE else NOREAD
    return NOREAD if stat.S_ISREG(st.st_mode) and not os.access(path, os.R_OK) else None


def base(r):
    """잠깐의 표시(없다·열지 못한다·바뀌었다)가 붙기 전 상태. 모르면 지금 상태."""
    return r.get("status_before_missing") or r["status"]


def same_run(old, new, key=False):
    """다시 읽은 실행이 장부에 적힌 것과 같은가(에너지·상태, key 면 시작 구조까지). 없다·열지 못한다·바뀌었다 같은
    잠깐의 표시는 바뀐 것으로 보지 않는다. 그 전 상태를 모르면 새로 사용 불가가 된 것만 바뀐 것으로 본다."""
    if old["energy_Ha"] != new["energy_Ha"] or (key and old.get("start_key") != new.get("start_key")):
        return False
    base = old.get("status_before_missing")
    if base is None and any(x in old["reasons"] for x in TRANSIENT):
        return new["status"] != "unusable" or old["status"] == "unusable"
    return (base or old["status"]) == new["status"]


def mark_stale(led):
    """원본 출력이 바뀌었거나 없어진(열지 못하는) 계산을 확인 필요로 낮추고, 돌아오면 원래 상태로 되돌린다.
    모든 명령이 장부를 읽을 때 부른다."""
    out = []
    for r in led["records"]:
        why = absent(r["file"])
        flag = [x for x in r["reasons"] if x in (MISSING, NOREAD)]
        if why:
            if flag != [why]:
                if not any(x in r["reasons"] for x in TRANSIENT):   # 바뀌었다 표시가 먼저 있으면 그때 적어 둔 상태를 둔다
                    r["status_before_missing"] = r["status"]
                for x in flag:
                    r["reasons"].remove(x)
                r["status"] = worst(r["status"], "check")
                r["reasons"].append(why)
                out.append(f"{r['id']}: {why}({r['file']})")
        elif flag:                                              # 파일이 돌아왔다
            for x in flag:
                r["reasons"].remove(x)
            if stale(r):                                        # 적어 둔 상태는 바뀌었다 표시의 원래 상태로 남긴다
                if STALE not in r["reasons"]:
                    r["status"] = worst(r["status"], "check")
                    r["reasons"].append(STALE)
                out.append(f"{r['id']}: {STALE}({os.path.basename(r['file'])})")
            elif before := r.pop("status_before_missing", None):
                if STALE in r["reasons"]:                       # 기록과 같은 파일이 돌아왔다
                    r["reasons"].remove(STALE)
                r["status"] = before
                out.append(f"{r['id']}: 원본 파일이 다시 있다({r['file']})")
            else:                                               # 옛 버전이 남긴 표시: 원래 상태를 모른다
                r["reasons"].append(BACK)
                out.append(f"{r['id']}: {BACK}({os.path.basename(r['file'])})")
        elif STALE not in r["reasons"] and stale(r):
            if BACK not in r["reasons"]:                        # 다시 읽을 때 진짜 바뀐 것만 알리려고 원래 상태를 적어 둔다
                r["status_before_missing"] = r["status"]
            r["status"] = worst(r["status"], "check")
            r["reasons"].append(STALE)
            out.append(f"{r['id']}: {STALE}({os.path.basename(r['file'])})")
    return out


def cmd_drop(a):
    led = load(a.ledger)
    want = [x for x in re.split(r"[,\s]+", a.ids) if x]
    led.setdefault("dropped", [])
    if a.restore:
        back = [r for r in led["dropped"] if r["id"] in want]
        if set(want) - {r["id"] for r in back}:
            sys.exit("뺀 목록에 없는 ID: " + ", ".join(sorted(set(want) - {r["id"] for r in back})))
        led["dropped"] = [r for r in led["dropped"] if r["id"] not in want]
        led["records"] = sorted(led["records"] + back, key=lambda r: int(r["id"][1:]))
        print(f"되살림: {', '.join(want)}. 지난 검사 때 값이니 scan 을 다시 실행한다.")
        for x in mark_stale({"records": back}):                 # 지난 검사 뒤 파일이 바뀌었으면 확인 필요로 둔다
            print(f"주의: {x}")
    else:
        pick(led, a.ids)
        led["dropped"] += [r for r in led["records"] if r["id"] in want]
        led["records"] = [r for r in led["records"] if r["id"] not in want]
        print(f"뺌: {', '.join(want)}. 같은 파일을 다시 scan 해도 넣지 않는다. 출력 파일은 그대로 있다.")
    refresh(led)
    save(led, a.ledger)
    hit = [d["name"] for d in led["derived"] if any(t["id"] in want for t in d["terms"])]
    if hit:
        print("영향받은 차이값: " + ", ".join(hit))


def common_root(records):
    ps = [os.path.dirname(r["file"]) for r in records]
    return os.path.commonpath(ps) if ps else ""


def pick(led, text):
    want = [x for x in re.split(r"[,\s]+", text or "") if x]
    missing = set(want) - {r["id"] for r in led["records"]}
    if missing:
        sys.exit("장부에 없는 ID: " + ", ".join(sorted(missing)))
    return [r for r in led["records"] if not want or r["id"] in want]


def print_ledger(led, only):
    recs = pick(led, only)
    root = common_root(recs)
    print(f"기준 폴더: {root}\n")
    rows, tw_of = [], twin_ids(led["records"])
    for r in recs:
        e = "-" if r["energy_Ha"] is None else f"{r['energy_Ha']:.8f}"
        rows.append([r["id"], f"{os.path.relpath(r['file'], root)}:{r['energy_line'] or '-'}",
                     r["run_type"] or "?", composition(r["elements"]) or r["natoms"] or "?", e, LABEL[r["status"]],
                     "; ".join(r["reasons"] + r["notes"] + (
                         [f"{tw}와(과) 시작 구조·설정이 같음: 독립된 계산이 아닐 수 있음"]
                         if (tw := tw_of.get(r["id"])) else [])) or "-"])
    print(table(["ID", "파일:행", "종류", "조성", "에너지 (Ha)", "상태", "이유·메모"], rows))
    c = {k: sum(r["status"] == k for r in recs) for k in RANK}
    print(f"\n계산 {len(recs)}개: " + ", ".join(f"{LABEL[k]} {v}" for k, v in c.items()))
    if led["derived"]:
        print("\n### 차이값\n")
        print(table(["이름", "종류", "식", "eV", "kJ/mol", "상태", "이유·메모"],
                    [[d["name"], d["kind"], formula(d),
                      "-" if d.get("value_eV") is None else f"{d['value_eV']:.6f}",
                      "-" if d.get("value_eV") is None else f"{d['value_eV'] / KJMOL_EV:.3f}", LABEL[d["status"]],
                      "; ".join(d["reasons"] + d["notes"]
                                + ([f"지난 값 {d['last_value_eV']:.6f} eV"] if d.get("last_value_eV") is not None
                                   else [])) or "-"] for d in led["derived"]]))


# ---------------------------------------------------------------- 차이값

def parse_terms(text):
    terms = []
    for m in re.finditer(r"([+-]?)\s*(?:(\d+(?:\.\d+)?)\s*\*\s*)?(r\d+)", text):
        c = float(m.group(2) or 1) * (-1 if m.group(1) == "-" else 1)
        terms.append({"id": m.group(3), "coef": c})
    if not terms or re.sub(r"([+-]?)\s*(?:(\d+(?:\.\d+)?)\s*\*\s*)?(r\d+)|\s", "", text):
        sys.exit(f"식을 읽지 못했다: {text!r} (예: 'r3 - r1 - 2*r2')")
    return terms


def same_start(a, b):
    """시작 구조와 설정이 모두 같은가. 자성 초기값처럼 출력에 안 나오는 차이는 알 수 없다."""
    core = lambda r: {k: v for k, v in r["settings"].items() if k not in ("optimizer", "opt_limits")}
    return bool(a["id"] != b["id"] and a["start_key"] and a["start_key"] == b["start_key"]
                and a["run_type"] == b["run_type"] and core(a) == core(b))


def twin_ids(recs, show=5):
    """{ID: 시작 구조·설정이 같은 다른 ID들을 적은 글(장부 차례, show 개를 넘으면 'rA, … 외 N개')}.
    same_start 와 같은 판정을 시작 구조·실행 종류가 같은 무리 안에서 한 번씩만 한다."""
    core = lambda r: {k: v for k, v in r["settings"].items() if k not in ("optimizer", "opt_limits")}
    found = {}
    for x in recs:
        if not x["start_key"]:
            continue
        reps, c = found.setdefault((x["start_key"], x["run_type"]), []), core(x)
        for rc, ids in reps:
            if rc == c:
                ids.append(x["id"])
                break
        else:
            reps.append((c, [x["id"]]))
    out = {}
    for reps in found.values():
        for _, ids in reps:
            for i in ids if len(ids) > 1 else ():
                o = [j for j in ids[:show + 1] if j != i][:show]
                out[i] = ", ".join(o) + (f" 외 {len(ids) - 1 - len(o)}개" if len(ids) - 1 > len(o) else "")
    return out


def composition(el):
    keys = [k for k in ("C", "H") if k in el and "C" in el] + sorted(k for k in el if "C" not in el or k not in "CH")
    return " ".join(k + (str(el[k]) if el[k] != 1 else "") for k in keys)


def formula(d):
    out = ""
    for i, t in enumerate(d["terms"]):
        c = t["coef"]
        sign = "-" if c < 0 else ("+" if i else "")
        out += f" {sign} " if i else sign
        out += (f"{abs(c):g}*" if abs(c) != 1 else "") + t["id"]
    return f"({out})/{d['per']:g}" if d["per"] != 1 else out


HARD = {"functional": "범함수", "dispersion": "분산 보정", "cutoff_Ry": "CUTOFF", "rel_cutoff_Ry": "REL_CUTOFF",
        "ecutwfc_Ry": "ecutwfc", "ecutrho_Ry": "ecutrho", "method": "방법", "hf_fraction": "HF 비율",
        "hf_potential": "HF 퍼텐셜", "solvent_permittivity": "용매 유전율", "efield_au": "전기장",
        "efield_berry": "전기장(Berry 위상)", "tefield": "톱니 퍼텐셜·쌍극자 보정", "isolated": "고립계·경계 보정",
        "gate": "게이트", "gcscf": "GC-SCF", "fcp": "FCP", "ecutfock_Ry": "ecutfock", "spin_orbit": "스핀-궤도 결합",
        "J0_eV": "Hubbard J0", "hubbard_BE_eV": "Hubbard B·E2·E3", "modified_ekin": "수정 운동 에너지(qcutz)",
        "external_forces": "외력(ATOMIC_FORCES)", "bfield": "외부 자기장", "press_kbar": "목표 압력(kbar)"}
SOFT = {"k_grid": "k점 격자", "smearing_K": "전자 온도", "smearing": "스미어링·점유 방식",
        "cell_A": "셀 크기", "periodicity": "주기성", "poisson": "푸아송 풀이", "eps_scf": "eps_scf",
        "conv_thr_Ry": "conv_thr", "spin_treatment": "스핀 처리", "mag_constraint": "자화 구속",
        "exx_qmesh": "EXX q점 격자"}
PER_KIND = {"basis": "기저", "potential": "퍼텐셜", "U_eV": "U", "J_eV": "J"}
CORE = set(HARD) | set(PER_KIND) | {"k_grid", "smearing", "smearing_K", "spin_treatment"}   # 한 계산 안에서 변하지 않는 설정


def ghost_basis(r, k, lab):
    """유령 종류도 기저는 그 원소의 기저로 본다(평형추 보정 조각의 유령 F는 복합체의 F와 같은 기저여야 한다).
    퍼텐셜·U·J는 유령에 없으니 보지 않는다. 좌표 블록으로 원소를 아는 종류만."""
    return k == "basis" and lab in (r["settings"].get("basis") or {}) and lab in r.get("kind_element", {})


def kind_els(r, k, x):
    """종류별 설정 k를 비교할 원소. 원소가 없는 계산은 그 원소를 비교하지 않는다(조성을 모르면 x의 원소).
    기저는 유령 원자의 원소도 본다."""
    els = set(r["elements"])
    if k == "basis":
        els |= {r["kind_element"][lab] for lab in r.get("ghost_kinds", ()) if ghost_basis(r, k, lab)}
    return els or set(x)


def per_element(r, k):
    """종류별 설정(기저·퍼텐셜·U·J)을 원소로 묶는다. {원소: '값 · 값'}. 유령 종류는 기저만 넣는다(퍼텐셜·U·J는 없다).
    U·J가 없는 종류는 0, 이 계산에 값이 있는데 어떤 종류만 빠졌으면 '없음'."""
    own = r["settings"].get(k) or {}
    labs = set(own) | set(r["settings"].get("basis", {})) | set(r["settings"].get("potential", {})) \
        | set(r.get("kind_element", {}))
    uj = k in ("U_eV", "J_eV")
    if not own and not uj:
        return {}
    out, chan, kinds = {}, {}, {}
    for lab in labs:
        if (re.search("ghost", lab, re.I) or lab in r.get("ghost_kinds", ())) and not ghost_basis(r, k, lab):  # 유령은 기저만
            continue
        v, el = str(own.get(lab, 0.0 if uj else "없음")), elem(r, lab)
        if uj and r.get("code") == "QE" and lab in own and (m := re.fullmatch(r"(.+?)-(\d[spdf](?:-\d[spdf])*)", lab)):
            v, el = v + f"({m.group(2)})", elem(r, m.group(1))  # QE 둘째 채널(Fe1-3p 등)은 오비탈까지 견준다
            chan.setdefault(el, {}).setdefault(m.group(2), set()).add(m.group(1))
        else:
            kinds.setdefault(el, set()).add(lab)
        out.setdefault(el, set()).add(v)
    for el, d in chan.items():                                  # 그 채널이 빠진 종류는 주 채널처럼 0으로 본다
        for orb, has in d.items():
            if kinds.get(el, set()) - has:
                out[el].add(f"{0.0}({orb})")
    for el in r["elements"]:
        out.setdefault(el, {str(0.0) if uj else "없음"})
    return {el: " · ".join(sorted(v)) for el, v in out.items()}


def kind_values(r, k, el):
    """원소 el인 종류마다 기저·퍼텐셜 k: {종류: 값}. 유령 종류는 기저만."""
    own = r["settings"].get(k) or {}
    labs = set(own) | set(r["settings"].get("basis", {})) | set(r["settings"].get("potential", {})) \
        | set(r.get("kind_element", {}))
    return {lab: str(own.get(lab, "없음")) for lab in labs if elem(r, lab) == el and
            (not (re.search("ghost", lab, re.I) or lab in r.get("ghost_kinds", ())) or ghost_basis(r, k, lab))}


def atom_values(r, k):
    """원자마다(좌표 순서) 기저·퍼텐셜 k의 값. 유령 원자의 퍼텐셜은 None. 원소 하나에 값이 여럿인데 원자마다 종류를 모르면 None."""
    xyz, own = r.get("xyz"), r["settings"].get(k) or {}
    if not xyz:
        return None
    if len(r.get("xyz_kind") or ()) == len(xyz):
        return [None if a[4] and k != "basis" else str(own.get(lab, "없음")) for a, lab in zip(xyz, r["xyz_kind"])]
    pe = per_element(r, k)
    if any(" · " in pe.get(a[0], "") for a in xyz):
        return None
    return [None if a[4] and k != "basis" else pe.get(a[0], "없음") for a in xyz]


def same_sites(amb, whole, frags):
    """원소 하나에 기저·퍼텐셜이 둘 이상일 때, 조각 원자마다 복합체의 같은 자리 원자와 값이 같게 놓아서 복합체를 덮는가.
    amb: [(설정, 원소, ...)], frags: [(벌 수, 조각, placements(full=True))].
    (True·False·None(모름), 어떻게 놓아도 맞지 않는 [(설정, 원소, 조각, 조각 값, 복합체 값)])."""
    wv = {a[0]: atom_values(whole, a[0]) for a in amb}
    if any(v is None for v in wv.values()):
        return None, []
    n, wrong = [], []
    for c, r, maps in frags:
        fv = {k: atom_values(r, k) for k in wv}
        if any(v is None for v in fv.values()):
            return None, []

        def miss(m, pairs):                                     # 처음 맞지 않는 원자의 (조각 값, 복합체 값)
            return next(((k, el, fv[k][i], wv[k][j]) for k, el in pairs for i, (a, j) in enumerate(zip(r["xyz"], m))
                         if a[0] == el and fv[k][i] is not None and fv[k][i] != wv[k][j]), None)
        pairs = [(a[0], a[1]) for a in amb]
        good = [h for h, m in maps if not miss(m, pairs)]
        if not good:
            for k, el in pairs:
                bad = [miss(m, [(k, el)]) for _, m in maps]
                if maps and all(bad):
                    wrong.append((k, el, r["id"], bad[0][2], bad[0][3]))
        n.append((c, good))
    if wrong:
        return False, wrong
    return covers(n, whole["xyz"]), []


def placements(frag, whole, tol=2e-3, full=False):
    """frag를 평행 이동 하나로 whole 안의 같은 원소 자리에 놓는 방법마다, 진짜 원자가 놓인 whole 번호 집합.
    유령 원자도 같은 이동으로 whole 자리에 놓여야 한다. 좌표가 없으면 None, 놓을 수 없으면 [].
    full이면 (그 집합, frag 원자마다 놓인 whole 번호)."""
    if not frag or not whole:
        return None
    real = [a for a in frag if not a[4]]
    if not real:
        return None
    grid = {}
    for i, (el, x, y, z, g) in enumerate(whole):
        if not g:
            grid.setdefault((el, round(x, 2), round(y, 2), round(z, 2)), []).append(i)

    def near(el, p):
        for dx in (-0.01, 0, 0.01):
            for dy in (-0.01, 0, 0.01):
                for dz in (-0.01, 0, 0.01):
                    for i in grid.get((el, round(p[0] + dx, 2), round(p[1] + dy, 2), round(p[2] + dz, 2)), ()):
                        if sum((a - b) ** 2 for a, b in zip(p, whole[i][1:4])) <= tol * tol:
                            return i
        return None

    count = {}
    for a in whole:
        count[a[0]] = count.get(a[0], 0) + 1
    anchor = min(real, key=lambda a: count.get(a[0], 0))
    out, seen = [], set()
    for w in (a for a in whole if a[0] == anchor[0] and not a[4]):
        t = [w[i] - anchor[i] for i in (1, 2, 3)]
        idx = []
        for a in frag:                                          # 맞지 않는 원자가 나오면 이 이동은 바로 버린다
            j = near(a[0], [a[i] + t[i - 1] for i in (1, 2, 3)])
            if j is None:
                break
            idx.append(j)
        else:
            hit = frozenset(i for i, a in zip(idx, frag) if not a[4])
            if len(hit) == len(real) and hit not in seen:
                seen.add(hit)
                out.append((hit, tuple(idx)) if full else hit)
    return out


def covers(frags, whole, limit=20000):
    """[(개수, 놓는 방법들)]의 조각이 겹치지 않고 whole의 진짜 원자를 모두 덮는가. 경우가 너무 많으면 None.
    정확 덮기로 찾는다: 아직 덮지 않은 원자 가운데 덮을 방법이 가장 적은 원자를 골라 그 방법만 차례로 해 보고, 더는 덮을 수
    없는 원자가 생기거나 어떤 조각의 남은 자리가 남은 벌보다 적어지면 바로 되돌아간다. 놓는 방법이 같은 조각(같은 분자를
    다른 ID로 쓴 것)은 한 조각으로 합친다. 되부름 없이 찾는다(조각 수백 벌도 된다). limit은 해 본 방법 수의 한도다."""
    total = frozenset(i for i, a in enumerate(whole) if not a[4])
    merged = {}
    for n, opts in frags:
        if int(round(n)) > 0:
            merged[frozenset(opts)] = merged.get(frozenset(opts), 0) + int(round(n))
    if not merged or any(not o for o in merged):
        return False
    if sum(n * len(next(iter(o))) for o, n in merged.items()) != len(total):   # 원자 수부터 다르면 찾을 것도 없다
        return False
    left = list(merged.values())                                # 조각마다 남은 벌 수
    opts = [(g, p) for g, o in enumerate(merged) for p in o if p <= total]
    gopts = [[] for _ in left]
    cand = [[] for _ in whole]                                  # 원자 → 그 원자를 덮는 방법 번호
    for o, (g, p) in enumerate(opts):
        gopts[g].append(o)
        for a in p:
            cand[a].append(o)
    live = [len(x) for x in gopts]                              # 조각마다 아직 놓을 수 있는 방법 수
    avail = [len(x) for x in cand]                              # 원자마다 아직 덮을 수 있는 방법 수
    if any(x < n for x, n in zip(live, left)) or any(not avail[a] for a in total):
        return False
    block = [0] * len(opts)                                     # 0이면 아직 고를 수 있는 방법
    done = [False] * len(whole)
    free, ones = set(total), []                                 # 아직 덮지 않은 원자, 덮을 방법이 하나로 줄어든 원자(어림)

    def take(o):                                                # 고르고 막힌 방법을 센다. (되돌릴 기록, 막다른 길인가)
        g, p = opts[o]
        left[g] -= 1
        for a in p:
            done[a] = True
        free.difference_update(p)
        shut = [q for a in p for q in cand[a]] + (gopts[g] if not left[g] else [])
        dead = False
        for q in shut:
            block[q] += 1
            if block[q] == 1:
                live[opts[q][0]] -= 1
                for b in opts[q][1]:
                    avail[b] -= 1
                    dead = dead or not (avail[b] or done[b])
                    if avail[b] == 1 and not done[b]:
                        ones.append(b)
        return (o, shut), dead or any(x < n for x, n in zip(live, left))

    def undo(rec):
        o, shut = rec
        g, p = opts[o]
        for q in reversed(shut):
            block[q] -= 1
            if not block[q]:
                live[opts[q][0]] += 1
                for b in opts[q][1]:
                    avail[b] += 1
        for a in p:
            done[a] = False
        free.update(p)
        left[g] += 1

    stack, steps, work = [], 0, 0
    while True:
        if free:                                                # 덮을 방법이 가장 적은 원자로 내려간다(하나뿐이면 바로)
            best = None
            while ones and best is None:
                a = ones.pop()
                best = a if avail[a] == 1 and not done[a] else None
            for a in free if best is None else ():
                work += 1
                if best is None or avail[a] < avail[best]:
                    best = a
                    if avail[a] <= 1:
                        break
            if work > 100 * limit:                              # 원자가 아주 많을 때 고르는 데 드는 시간의 한도
                return None
            stack.append([[o for o in cand[best] if not block[o]], 0, None])
        elif not any(left):
            return True
        while True:                                             # 맨 위 원자의 다음 방법. 다했으면 앞 원자로 되돌아간다
            if not stack:
                return False
            f = stack[-1]
            if f[2]:
                undo(f[2])
                f[2] = None
            while f[1] < len(f[0]):
                steps += 1
                if steps > limit:
                    return None
                rec, dead = take(f[0][f[1]])
                f[1] += 1
                if not dead:
                    f[2] = rec
                    break
                undo(rec)
            if f[2]:
                break
            stack.pop()


def evaluate(name, kind, terms, per, ids):
    rs = [(t["coef"], ids[t["id"]]) for t in terms]
    status, reasons, notes = "usable", [], []
    for _, r in rs:
        if r["status"] != "usable":
            status = worst(status, r["status"])
            reasons.append(f"{r['id']} {LABEL[r['status']]}({'; '.join(r['reasons'])})")
    if len({r["code"] for _, r in rs}) > 1:
        status = "unusable"
        reasons.append("서로 다른 프로그램의 전체 에너지를 뺐다")

    def differ(key):
        return len({json.dumps(r["settings"].get(key), sort_keys=True) for _, r in rs}) > 1

    hard = dict(HARD)
    if all("xc_id" in r["settings"] for _, r in rs):            # QE는 같은 범함수도 버전마다 이름을 다르게 쓴다
        hard.pop("functional")
        hard["xc_id"] = "범함수(QE 번호)"
    if {r["settings"].get("dispersion") for _, r in rs} & {TS_MBD}:
        hard.pop("dispersion")                                  # 아래에서 따로 본다
        if len({r["settings"].get("dispersion") for _, r in rs} - {TS_MBD, "TS-vdW", "MBD"}) or \
                None in {r["settings"].get("dispersion") for _, r in rs}:
            hard["dispersion"] = "분산 보정"
    bad = [f"{v}({' / '.join(str(r['settings'].get(k, '없음')) for _, r in rs)})" for k, v in hard.items() if differ(k)]
    pk_unk, amb = [], []
    for k, v in PER_KIND.items():                               # 종류 이름이 아니라 원소로 묶는다(Cu_up, Cu1 ...)
        pe = [(r, per_element(r, k)) for _, r in rs]
        if k in ("basis", "potential") and any(x for _, x in pe):
            pk_unk += [f"{v}({r['id']})" for r, x in pe if not x and r["elements"]]
            pe = [(r, x) for r, x in pe if x]
        seen = {}
        for r, x in pe:                                         # 원소가 없는 계산은 그 원소를 비교하지 않는다
            for el in kind_els(r, k, x):
                seen.setdefault(el, set()).add(x.get(el, "없음"))
        bad += [f"{el} {v}({' / '.join(sorted(x))})" for el, x in seen.items() if len(x) > 1]
        for el, x in seen.items() if k in ("basis", "potential") else ():
            if len(x) == 1 and " · " in min(x):                 # 원소 하나에 값이 둘 이상: 아래에서 같은 자리 원자끼리 본다
                labs = {json.dumps(kind_values(r, k, el), sort_keys=True) for r, y in pe if el in kind_els(r, k, y)}
                amb.append((k, el, min(x), len(labs) == 1))     # 자리를 못 보면 종류 이름마다 값이 같은 것으로 갈음한다
    um = {r["settings"]["plus_u_method"] for _, r in rs if "plus_u_method" in r["settings"]}
    if len(um) > 1:
        bad.append(f"DFT+U 방식({' / '.join(sorted(um))})")
    if any(r["code"] == "QE" and "charge" not in r["settings"] for _, r in rs):
        status = worst(status, "check")
        reasons.append("QE 출력에서 전하를 구하지 못했다(종별 원자가·전자 수). 입력에서 같은지 확인")
    if any(r["settings"].get("hubbard_V") or r["settings"].get("hubbard_orbital_resolved") for _, r in rs):
        status = worst(status, "check")
        reasons.append("DFT+U+V·오비탈별 U 값은 출력에서 읽지 않는다. 입력에서 같은지 확인")
    q = [r["settings"].get("charge") for _, r in rs]
    if None not in q and abs(sum(c * x for (c, _), x in zip(rs, q))) > 1e-9:
        status = worst(status, "check" if kind == "other" else "unusable")
        reasons.append("전체 전하가 맞지 않는다")
    if bad:
        status = "unusable"
        reasons.append("설정이 다른 계산끼리 뺐다: " + ", ".join(bad))
    soft = [v for k, v in SOFT.items() if differ(k)]
    if soft:
        status = worst(status, "check")
        reasons.append("다른 설정이 있다: " + ", ".join(soft))
    if len({r["version"] for _, r in rs}) > 1:
        notes.append("프로그램 버전이 다르다")
    status = worst(status, qe_compare(rs, reasons, notes))     # QE: k점·외력·자화 구속·목표 압력
    blind = [r["id"] for _, r in rs if not r["elements"]]
    if blind:
        status = worst(status, "check")
        reasons.append(f"{', '.join(blind)}의 조성을 출력에서 읽지 못해 원소별 원자 수 균형을 검사하지 못했다")
        nat = [r["natoms"] for _, r in rs]
        if None not in nat and kind != "other" and abs(sum(c * x for (c, _), x in zip(rs, nat))) > 1e-9:
            status = "unusable"
            reasons.append("전체 원자 수가 맞지 않는다(" + ", ".join(f"{r['id']} {r['natoms']}개" for _, r in rs) + ")")
    need = {"CP2K": ("functional", "cutoff_Ry"), "QE": ("functional", "ecutwfc_Ry")}
    unk = sorted({f"{HARD[k]}({r['id']})" for _, r in rs for k in need.get(r["code"], ())
                  if r["settings"].get(k) is None and not (k == "cutoff_Ry" and r["settings"].get("method") not in
                                                           (None, "GPW", "GAPW", "GAPW_XC"))})
    unk += pk_unk
    if unk:
        status = worst(status, "check")
        reasons.append("출력에 없어 같은지 비교하지 못한 설정: " + ", ".join(unk))
    disp = {r["settings"].get("dispersion") for _, r in rs}
    if TS_MBD in disp and disp <= {TS_MBD, "TS-vdW", "MBD"}:
        status = worst(status, "check")
        reasons.append("분산 보정이 TS-vdW인지 MBD인지 출력으로 구분하지 못했다. 입력의 vdw_corr 확인")
    last = {}
    for r in ids.values():
        last[r["file"]] = max(last.get(r["file"], -1), r.get("run_index", 0))
    for _, r in rs:
        if r.get("run_index", 0) < last.get(r["file"], 0):
            later = [x["id"] for x in ids.values() if x["file"] == r["file"] and x.get("run_index", 0) > r["run_index"]]
            status = worst(status, "check")
            reasons.append(f"{r['id']}은(는) 파일의 앞선 실행이다. 같은 파일에 뒤 실행 {', '.join(later)}이(가) 있다"
                           "(다시 돌린 계산이면 새 ID로 식을 고친다)")

    bal = {}
    for c, r in rs:
        for el, n in r["elements"].items():
            bal[el] = bal.get(el, 0) + c * n
    off = {el: n for el, n in bal.items() if abs(n) > 1e-9}
    if off and kind != "other":
        status = "unusable"
        reasons.append("원자 수가 맞지 않는다: " + ", ".join(f"{el} {n:+g}" for el, n in off.items()))
    elif off:
        status = worst(status, "check")
        reasons.append("원자 수가 상쇄되지 않는다: " + ", ".join(f"{el} {n:+g}" for el, n in off.items()))

    dup = [(a["id"], b["id"]) for i, (_, a) in enumerate(rs) for _, b in rs[i + 1:] if same_start(a, b)]
    if dup and kind == "relative":
        status = worst(status, "check")
        reasons.append(", ".join(f"{a}와(과) {b}" for a, b in dup)
                       + "는 시작 구조와 설정이 같다. 서로 다른 구조의 비교가 아닐 수 있다")

    refs = [r for c, r in rs if c < 0]
    tops = [r for c, r in rs if c > 0]
    if kind in ("interaction", "adsorption", "binding") and rs:  # 부호 약속과 상관없이 원자가 가장 많은 것이 복합체
        big = max(rs, key=lambda cr: (sum(cr[1]["elements"].values()), cr[0] > 0))
        tops, refs = [big[1]], [r for _, r in rs if r is not big[1]]
        if big[0] < 0:
            notes.append(f"부호 약속: 원자가 가장 많은 {big[1]['id']}을(를) 빼는 식이라 결합이 안정하면 양수다. "
                         "본문의 정의와 부호가 같은지 확인")
    if kind in ("adsorption", "binding"):                   # 원자 하나짜리 기준은 이완할 구조가 없다
        sp = [r["id"] for r in refs if not r["optimized"]
              and not (sum(r["elements"].values()) == 1 and not r.get("ghosts"))]
        if sp:
            status = worst(status, "check")
            reasons.append(f"기준 {', '.join(sp)}이(가) 이완 계산이 아니다. 따로 이완한 구조의 단일점이라는 근거가 "
                           "없으면 흡착·결합 에너지가 아니라 상호작용 에너지(E_int)다")
        sp = [r["id"] for r in tops if not r["optimized"]]
        if sp:
            status = worst(status, "check")
            reasons.append(f"복합체 {', '.join(sp)}이(가) 이완 계산이 아니다")
    if kind == "interaction" and any(r["optimized"] for r in refs):
        status = worst(status, "check")
        reasons.append("조각이 따로 이완된 계산이다. 복합체 안 구조로 고정한 조각이 아니면 E_int가 아니다")
    if kind in ("interaction", "adsorption", "binding") and rs[0][1]["code"] == "CP2K":
        notes.append("원자 중심 기저라 BSSE 보정 여부를 밝혀야 한다")
    if kind in ("adsorption", "binding", "relative"):
        fx = [(c, r["id"], r["settings"].get("fixed_atoms")) for c, r in rs if r["optimized"]]
        unknown = [(i, v) for _, i, v in fx if not isinstance(v, int)]
        if unknown:
            status = worst(status, "check")
            reasons.append("고정 원자 수를 알 수 없다(" + ", ".join(f"{i}: {v or '기록 없음'}" for i, v in unknown)
                           + "). 입력의 FIXED_ATOMS·if_pos에서 복합체와 기준이 같은 원자를 고정했는지 확인")
        elif fx and abs(sum(c * v for c, _, v in fx)) > 1e-9:
            status = worst(status, "check")
            reasons.append("고정 원자 수가 맞지 않는다(" + ", ".join(f"{i} {v}개" for _, i, v in fx)
                           + "). 복합체와 기준에서 같은 원자를 고정했는지 확인")
        elif any(v for _, _, v in fx):
            notes.append("고정 원자: " + ", ".join(f"{i} {v if v is not None else '기록 없음'}" for _, i, v in fx))
    if kind == "interaction":
        whole = tops[0] if tops else None
        if not whole or not whole.get("xyz"):
            notes.append("좌표가 없어 조각이 복합체 안의 구조 그대로인지 검사하지 못했다")
        elif (whole["run_type"] or "").upper() in OPT_TYPES:
            notes.append(f"복합체 {whole['id']}이(가) 구조 최적화 계산이라 출력의 처음 구조만 안다. "
                         "조각 좌표가 최종 구조에서 왔는지 직접 확인")
        else:
            cw = next(c for c, r in rs if r is whole)
            maps = {r["id"]: placements(r.get("xyz"), whole["xyz"], full=True) for r in refs}
            res = {i: v if v is None else [h for h, _ in v] for i, v in maps.items()}
            off = [i for i, v in res.items() if v == []]
            if off:
                status = worst(status, "check")
                reasons.append(f"조각 {', '.join(off)}의 좌표가 복합체 {whole['id']} 안의 위치와 맞지 않는다(평행 이동은 "
                               "허용). 복합체 구조에서 잘라 낸 고정 조각이 아니면 E_int가 아니다")
            elif any(v is None for v in res.values()):
                notes.append("좌표가 없는 조각이 있어 복합체 안의 구조 그대로인지 일부 검사하지 못했다")
            else:
                n = [(abs(c / cw), res[r["id"]]) for c, r in rs if r is not whole]
                whole_n = all(abs(k - round(k)) < 1e-9 for k, _ in n)
                ok = covers(n, whole["xyz"]) if whole_n else None
                fit, wrong = same_sites(amb, whole, [(abs(c / cw), r, maps[r["id"]]) for c, r in rs if r is not whole]) \
                    if ok and amb else (None, [])
                if fit is False:                                # 같은 자리 원자끼리 기저·퍼텐셜이 다르다
                    status = "unusable"
                    reasons.append("설정이 다른 계산끼리 뺐다: " + (", ".join(
                        f"{el} {PER_KIND[k]}(같은 자리 원자가 {i} {x} / {whole['id']} {y})" for k, el, i, x, y in wrong)
                        or ", ".join(f"{el} {PER_KIND[k]}(같은 자리 원자끼리 다름)" for k, el, *_ in amb)))
                elif fit:
                    notes.append("원소 하나에 값이 둘 이상이라 같은 자리 원자끼리 비교했다(모두 같다): "
                                 + ", ".join(f"{el} {PER_KIND[k]}" for k, el, *_ in amb))
                if fit is not None:
                    amb = []
                if ok:
                    notes.append(f"조각 좌표가 복합체 {whole['id']} 안의 위치와 같고, 조각들이 겹치지 않게 복합체의 "
                                 "원자를 모두 덮는다(평행 이동 허용, 0.002 Å 안)")
                elif ok is False:
                    status = worst(status, "check")
                    reasons.append(f"조각마다 복합체 {whole['id']} 안에 놓이지만, 조각들이 복합체의 원자를 겹치지 않게 "
                                   "모두 덮지 않는다(같은 조각을 두 번 셌거나 빠진 부분이 있음). 회전으로만 겹치는 "
                                   "대칭 조각이 아니면 식의 ID와 계수를 고친다")
                elif whole_n:                                   # 찾을 경우가 한도를 넘었다
                    status = worst(status, "check")
                    reasons.append(f"경우가 너무 많아 조각들이 복합체 {whole['id']}의 원자를 겹치지 않게 모두 덮는지 끝까지 "
                                   "검사하지 못했다. 식의 ID와 계수가 복합체를 한 번씩 덮는지 직접 확인")
                else:
                    notes.append("계수가 정수가 아니어서 조각이 복합체를 겹치지 않게 덮는지 검사하지 못했다")
        gh = [bool(r.get("ghosts")) for r in refs]
        if any(gh) and not all(gh):
            status = "unusable"
            reasons.append("유령 원자가 있는 조각과 없는 조각을 섞었다(BSSE를 반만 보정)")
    amb = [a for a in amb if not a[3]]
    if amb:                                                     # 원소로 묶으면 같아 보이지만 어느 원자에 어느 값인지 모른다
        status = worst(status, "check")
        reasons.append(", ".join(f"{el} {PER_KIND[k]}({x})" for k, el, x, _ in amb) + ": 원소 하나에 값이 둘 이상이고 "
                       "종류 이름이 계산마다 달라, 같은 원자에 같은 값을 썼는지 출력으로 확인하지 못했다. 입력의 &KIND와 "
                       "좌표로 확인")
    es = [r["energy_Ha"] for _, r in rs]
    val = None if None in es else sum(c * e for (c, _), e in zip(rs, es)) * HA_EV / per
    if val is None:
        status = "unusable"
    elif kind == "deformation" and (val < 0 or any(not r["optimized"] for r in refs)):
        status = worst(status, "check")
        reasons.append("변형 에너지는 (고정 조각 − 이완 조각)이고 0 이상이어야 한다")
    return {"name": name, "kind": kind, "terms": terms, "per": per, "value_eV": val,
            "status": status, "reasons": reasons, "notes": notes}


def cmd_derive(a):
    led = load(a.ledger)
    ids = {r["id"]: r for r in led["records"]}
    terms = parse_terms(a.formula)
    missing = [t["id"] for t in terms if t["id"] not in ids]
    if missing:
        sys.exit("장부에 없는 ID: " + ", ".join(missing))
    d = evaluate(a.name, a.kind, terms, a.per, ids)
    led["derived"] = [x for x in led["derived"] if x["name"] != a.name] + [d]
    save(led, a.ledger)
    if d["value_eV"] is None:
        print(f"{a.name}: 값을 낼 수 없음")
    else:
        v = d["value_eV"]
        print(f"{a.name} = {formula(d)} = {v:.6f} eV = {v * 1000:.2f} meV = {v / KJMOL_EV:.3f} kJ/mol")
    print(f"상태: {LABEL[d['status']]}")
    for x in d["reasons"]:
        print(f"- {x}")
    for x in d["notes"]:
        print(f"- (메모) {x}")


# ---------------------------------------------------------------- 설정

def cmd_settings(a):
    led = load(a.ledger)
    rs = pick(led, a.ids)
    if not rs:
        sys.exit("고른 계산이 없다")
    keys = []
    for r in rs:
        keys += [k for k in r["settings"] if k not in keys]
    rows_same, rows_diff = [["program", ", ".join(sorted({f"{r['code']} {r['version']}" for r in rs}))]], []
    for k in keys:
        if k in PER_KIND:                                       # 종류 이름이 아니라 원소로 묶는다(Ow → O)
            per = [(r, per_element(r, k)) for r in rs]
            els = sorted(set().union(*(x for _, x in per)))
            diff = []
            same = []
            for el in els:
                vals = {}
                for r, x in per:                                # 그 원소가 있는 계산끼리만 비교한다
                    if el in kind_els(r, k, x):
                        vals.setdefault(x.get(el, "기록 없음"), []).append(r["id"])
                if len(vals) > 1:
                    diff.append(f"{el} " + "; ".join(f"{v} ← {', '.join(i)}" for v, i in vals.items()))
                elif vals:
                    same.append(f"{el}: {next(iter(vals))}")
            if same or not diff:                                # 같은 원소는 공통 설정에, 다른 원소만 아래에
                rows_same.append([k, ", ".join(same)])
            if diff:
                rows_diff.append([k, " | ".join(diff)])
            continue
        vals = {}
        for r in rs:
            v = r["settings"].get(k)
            vals.setdefault("기록 없음" if v is None else json.dumps(v, ensure_ascii=False), []).append(r["id"])
        if len(vals) == 1:
            rows_same.append([k, next(iter(vals))])
        else:
            rows_diff.append([k, "; ".join(f"{v} ← {', '.join(i)}" for v, i in vals.items())])
    for row in rows_same + rows_diff:                           # 격자가 아니다: 대칭이 다르면 같은 격자도 수가 다르다
        row[0] = "n_kpoints(대칭으로 줄인 수)" if row[0] == "n_kpoints" else row[0]
    kin = {}                                                    # QE k점은 입력의 K_POINTS로 적는다(출력엔 줄인 수만 있다)
    for r in rs:
        if r["code"] == "QE":
            kin.setdefault(r.get("qe_extra", {}).get("k_input", "기록 없음"), []).append(r["id"])
    if len(kin) == 1:
        rows_same.append(["k_points(입력)", next(iter(kin))])
    elif kin:
        rows_diff.append(["k_points(입력)", "; ".join(f"{v} ← {', '.join(i)}" for v, i in kin.items())])
    print("### 공통 설정\n\n" + table(["항목", "값"], rows_same))
    if any(r["settings"].get("periodicity", "NONE") != "NONE" and "k_scheme" not in r["settings"] for r in rs):
        print("\n주기 계산인데 k점 격자 기록이 없다. KPOINTS 절이 없으면 Γ점만 쓴 것이니 입력에서 확인해 본문에 적는다.")
    if rows_diff:
        print("\n### 계산마다 다른 설정\n\n" + table(["항목", "값 ← 계산"], rows_diff))
    fixed = any("fixed_atoms" in r["settings"] for r in rs)
    print("\n### 출력만으로 알 수 없어 따로 확인할 것\n\n"
          "- 구조 출처, 슬랩 두께, 진공 두께" + ("" if fixed else ", 고정한 원자") + "\n- 컷오프·k점·셀 크기 수렴 시험\n"
          "- BSSE 보정, 쌍극자 보정\n- 진동수 계산(극소점 확인), 영점 에너지"
          + ("" if any("opt_limits" in r["settings"] for r in rs) else "\n- 구조 최적화 기준(힘·변위)")
          + ("\n- k점 격자(QE 출력에는 대칭으로 줄인 k점 수만 있다. 입력의 K_POINTS를 본다)"
             if any(r["code"] == "QE" and "k_input" not in r.get("qe_extra", {}) for r in rs) else "")
          + ("\n- EXX q점 격자(nqx1·nqx2·nqx3). 옛 QE 출력에는 격자가 없다"
             if any(r["code"] == "QE" and r["settings"].get("hf_fraction")
                    and not re.fullmatch(r"\d+x\d+x\d+", r["settings"].get("exx_qmesh", "")) for r in rs) else "")
          + ("\n- 외력(ATOMIC_FORCES) 값. 출력에는 외력이 한 일만 있다"
             if any("external_forces" in r["settings"] and "forces_sig" not in r.get("qe_extra", {}) for r in rs) else "")
          + ("\n- 자화 구속의 종류와 목표(constrained_magnetization, angle1·angle2, fixed_magnetization)"
             if any("목표" not in r["settings"].get("mag_constraint", "목표") for r in rs) else "")
          + ("\n- 스핀 처리(스핀 분극, 비공선, 스핀-궤도 결합)"
             if any(not {"spin", "spin_treatment"} & set(r["settings"]) for r in rs) else "")
          + ("\n- 셀 최적화의 목표 압력(press). 장부에는 0이 아닌 압력만 press_kbar로 적힌다"
             if any((r["run_type"] or "").startswith("vc-") and "press_kbar" not in r["settings"] for r in rs) else ""))
    dois = [d for r in rs for d in r["dois"]]
    if dois:
        print("\n### 프로그램이 출력에 적은 참고문헌 DOI\n\n쓴 방법에 해당하는 것만 골라 서지 정보를 확인한 뒤 인용한다.\n\n- "
              + "\n- ".join(dict.fromkeys(dois)))
    bad = [r["id"] for r in rs if r["status"] != "usable"]
    if bad:
        print(f"\n주의: {', '.join(bad)}은(는) 결과로 쓸 수 있는 상태가 아니다.")


# ---------------------------------------------------------------- 원고 대조

U_ALT = (r"kJ\s*/\s*mol|kJ[\s·⋅]*mol\s*\^?\s*-\s*1|kcal\s*/\s*mol|kcal[\s·⋅]*mol\s*\^?\s*-\s*1|"
         r"meV|eV|mHa|Ha(?:rtrees?)?|hartrees?|mRy|Ry(?:dbergs?)?|a\.u\.|E_\s*h")
U_RE = r"(?P<unit>" + U_ALT + r")(?![A-Za-z])"
NUM_T = r"[-+]?\d+(?:\.\d+)?(?:\(\d+\))?"
ONE = NUM_T + r"(?:\s*\))?"
SEP = r"\s*(?:«CITE»\s*)?(?:±|,\s*and|,|;|and|to|or|vs\.?|/|–|과|와|및|에서|~|\()\s*"
QTY = re.compile(r"(?<![\w.])(?P<nums>" + ONE + r"(?:" + SEP + ONE + r"){0,30})\s*\)?\s*(?:\([^)\d]*\)\s*)?" + U_RE)
PER = re.compile(r"\s*(?:(?:/|per\b|\\per)\s*\\?\s*[^\s.,;)|&]+|\(\s*per\s+[^)]*\)|"
                 r"[.·]?\s*\\?(?:[A-Za-zÅ]+\.?)+\s*\^\s*\(?\s*-\s*\d|\([^()]{1,20}\)\s*\^\s*\(?\s*-\s*\d)")
PER_PRE = re.compile(r"(?<![A-Za-z])(?<!as\s)per[\s-]+(?!(?:cent|se|Eq|equation|Ref|the|our|their|its)\b)[A-Za-z][\w.]*"
                     r"(?:\s+(?!(?:is|are|was|were|of|and|or|in|on|at|for|with|by|to|from|the|amounts?|equals?|becomes?|gives?|"
                     r"yields?|reaches|lies|remains?)\b)[A-Za-z]\w*)?|"
                     r"(?:divid(?:ed|ing|e)|normali[sz](?:ed|ing|e)|scal(?:ed|ing|e))\s+by\s+(?:the\s+)?(?:total\s+)?number\s+of\s+"
                     r"(?:[A-Za-z]\w*\s+(?!(?:is|are|was|were|and|or|in|on|at|for|with|to|gives?|yields?|amounts?)\b))?[A-Za-z]\w*|"
                     r"energ(?:y|ies)\s*/\s*(?:atom|molecule|cell|f\.\s*u\.|formula\s+unit|adsorbate|site|bond)s?\b|"
                     r"(?P<ko>[가-힣A-Za-z0-9]+)\s*(?:하나|한\s*개|1\s*개)?\s*당(?:으로)?(?![가-힣])|"
                     r"[가-힣]+\s*(?:의\s*)?(?:개\s*)?수로\s*나누", re.I)   # 값 앞에 쓴 나눈 기준('per atom', 'per-atom', '원자당')
KO_DANG = set("해 상 타 적 정 담 감 배 할 부 식 혈 사 일 마 강 본 충 전 성 과 단 다 유 무 여 야 공 민 창 입 탈 불 노 가 두 서 학 "
              "명 제 젖 엿 당 포도".split())                     # '해당', '상당', '포도당'처럼 '당'으로 끝나는 다른 낱말
PER_PLACE = (r"(?:adsorbed|placed|located|positioned|deposited|introduced|inserted|removed|added|created|substituted|"
             r"doped|bound|attached|present|included|contained|chemisorbed|physisorbed|co-?adsorbed|intercalated|embedded|"
             r"anchored|loaded|trapped|dissolved|confined|encapsulated|coordinated|accommodated|stored|dispersed|supported|"
             r"grafted|bonded|dissociated|hydrogenated|adsorbing|occupying|sitting|residing|remaining|lying)\b")   # 수를 센 말 뒤의 놓인 꼴('one molecule adsorbed per cell')
PER_CW = (r"(?:(?<![\w.])\d+(?:\.\d+)?|\b(?:one|two|three|four|five|six|seven|eight|nine|ten|single|each|several|"
          r"number\s+of)\b)\s*(?P<w>(?:(?!(?:and|or|but|while)\b)(?!(?:is|are|was|were|be|been)\b(?!\s+" + PER_PLACE + r"))[^\s,;]+\s+)")
PER_COUNT = re.compile(PER_CW + r"{0,3})$", re.I)
PER_COUNT0 = re.compile(r"(?:(?<![\w.])\d+(?:\.\d+)?|\b(?:one|two|three|four|five|six|seven|eight|nine|ten|single|each|several|"
                        r"number\s+of)\b)\s*(?P<w>(?:[^\s,;]+\s+){0,3})$", re.I)   # 가장 앞의 셈('one activation and two per')
# 수를 센 말: 'one molecule per cell', 'one (oxygen) vacancy per supercell', '4 k-points per direction', 'the number of X per cell'
PER_IDIOM = re.compile(r"per[\s-]+(?:(?:SCF|MD|ionic|electronic|optimi[sz]ation|geometry|relaxation)[\s-]+)?"
                       r"(?:default|cycles?|steps?|iterations?|runs?|nodes?|cores?|CPUs?|GPUs?|processors?|threads?|tasks?|"
                       r"jobs?|seconds?|minutes?|hours?|days?|directions?|dimensions?|axis|axes)\b"
                       r"(?![\s-]+(?:atoms?|sites?|edges?|molecules?|adsorbates?|cells?|units?|bonds?|ions?|layers?|pairs?|"
                       r"rows?|surfaces?|facets?|areas?)\b)", re.I)
# 나눈 기준이 아닌 관용구('per default', 'cost per SCF cycle', 'k-points per direction'). 'per step atom'은 나눈 기준이다
PER_UNIT = re.compile(r"\s*\)?\s*(?:" + U_ALT + r")(?![A-Za-z])")
HEAD_U = (re.compile(r"[(\[]\s*" + U_RE + r"\s*(?P<tail>(?:/|per\b)[^)\]]*|[.·]?\s*\\?(?:[A-Za-zÅ]+\.?)+\s*\^\s*-\s*\d\s*)?[)\]]"),
          re.compile(r"/\s*" + U_RE + r"(?P<tail>\s*(?:per\s+\w+|/\s*\\?[A-Za-zÅ]+|[.·]?\s*\\?(?:[A-Za-zÅ]+\.?)+\s*\^\s*-\s*\d))?"),
          re.compile(r"^\s*(?:energ(?:y|ies)\s+)?" + U_RE + r"(?P<tail>\s*(?:per\s+\w+|/\s*\\?[A-Za-zÅ.]+))?\s*$", re.I))
TERMS = {"ads": r"(?:ad|physi|chemi)sorption[\s_]+energ|\bE\s*[_^]?\s*(?:ads?|adsorption)\b|\bE\s*[_^]\s*b(?:ind(?:ing)?)?\b|"
                r"\bE\s*_?\s*binding\b|binding[\s_]+energ|energ(?:y|ies)\s+of\s+(?:(?:ad|physi|chemi)sorption|binding)\b|"
                r"흡착\s*에너지|결합\s*에너지",
         "interaction": r"interaction[\s_]+energ|\bE\s*[_^]?\s*int(?:eraction)?\b|energ(?:y|ies)\s+of\s+interaction\b|상호작용\s*에너지",
         "deformation": r"(?:deformation|distortion|strain)[\s_]+energ|\bE\s*[_^]?\s*def(?:ormation)?\b|"
                        r"energ(?:y|ies)\s+of\s+(?:deformation|distortion)\b|변형\s*에너지",
         "gap": r"(?:band|HOMO\s*[-–]?\s*LUMO|optical|fundamental|electronic|direct|indirect|energy|quasi-?particle)"
                r"\s*[-–]?\s*gaps?\b|\bE\s*_\s*g(?:ap)?\b|\bgaps?\s+(?:of|is|was|were|are|=|opens|closes)\b|밴드\s*갭|에너지\s*갭|갭",
         "fermi": r"fermi\s*(?:level|energ)|\bE\s*_\s*F\b|페르미\s*(?:준위|에너지|레벨)",
         "total": r"total\s+energ(?:y|ies)(?!\s+differences?)|전체\s*에너지|총\s*에너지"}
DELTA = "Δ∆𝚫𝛥𝜟𝝙𝞓"                                               # 그리스 대문자 델타, 증분 기호(U+2206), 수식 글꼴 델타
NAMES = dict(TERMS, free=r"free[\s-]+energ|\bGibbs\b|깁스|기브스|(?:\\?Delta|[" + DELTA + r"])\s*[GH](?![a-z])|자유\s*에너지|"
                        r"enthalp|엔탈피",                     # 장부에는 자유 에너지·엔탈피가 없다
             misc=r"barrier|activation|formation\s+energ|reaction\s+energ|dissociation\s+energ|cohesive|surface\s+energ|"
                  r"장벽|활성화|형성\s*에너지|반응\s*에너지|해리\s*에너지",
             weak=r"migration|diffusion|vacancy")                # 다른 이름을 꾸밀 때가 많은 낱말
NAME_RE = re.compile(r"(?=[^\W\d_]|[\\∆])(?:" + "|".join(f"(?P<{k}>{p})" for k, p in NAMES.items()) + ")", re.I)  # 글자에서만 시작한다
KNAME = {"ads": "흡착·결합 에너지", "interaction": "상호작용 에너지", "deformation": "변형 에너지", "gap": "갭",
         "fermi": "페르미 준위", "total": "전체 에너지", "misc": "장벽·형성·반응 에너지 같은 다른 물리량", "free": "자유 에너지·엔탈피"}
LIST = re.compile(r"(?P<rel>rel\w*[\s_-]*cut\s*-?\s*off\w*|relative\s+cut\s*-?\s*offs?|상대\s*컷오프)|"
                  r"(?P<rho>ecutrho|(?:(?:charge|electron(?:ic)?)[\s-]*)?densit(?:y|ies)|전하\s*밀도)|"
                  r"(?P<wfc>ecutwfc|wave\s*-?\s*functions?|kinetic(?:[\s-]*energy)?|파동\s*함수)|"
                  r"(?P<cut>(?<!\w)cut\s*-?\s*offs?|컷오프)|"
                  r"(?P<free>free[\s-]+energ\w*|\bGibbs\b|깁스|(?:\\?Delta|[" + DELTA + r"])\s*G(?![a-z]))|"
                  r"(?P<ads>adsorption|binding|흡착|결합|\bE\s*[_^]\s*(?:ads?|adsorption|b(?:ind(?:ing)?)?)\b)|"
                  r"(?P<interaction>interaction|상호작용|\bE\s*[_^]\s*int(?:eraction)?\b)|"
                  r"(?P<deformation>deformation|distortion|변형|\bE\s*[_^]\s*def(?:ormation)?\b)|"
                  r"(?P<gap>\bgaps?\b|갭|\bE\s*_\s*g(?:ap)?\b)|(?P<fermi>fermi|페르미|\bE\s*_\s*F\b)|"
                  r"(?P<total>\btotal\b|전체|총)|(?P<misc>barrier|activation|formation|reaction|장벽|활성화|형성|반응)", re.I)
CUTF = {"rel", "rho", "wfc", "cut", "cp2k"}                    # 컷오프 이름. 에너지 이름과 한 목록으로 잇지 않는다
CUTK = re.compile(r"(?P<rel>rel\w*[\s_-]*cut\s*-?\s*off\w*|relative\s+(?:density\s+)?cut\s*-?\s*off|상대\s*컷오프)|"
                  r"(?P<rho>ecutrho|(?:charge[\s-]*)?density\s+cut\s*-?\s*off|cut\s*-?\s*off\s+(?:for|of|on)\s+the\s+"
                  r"(?:charge\s+)?density|전하\s*밀도\s*컷오프)|"
                  r"(?P<wfc>ecutwfc|(?:wave\s*-?\s*functions?|kinetic(?:[\s-]*energy)?)\s+cut\s*-?\s*off|"
                  r"cut\s*-?\s*off\s+(?:for|of|on)\s+the\s+wave\s*-?\s*functions?|파동\s*함수\s*컷오프)|"
                  r"(?P<pw>plane[\s-]*wave(?:\s+(?:energy|basis))?\s+cut\s*-?\s*off|energy\s+cut\s*-?\s*off|ENCUT)|"
                  r"(?P<cut>(?<!\w)cut\s*-?\s*offs?|컷오프)", re.I)
POSTCUT = re.compile(r"\s*(?:\(\s*|(?:(?:kinetic[\s-]+)?(?:energy[\s-]+)?cut\s*-?\s*offs?\s+)?(?:for|on|of)\s+(?:the\s+)?)(?:(?P<rel>REL_?CUTOFF|rel(?:ative)?[\s_-]*cut\s*-?\s*off)|"
                     r"(?P<cut>CUTOFF)|(?P<rho>ecutrho|(?:(?:charge|electron(?:ic)?)[\s-]*)?densit(?:y|ies)|전하\s*밀도)|"
                     r"(?P<wfc>ecutwfc|wave\s*-?\s*functions?|파동\s*함수))(?![\w-])", re.I)
PRECUT = re.compile(r"\s*(?:(?P<rel>REL_?CUTOFF|rel(?:ative)?[\s_-]*cut\s*-?\s*off)|(?P<cut>(?-i:CUTOFF))|"
                    r"(?P<rho>ecutrho|(?:(?:charge|electron(?:ic)?)[\s-]*)?densit(?:y|ies)[\s-]+cut\s*-?\s*offs?)|"
                    r"(?P<wfc>ecutwfc|(?:wave\s*-?\s*functions?|orbitals?|kinetic(?:[\s-]+energy)?)[\s-]+cut\s*-?\s*offs?))"
                    r"(?![\w-])", re.I)                                # 값 바로 뒤 컷오프 이름('400 Ry REL_CUTOFF')
CLAUSE_CUT = re.compile(r"(?P<rel>REL_?CUTOFF|rel(?:ative)?[\s_-]*cut\s*-?\s*off)|"
                        r"(?P<rho>ecutrho|(?:(?:charge|electron(?:ic)?)[\s-]*)?densit(?:y|ies)"
                        r"(?![\s-]*(?:functional|of\s+states|difference))|전하\s*밀도(?!\s*차))|"
                        r"(?P<wfc>ecutwfc|wave\s*-?\s*functions?|파동\s*함수)", re.I)   # 값이 든 마디 안의 종류 낱말
CUT_CTX = re.compile(r"cut\s*-?\s*off|ecut|plane[\s-]*waves?|expan(?:ded|sion)|basis|truncat|up\s+to|컷오프|평면파|전개|까지",
                     re.I)                                      # 컷오프·평면파 전개를 말하는 문장
ALLOW = {"rel": {"rel_cutoff"}, "rho": {"cutoff", "ecutrho"}, "wfc": {"ecutwfc"}, "pw": {"cutoff", "ecutwfc"},
         "cut": {"cutoff", "ecutwfc", "ecutrho"}, "cp2k": {"cutoff"}, None: {"cutoff", "rel_cutoff", "ecutwfc", "ecutrho"}}
CNAME = {"rel": "상대 컷오프(REL_CUTOFF)", "rho": "밀도 컷오프", "wfc": "파동함수 컷오프(ecutwfc)", "pw": "평면파 컷오프",
         "cut": "컷오프", "cp2k": "CUTOFF"}
THRW = re.compile(r"threshold|criteri(?:on|a)|tolerance|EPS_SCF|conv_thr|수렴\s*(?:기준|조건|한계|문턱)", re.I)
SMEARW = re.compile(r"smearing|broadening|degauss|스미어링", re.I)
SMEAR_POST = re.compile(r"^\s*\)?\s*(?:of\s+)?(?:(?!(?:without|with|using|by|for|in|from|and|or|at)\b)\S+\s+){0,2}"
                        r"(?:smearing|broadening)", re.I)
RELAX = re.compile(r"force|relax|geometr|ionic|optimi[sz]|BFGS|etot_conv|forc_conv|EPS_DEFAULT|MAX_FORCE|RMS_FORCE|"
                   r"MAX_DR|RMS_DR|displacement|구조\s*최적화|힘", re.I)
UATT = re.compile(r"(?:(?<![A-Za-z+])(?<!\+\s)(?<!\+\s\s)U(?![A-Za-z])|Hubbard)(?P<gap>[^.;\d]{0,25}"  # 'U = 3 eV와 5 eV'의 5도 U
                  r"(?:[-+]?\d+(?:\.\d+)?\s*(?:m?eV)?\s*(?:\((?:[^().;\d]|\d[spdf]){0,12}\)\s*)?(?:(?:on|for|to|at|in)\s+[^.;\d,]{0,15}?\s*)?"
                  r"(?:,|and|or|와|과|및|/)\s*[^.;\d]{0,6}){0,6})$")
UWORD = re.compile(r"energ|gap|barrier|level|에너지|갭|장벽|준위", re.I)
UTOK = re.compile(r"(?<![A-Za-z+])(?<!\+\s)(?<!\+\s\s)U(?![A-Za-z])|Hubbard")   # DFT+U 같은 방법 이름은 빼고
UNEXT = re.compile(r"\s*[_({\[]?\s*[A-Z][a-z]?(?:\s*\d[spdf])?\s*[)}\]]?\s*(?:,\s*(?:and\s+)?|and\s+|와\s*|과\s*|및\s*|/\s*)")


def u_here(unit, pre):
    """값 바로 앞에 U가 있어 U 설정값으로 읽을 값인가."""
    return unit in ("eV", "meV") and (u := UATT.search(pre)) is not None and not UWORD.search(u.group("gap"))
DF = set("Sc Ti V Cr Mn Fe Co Ni Cu Zn Y Zr Nb Mo Tc Ru Rh Pd Ag Cd Hf Ta W Re Os Ir Pt Au Hg La Ce Pr Nd Pm Sm Eu Gd "
         "Tb Dy Ho Er Tm Yb Lu Ac Th Pa Np Pu Am Cm".split())
AMBIG = {"In", "As", "At", "Be", "No", "Am", "V", "W", "Y", "I"}         # 영어 낱말·다른 기호와 겹치는 원소 기호
CUE = re.compile(r"report|previous|literature|experiment|expt|exp\.|reference|\bref\.|\brefs\.|보고|문헌|선행|실험|참고", re.I)
COMPARE = re.compile(r"agree|consisten|compar|in (?:good |excellent |reasonable )?(?:line|agreement)|match|close to|"
                     r"\bthan\b|deviat|similar|reproduc|잘\s*맞|일치|비교|보다|가깝|재현", re.I)
REFNO = re.compile(r"(?:Fig(?:ure)?s?\.?|Tab(?:le)?s?\.?|Eq(?:uation)?s?\.?|Refs?\.?|Sec(?:tion)?s?\.?|Schemes?|"
                   r"Steps?|그림|표|식)\s*(?:\d+[a-z]?\s*(?:,|and|&|–|-)\s*)*$", re.I)
OWN = re.compile(r"\bour\b|\bwe\b|this (?:work|study)|본 연구|우리|calculated|computed", re.I)
LOOSE = re.compile(r"(?<![A-Za-z])(?:kJ|kcal|m?eV|m?Ry|m?Ha|hartree|a\.u\.|E_?\s?h(?![A-Za-z]))|\\(?:SI|qty)\w*|"
                   r"\\(?:milli|kilo|electronvolt|electron|joule|calorie|hartree|rydberg)(?![A-Za-z])")
ABBR = re.compile(r"(?<![A-Za-z])(?:figs?|eqs?|refs?|tabs?|secs?|sects?|chaps?|approx|ca|al|vs|conf|cf|nos?|calc|"
                  r"expt|exp|resp|suppl?|i\.e|e\.g|ibid|vol|pp?|eds?|etc|dr|prof|comm|priv|viz)$", re.I)
RESP = re.compile(r"respectively|각각")
APPOS = re.compile(r",\s*(?:(?:and|but|or|just|much|exactly)\s+)?"
                   r"(?:(?:which|that|who|whose|where|defined|computed|calculated|obtained|evaluated|given|being|"
                   r"like|unlike|as\s+opposed\s+to|as\s+(?:with|in|for)|similar(?:ly)?\s+to|namely|rather\s+than|instead\s+of|"
                   r"in\s+contrast\s+to|contrary\s+to|compared\s+(?:to|with)|not|without|excluding|before|apart\s+from|besides|"
                   r"as\s+well\s+as|together\s+with|along(?:side|\s+with)|in\s+addition\s+to|relative\s+to)\b|"
                   r"(?:i\.\s*e|e\.\s*g)\.\s*,?)[^,;]*,|"
                   r",[^,;=]*=[^,;]*,|\([^()]*\)|\[[^\[\]]*\]|"
                   r"—[^—,;]{0,80}—|\s–\s[^–,;]{0,80}?\s–\s", re.I)  # 삽입구(', which ...,', ', like X,', ', i.e. X,', 괄호, 줄표)
APPOS_KO = re.compile(r"(?:[^\s,;]+\s+)?[^\s,;]+(?:이|가)\s*아(?:니(?:라|고)|닌)\s|"
                      r"(?:[^\s,;]+\s+)?[^\s,;]+(?:와|과)\s*(?:달리|마찬가지로|같이|비교하면|비교해|비해서?)\s")  # 'X가 아니라', 'X와 달리'의 X
ATT = re.compile(r"\w*\s*(?:[(\[]|,|:|of\b|,?\s*(?:which|that)\s+(?:is|was|are|were|amounts?\s+to|equals?)\b)"
                 r"\s*(?:(?:about|approximately|around|only|just|roughly|nearly|ca\.?)\b\s*)?(?:[≈~<>≤≥]\s*)?", re.I)
# 이름에 값이 바로 붙은 꼴: 'X (V', 'X, V', 'X of V', 'X, which is V'
KWORD = (r"(?:(?P<ads>adsorption|binding|흡착|결합)|(?P<interaction>interaction|상호작용)|"
         r"(?P<deformation>deformation|distortion|변형))")       # 'energy' 없이 쓴 이름
ADJ = re.compile(KWORD + r"\s*[(\[]\s*(?:[≈~]\s*)?$", re.I)  # 'The adsorption (V1) and interaction (V2) energies'
KONLY = re.compile(r"\s*" + KWORD + r"(?:\s+energ\w*)?\s*", re.I)   # '-0.227 eV (interaction)'
COPULA_ONLY = re.compile(r"\s*(?:(?:is|are|was|were|amounts?\s+to|equals?|becomes?|remains?|lies|stays|of)\b\s*)?"
                         r"(?:(?:about|approximately|around|only|just|roughly|nearly|ca\.?|(?:calculated|computed|found|estimated)"
                         r"\s+to\s+be)\b\s*)?(?:[≈~=<>≤≥]\s*)?", re.I)
SUBJ = re.compile(r"\s*(?:the|a|an|our|this|these|its|their|each|both|E\s*[_^])\b", re.I)   # 주어로 시작하는 마디
PREV_OK = re.compile(r"(?:\b(?:is|are|was|were|be|been|being|of|to|from|by|about|approximately|around|roughly|nearly|only|just|ca\.?|"
                     r"as|and|or|vs\.?|versus|between|than)|[(\[,:=≈~]|에서|에는|는|은|이|가|로|으로|와|과)\s*$", re.I)
KO_EO = "".join(chr(0xAC00 + (i * 21 + v) * 28) for i in range(19) for v in (0, 1, 4, 6, 9, 10, 14))
# 받침 없는 ㅏ·ㅐ·ㅓ·ㅕ·ㅘ·ㅙ·ㅝ 글자. '-어서'의 앞 글자('커서', '작아서', '해서', '돼서'). '에서'·'로서'는 빠진다
CLAUSE = re.compile(r"[,;:]|\b(?:and|while|whereas|but|whilst)\b|그리고|반면|"
                    r"(?<=[가-힣])(?:면서|면|지만|데|며|고|으나|(?<=[" + KO_EO + r"])서)\s|"   # 한글 이음 어미('않았고', '다루며', '다른데')
                    r"(?<![\w.])[-+]?\d+\.\d+|"
                    r"(?<![\w.])[-+]?\d+\s*(?:" + U_ALT + r")(?![A-Za-z])")
RUNSEP = re.compile(r"\s*\)?\s*(?:(?:" + U_ALT + r")(?![A-Za-z]))?\s*(?:\([^()\d]{0,30}\)\s*)?(?:«CITE»\s*)?"
                    r"(?:,\s*(?:and\s+|or\s+)?|(?:and|or)\s+|와\s*|과\s*|및\s*|;\s*|/\s*)")
CONV = re.compile(r"\s*\)?\s*(?:(?:" + U_ALT + r")(?![A-Za-z]))?\s*[(\[]\s*(?:(?:or|i\.\s*e\.,?|ca\.|about)\s*)?(?:[≈~]\s*)?", re.I)   # 'X eV (Y kJ/mol)'의 괄호
NAMESEP = re.compile(r"[\s\-]*(?:(?:energ(?:y|ies)|cut\s*-?\s*offs?|values?|에너지|컷오프|값)\s*)?"
                     r"(?:(?:of|for|on|in|at|between)\s+(?:the\s+)?[^,;\d()]{0,30}?\s*)?"   # 'the interaction energy of the dimer and'
                     r"(?:,\s*(?:and\s+|or\s+)?|(?:and|or)\s+|와\s*|과\s*|및\s*|/\s*)(?:the\s+)?", re.I)
UNITISH = re.compile(r"\s*(?:Å|\\AA|ML\b|nm\b|pm\b|bohr|a_?0\b|e\b|e/|%|K\b|GPa|kbar|°|deg|μ_?B|\\mu|mu_?B|"
                     r"electrons?\b|atoms?\b|layers?\b|ps\b|fs\b|THz|cm|s\b|g\b|mol\b|M\b|m?V\b|wt|at\.|times\b|fold\b|"
                     r"×|x\s*\d|eq\b|equiv|nm|μm|kHz|MHz|GHz|Hz|ppm|mL|L\b|h\b|min\b|원자|층|배|"
                     r"of\s+(?:the|its|their|that)\b|(?:exact|HF|Hartree-Fock|Fock)\s+exchange|exchange\b|mixing\b)", re.I)   # 다른 단위가 붙은 숫자
BARE = re.compile(r"(?<![\w.^_\\/-])[-+]?\d+\.\d+(?![A-Za-z0-9_]|\.\d)")        # 단위 없는 소수. 뒤에 한글 조사는 와도 된다
NEXT_OK = re.compile(r"\s*(?:$|[,;:.)\]]|\(|(?:and|or|vs\.?|versus|to|for|on|in|at|from|with|while|whereas|compared|than|"
                     r"respectively|when|under|without|using)\b|와|과|및|에서|이고|이며|이다|이었|이나|으로|로|이|은|는)", re.I)
VTAIL = re.compile(r"\s*\)?\s*(?:\([^()]{0,40}\)\s*)?(?:(?:on|for|at|in|with|from|over|under|using|without)\s+[^,;()\d]{0,40}?"
                   r"(?=\s*(?:[,;.)]|$|\b(?:and|or|vs|versus|to|while|whereas)\b|와|과|및)))?", re.I)  # 값 뒤 꼬리표
ESYM = (r"(?:(?:\\Delta|[Δ∆𝛥])\s*[EGH]|(?<![A-Za-z\\])E)(?![A-Za-z])"
        r"(?:\s*[_^]\s*\\?[\w.,\-]{1,12}|\s*\(\s*[^()=\d]{1,20}\))*")     # 에너지 기호: E_b, E_\mathrm{b}, ΔE, E(defect), E_1
ESYM_END = re.compile(ESYM + r"\s*[=≈]\s*$")
LINK = re.compile(r"\s*\)?\s*(?:\([^()]{0,40}\)\s*)?(?:«CITE»\s*)?"
                  r"(?:(?:on|for|at|in|with|from|over|under|using|without)\s+[^,;()\d]{0,40}?\s*)?"
                  r"(?:,\s*(?:and\s+|or\s+|while\s+|whereas\s+)?|;\s*|(?:and|or|vs\.?|versus|to|while|whereas)\s+|"
                  r"와\s*|과\s*|및\s*|[–~]\s*)(?:[^,;()\d]{0,20}?(?:에서|에는|에선)\s*)?"
                  r"(?:(?:(?:on|for|at|in|with)\s+[^,;()\d=]{0,30}?\s*)?" + ESYM + r"\s*[=≈]\s*)?", re.I)   # 나란히 놓인 두 값 사이
DIMLESS = re.compile(r"(?<![A-Za-z])(?:ratios?|fractions?|factors?|coverages?|occupanc(?:y|ies)|occupations?|weight(?:s|ed|ing)?|"
                     r"(?<!exchange-)(?<!exchange )(?<!exchange–)correlations?|coefficients?|slopes?|R\s*\^\s*2|R²|"
                     r"percent\w*|proportions?|shares?|bond\s+orders?|(?-i:ELF)|charges?|Bader|dipoles?|moments?(?![a-z])|"
                     r"magneti[sz]ations?|lengths?|distances?|angles?|lattice\s+(?:constant|parameter)s?|"
                     r"exchange(?![\s–-]*(?:and\s+)?correlation)|mixing|damping|(?-i:pH)(?![A-Za-z])|monolayers?|"
                     r"probabilit(?:y|ies)|populations?|amplitudes?|filling|polari[sz]ations?|frequenc(?:y|ies))|"
                     r"비율|비중|분율|인자|덮임률|피복률|피복도|점유율|상관\s*계수|계수|전하|쌍극자|자기\s*모멘트|길이|거리|각도|"
                     r"격자\s*상수", re.I)                     # 에너지가 아닌 물리량 낱말(앞 마디나 숫자 바로 뒤에 있으면 빌리지·알리지 않는다)
DCUT = re.compile(r"[,;:]|\b(?:while|whereas|but|whilst)\b|그리고|반면|(?<=[가-힣])(?:면|지만|는데|으며|이며|이고|하고|고|며)\s|"
                  r"(?<![\w.^_])[-+]?\d+(?:\.\d+)?")           # DIMLESS를 찾는 마디의 경계(쉼표, 접속사, 앞 숫자)
OTHERU = re.compile(r"\s*(?:\\?%|per\s*cent|퍼센트|\|\s*e\s*\||D\b|Debye|monolayers?|\\(?:angstrom|degree|percent|ang)\b)", re.I)
NOT_NEXT = re.compile(r"\s*(?:[*/×·+=]|\\times|\\?[A-Za-zΔ∆]{1,6}\s*[_^])")  # 식의 계수('0.5 E_O + 0.1 eV')
GAP_SEP = re.compile(r"\s*\)?\s*(?:\([^()]{0,40}\)\s*)?(?:(?:on|for|at|in|with|from|over|under|using)\s+[^,;()\d]{0,40}?\s*)?"
                     r"(?:,|;|\b(?:and|but|while|whereas|versus)\b|\bvs\b\.?|이지만|지만|이고|이며|이나|인\s*반면|"
                     r"반면|와|과|및)", re.I)                    # 값과 나란한 숫자 사이의 시작
GAP_VERB = re.compile(r"\b(?:is|are|was|were|be|been|becomes?|remains?|equals?|amounts?)\b|"
                      r"\b(?!values?\b)[A-Za-z][\w-]*\s+of\s*$|(?<!에서)(?:은|는|이|가)\s*$", re.I)   # 새 주어·술어가 있는 사이


def headword(w):
    """값 바로 앞 낱말(조사·of·괄호를 뗀 것): 'PBE value of', '결함 표면은', 'PBE 값('. 나란한 두 값의 머리 낱말을 견준다."""
    w = re.sub(r"(?:\s|[(:=≈]|\b(?:of|is|was|are|were)\b)*$", "", w)
    m = re.search(r"[\w가-힣\-]+$", w)
    t = re.sub(r"(?:에서는|에서|에는|은|는|이|가|의|으로|로|도)$", "", m.group(0)).lower() if m else ""
    return t if (len(t) > 1 or re.match("[가-힣]", t)) and t not in ("the", "an", "and", "or", "by", "to", "for", "in", "on", "at",
                                                                 "with", "from", "than", "be", "it", "this", "that") else None


LONE_NUM = re.compile(r"(?<![\w.^_])[-+]?\d")                # 낱말에 붙지 않은 숫자('PBE-D3'의 3은 빼고)
COMPW = re.compile(r"\bthan\b|\bcompared\s+(?:with|to)\b|\bversus\b|\bvs\b|\brelative\s+to\b|\b(?:above|below|exceeds?|"
                   r"higher|lower|larger|smaller|greater|stronger|weaker)\b|보다|비해|대비|비교", re.I)   # 값과 견주는 말
NLZ = lambda k: "\u200b\n" * k                                   # 지운 줄바꿈 자리. 빈 줄(문단 경계)을 만들지 않는다


def names_in(t):
    """글에 나온 물리량 이름 [(위치, 종류)]. 꾸밈말(vacancy 등)은 'weak'."""
    return [(m.start(), m.lastgroup) for m in NAME_RE.finditer(t)]


def unparen(t):
    """삽입구와 'X가 아니라'·'X가 아닌'·'X와 달리'의 X를 지운다."""
    t = APPOS.sub(" ", t)
    return APPOS_KO.sub(" ", t) if re.search("아니|아닌|달리|마찬가지|같이|비교|비해", t) else t


NEG_FREE = re.compile(r"\b(?:without|no|not|excluding|neglecting|ignoring|before|w/o)\s+(?:\S+\s+){0,2}$", re.I)


KO_TOPIC = re.compile(r"\s*(?:에너지|값|크기|세기|성분|항)?\s*(?:은|는)(?![가-힣])")     # 이름 뒤 주제 조사('흡착 에너지는')
KO_SUBJ = re.compile(r"\s*(?:에너지|값|크기|세기|성분|항)?\s*(?:이|가)(?![가-힣])")      # 이름 뒤 주격 조사('흡착 에너지가')
KO_AND = re.compile(r"\s*(?:에너지|값)?\s*(?:와|과|및|,|또는|이나|하고)\s*")         # 'X와 Y는'


def head_name(t):
    """한 마디의 머리 이름: 처음 나온 이름(꾸밈말은 뺀다). 자유 에너지가 부정('without free-energy corrections',
    '자유 에너지 보정 없이') 없이 나오면 그것. 한글 글에서는 꾸밈 마디 뒤에 머리 이름이 오므로('상호작용 에너지를 포함한
    흡착 에너지는', '상호작용 에너지는 포함하지 않은 흡착 에너지는', '상호작용 에너지를 포함한 흡착 에너지로')
    마지막으로 은·는이 붙은 이름 → 마지막으로 이·가가 붙은 이름 → 마지막 이름 차례로 고른다(조사 없이 '보다'로
    이름을 견주면 '?'). 'X와 Y는'처럼 이름을 나란히 놓은 주어는 종류가 다르면 '?'."""
    neg = lambda p: NEG_FREE.search(t[max(0, p - 40):p]) or re.match(r"[^,;.]{0,20}?(?:없이|없는|제외|빼고|뺀|이전|전(?:의|에|\s|$)|않은|않고)", t[p:])
    ms = [m for m in NAME_RE.finditer(t) if m.lastgroup != "weak" and not (m.lastgroup == "free" and neg(m.start()))]
    if any(m.lastgroup == "free" for m in ms):                 # 부정한 자유 에너지는 이름이 아니다
        return "free"
    if not ms:
        return None
    if re.search("[가-힣]", t):
        top = [m for m in ms if KO_TOPIC.match(t, m.end())][-1:] or [m for m in ms if KO_SUBJ.match(t, m.end())][-1:]
        if not top and len({m.lastgroup for m in ms}) > 1 and any(
                re.match(r"\s*(?:보다|에\s*비해|와\s*비교|과\s*비교|대비)", t[m.end():]) for m in ms):
            return "?"                                          # '흡착 에너지보다 작은 상호작용 에너지'
        if top := top or ms[-1:]:
            i = ms.index(top[0])
            ks = {top[0].lastgroup}
            while i and KO_AND.fullmatch(t, ms[i - 1].end(), ms[i].start()):
                i -= 1
                ks.add(ms[i].lastgroup)
            return ks.pop() if len(ks) == 1 else "?"
    return ms[0].lastgroup


ENAME = r"(?:(?:[\w\-]+\s+){0,4}?energ(?:y|ies)|E\s*[_^]\s*\{?\s*\w+\s*\}?)(?:\s+(?:of|for|on|at|in)\s+[^,;.\d()]{0,40}?)?"
VFIRST = re.compile(r"\s*\)?\s*(?:"
                    r",\s*(?:i\.\s*e\.,?\s*|namely\s+|which\s+is\s+)?(?:the|our)\s+(?P<app>" + ENAME + r")"
                    r"\s*(?=[,;.)]|$|\b(?:and|respectively)\b)|"
                    r"(?:is|was|are|were|represents?|corresponds\s+to|denotes?)\s+(?:the|our|an?)\s+(?P<pred>" + ENAME + r")"
                    r"\s*(?=[,;.)]|$|\b(?:and|while|whereas|here|respectively)\b)|"
                    r"(?:the|our)\s+(?P<ell>" + ENAME + r")\s*(?=[,;.)]|$)|"
                    r"(?:은|는)\s*(?P<ko>[^,;.\d()]{0,30}?(?:에너지|갭|장벽))\s*(?=$|[,;.)]|이다|이며|이고|였다|이었다|이었고))", re.I)
NOT_NAME = re.compile(r"\b(?:than|difference|between|minus|sum|ratio|change|relative|compared)\b|차이|보다", re.I)


def value_first(post, pre=""):
    """값이 주어나 앞말인 꼴에서 값 뒤에 쓴 이름: 'V, the adsorption energy,', 'V is the interaction energy',
    '(… is X,) V the Y energy', 'V는 흡착 에너지(이다)'. 없으면 None.
    값 뒤 쉼표 이름(app)과 줄인 꼴(ell)은 값의 마디(pre의 마지막 마디)에 이름이 없을 때만 쓴다
    ('The adsorption energy is V, the interaction energy, by contrast, ...'의 뒤 이름은 다음 마디의 주어다)."""
    m = VFIRST.match(post)
    if not m or NOT_NAME.search(m.group(m.lastgroup)):
        return None
    if m.lastgroup in ("app", "ell"):
        q = unparen(pre)
        cl = list(CLAUSE.finditer(q))
        if head_name(q[cl[-1].end():] if cl else q):
            return None
    t = unparen(m.group("ko")) if m.lastgroup == "ko" else m.group(m.lastgroup)   # 'V는 X가 아니라 Y 에너지'
    k = head_name(t)
    if m.lastgroup == "ko" and k not in ("?", "free") and (ns := [x for x in NAME_RE.finditer(t) if x.lastgroup != "weak"]):
        return ns[-1].lastgroup                                 # 'V는 X가 큰 Y 에너지이다': 이다 앞 마지막 이름이 술어
    return k


def ko_subject(q):
    """한글 글 q가 '이름 + 이·가'로 끝나면(값 바로 앞의 주어: '흡착 에너지가 V인') 그 이름. 'X와 Y가'는 종류가 다르면 '?'."""
    ms = [m for m in NAME_RE.finditer(q) if m.lastgroup != "weak"]
    if not ms or not (s := KO_SUBJ.match(q, ms[-1].end())) or not re.fullmatch(
            r"\s*(?:약|대략|거의|최대|최소)?\s*[≈~]?\s*", q[s.end():]):
        return None
    i, ks = len(ms) - 1, {ms[-1].lastgroup}
    while i and KO_AND.fullmatch(q, ms[i - 1].end(), ms[i].start()):
        i -= 1
        ks.add(ms[i].lastgroup)
    return ks.pop() if len(ks) == 1 else "?"


KO_ADJ = set("작은 큰 낮은 높은 비슷한 같은 가까운 약한 강한 유사한 동일한 다른 많은 적은 넓은 좁은 긴 짧은 깊은 얕은 "
             "안정한 불안정한 유리한 불리한 뚜렷한 상당한 미미한".split())    # V를 꾸미는 형용사의 관형형
KO_ADV = re.compile(r"[가-힣]+보다|[그이저](?:와|것과)|가장|제일|약간|조금|훨씬|더|매우|다소|비교적|상대적으로|꽤|아주|좀|살짝|한층|거의|크게|약|대략")


KO_NOT_STOP = set("가운데 군데 한데 최고 참고 비고 보고 재고 경고 사고 원고 광고 창고 금고".split())   # 어미처럼 끝나는 명사


def ko_closed(seg):
    """주제('X는') 뒤의 글 seg(값의 'Y가' 앞까지)에 주제의 값이 있는가('X는 -0.227 eV로, Y가 …', 'X는 V1이며 Y가 …').
    그럴 때만 주제의 마디가 끝났다고 본다. 이음 어미('민감하며,', '작았고', '…한 반면')만으로는 정하지 않는다:
    꾸밈 마디('제안되었으나 확인되지 않은 배치에서')나 다른 주어의 술어('W은 크지 않았고')일 수 있고, 한국어 주제는 뒤
    마디까지 닿는다."""
    return bool(re.search(r"(?<![\w.])[-+−–]?\$?\d+\.\d+", seg))


def ko_after(post, k):
    """값 뒤 같은 마디에 값이 꾸미는 다른 이름(종류가 k가 아닌)이 있는가('V의 X′', 'V 수준의 X′를 보였다', 'V로 계산된
    X′는'). 견주는 짝('V로 X′와 비슷했다', 'X′보다', 'X′에 비해', 'X′도')은 값의 이름이 아니다. 값 바로 뒤 괄호('(−21.0
    kJ/mol)', '(Fig. 3b)')는 건너뛰고, 마침표·쌍반점·쉼표, 다른 값, 술어 어미('보였다', '작았고', '…며')에서 마디가 끝난다."""
    t = re.sub(r"^\s*(?:[A-Za-z/]+\s*)?(?:\([^()]*\)\s*|\[[^\[\]]*\]\s*)+", " ", post)
    t = re.sub(r"\b(?:Figs?|Refs?|Eqs?|Tabs?|cf|ca|vs|e\.g|i\.e|al)\.", "_", t)
    z = len(t)
    for w in re.finditer(r"[^\s,;.]+|[,;.]", t):
        x = w.group(0)
        if x in ",;." or re.fullmatch(r"[-+−–]?\d+\.\d+", x) or (
                x not in KO_NOT_STOP and re.search(r"(?<=[가-힣])(?:다|고|며|지만|으나|는데|면서)$", x)
                and not re.search(r"(?:다고|라고)$", x)):
            z = w.start()
            break
    z = t[:z]
    toks = [(w.group(0), w.end()) for w in re.finditer(r"\S+", z)]
    for x in NAME_RE.finditer(z):
        if x.lastgroup in ("weak", k) or KO_CMP.match(z, x.end()):
            continue                                            # 'X′와 비슷했다', 'X′보다', 'X′도'
        if re.match(r"\s*(?:에너지|값)?\s*(?:으로|로|라고|이라고)(?![가-힣])", z[x.end():]):
            return True                                         # 'V를 X′로 보고했다'
        before = [w for w, e in toks if e <= x.start()]
        link = True                                             # 값 바로 뒤의 이름
        for i in range(len(before) - 1, max(-1, len(before) - 5), -1):
            w = before[i]
            if KO_CLAUSE_N.fullmatch(w):
                link = False                                    # 'V를 보인 반면 X′는', 'V인 경우 X′는': X′는 다음 마디의 주어
                break
            if w.endswith("의"):
                link = i == 0 or bool(KO_MEASURE.search(w))   # 'V의 (CO) X′', 'V 수준의 X′'. 'V인 top 자리의 X′'는 자리의 X′
                break
            if KO_ADNOM.search(w):
                break                                           # 'V로 계산된 X′', 'V를 보이는 X′'
            if re.search("[가-힣]$", w) and KO_PART.search(w):
                link = False                                    # 'V로 X′를 웃돌았다', 'V인 구조에서는 X′', 'V인 구조를 골라 그 X′'
                break
            if re.search("[가-힣]$", w) and (jong(w[-1]) in (4, 8) or w[-1] in "는은"):
                break                                           # 'V로 얻은 X′', 'V라는 X′', 'V를 지닌 X′'(그리고 'V인 구조는 X′가')
        if link:
            return True
    return False


KO_CLAUSE_N = re.compile(r"(?:반면|경우|때|동안|한편|반해|비해|달리|동시|이후|후|뒤|다음|결과|반대로)(?:에|에는|에도|로|로는|는|도)?[,，]?")
KO_MEASURE = re.compile(r"(?:수준|정도|가량|안팎|내외|크기|규모|부근|근처|언저리)의$")
jong = lambda c: (ord(c) - 0xAC00) % 28 if "가" <= c <= "힣" else -1


KO_CMP = re.compile(r"\s*(?:에너지|값)?\s*(?:와|과|보다|에\s*비해|에\s*비하여|도|역시|만큼|처럼)")
KO_ADNOM = re.compile(r"(?:의|인|된|한|난|낸|진|친|린|운|른|던|하는|되는|있는|없는|이르는|달하는|보이는|갖는|가지는|나타내는|웃도는|넘는|"
                      r"가까운|같은|비슷한|작은|큰|낮은|높은|많은|적은)$")   # 값이 꾸미는 이름 앞의 말
KO_PART = re.compile(r"(?:으로|로|를|을|에서|에|와|과|가|이|도|만|보다|처럼|까지|부터|에게)(?:는|은|도)?$")   # 토씨로 끝나는 말


def ko_adn(q):
    """한글 글 q가 '이름 + 이·가 + (부사) + 꾸밈말(KO_ADJ: 작은·큰·낮은·비슷한)'로 끝나면('흡착 에너지가 이보다 약간 작은 V',
    '흡착 에너지가 가장 낮은 V인 구조') (그 이름, 그 이름의 시작 위치). 꾸밈말은 V를 꾸미고 'Y가'는 V를 술어로 갖는다.
    이음 어미('작아', '커서')로 끝나면 None(그 술어는 앞 주제의 것일 수 있다). 'X와 Y가'는 종류가 다르면 '?'."""
    ms = [m for m in NAME_RE.finditer(q) if m.lastgroup != "weak"]
    if not ms or not (s := KO_SUBJ.match(q, ms[-1].end())):
        return None
    ws = re.sub(r"\s*(?:약|대략|거의)?\s*[≈~]?\s*$", "", q[s.end():]).split()
    if not ws or len(ws) > 4 or ws[-1] not in KO_ADJ or not all(KO_ADV.fullmatch(w) for w in ws[:-1]):
        return None
    i, ks = len(ms) - 1, {ms[-1].lastgroup}
    while i and KO_AND.fullmatch(q, ms[i - 1].end(), ms[i].start()):
        i -= 1
        ks.add(ms[i].lastgroup)
    return (ks.pop() if len(ks) == 1 else "?"), ms[i].start()


KO_NOT_SUBJ = re.compile(r"(?:같|많|없|높|깊|길|차|사|넓|증|추|평|참|부)(?:이|가)$")   # '같이', '길이', '사이', '추가': 주격 조사가 아니다


def ko_topic(q, cl):
    """값의 마디에 이름이 없는 한글 글 q(cl은 마디 경계)에서 값의 주어: 가장 가까운 '이름 + 은·는' 마디의 이름.
    주제는 뒤 마디들의 술어까지 닿는다('흡착 에너지는 변형 에너지가 크고 상호작용 에너지가 작아서 V이다'의 V는 흡착 에너지).
    주제 마디가 주제 자신의 술어로 닫혔고('X는 계산하지 않았고') 뒤 마디에 다른 종류의 '이름 + 이·가'가 있으면
    어느 쪽인지 모른다('?'). 주제와 뒤의 'Y가' 사이에 다른 값이 있으면 주제는 그 값으로 끝났고 Y가 V의 주어다
    ('흡착 에너지는 V1이고 상호작용 에너지가 커서 V2이다'). 주제가 없으면 None."""
    cuts = [(0, cl[0].start())] + [(a.end(), b.start()) for a, b in zip(cl, cl[1:])]
    for a, b in reversed(cuts):
        tops = [x for x in NAME_RE.finditer(q, a, b) if x.lastgroup != "weak" and KO_TOPIC.match(q, x.end())]
        if not tops:
            continue
        k = head_name(q[a:b])
        later = [x for x in NAME_RE.finditer(q, b) if x.lastgroup not in ("weak", k) and KO_SUBJ.match(q, x.end())]
        if k not in (None, "?", "free") and later and re.search(r"(?<![\w.])[-+]?\d+\.\d+", q[tops[-1].end():later[-1].start()]):
            return later[-1].lastgroup
        if k in (None, "?", "free") or any(not KO_NOT_SUBJ.search(w.group(0)) for w in re.finditer(
                r"[가-힣A-Za-z0-9)]+(?:이|가)(?=\s)", q[tops[-1].end():b])):
            return k                                            # 주제 뒤에 다른 주어가 있다('X는 Y가 크고'): 주제가 열려 있다
        return "?" if later else k
    return None


def named(pre, post, found):
    """값의 물리량 이름. 값 바로 뒤 괄호 → 값이 바로 붙은 이름('X (V', 'X, V', 'X of V', 'X, which is V')
    → 값이 든 마디의 앞부분 → 값 뒤 마디 → 앞 마디들(가까운 것부터) → 문장 전체 차례로 본다.
    마디 안에서는 머리 이름(처음 나온 이름)을 쓴다.
    삽입구(', which ...,', ', like X,', ', E = ...,', 괄호)는 빼고 보되, 다른 데에 이름이 없으면 괄호 안을 본다.
    found는 문장 전체의 names_in(삽입구를 뺀 문장). 여럿이면 '?'."""
    if (m := re.match(r"\s*\(([^()]*)\)", post)) and (k := head_name(m.group(1)) or
                                                       ((b := KONLY.fullmatch(m.group(1))) and b.lastgroup)):
        return k                                                # '-0.227 eV (E_int)', '-0.227 eV (interaction)'
    if k := value_first(post, pre):
        return k
    q = unparen(pre)
    q += "" if q.endswith("면") else " "                       # pre는 끝 빈칸을 뺐다. 값 바로 앞 이음 어미('작아서 V')도 마디 끝이다.
    ko = re.search("[가-힣]", q)                                # '-면'은 빼고 값의 마디로 둔다('X를 계산하면 V이다')
    if ko and re.match(r"\s*\)?\s*(?:이|인|일|였|으로|로)", post) and (k := ko_subject(q)):
        return k                                                # '상호작용 에너지는 흡착 에너지가 V인 구조에서': 값의 주어가 앞 주제보다 먼저
    if ko and (r := ko_adn(q)) and head_name(q) != "free" and not any(
            head_name(q[max([c.end() for c in CLAUSE.finditer(q, 0, x.start())] or [0]):t.end()]) in ("free", "?")
            for x in NAME_RE.finditer(q, 0, r[1]) if (t := KO_TOPIC.match(q, x.end()))):
        # 앞 주제가 자유 에너지·'X와 Z는'이면 아래의 이전 읽기를 쓴다
        # '..., 흡착 에너지가 이보다 작은 V였다': 값의 주어는 Y. 값 앞에 자유 에너지가 있으면('자유 에너지 보정을 더한 흡착 에너지가',
        # 'X는 자유 에너지 보정을 더하면 Y가') 아래의 이전 읽기를 쓴다
        k, ys = r
        if k == "?" or ko_after(post, k):
            return "?"                                          # 'Y가 가장 작은 V의 X′', 'V 수준의 X′를 보였다': V는 X′일 수도 있다
        for x in NAME_RE.finditer(q, 0, ys):                    # 앞의 다른 주제('X는')가 제 값을 갖지 않았으면 V는 X일 수도 있다
            if x.lastgroup not in ("weak", k) and (t := KO_TOPIC.match(q, x.end())) and not ko_closed(q[t.end():ys]):
                return "?"                                      # ('X는 …에 민감하며, Y가 가장 낮은 V', 'X는 W가 작고 Y가 큰 V')
        return k
    ms = [m for m in NAME_RE.finditer(q) if m.lastgroup != "weak"]
    if ms and ATT.fullmatch(q, ms[-1].end()):
        return ms[-1].lastgroup
    if m := ADJ.search(q):
        return m.lastgroup
    cl = list(CLAUSE.finditer(q))
    for i, t in enumerate((q[cl[-1].end():] if cl else q, CLAUSE.split(unparen(post), 1)[0])):   # 값의 마디 → 값 뒤
        if i and (b := re.match(r"\s*\)?\s*의\s*", t)) and (b := NAME_RE.match(t, b.end())) and b.lastgroup != "weak":
            return b.lastgroup                                  # '-0.227 eV의 상호작용 에너지를 포함한 흡착 에너지'
        if k := head_name(t):
            if i == 0 and ko and cl and all(KO_SUBJ.match(t, x.end()) for x in NAME_RE.finditer(t) if x.lastgroup != "weak") and (
                    not ko_subject(q)) and (b := ko_topic(q, cl)):
                return b                                        # 'X는 표면이 평평하며 Y가 작아 V이다': 값 앞에 술어가 있는 'Y가'는 V의 주어가 아니다
            if (i == 0 and cl and cl[-1].group(0).strip() in ("and", "or")
                    and (b := re.search(KWORD + r"\s*$", q[:cl[-1].start()], re.I)) and b.lastgroup != k):
                return "?"                                      # 'the adsorption and interaction energies are both V'
            return k
    if cl and ko and (k := ko_topic(q, cl)):
        return k                                                # 'X는 Y가 A고 Z가 B해서 V이다': 주제 X가 V의 주어
    if cl and COPULA_ONLY.fullmatch(q, cl[-1].end()):          # 'X, <삽입구>, is V': 주어 마디의 이름
        cuts = [(0, cl[0].start())] + [(a.end(), b.start()) for a, b in zip(cl, cl[1:])]
        for a, b in reversed(cuts):                             # 한글은 이름에 은·는·이·가가 붙은 가장 가까운 마디('X는 ...고 Y는 ...데 V이다')
            if (a == 0 or SUBJ.match(q, a, b) or any(
                    (KO_TOPIC.match(q, x.end()) or KO_SUBJ.match(q, x.end())) for x in NAME_RE.finditer(q, a, b)
                    if x.lastgroup != "weak")) and (k := head_name(q[a:b])):
                return k                                        # 'Y와 마찬가지로', 'Y를 포함하여' 마디는 주어가 아니다
    if ms:                                                      # 이름이 있는 가장 가까운 앞 마디
        lo = max((c.end() for c in cl if c.end() <= ms[-1].start()), default=0)
        hi = min((c.start() for c in cl if c.start() > ms[-1].start()), default=len(q))
        if k := head_name(q[lo:hi]):
            return k
    for m in reversed(list(re.finditer(r"\(([^()]*)\)", pre))):   # 주어가 이름이 아닐 때만 괄호 안 기호('(E_ads)')
        if k := head_name(m.group(1)):
            return k
    ks = {k for _, k in found if k != "weak"}
    if len(ks) > 1:
        return "free" if "free" in ks else "?"
    return ks.pop() if ks else "misc" if found else None


def cell_name(cell, head, row):
    """표 칸 값의 이름: 칸 안 → 열 머리 → 행의 첫 칸 차례로 본다."""
    for t in (cell, head):
        if k := head_name(t):
            return k
    found = names_in(row)
    ks = {k for _, k in found if k != "weak"}
    if len(ks) > 1:
        return "?"
    return ks.pop() if ks else "misc" if found else None


def decomment(text, is_tex):
    """주석을 걷어 낸다. 줄 수는 그대로 둔다."""
    keep = lambda new: lambda m: new + "\n" * m.group(0).count("\n")
    text = re.sub(r"<!--.*?-->", keep(" "), text, flags=re.S)
    if is_tex:
        text = re.sub(r"\\href\s*\{[^{}]*\}\s*\{([^{}]*)\}",
                      lambda m: NLZ(m.group(0).count("\n")) + m.group(1).replace("\n", " "), text)
        text = re.sub(r"\\url\s*\{[^{}]*\}", keep(" "), text)    # 주소 안의 %는 주석이 아니다
        text = re.sub(r"\\begin\{comment\}.*?\\end\{comment\}|\\iffalse\b.*?\\fi\b", keep(" "), text, flags=re.S)
        text = re.sub(r"(?<!\\)%.*", "", text)
    return text


def footnotes(text):
    """각주를 본문에서 떼어 낸다. (본문, [(각주, 각주가 시작한 줄 - 1)])"""
    out, notes, i = [], [], 0
    for m in re.finditer(r"\\(?:footnote|footnotetext|tablefootnote)\s*(?:\[[^\]]*\])?\{", text):
        if m.start() < i:
            continue
        depth, j = 1, m.end()
        while j < len(text) and depth:
            if text[j - 1] != "\\":
                depth += {"{": 1, "}": -1}.get(text[j], 0)
            j += 1
        notes.append((text[m.end():j - 1], text.count("\n", 0, m.end())))
        out.append(text[i:m.start()] + " " + "\n" * text.count("\n", m.start(), j))
        i = j
    out.append(text[i:])
    return "".join(out), notes


def siunits(text):
    text = re.sub(r"\\electron\s*\\volt(?![A-Za-z])", r"\\electronvolt", text)
    for x, y in ((r"\\per\s*\\mole?(?![A-Za-z])", "/mol"), (r"\\mole?(?![A-Za-z])", "mol"),
                 (r"\\per\s*\\(?!milli|kilo|electron|eV|meV|hartree|rydberg|joule|kJ|calorie|kcal)([A-Za-z]+)", r"/\1"),
                 (r"\\milli\s*", "m"),
                 (r"\\kilo\s*", "k"), (r"\\electronvolt(?![A-Za-z])|\\eV(?![A-Za-z])", "eV"), (r"\\meV(?![A-Za-z])", "meV"),
                 (r"\\hartree(?![A-Za-z])", "Ha"), (r"\\rydberg(?![A-Za-z])", "Ry"), (r"\\joule(?![A-Za-z])", "J"),
                 (r"\\kJ(?![A-Za-z])", "kJ"), (r"\\calorie(?![A-Za-z])", "cal"), (r"\\kcal(?![A-Za-z])", "kcal")):
        text = re.sub(x, y, text)
    return text


def sign(m):
    """'- 0.2'처럼 띄어 쓴 음수 부호를 붙인다. 앞이 숫자나 괄호면 빼기·범위로 본다."""
    pre = m.group("pre")
    if pre and (pre.isdigit() or pre in ")]%"):
        return m.group(0)
    return pre + m.group("sp") + NLZ(m.group("gap").count("\n")) + "-"


LABEL_TAIL = re.compile(r"(?<=\s)([-+−–]?\d+\.\d+)\s*$")    # 행 이름 칸 끝에 붙은 소수(넘친 행 이름 뒤의 값이거나 '변형률 1.5')
CELL_NUM = re.compile(r"[-+−–]?\d+(?:\.\d+)?")
CELL_NONE = re.compile(r"[-–—−·×…/]*|n/?a|N/?A|NA")              # 빈 칸으로 보는 칸 글
NUM_HEAD = re.compile(r"[(\[]|/\s*\S|\beV\b|에너지|energ|\bE_|Δ", re.I)   # 숫자가 들어갈 열의 머리('E_ads (eV)', '거리 (Å)')


def md_tables(text):
    """pandoc의 단순·여러 줄·격자 표와 HTML 표를 파이프 표로 바꾼다. 줄 수는 그대로 두고,
    여러 줄에 걸친 칸은 행의 첫 줄에 모은다. 머리가 없는 표에는 빈 머리('·')를 넣는다.
    칸을 화면 너비로 맞춘 표(pandoc)와 글자 수로 맞춘 표(str.ljust, 손으로 쓴 표)를 표의 모양으로 가린다.
    어느 쪽으로도 모양이 맞지 않는 행은 숫자가 든 줄을 UNREAD 표시('|\\ue000|')로 바꿔 읽지 못한 줄로 알린다."""
    from unicodedata import east_asian_width
    L = text.split("\n")
    out, n = list(L), len(L)
    # pandoc은 칸을 화면 너비로 맞춘다. 한글·한자처럼 두 칸을 차지하는 글자 뒤에 '\0'을 넣어 글자 위치 = 화면 열로 만든다
    wide = lambda ln: ln if ln.isascii() else "".join(ch + "\0" if east_asian_width(ch) in "WF" else ch for ch in ln)
    dash = lambda ln: re.fullmatch(r"[ \t]*-{2,}(?:[ \t]+-{2,})*[ \t]*", ln)
    blank = lambda ln: not ln.strip()
    pipe = lambda cells: "| " + " | ".join(c.replace("|", "/") for c in cells) + " |"

    def put(head, rows, lo, hi):                                # head·rows: (첫 줄, [칸 글])
        ncol = max(len(c) for _, c in rows + ([head] if head else []))
        for k in range(lo, hi):
            out[k] = "||"                                       # 파이프 표의 구분 줄로 읽힌다
        if head is None and lo < rows[0][0]:
            head = (lo, ["·"] * ncol)
        for first, cells in ([head] if head else []) + rows:
            out[first] = pipe(cells)

    def choose(ks, fit, split, score=None, loose=None, head=(), quiet=(), hdr=()):
        """줄마다 칸을 자를 글: 화면 열(wide)과 글자 위치 가운데 표의 모양(fit)에 맞는 것. 표의 모든 줄에 맞는 쪽을
        먼저 쓰고, 아니면 줄마다 고른다. 두 칸 글자가 없는 줄은 둘이 같다. 어느 쪽도 맞지 않으면 느슨한 모양(loose)으로
        다시 보고, 그래도 맞지 않으면 None.
        두 쪽에 다 맞는데 칸이 달리 잘리는 줄(split이 다름)은 표의 줄들이 알려 주는 방식으로 고른다. 한쪽에만 맞는 줄이
        있으면 그쪽, 없으면 두 쪽에 다 맞는 줄마다 칸 글이 열의 왼끝·오른끝·가운데에서 덜 벗어난 쪽(score. 한 줄 머리(head)는
        빈 칸이 적은 쪽).
        알려 주는 방식이 하나가 아니면(엇갈리거나 없으면) None(읽지 못한 줄). 다만 숫자 없는 한 줄 행(quiet)은 처음 고른 쪽.
        고른 쪽이 한글 행 이름 칸 끝에 소수를 붙였고 다른 쪽은 그 소수를 바로 다음 칸으로 자르는 행(열 줄을 넘친 행 이름 뒤의
        값이거나 '변형률 1.5' 같은 행 이름)은, 고른 쪽이 다른 쪽의 숫자 자리에 글을 두거나 비우고, 다른 쪽이 그럴듯할 때
        (머리(hdr)나 다른 행이 다른 쪽에만 맞거나 그 행이 다른 쪽에 꼭 맞을 때)만 None(읽지 못한 줄)으로 둔다.
        다른 쪽으로 옮기지는 않는다."""
        alt = {k: (wide(L[k]), L[k]) for k in ks}
        two = [k for k in ks if alt[k][0] != alt[k][1]]
        ok = {k: [c for c in (0, 1) if fit(alt[k][c])] or [c for c in (0, 1) if loose and loose(alt[k][c])] for k in two}
        pick = next(({k: c for k in two} for c in (0, 1) if all(c in ok[k] for k in two)), None) or {
            k: (ok[k] + [None])[0] for k in two}
        table = {ok[k][0] for k in two if len(ok[k]) == 1}      # 표의 줄들이 알려 주는 방식
        if not table and score:
            sc = lambda k, c: score(alt[k][c]) + (100 * split(alt[k][c]).count("") if k in head else 0)
            table = {0 if d < 0 else 1 for k in two if len(ok[k]) == 2 and (d := sc(k, 0) - sc(k, 1))}
        for k in two:
            if len(ok[k]) == 2 and split(alt[k][0]) != split(alt[k][1]):
                pick[k] = next(iter(table)) if len(table) == 1 else pick[k] if k in quiet else None
        cand = {}                                               # 행 이름 끝의 소수를 다른 쪽이 바로 다음 칸으로 자르는 행
        for k in two:
            if pick[k] is not None and k not in hdr:
                a, b = split(alt[k][pick[k]]), split(alt[k][1 - pick[k]])
                if (a and len(b) > 1 and re.search("[가-힣]", a[0]) and (t := LABEL_TAIL.search(a[0])) and b[1] == t.group(1)
                        and a[0].split() == (b[0] + " " + b[1]).split()):   # 다른 쪽이 행 이름을 '이름 | 소수'로 자른다
                    cand[k] = (a, b)
        ev = {ok[j][0] for j in two if len(ok[j]) == 1 and j not in cand}   # 머리와 다른 행이 한쪽에만 맞는 방식
        hlay = lambda h: (ok[h][0] if len(ok[h]) == 1 else pick[h] if pick[h] is not None else 0) if h in two else 0
        for k, (a, b) in cand.items():
            o = 1 - pick[k]
            other = o in ev and not (hdr and all((ok[h] if h in two else [0, 1]) == [pick[k]] for h in hdr))
            hc = [" ".join(x) for x in zip(*[split(alt[h][hlay(h)]) for h in hdr])] if hdr else []   # 열 머리(머리가 맞는 방식)
            num = [bool(CELL_NUM.fullmatch(y)) and (c >= len(hc) or bool(NUM_HEAD.search(hc[c])))   # 숫자 열의 숫자
                   for c, y in enumerate(b[1:], 1)]
            text = any(not CELL_NONE.fullmatch(x) and not CELL_NUM.fullmatch(x) and y for x, y in zip(a[1:], num))
            hole = any(CELL_NONE.fullmatch(x) and y for x, y in zip(a[1:], num))
            gap = re.search(r"\S\s{2,}" + re.escape(b[1]) + r"\s*$", a[0])   # 행 이름과 소수 사이가 두 칸 넘게 비었다
            if (text and (other or fit(alt[k][o]))) or (hole and (other or (gap and fit(alt[k][o])))):
                pick[k] = None                                  # 다른 쪽이 그럴듯한데(머리·다른 행이 가리키거나 그 행이 다른 쪽에 꼭 맞음)
                                                                # 고른 쪽은 다른 쪽의 숫자 자리에 글을 두거나 비운다: 넘친 행 이름 뒤의 값일 수 있어 읽지 못한 줄
        return {k: (alt[k][pick[k]] if pick[k] is not None else None) if k in pick else alt[k][0] for k in ks}

    def emit(hl, rows, got, cells, lo, hi):
        """hl: 머리 줄들, rows: 행마다 줄들, got: choose의 결과. 모양이 맞지 않는 행(머리가 맞지 않으면 모든 행)의
        숫자 줄은 읽지 못한 줄로 남기고 나머지만 파이프 표로 바꾼다."""
        bad = rows if any(got[k] is None for k in hl) else [r for r in rows if any(got[k] is None for k in r)]
        ok = [r for r in rows if r not in bad]
        if ok:
            put((hl[0], cells(hl)) if hl else None, [(r[0], cells(r)) for r in ok], lo, hi)
        else:
            for k in range(lo, hi):
                out[k] = "||"
        for k in (k for r in bad for k in r if re.search(r"\d", L[k])):
            out[k] = "|\ue000|"

    i = 0
    while i < n:
        ln = L[i]
        if re.fullmatch(r"[ \t]*\+(?:[-=:]+\+)+[ \t]*", ln):                      # 격자 표
            cols = [m.start() for m in re.finditer(r"\+", ln)]
            j, rows, cur, hl = i + 1, [], [], []
            while j < n and (re.fullmatch(r"[ \t]*\+(?:[-=:]+\+)+[ \t]*", L[j]) or re.fullmatch(r"[ \t]*\|.*\|[ \t]*", L[j])):
                if L[j].lstrip().startswith("+"):
                    if cur:
                        rows.append(cur)
                        if "=" in L[j] and not hl and len(rows) == 1:
                            hl = rows.pop()
                    cur = []
                else:
                    cur.append(j)
                j += 1
            if rows:                                            # 행의 '|'가 모두 테두리의 '+' 열에 있어야 맞는 모양이다
                fit = lambda s: (p := [x for x, ch in enumerate(s) if ch == "|"]) and set(p) <= set(cols) and (
                    p[0] == cols[0] and p[-1] == cols[-1])
                got = choose(hl + [k for r in rows for k in r], fit,
                             lambda s: [s[a + 1:b].replace("\0", "").strip() for a, b in zip(cols, cols[1:])], hdr=hl)
                emit(hl, rows, got, lambda ks: [" ".join(got[k][a + 1:b].replace("\0", "").strip() for k in ks).strip()
                                                for a, b in zip(cols, cols[1:])], i, j)
            i = max(j, i + 1)
            continue
        if dash(ln) and len(re.findall(r"-+", ln)) >= 2 and not blank(ln):           # 단순·여러 줄 표의 열 줄
            segs = [m.start() for m in re.finditer(r"-+", ln)]
            runs = [m.span() for m in re.finditer(r"-+", ln)]
            gaps = [x for (_, a), (b, _) in zip(runs, runs[1:]) for x in range(a, b)]   # 열 사이 빈칸(맞는 모양이면 비어 있다)

            def bounds(s):                                      # 열 경계에 걸친 낱말은 숫자면 오른쪽, 아니면 왼쪽 칸
                b = [0] + segs[1:]
                for c in range(1, len(b)):
                    x = b[c]
                    if 0 < x < len(s) and not s[x - 1].isspace() and not s[x].isspace():
                        l, r = x, x
                        while l > b[c - 1] + 1 and not s[l - 1].isspace():
                            l -= 1
                        while r < len(s) and not s[r].isspace():
                            r += 1
                        b[c] = l if re.match(r"[-+−–]?\.?\d", s[l:r]) else r
                return list(zip(b, b[1:] + [max(len(s), b[-1])]))

            def cut(s):
                return [s[x:y].replace("\0", "").strip() for x, y in bounds(s)]

            def score(s):                                       # 칸 글이 열의 왼끝·오른끝·가운데에서 벗어난 칸 수의 합
                t = 0                                           # (가운데는 한 칸 차이까지 맞음), 열 밖으로 넘친 칸 수,
                for (cs, ce), (x, y) in zip(runs, bounds(s)):   # 두 칸이 한 칸으로 합쳐진 꼴(긴 빈칸, 숫자 둘)
                    if g := s[x:y].strip():
                        lp, rp = s.index(g, x) - cs, ce - s.index(g, x) - len(g)
                        t += (min(abs(lp), abs(rp), max(0, abs(lp - rp) - 1)) + max(0, -lp) + max(0, -rp)
                              + 100 * (len(re.findall(r"\s{2,}", g)) + max(0, len(re.findall(r"(?<!\S)[-+−]?\d+(?:\.\d+)?(?!\S)", g)) - 1)))
                return t

            def loose(s):                                       # 앞 칸 글이 열 사이로 넘쳤지만 다음 열 앞에 빈칸이 남았다
                for (_, a), (b, _) in zip(runs, runs[1:]):
                    g = s[a:b]
                    if g.strip() and not (a and a < len(s) and not s[a - 1].isspace() and re.fullmatch(r"\S+\s+", g)):
                        return False
                return True
            k = i - 1
            if k >= 0 and not blank(L[k]) and not dash(L[k]):
                hl = [k]
                while hl[0] - 1 >= 0 and not blank(L[hl[0] - 1]) and not dash(L[hl[0] - 1]):
                    hl.insert(0, hl[0] - 1)
                top = hl[0] - 1 if hl[0] - 1 >= 0 and dash(L[hl[0] - 1]) else None
                if top is None and len(hl) > 1:                 # 머리 위에 줄이 없으면 단순 표의 한 줄 머리만
                    hl = hl[-1:]
                lo = top if top is not None else hl[0]
            else:
                hl, top, lo = [], None, i
            j, rows, cur = i + 1, [], []
            end = next((k for k in range(i + 1, n) if dash(L[k]) or (blank(L[k]) and (k + 1 >= n or blank(L[k + 1])))), n)
            multi = top is not None or (not hl and any(blank(L[k]) for k in range(i + 1, end)))  # 머리 없는 표: 빈 줄로 행을 나누면 여러 줄 표
            while j < n and not dash(L[j]):
                if blank(L[j]):
                    if not multi or j + 1 >= n or blank(L[j + 1]):
                        break
                    if cur:
                        rows.append(cur)
                    cur = []
                elif multi:
                    cur.append(j)
                else:
                    rows.append([j])                            # 단순 표는 한 줄이 한 행
                j += 1
            if cur:
                rows.append(cur)
            closed = j < n and dash(L[j])
            if multi and not closed:
                i += 1
                continue
            if rows:
                got = choose(hl + [k for r in rows for k in r], lambda s: all(x >= len(s) or s[x] in " \t" for x in gaps),
                             cut, score, loose, hl if len(hl) == 1 else (),
                             {r[0] for r in rows if len(r) == 1 and not re.search(r"\d", L[r[0]])}, hl)
                emit(hl, rows, got, lambda ks: [" ".join(x).strip() for x in zip(*[cut(got[k]) for k in ks])],
                     lo, j + 1 if closed else j)
                i = j + 1
                continue
        if re.match(r"[ \t]*<table\b", ln, re.I):                                     # HTML 표
            j = i
            while j < n and not re.search(r"</table>", L[j], re.I):
                j += 1
            if j < n:
                blk, starts = "\n".join(L[i:j + 1]), [0]
                for x in L[i:j + 1]:
                    starts.append(starts[-1] + len(x) + 1)
                rows, head = [], None
                for tr in re.finditer(r"<tr\b[^>]*>(.*?)</tr>", blk, re.S | re.I):
                    tds = list(re.finditer(r"<t([hd])\b[^>]*>(.*?)</t\1>", tr.group(1), re.S | re.I))
                    cells = [" ".join(re.sub(r"<[^>]+>", " ", c.group(2)).split()) for c in tds]
                    at = tr.start(1) + next((c.start() for c in tds if re.search(r"\d", c.group(2))), 0)
                    first = i + next(k for k in range(len(starts)) if starts[k + 1] > at)   # 숫자가 든 첫 칸의 줄
                    th = re.search(r"<th\b", tr.group(1), re.I) and not re.search(r"<td\b", tr.group(1), re.I)
                    if th and head is None and not rows:
                        head = (first, cells)
                    elif cells and all(first != f for f, _ in rows) and (head is None or first != head[0]):
                        rows.append((first, cells))
                if rows:
                    put(head, rows, i, j + 1)
                i = j + 1
                continue
        i += 1
    return "\n".join(out)


def clean(text, is_tex):
    """줄 수는 그대로 두고 LaTeX·HTML 표기를 걷어 낸다(주석은 decomment가 먼저 걷는다)."""
    keep = lambda new: lambda m: new + NLZ(m.group(0).count("\n"))
    def lead(f):                                                # 숫자(첫 묶음)까지의 줄바꿈은 앞에, 나머지는 뒤에 둔다
        def h(m):
            k = m.group(0)[:m.end(1) - m.start()].count("\n")
            return NLZ(k) + f(m).replace("\n", " ") + NLZ(m.group(0).count("\n") - k)
        return h
    if not is_tex:
        text = md_tables(text)
        text = re.sub(r"(?m)^([ \t]*)(?:[-+*]|\d{1,3}[.)])(?=[ \t]+\S)", r"\1 «ROW» ", text)   # 목록 항목은 따로 읽는다
        text = re.sub(r"<(su[bp])>\s*([^<>\n]{1,20}?)\s*</\1>", lambda m: ("~%s~" if m.group(1).lower() == "sub" else "^%s^")
                      % m.group(2).replace(" ", ""), text, flags=re.I)   # HTML 아래·위 첨자를 pandoc 꼴로
        text = re.sub(r"</?(?:i|em|b|strong|span)\b[^>\n]*>", "", text, flags=re.I)
        text = re.sub(r"~([^~\s]{1,20})~", r"_\1", text)       # pandoc 아래 첨자: 'E~b~' → 'E_b'
    for x, y in (("&minus;", "-"), ("&#8722;", "-"), ("&ndash;", "–"), ("&nbsp;", " "), ("&plusmn;", "±"),
                 ("&approx;", "≈"), ("&sim;", "≈")):
        text = text.replace(x, y)
    if is_tex:
        text = re.sub(r"\\begin\s*\{(tabular\w*\*?|longtable\*?|array|tabu\*?|tblr)\}.*?\\end\s*\{\1\}",
                      lambda m: m.group(0).replace("\\\\", " «ROW» "), text, flags=re.S)
        text = text.replace("\\\\", "  ").replace("\\_", "_")    # 표 밖의 \\는 줄 나눔일 뿐이다
        text = re.sub(r"\\(?:approx|simeq|sim|gtrsim|lesssim|geq?|leq?|gg|ll|lt|gt)(?![A-Za-z])", " ≈ ", text)
    text = text.replace(r"\pm", "±").replace("+/-", "±").replace("+-", "±").replace(r"\textminus", "-")
    text = re.sub(r"(?<!\\)\\[()]", "$", text)
    text = re.sub("[\u2010-\u2012\u2212\uff0d]", "-", text).replace("---", "\u2014").replace("--", "\u2013")
    text = re.sub(r"(?<![\d)])(\$|=|\()\s*[-\u2013]\s*(?:\\[,;:! ]|\\num|[{$]|\s)*(?=\d)",
                  lambda m: m.group(1) + NLZ(m.group(0).count("\n")) + "-", text)
    text = re.sub(r"(?<![\w.)\]$])\u2013(?=\d)", "-", text)       # 앞에 숫자가 없는 짧은 줄표는 음수 부호
    if is_tex:
        A = r"\{((?:[^{}]|\{[^{}]*\})*)\}"                     # 중괄호 한 겹까지 든 인자('eV.atom^{-1}')
        text = re.sub(r"\\(?:SI|qty)range\s*(?:\[[^\]]*\])?" + A + r"\s*" + A + r"\s*" + A,
                      lead(lambda m: f"{m.group(1)} – {m.group(2)} {m.group(3)}"), text)
        text = re.sub(r"\\(?:SI|qty)list\s*(?:\[[^\]]*\])?" + A + r"\s*" + A,
                      lead(lambda m: ", ".join(x.strip() for x in m.group(1).split(";")) + " " + m.group(2)), text)
        text = re.sub(r"\\num\s*(?:\[[^\]]*\])?\{([^{}]*)\}", lead(lambda m: m.group(1)), text)
        text = re.sub(r"\\(?:SI|qty)\s*(?:\[[^\]]*\])?\{([^{}]*)\}\s*" + A,
                      lead(lambda m: m.group(1) + " " + m.group(2)), text)
        text = re.sub(r"\\(?:si|unit)\s*(?:\[[^\]]*\])?" + A, lead(lambda m: m.group(1)), text)
        text = siunits(text).replace(r"\pm", "±")
    cite = keep(" «CITE» ")
    text = re.sub(r"\\\w*cite\w*\*?\s*(?:\[[^\]]*\]\s*)*\{[^}]*\}", cite, text)
    text = re.sub(r"\[@[^\]]+\]", cite, text)
    text = re.sub(r"\\\[\s*\d{1,4}(?:\s*[,–-]\s*\d{1,4})*\s*\\\]", cite, text)    # pandoc이 옮긴 [12]
    text = re.sub(r"(?<![\w$\\])\[\s*\d{1,4}(?:\s*[,–-]\s*\d{1,4})*\s*\](?!\()", cite, text)
    text = re.sub(r"(?:(?<=[A-Za-z][A-Za-z])|(?<=[.)\]]))\s*\$\^\{?\s*\d{1,4}(?:\s*[,–-]\s*\d{1,4})*\s*\}?\$", cite, text)
    text = re.sub(r"\\textsuperscript\s*\{\s*\d{1,4}(?:\s*[,–-]\s*\d{1,4})*\s*\}|(?<=[A-Za-z.)])\^\d{1,4}(?:[,–-]\d{1,4})*\^",
                  cite, text)
    text = re.sub(r"(?<=\w)([.!?])(\s*)«CITE»(?!\s*[a-z])", r" «CITE»\1\2", text)    # 'reported.^12^'의 인용은 앞 문장에 붙는다
    text = re.sub(r"\\(?:ref|eqref|label|autoref|cref|Cref|includegraphics)\s*(?:\[[^\]]*\])?\{[^}]*\}", keep(" "), text)
    text = re.sub(r"\\(?:mathrm|text|textrm|textup|textnormal|textsl|rm|mathit|mathbf|mathup|mathnormal|operatorname|textbf|"
                  r"textit|emph|texttt|textsf|mathtt|mathsf|textsc|boldsymbol|bm|mbox)(?![A-Za-z])", "", text)
    text = re.sub(r"\\cdot(?![A-Za-z])", "·", text)
    text = re.sub(r"\\[,;:! ]", " ", text)
    text = text.replace("\u2212", "-").replace("\u2013", "–").replace("--", "–").replace("\u00a0", " ")
    text = text.replace("\u207b\u00b9", "^-1")
    text = re.sub(r"[${}~*]", " ", text)
    text = re.sub(r"([가-힣])(?=[-+]?\d)", r"\1 ", text)
    text = re.sub(r"(?P<pre>\S?)(?P<sp>\s*)-(?P<gap>\s+)(?=\d)", sign, text)
    text = re.sub(r"(?<![\d.,])([1-9]\d{0,2}(?:,\d{3})+)(?=(?:\.\d+)?(?![\d,]))", lambda m: m.group(1).replace(",", ""), text)
    text = re.sub(r"(?<![\w.\-–])(\d+\.\d+)-(\d+\.\d+)(?=\s*(?:m?eV|kJ|kcal|m?Ry|m?Ha))", r"\1–\2", text)  # 범위
    text = re.sub(r"(?<![\w.])([-+]?\d+(?:\.\d+)?)\s*(?:(?:\\times|×|·|x)\s*10\s*\^\s*\(?\s*(-\s*\d+)(?:\s*\))?|[eE](-\d+))"
                  r"(?![\d.])", lambda m: expo(m) + NLZ(m.group(0).count("\n")), text)
    return re.sub(r"(?<![\w.^])10\s*\^\s*\(?\s*(-\s*\d+)(?:\s*\))?(?![\d.])",
                  lambda m: format(Decimal(1).scaleb(int(re.sub(r"\s", "", m.group(1)))), "f")
                  + NLZ(m.group(0).count("\n")), text)


def expo(m):
    """음수 지수 표기를 소수로 바꾼다. 유효 자릿수는 그대로 둔다."""
    return format(Decimal(m.group(1)).scaleb(int(re.sub(r"\s", "", m.group(2) or m.group(3)))), "f")


def pool(led):
    items = []
    for r in led["records"]:
        src = f"{r['id']} ({os.path.basename(r['file'])}:{r['energy_line']})"
        if r["energy_eV"] is not None:
            items.append((r["energy_eV"], f"{src} 전체 에너지", r["status"], "total", "; ".join(r["reasons"])))
        for x, nm in ([(r["fermi_eV"], "페르미 준위")] + [(g, f"갭({k})") for k, g in r["gaps_eV"].items()]
                      + [(f, f"페르미 준위({k})") for k, f in r.get("fermi_by_spin_eV", {}).items()]):
            if x is not None:
                items.append((x, f"{src} {nm}", r["status"], "fermi" if nm.startswith("페") else "gap", "; ".join(r["reasons"])))
    for d in led["derived"]:
        if d.get("value_eV") is not None:
            items.append((d["value_eV"], f"{d['name']} = {formula(d)}", d["status"], d["kind"], "; ".join(d["reasons"])))
        elif d.get("last_value_eV") is not None:                # 재료가 바뀌어 지금은 값이 없다
            items.append((d["last_value_eV"], f"{d['name']} = {formula(d)}의 지난 값", "unusable", d["kind"],
                          "; ".join(["지금은 값을 구할 수 없다"] + d["reasons"])))
    return items


KB_EV = 8.617333262e-5


def evidence(led):
    """원고와 맞춰 볼 장부의 값: 에너지, 컷오프, 수렴 기준, 스미어링, U."""
    E = {"items": pool(led), "cuts": [], "thr": [], "smear": [], "u_val": {}, "u_el": {}, "els": set(),
         "status": {r["id"]: r["status"] for r in led["records"]}}
    for r in led["records"]:
        s = r["settings"]
        for k in ("cutoff_Ry", "rel_cutoff_Ry", "ecutwfc_Ry", "ecutrho_Ry"):
            if k in s:
                E["cuts"].append((k[:-3], s[k], r["id"]))
        if isinstance(s.get("conv_thr_Ry"), (int, float)):
            E["thr"].append(("conv_thr", s["conv_thr_Ry"], r["id"]))
        if isinstance(s.get("eps_scf"), (int, float)):
            E["thr"].append(("EPS_SCF", 2 * s["eps_scf"], r["id"]))  # CP2K는 하트리
        if m := re.search(r"(" + NUM + r")\s*Ry", str(s.get("smearing", ""))):
            E["smear"].append(("smearing", fl(m.group(1)), r["id"]))
        if isinstance(s.get("smearing_K"), (int, float)):      # CP2K 전자 온도 → kT
            E["smear"].append(("전자 온도", s["smearing_K"] * KB_EV / RY_EV, r["id"]))
        for lab, u in s.get("U_eV", {}).items():
            el = elem(r, lab)
            E["u_val"].setdefault(u, set()).add(el)
            E["u_el"].setdefault(el, set()).add(u)
        E["els"] |= set(r["elements"])
    E["cand"] = (E["els"] | DF | set(E["u_el"])) - {"U"}
    E["ucand"] = (DF | set(E["u_el"])) - {"U"}                 # U를 거는 원소(전이·란타넘족, 장부에 U가 있는 원소)
    return E


def el_ok(sent, end, e):
    """영어 낱말과 겹치는 원소 기호(In, As 등)는 뒤에 오비탈·atoms 등이 올 때만 원소로 본다."""
    return e not in AMBIG or re.match(r"\s*\d[spdf]|\s+(?:atoms?|ions?|sites?|cations?|centers?)|\d?\+|-\d[spdf]|의",
                                      sent[end:end + 12])


def mentions(sent, cand):
    """문장에 나온 원소 기호와 위치, 나온 차례대로."""
    out = []
    for e in cand:
        for m in re.finditer(rf"(?<![A-Za-z]){e}(?![a-z])", sent):
            if el_ok(sent, m.end(), e):
                out.append((m.start(), e))
    return sorted(out)


def el_list(sent, p, cand):
    """sent[p:]에서 시작하는 원소 나열('Cu 3d and Bi 6p', 'Fe, Co')의 원소들."""
    one = r"(?:the\s+)?(?P<e>" + "|".join(sorted(cand, key=len, reverse=True)) + r")(?![A-Za-z])(?:\s*\d[spdf])?"
    out = []
    while m := re.compile(one).match(sent, p):
        if not el_ok(sent, m.end("e"), m.group("e")):
            break
        out.append(m.group("e"))
        n = re.compile(r"(?:\s+(?:states?|orbitals?|atoms?|ions?|sites?|d|f))?\s*(?:,\s*(?:and\s+)?|\s+and\s+|\s+or\s+|"
                       r"\s*와\s*|\s*과\s*|\s*및\s*)").match(sent, m.end())
        if not n:
            break
        p = n.end()
    return out


def u_bind(sent, a, b, ups, single, E):
    """문장 sent에서 U 값(시작 a, 묶음 끝 b)이 가리키는 원소 목록. ups는 문장 안 U 값들의 시작 위치.
    respectively·각각 → 차례로 짝, U(Fe)·U_Fe → 괄호 안, 'Fe: 3 eV'·'Fe = 3 eV' → 바로 앞,
    'U = 3 eV for Fe'·'3 eV (Fe)' → 뒤, 'Fe의 U는' → 앞. 모르면 None."""
    ms = mentions(sent, E["ucand"])
    els = list(dict.fromkeys(el for _, el in ms))
    k = ups.index(a) if a in ups else 0
    if RESP.search(sent) and len(ups) > 1 and len(els) == len(ups):
        return [els[k]]
    prev = ups[k - 1] if k else 0
    toks = [m.start() for m in UTOK.finditer(sent, prev, a)]
    allt = list(UTOK.finditer(sent, 0, a))
    t0 = toks[-1] if toks else allt[-1].start() if allt else None
    if t0 is not None:                                          # U 낱말과 첫 값 사이의 원소('U(Fe, Co) = 5, 3 eV')
        v0 = min((u for u in ups if u > t0), default=a)
        for x, y in reversed(list(zip(allt, allt[1:]))):      # 'U_Fe, U_Co = 5, 3 eV': 원소 하나씩 붙은 U 낱말을 잇는다
            if y.start() == t0 and UNEXT.fullmatch(sent, x.end(), y.start()):
                t0 = x.start()
        inside = list(dict.fromkeys(el for p, el in ms if t0 <= p < v0))
        if len(inside) > 1:
            nt = next((m.start() for m in UTOK.finditer(sent, v0)), len(sent))
            run = [u for u in ups if v0 <= u < nt]              # 그 U 낱말 뒤의 값들
            if a in run and len(run) == len(inside):
                return [inside[run.index(a)]]                   # 원소와 값의 수가 같으면 차례로 짝짓는다
            return inside if len(run) == 1 else None            # 값 하나는 모든 원소의 값. 수가 다르면 모른다
        if inside and toks:
            return inside
    if (m := re.search(r"(?<![A-Za-z])([A-Z][a-z]?)\s*[:=]\s*$", sent[prev:a])) and m.group(1) in E["cand"]:
        return [m.group(1)]                                     # 'Fe: 3 eV, Co: 5 eV', 'Fe = 3 eV and Co = 5 eV'
    nxt = ups[k + 1] if k + 1 < len(ups) else len(sent)
    if m := re.match(r"\s*\(\s*([A-Z][a-z]?)(?![A-Za-z])(?:\s*\d[spdf])?\s*\)", sent[b:nxt]):
        if m.group(1) in E["cand"]:
            return [m.group(1)]
    if single:
        m = re.match(r"\s*\)?\s*(?:(?:was|were|is)\s+)?(?:(?:applied|used|set|chosen|added)\s+)?(?:for|on|to|of|at|in)\s+"
                     r"(?:the\s+)?", sent[b:nxt])
        if m:
            after = el_list(sent, b + m.end(), E["cand"])
            if after:
                return list(dict.fromkeys(after))
    if toks:
        near = [el for p, el in ms if max(prev, toks[-1] - 20) <= p < toks[-1]]
        before = {el for p, el in ms if prev <= p < toks[-1]}
        if near and len(before) == 1:                           # 'For Fe and Co, U = 3 and 5 eV'은 짝을 모른다
            return [near[-1]]
    return None


def said(ctx, cand):
    """문장에 나온 원소 기호."""
    out = set()
    for e in cand:
        if not re.search(rf"(?<![A-Za-z]){e}(?![a-z])", ctx):
            continue
        if e in AMBIG and not re.search(rf"(?<![A-Za-z]){e}(?:\s*\d[spdf]|\s+(?:atoms?|ions?|sites?|cations?|centers?)|"
                                        rf"\d?\+|-\d[spdf]|의)", ctx):
            continue
        out.add(e)
    return out


def ids_of(hits):
    by = {}
    for k, _, i in hits:
        by.setdefault(k, []).append(i)
    return ", ".join(f"{k} ({v[0]}" + (f" 외 {len(v) - 1}개)" if len(v) > 1 else ")") for k, v in by.items())


TO_RY = {"Ry": 1.0, "Ha": 2.0, "a.u.": 2.0, "mRy": 1e-3, "mHa": 2e-3, "eV": 1 / RY_EV, "meV": 1e-3 / RY_EV}


def judge_u(v, tol, E, ctx, bound=None):
    els = {el for u, x in E["u_val"].items() if abs(u - v) <= tol for el in x}
    have = "; ".join(f"{el} {', '.join(f'{u:g}' for u in sorted(us))} eV" for el, us in sorted(E["u_el"].items()))
    if bound:                                                   # 값이 가리키는 원소를 문장에서 찾았다
        bad = [el for el in bound if not any(abs(u - v) <= tol for u in E["u_el"].get(el, ()))]
        if not bad:
            return "일치", f"U 설정값({', '.join(bound)})"
        if els:
            return "불일치", (f"본문은 {', '.join(bad)}의 U인데 장부에서 {v:g} eV는 {', '.join(sorted(els))}의 값이다. "
                           f"장부의 U: {have}")
        if any(el in E["u_el"] for el in bad):
            return "불일치", f"장부의 U: {have}"
        return "근거 없음", f"장부에 {', '.join(bad)}의 U가 없다" + (f"(장부의 U: {have})" if have else "")
    named_ = said(ctx, E["cand"])
    if els:
        if len(named_ & set(E["u_el"])) > 1:
            return "확인 필요", (f"U {v:g} eV는 장부에서 {', '.join(sorted(els))}의 값인데 문장에 원소가 여럿"
                             f"({', '.join(sorted(named_))})이라 어느 원소의 U인지 정하지 못했다")
        if named_ and not named_ & els:
            return "불일치", (f"U {v:g} eV는 장부에서 {', '.join(sorted(els))}의 값인데 문장에는 "
                           f"{', '.join(sorted(named_))}")
        return "일치", f"U 설정값({', '.join(sorted(els))})"
    if named_ & set(E["u_el"]):
        return "불일치", f"장부의 U: {have}"
    return "근거 없음", f"장부에 이 U 값이 없다" + (f"(장부의 U: {have})" if have else "(장부에 U 설정이 없다)")


def judge_cut(val, half, unit, ck, E):
    ry = val * TO_RY[unit]
    tol = half * TO_RY[unit] * (1 + 1e-9) + 1e-9
    cuts, ok = E["cuts"], ALLOW[ck]
    hit = [c for c in cuts if abs(c[1] - ry) <= tol]
    good = [c for c in hit if c[0] in ok]
    conv = "" if unit == "Ry" else f" ({ry:.4g} Ry로 바꿔 대조)"
    if good:
        vals = lambda k: sorted({v for kk, v, _ in cuts if kk == k})
        many = [f"{k}: {', '.join(f'{x:g}' for x in vals(k))} Ry" for k in dict.fromkeys(c[0] for c in good)
                if len(vals(k)) > 1]
        if many:
            return "확인 필요", (f"컷오프 {ids_of(good)}{conv}. 장부에 같은 종류의 컷오프가 여러 값이다({'; '.join(many)}): "
                             "본문이 어느 계산의 값인지 확인")
        if all(E["status"].get(c[2]) == "unusable" for c in good):
            return "확인 필요", f"컷오프 {ids_of(good)}{conv}. 쓸 수 없는 계산에만 있는 값이다"
        return "일치", "컷오프 " + ids_of(good) + conv
    have = sorted({(k, v) for k, v, _ in cuts if k in ok})
    show = ", ".join(f"{k} {v:g} Ry" for k, v in have)
    if hit:
        if have and ck in ("rel", "rho", "wfc", "cp2k"):
            return "불일치", f"본문은 {CNAME[ck]}인데 장부에서 {ry:g} Ry는 {ids_of(hit)}의 값이다. 장부의 {CNAME[ck]}: {show}"
        return "확인 필요", f"본문과 다른 종류의 컷오프와 같은 값: {ids_of(hit)}"
    if unit == "Ry":
        twice = [c for c in cuts if c[0] in ("cutoff", "rel_cutoff") and c[0] in ok and abs(c[1] - 2 * ry) <= 2 * tol]
        if twice:
            return "불일치", f"출력의 a.u.(Hartree) 값을 Ry로 적은 것으로 보임. 실제 {2 * val:g} Ry: " + ids_of(twice)
    if ck and have and unit not in ("eV", "meV"):
        return "근거 없음", f"장부에 같은 컷오프가 없다. 장부의 컷오프: {show}"
    return None


def judge_set(val, half, unit, kind, E):
    ry = val * TO_RY[unit]
    tol = half * TO_RY[unit] * (1 + 1e-9) + 1e-18
    have = E[kind]
    nm = {"thr": "수렴 기준", "smear": "스미어링 폭"}[kind]
    show = lambda k, v: f"전자 온도 {v * RY_EV / KB_EV:g} K" if k == "전자 온도" else f"{k} {v:g} Ry"
    hit = [c for c in have if abs(c[1] - ry) <= tol]
    if hit:
        vals = lambda k: sorted({v for kk, v, _ in have if kk == k})
        many = [", ".join(show(k, x) for x in vals(k)) for k in dict.fromkeys(c[0] for c in hit) if len(vals(k)) > 1]
        if many:
            return "확인 필요", f"설정값 {nm} {ids_of(hit)}. 장부에 같은 종류의 값이 여러 개다({'; '.join(many)}): 어느 계산의 값인지 확인"
        if all(E["status"].get(c[2]) == "unusable" for c in hit):
            return "확인 필요", f"설정값 {nm} {ids_of(hit)}. 쓸 수 없는 계산에만 있는 값이다"
        return "일치", f"설정값 {nm} " + ids_of(hit)
    if have:
        return "불일치", f"장부의 {nm}: " + ", ".join(sorted({show(k, v) for k, v, _ in have}))
    return "확인 필요", f"{nm}은(는) 장부에 기록이 없다. 입력 파일에서 확인"


def governs(pre):
    """pre 끝의 값을 다스리는 설정어: ('cut', 매치) / ('thr', 매치) / ('smear', 매치) / None.
    가장 가까운 설정어를 고르고, 설정어와 값 사이에 물리량 이름이 있으면 다스리지 않는 것으로 본다.
    'The barrier obtained with cold smearing is 0.27 eV'처럼 설정어가 앞 이름을 꾸미고(with·using·괄호·쉼표 뒤)
    값이 is·괄호 닫기·쉼표 뒤에 오면 값은 그 이름의 것이다."""
    cands = [(k, ms[-1]) for k, rx in (("cut", CUTK), ("thr", THRW), ("smear", SMEARW)) if (ms := list(rx.finditer(pre)))]
    if not cands:
        return None
    k, m = max(cands, key=lambda c: c[1].end())
    gap = pre[m.end():]
    if head_name(gap) or len(gap) > 120 or (k != "cut" and (re.search(r"[\d.;]", gap) or len(gap) > 40)):
        return None
    lead = pre[max(0, m.start() - 150):m.start()]
    if ((ns := [x for x in NAME_RE.finditer(lead) if x.lastgroup != "weak"])
            and re.search(r"\b(?:with|using|by|under|from|at|without|within|in)\b|[(,]", lead[ns[-1].end():], re.I)
            and re.search(r"\b(?:is|are|was|were|amounts?\s+to|equals?|gives?|yields?)\b|=|[),]|은\s|는\s|이다", gap, re.I)):
        return None
    return k, m


def clause_of(pre):
    """값이 든 마디(pre의 마지막 마디). 'Wave functions: 400 Ry'처럼 쌍점 바로 뒤의 값이면 쌍점 앞 마디."""
    parts = CLAUSE.split(pre)
    return parts[-2] if len(parts) > 1 and not parts[-1].strip() and pre.rstrip().endswith(":") else parts[-1]


def judge(num, unit, E, ctx, pre, post, pair=None, cite=None, ubound=None, nm=None):
    """한 숫자의 판정. pair는 respectively로 짝지은 이름('?'면 짝을 못 맞춤), nm은 문장에서 읽은 이름('?'면 여럿),
    cite는 인용이 붙은 정도."""
    dec = len(num.split(".")[1]) if "." in num else 0
    sig = len(num.lstrip("+-").replace(".", "").lstrip("0"))
    val, half = float(num), 0.5 * 10 ** -dec
    f = UNIT_EV[unit]

    if u_here(unit, pre):
        return judge_u(val * f, half * f * (1 + 1e-9) + 1e-12, E, ctx, ubound)
    gv = governs(pre)
    if pair is not None:
        ck = pair if pair in ALLOW else None
    elif m := PRECUT.match(post) or POSTCUT.match(post):        # '400 Ry (REL_CUTOFF)', '50 Ry for the wave functions'
        ck = "cp2k" if m.lastgroup == "cut" and m.group("cut") == "CUTOFF" else m.lastgroup
    # 값의 마디('Wave functions: 400 Ry'는 쌍점 앞)에 밀도·파동함수 낱말이 있고 그 뒤에 에너지 이름이 없으며
    # ('the electron density converged to give a total energy of'은 빼고), 문장이 컷오프·평면파 전개를 말하거나
    # 값이 컷오프처럼 생겼으면(양수이고 10 이상이거나 소수 한 자리까지) 그 종류의 컷오프로 본다
    elif (unit in TO_RY and unit not in ("eV", "meV")
          and (ms := list(CLAUSE_CUT.finditer(cl := clause_of(pre))))
          and not any(x.lastgroup != "weak" for x in NAME_RE.finditer(cl, ms[-1].end()))
          and (CUT_CTX.search(ctx) or num[0] != "-" and (float(num) >= 10 or re.fullmatch(r"\+?\d+(?:\.\d)?", num)))):
        ck = ms[-1].lastgroup                                   # 'the wavefunctions were expanded with a 400 Ry cutoff and the density with a 50 Ry cutoff'
    elif gv and gv[0] == "cut":
        m = gv[1]
        ck = "cp2k" if m.lastgroup == "cut" and m.group(0) == "CUTOFF" else m.lastgroup
    else:
        ck = None
    if unit in TO_RY and (unit not in ("eV", "meV") or ck):
        if res := judge_cut(val, half, unit, ck, E):
            return res
    kind = gv[0] if gv and gv[0] != "cut" else "smear" if SMEAR_POST.search(post) else None
    if kind and unit in TO_RY:
        if kind == "thr":
            w = pre[max(0, gv[1].start() - 40):]
            if RELAX.search(w) and not re.search(r"SCF|EPS_SCF|(?<!etot_)conv_thr|electronic|전자", w, re.I):
                return "확인 필요", "구조 최적화(힘·에너지 변화) 기준은 장부와 대조하지 않는다. 입력 파일에서 확인"
        return judge_set(val, half, unit, kind, E)

    items = E["items"]
    match = lambda x: abs(x / f - val) <= half * (1 + 1e-9) + 1e-12
    hits = [i for i in items if match(i[0])]
    if hits:
        good = [h for h in hits if h[2] == "usable"]
        names = "; ".join(h[1] for h in hits[:3]) + (f" 외 {len(hits) - 3}개" if len(hits) > 3 else "")
        if not good:
            bad = [h for h in hits if h[2] == "unusable"]
            why = f" — {hits[0][4]}" if hits[0][4] else ""
            return ("사용 불가 값" if len(bad) == len(hits) else "확인 필요"), names + why
        kinds = {"ads" if h[3] in ("adsorption", "binding") else h[3] for h in good}
        kn = "·".join(KNAME.get(k, f"--kind {k} 차이값") for k in sorted(kinds))
        name = pair if pair in NAMES else (nm if pair is None else None)
        if name in TERMS and nm == "free":                      # 'adsorption free energies ..., respectively'
            name = "free"
        if name == "free":
            if kinds <= {"total"}:
                return "확인 필요", f"{names} — 본문은 자유 에너지라고 부름. 스미어링의 자유 에너지인지 확인"
            return "이름 틀림", f"{names} — 장부 값은 전자 에너지(영점·열 보정 없음)인데 본문은 자유 에너지·엔탈피라고 부름"
        if name == "misc":
            if kinds <= {"gap", "fermi", "total"}:
                return "근거 없음", f"본문의 물리량(장벽·형성·반응 에너지 등)은 장부에 없다. 숫자만 {names}와 같다"
            if kinds & {"ads", "interaction", "deformation"}:
                return "확인 필요", f"{names} — 장부에서는 {kn}인데 본문은 다른 이름(장벽·형성·반응 등)으로 부름. 같은 물리량인지 확인"
        elif name and name != "?" and name not in kinds:
            if kinds <= set(TERMS) or name in ("gap", "fermi", "total"):
                return "이름 틀림", f"{names} — 장부에서는 {kn}인데 본문은 {KNAME[name]}(이)라고 부름"
            return "확인 필요", (f"{names} — 장부에서는 {kn}이라 {KNAME[name]}인지 검사하지 못했다. "
                             "맞으면 derive 의 --kind 를 바꿔 다시 만든다")
        elif not name and kinds <= {"fermi", "gap"}:
            return "확인 필요", names + " — 무엇의 값인지 문장에 없어 우연히 같은 값일 수 있음"
        if len(good) != len(hits):
            return "확인 필요", names + " — 쓸 수 없는 계산과도 같은 값이라 출처를 구분해야 함"
        if len(hits) > 1 and len({h[3] for h in hits}) + len({round(h[0], 9) for h in hits}) > 2 or sig < 2:
            return "확인 필요", names + " — 자릿수가 적거나 후보가 여럿이라 출처를 단정할 수 없음"
        if pair == "?":
            return "확인 필요", names + " — 각각(respectively)으로 나열한 이름과 값의 짝을 맞추지 못했다"
        if name == "?":
            return "확인 필요", names + " — 문장에 물리량 이름이 여럿이라 이 값이 어느 것인지 정하지 못했다"
        return "일치", names
    if sig >= 2:
        items = sorted(items, key=lambda i: RANK[i[2]])
        tag = lambda i: "" if i[2] == "usable" else f" ({LABEL[i[2]]} 계산: {i[4]})"
        for i in items:
            x = i[0] / f
            if abs(abs(x) - abs(val)) <= half and val != 0:
                return "불일치", f"부호가 반대: {i[1]} = {x:.{max(dec, 2)}f} {unit}{tag(i)}"
            if abs(x - val) <= 2 * half * (1 + 1e-9):
                return "불일치", f"끝자리가 다름(반올림 확인): {i[1]} = {x:.{dec + 3}f} {unit}{tag(i)}"
        if sig >= 3:
            for i in items:
                for u, g in UNIT_EV.items():
                    if u not in (unit, "a.u.") and abs(i[0] / g - val) <= half:
                        return "불일치", f"단위가 틀린 듯: {i[1]} = {i[0] / g:.{dec}f} {u}{tag(i)}"
    if cite in ("imm", "att") and (cite == "imm" or CUE.search(ctx)) and not OWN.search(ctx):
        return "문헌값", "인용이 붙은 값. 장부가 아니라 인용한 논문에서 확인"
    if cite:
        return "근거 없음", "장부에 없음. 인용이 값에 바로 붙어 있지 않아 본인 값으로 보고 대조했다(인용은 비교 대상일 수 있음)"
    return "근거 없음", "장부에 같은 값이 없음"


def boundaries(text):
    """문장 경계 (시작, 끝) 목록. 약어(Fig., etc. 등) 뒤의 마침표는 경계가 아니다(etc. 뒤에 대문자가 오면 경계)."""
    out = []
    for m in re.finditer(r"[.!?。](?:\s|$)|\n\s*\n|«ROW»", text):
        if m.group(0)[0] in ".!?。" and (w := ABBR.search(text[max(0, m.start() - 8):m.start()])):
            if not (w.group(0).lower() == "etc" and re.match(r"\s*[A-Z]", text[m.end() - 1:m.end() + 3])):
                continue
        out.append((m.start(), m.end()))
    return out


def tables(text, is_tex):
    """표 몸통의 칸마다 {s, e: 칸 위치, head: 열 머리 글, hsp: 머리 칸 위치, row: 행의 첫 칸 글}.
    머리는 표의 첫 줄로 본다. 마크다운의 pandoc 표·HTML 표는 clean()이 파이프 표로 바꿔 둔다."""
    found = []
    if is_tex:
        for b in re.finditer(r"\\begin\s*(tabular\w*|longtable|array)\b(.*?)\\end\s*\1\b", text, re.S):
            rows, p = [], b.start(2)
            for part in re.split(r"(«ROW»)", b.group(2)):
                if part != "«ROW»" and "&" in part:
                    cuts = [p] + [p + m.start() for m in re.finditer(r"(?<!\\)&", part)] + [p + len(part)]
                    rows.append([(cuts[0], cuts[1])] + [(x + 1, y) for x, y in zip(cuts[1:-1], cuts[2:])])
                p += len(part)
            found.append(rows)
    else:
        rows, p = [], 0
        for ln in text.split("\n") + [""]:
            if re.match(r"\s*\|.*\|\s*$", ln):
                if not re.fullmatch(r"[\s|:\-=\u200b\ue000]+", ln):        # 구분 줄과 md_tables가 남긴 UNREAD 표시는 건너뛴다
                    bars = [p + i for i, ch in enumerate(ln) if ch == "|"]
                    rows.append([(x + 1, y) for x, y in zip(bars, bars[1:])])
            elif rows:
                found.append(rows)
                rows = []
            p += len(ln) + 1
    out = []
    for rows in found:
        if len(rows) < 2:
            continue
        head = rows[0]
        for row in rows[1:]:
            label = text[row[0][0]:row[0][1]]
            for col, (s, e) in enumerate(row):
                if col < len(head):
                    out.append({"s": s, "e": e, "head": text[head[col][0]:head[col][1]], "hsp": head[col],
                                "row": label if col else "", "rsp": row[0]})
    return sorted(out, key=lambda c: c["s"])


PER_SKIP = re.compile(r"\s*\)?\s*(?:(?:" + U_ALT + r")(?![A-Za-z])|(?!per\b)[A-Za-zÅ\\%]+\.?)?")   # 앞 숫자의 단위
KO_LINK = ("면서", "면", "지만", "데", "며", "고", "으나", "서")      # CLAUSE의 한글 이음 어미
PER_LEAD = re.compile(r"\s*(?:(?:when|after|once|if|upon|before|as|since)\b|per\b|by\b|with\b|on\s+a\b|[A-Za-z]+(?:ed|ing)\b|"
                      r"we\s+(?:divide|normali[sz]e|average|express|report)\b)", re.I)   # 주어 없는 앞 구('Normalised per ...')
PER_VP = re.compile(r"\s*(?:obtain(?:s|ed)?|gives?|gave|yields?|find|finds|found|get|gets|arrive[sd]?|leads?|results?)\b", re.I)


def per_from(w, a, b):
    """값 앞 글 w[a:b](b가 값 자리)에서 나눈 기준을 찾기 시작할 자리. 값의 마디에서 찾되, 그 마디에 이름이 없으면
    이름이 있는 가장 가까운 앞 마디부터('The interaction energy, normalised per atom, is V', '상호작용 에너지를 분자 수로
    나누면 V'). 그 앞의 쉼표·한글 이음 어미로만 이어진 마디도, 다른 종류의 이름이 없으면 본다('Per molecule, the
    BSSE-corrected interaction energy is V', 'When normalised per atom, we obtain an interaction energy of V',
    '분자당으로 환산하면 우리 계산의 상호작용 에너지는 V'). 문장에 이름이 없으면 a부터.
    and·while 같은 접속사 뒤 마디와 다른 이름의 마디('While the adsorption energy per atom is small, the interaction ...',
    'One vacancy per supercell was created, and the ...')의 'per X'는 보지 않는다.
    다만 이름 없이 에너지 전체를 말하는 앞 마디('All energies are given per atom, and the ...')는 값의 이름 쪽으로 본다."""
    cuts = list(CLAUSE.finditer(w, a, b))
    starts, ends = [a] + [c.end() for c in cuts], [c.start() for c in cuts] + [b]
    i, n = len(starts), None
    while i and not n:
        i -= 1
        n = next((x for x in NAME_RE.finditer(w, starts[i], ends[i]) if x.lastgroup != "weak"), None)
    if not n:
        return a
    other = lambda j: any(x.lastgroup not in ("weak", n.lastgroup) for x in NAME_RE.finditer(w, starts[j], ends[j]))
    while i and (cuts[i - 1].group(0) == "," or cuts[i - 1].group(0).strip() in KO_LINK) and not other(i - 1):
        i -= 1
    while i and cuts[i - 1].group(0).strip().lower() in ("and", "or") and not other(i - 1) and (
            PER_LEAD.match(w, starts[i - 1]) or PER_VP.match(w, starts[i])):
        i -= 1                                                  # 'Normalised per molecule and corrected for BSSE, the ...',
    return next((starts[e] for e in range(i) if re.search(r"\benerg(?:y|ies)\b|에너지", w[starts[e]:ends[e]], re.I)
                 and not any(x.lastgroup != "weak" for x in NAME_RE.finditer(w, starts[e], ends[e]))), starts[i])


def per_before(w, unit, cut=True):
    """값 앞 글 w에 쓴 나눈 기준('per atom', '원자당'). 없으면 None. cut이면 문장의 앞 숫자 뒤부터 보고,
    앞 숫자에 붙은 단위·꼬리('4.5 eV per atom', '0.25 ML per cell')는 그 숫자의 것이라 뺀다. kJ/mol의 'per mole'도 뺀다.
    앞 숫자가 같은 목록의 값이면('per molecule are V1 (dimer) and V2', '분자당 ... A 자리에서 V1, B 자리에서 V2')
    목록 앞까지 거슬러 본다. 그 앞에서는 값의 마디와 값을 부르는 이름 쪽만 본다(per_from).
    수를 센 말에 딸린 것('one molecule per cell', '셀당 물 분자 하나를')과 관용구('per default', 'per SCF cycle')는 뺀다.
    한글 'X당'은 바로 뒤에 에너지 이름이나 값이 올 때만 본다."""
    w = w[-300:].split(";")[-1] if cut else w
    spans, hi = [], len(w)
    nums = list(re.finditer(r"(?<![\w.^_])(?<![_^]\s)\d+(?:\.\d+)?", w)) if cut else []
    while True:
        if not nums:
            spans.append((0, hi))
            break
        last = nums.pop()
        k = PER_SKIP.match(w, last.end()).end()
        if m := PER.match(w, k):
            k = m.end()
        spans.append((k, hi))
        if not (PER_UNIT.match(w, last.end()) and LINK.fullmatch(w, k, hi)):
            break
        hi = last.start() - (1 if last.start() and w[last.start() - 1] in "-+" else 0)
    if cut:
        spans[-1] = (per_from(w, *spans[-1]), spans[-1][1])
    for a, b in spans:
        for m in PER_PRE.finditer(w, a, b):
            if unit in ("kJ/mol", "kcal/mol") and re.search(r"\bmol(?:e|es)?\b|몰", m.group(0), re.I):
                continue                                        # 'per mole of dimer'. 'per molecule'은 나눈 기준이다
            if PER_IDIOM.match(m.group(0)):
                continue
            if m.group("ko"):
                rest = w[m.end():b]
                r = re.match(r"\s*(?:평균\s*)?(?:의\s*)?(?:[가-힣]+(?:한|된|낸|눈|린|면|서|여)\s*,?\s+)?(?:평균\s*)?", rest).end()
                if m.group("ko") in KO_DANG or not (re.fullmatch(r"[(≈~=:\s]*", rest[r:]) or NAME_RE.match(rest, r) or (
                        m.group(0).endswith("으로") and re.match(r"\s*(?:환산|계산|나타내|나타낸|표현|보|따지|나누|나눈|정규화|규격화|평균)", rest))):
                    continue                                    # '해당', '셀당 물 분자 하나를'. '원자당으로 환산하면, X는', '분자당으로 보면'은 나눈 기준
            elif m.group(0)[:3].lower() == "per":
                c = PER_COUNT.search(w, max(0, m.start() - 60), m.start())
                c0 = PER_COUNT0.search(w, max(0, m.start() - 60), m.start())   # 앞의 다른 셈부터 보면 이름이 낄 수 있다
                if c and c0 and all(k == "weak" for _, k in names_in(c0.group("w"))) and not (
                        (t := c.group("w").split()) and re.fullmatch(r"[A-Za-z]+(?:ed|ing)", t[-1])
                        and not re.fullmatch(PER_PLACE, t[-1], re.I)):   # 'one dimer normalised per atom'은 나눈 기준
                    continue                                    # 'one molecule per unit cell', 'one vacancy per supercell'
                if re.match(r"per\s+[A-Z][a-z]+$", m.group(0)) and re.match(r"\s+(?:and|&)\s+[A-Z]|\s+et\s+al\b", w[m.end():]):
                    continue                                    # 'computed per Boys and Bernardi'
            return " ".join(m.group(0).split())
    return None


def unit_of(u):
    u = re.sub(r"\s+", "", u)
    low = u.lower()
    return ("kJ/mol" if low.startswith("kj") else "kcal/mol" if low.startswith("kcal")
            else "Ha" if low in ("ha", "hartree", "hartrees", "e_h") else "Ry" if low.startswith("ry") else u)


def attach(text, cites, g):
    """인용이 값에 붙은 정도: 'imm'(바로 붙음), 'att'(같은 마디), 'far'(문장에만 있음), None. cites는 문장 안 인용 위치."""
    if not cites:
        return None
    if any(g["start"] <= a < g["end"] for a, _ in cites):
        return "imm"
    after = [a for a, _ in cites if a >= g["end"]]
    if after:
        between = text[g["end"]:after[0]]
        if not between.strip(" .,)"):
            return "imm"
        if len(between) <= 80 and not COMPARE.search(between) and not re.search(r"[;:]", between):
            return "att"
    before = [b for _, b in cites if b <= g["start"]]
    if before:
        between = text[before[-1]:g["start"]]
        if (len(between) <= 60 and not re.search(r"[,;:]", between) and not COMPARE.search(between)
                and re.search(r"report|obtain|found|find|predict|measur|estimat|보고|얻|구했", between, re.I)):
            return "att"
    return "far"


def pairing(text, s, e, nums, resp=True):
    """respectively·각각 문장에서 값마다 짝인 이름 {값 위치: 이름}. nums는 문장 안 값의 (시작, 끝), 차례대로.
    값 뒤의 '± 불확도'와 괄호 안 환산값('X eV (Y kJ/mol)')은 앞 값에 딸린 것으로 보고 그 값의 짝을 따른다.
    딸린 값을 뺀 값을 쉼표·and로 이은 목록마다, 앞(가까운 것부터)이나 뒤의 이름 목록 가운데 길이가 같은 것과 차례로 짝짓는다.
    짝을 못 맞추면 '?'. 값이 하나뿐인 목록은 짝짓지 않는다.
    resp가 거짓(respectively가 없는 문장)이면 길이가 같은 이름 목록이 문장에 꼭 하나일 때만 짝짓는다('A and B are X and Y')."""
    owner, end, conv = {}, {}, []                               # 딸린 값 → 주인 값, 주인 값의 끝(딸린 것 포함), 괄호 묶음
    i = 0
    while i < len(nums):
        if i and re.fullmatch(r"\s*±\s*", text[nums[i - 1][1]:nums[i][0]]):
            owner[i] = owner.get(i - 1, i - 1)
            end[owner[i]] = nums[i][1]
            i += 1
            continue
        if i and (m := CONV.fullmatch(text, nums[i - 1][1], nums[i][0])):
            close = re.compile(r"[)\]]").search(text, nums[i][0], e)
            stop = close.start() if close else e
            grp = [j for j in range(i, len(nums)) if nums[j][0] < stop]
            first = owner.get(i - 1, i - 1)
            conv.append((first, grp))
            for j in grp:
                owner[j] = first
            end[first] = close.end() if close else nums[grp[-1]][1]
            i = grp[-1] + 1
            continue
        end[i] = nums[i][1]
        i += 1
    main = [i for i in range(len(nums)) if i not in owner]
    runs = []
    for i in main:
        if runs and RUNSEP.fullmatch(text, end[runs[-1][-1]], nums[i][0]):
            runs[-1].append(i)
        else:
            runs.append([i])
    has_cut = re.search(r"cut\s*-?\s*off|ecut|컷오프", text[s:e], re.I)
    toks = []
    for m in LIST.finditer(text, s, e):
        k = "cp2k" if m.lastgroup == "cut" and m.group(0) == "CUTOFF" else m.lastgroup
        if k in ("rho", "wfc") and not has_cut:                 # 컷오프 말이 없는 문장의 'density'·'wave function'
            continue
        if k == "cut" and toks and toks[-1][2] in ("rel", "rho", "wfc") and re.fullmatch(r"[\s\-]*", text[toks[-1][1]:m.start()]):
            toks[-1] = (toks[-1][0], m.end(), toks[-1][2])
            continue
        toks.append((m.start(), m.end(), k))
    lists = []
    for t in toks:
        if lists and (t[2] in CUTF) == (lists[-1][-1][2] in CUTF) and NAMESEP.fullmatch(text, lists[-1][-1][1], t[0]):
            lists[-1].append(t)
        else:
            lists.append([t])
    out, got_of = {}, {}
    for j, run in enumerate(runs):
        if len(run) < 2:
            continue
        a, b = nums[run[0]][0], nums[run[-1]][1]
        lo = end[runs[j - 1][-1]] if j else s
        hi = nums[runs[j + 1][0]][0] if j + 1 < len(runs) else e
        before = [x for x in lists if x[0][0] >= lo and x[-1][1] <= a]
        after = [x for x in lists if x[0][0] >= b and x[-1][1] <= hi]
        if not resp:                                            # 값 목록 바로 앞이나 뒤의 이름 목록과 길이가 같을 때만
            if re.search(r"(?:between|from|range\s+of|ranging\s+from|within)\s*$", text[max(s, a - 25):a], re.I):
                continue                                        # 범위의 양 끝
            same = [x for x in before[-1:] + after[:1] if len(x) == len(run)]
            if len(same) != 1:
                continue
            got = [t[2] for t in same[0]]
        else:
            got = next(([t[2] for t in x] for x in before[::-1] + after if len(x) == len(run)), None)
            if got is None:
                ks = {t[2] for x in (before or after) for t in x}
                if not ks:
                    continue
                got = [ks.pop() if len(ks) == 1 else "?"] * len(run)
        for i, k in zip(run, got):
            out[nums[i][0]] = got_of[i] = k
    for first, grp in conv:                                     # 괄호 안 환산값
        run = next((r for r in runs if r[-1] == first), None)
        if first not in got_of:
            continue
        if run and len(grp) == len(run) > 1:
            for j, i in zip(grp, run):
                out[nums[j][0]] = got_of[i]
        elif len(grp) == 1:
            out[nums[grp[0]][0]] = got_of[first]
        elif resp:
            for j in grp:
                out[nums[j][0]] = "?"
    for j, i in owner.items():                                  # ± 불확도
        if nums[j][0] not in out and i in got_of:
            out[nums[j][0]] = got_of[i]
    return out


BADW = re.compile(r"(?:factor|ratio|fraction|coverage|occupanc\w*|weights?|scal\w*|charges?|distances?|lengths?|"
                  r"exchange|mixing|admixture|damping|pH|correlation|slope|intercept|R\s*\^?\s*2|피복률|피복도|점유율|"
                  r"angles?|lattice\s+(?:constant|parameter)s?|thickness|parameters?|coefficients?|exponents?|"
                  r"비율|인자|덮임률|전하|거리|길이|각도|격자\s*상수)\s+(?:(?P<v>of|is|was|were|are|=|는|은|이|가)\s+)?$", re.I)
DPP = re.compile(r"\s*(?:(?:of|to|between|from|in|on|over|versus|vs\.?|relative\s+to|with\s+respect\s+to)\s+"
                 r"(?:(?:the|a|an|its|their|this|these|that)\s+)?(?:(?!(?:the|a|an)\b)[^\s,;()]+\s+){0,3}?)+", re.I)
DADJ = re.compile(r"\b(?:at|in|on|for|with|under|over|across|from|near|within|upon|of|by|per|vs|versus|against|during|"
                  r"after|between|among|before|without|using|to|as|and|or|is|are|was|were)\b", re.I)   # 이름과 낱말 사이의 전치사·접속사


def d_head(c, d, ns):
    """마디 c(숫자 바로 앞까지)에서 비율·피복률 같은 낱말 d(DIMLESS 매치)가 숫자의 머리인가. ns는 c의 에너지 이름들.
    영어: 이름이 없거나, 'the ratio of X to the interaction energy'처럼 d 뒤 전치사구 안에 이름이 있거나,
    'the interaction energy ratio'처럼 이름 바로 뒤에 붙으면 머리다. 'At 0.25 ML coverage the adsorption energy',
    'the adsorption energy at full coverage', 'Boltzmann-weighted', 'charged'는 아니다.
    한글: d에 은·는·이·가가 붙거나 d가 숫자 바로 앞이면 머리다('비율은 0.4'). 뒤에 은·는·이·가가 붙은 이름이 있거나
    ('피복률이 높을 때 흡착 에너지는'), 에서·를이 붙으면('높은 피복률에서', '전하를 띤 셀에서') 아니다."""
    x = d.group(0)
    if re.match("[가-힣]", x):
        m = re.match(r"(?:\s+[가-힣]+?){0,3}\s*(?:(은|는|도)|(이|가))(?![가-힣])|\s*[=≈:]?\s*$", c[d.end():])
        if not m or any(KO_TOPIC.match(c, n.end()) or KO_SUBJ.match(c, n.end()) for n in ns if n.start() >= d.end()):
            return False
        return not (m.group(2) and any(KO_TOPIC.match(c, n.end()) for n in ns if n.end() <= d.start()))
    if re.match(r"[A-Za-z]", c[d.end():d.end() + 1]) or re.search(r"weighted$", x, re.I):
        return False                                            # 'charged', 'fractional', 'Boltzmann-weighted'은 꾸밈말
    if not ns:
        return True
    na = [n for n in ns if n.start() >= d.end()]
    if na and DPP.fullmatch(c, d.end(), na[0].start()):
        return True                                             # 'the ratio of the dispersion contribution to the total ...'
    nb = [n for n in ns if n.end() <= d.start()]
    return bool(nb and not DADJ.search(c, nb[-1].end(), d.start()))   # 'the interaction energy ratio'


def borrow(text, s, e, gs, bare):
    """문장 [s, e)의 단위 없는 소수(bare) 가운데 같은 문장 값(gs)의 단위를 빌려 읽을 것.
    두 가지만 빌린다. (1) 값과 나란히 놓인 숫자: 사이가 꼬리표('(PBE)', 'for the clean slab')와 쉼표·and·vs.·to뿐이다
    ('E_b = 1.41 ... and E_b = -0.218 eV'처럼 값 앞에 에너지 기호가 와도 된다).
    값의 꼬리표에는 물리량 이름이 있는데 숫자의 꼬리표에는 없으면('0.95 for the ratio and -0.2 eV for the adsorption energy')
    빌리지 않는다. (2) 숫자가 든 마디의 앞에 에너지 이름이 있다('the adsorption energy is 1.41, while ... -0.218 eV').
    뒤에 다른 단위('0.25 ML', '0.97 Å', '0.35 e')나 'is'가 오는 숫자, 앞에 is·of·괄호 같은 말이 없는 숫자('VASP 5.4'),
    'θ = 0.25', 판 번호, 그림 번호, 비율·피복률 같은 낱말이 머리인 숫자(d_head: 'the ratio of X to the interaction energy is',
    '비율은'. 'At 0.25 ML coverage the adsorption energy is'처럼 조건으로 쓴 낱말은 아니다)는 빌리지 않는다.
    빌리지 못한 숫자는 에너지로 보일 때만 '읽지 못한 줄'로 돌려준다: 값과 나란하거나, 마디 머리에 에너지 이름이 있거나,
    에너지 기호 = 뒤에 있다."""
    toks = sorted([(k.start(), k.end(), None) for k in bare] + [(g["start"], g["end"], g) for g in gs], key=lambda t: t[0])
    chains = []
    for t in toks:
        if chains and LINK.fullmatch(text, chains[-1][-1][1], t[0]):
            chains[-1].append(t)
        else:
            chains.append([t])
    label = lambda q: head_name(VTAIL.match(text, q).group(0))
    back = lambda p, n=40: text[max(s, p - n):p]

    def cuts(rx, w, end=None):                                  # 마디 경계. '0.25 ML'처럼 다른 단위가 붙은 숫자에서는 끊지 않는다
        return [x for x in rx.finditer(w, 0, len(w) if end is None else end)
                if not (x.group(0)[-1:].isdigit() and UNITISH.match(w, x.end()))]

    def last_clause(w):                                         # 숫자 앞 마지막 마디('The adsorption energy at 0.25 ML coverage is ')
        w = unparen(w)
        cl = cuts(CLAUSE, w)
        return w[cl[-1].end():] if cl else w

    memo = {}

    def bad(p):                                                 # 에너지가 아닌 숫자: 번호·판·첨자·다른 기호 = 숫자
        if ("bad", p) not in memo:
            memo["bad", p] = bad_(p)
        return memo["bad", p]

    def bad_(p):
        w = back(p)
        if REFNO.search(w) or re.search(r"(?:version|ver\.?|v\.?|release)\s*$|doi\s*:?\s*$|[_^]\s*$|\\ang\s*$", w, re.I):
            return True
        if m := BADW.search(W := back(p, 200), max(0, len(W) - 60)):   # 'the ratio is 0.62', 'a coverage of 0.25'
            c0 = max((x.end() for x in cuts(DCUT, W, m.start())), default=0)
            ns = [x for x in NAME_RE.finditer(W, c0, m.start()) if x.lastgroup != "weak"]
            if not (m.group("v") and m.group("v").lower() in ("is", "was", "were", "are") and ns
                    and DADJ.search(W, ns[-1].end(), m.start())):
                return True                                     # 'the adsorption energy at full coverage is 1.41'은 남긴다
        # 'θ = 0.25', 'R^2 = 0.98'은 빼고, 에너지 기호·U·이름 = 숫자는 남긴다
        m = re.search(r"[=≈]\s*$", w) and re.search(r"((?:\S+\s+){0,2}\S{1,15})\s*[=≈]\s*$", w)
        return bool(m and not ESYM_END.search(w) and not re.search(r"(?<![A-Za-z])U(?:\s*[_^]\s*\w+)?\s*[=≈]\s*$", w)
                    and not head_name(m.group(1)))

    def dimless(p, q):                                          # 숫자 바로 뒤나 숫자의 마디 머리에 에너지가 아닌 물리량 낱말
        if ("dim", p) not in memo:
            memo["dim", p] = dimless_(p, q)
        return memo["dim", p]

    def dimless_(p, q):
        noun = lambda x: [d for d in DIMLESS.finditer(x) if not re.match(r"[A-Za-z]", x[d.end():d.end() + 1])
                          and not d.group(0).lower().endswith("weighted")]
        if noun(re.compile(r"\s*\)?\s*[^\s,;.()]*").match(text, q, e).group(0)):
            return True                                         # '0.62 ratio'
        w = back(p, 200)
        cut = cuts(DCUT, w)
        c = w[cut[-1].end():] if cut else w
        ns = [m for m in NAME_RE.finditer(c) if m.lastgroup != "weak"]
        if not ns:                                              # 마디에 에너지 이름이 없으면 값 뒤 꼬리표도 본다('0.95 for the ratio')
            t = VTAIL.match(text, q)
            if noun(t.group(0) + re.compile(r"\s*\)?\s*[^\s,;.()]*").match(text, min(t.end(), e), e).group(0)):
                return True
        return any(d_head(c, d, ns) for d in DIMLESS.finditer(c))   # 'at full coverage'·'(full coverage)'는 조건이다

    def gap_ok(a, b, c, d):                                     # 숫자 [a, b)와 값 [c, d) 사이(앞뒤 어느 쪽이든)가 나란한 꼴
        gap = text[b:c]                                         # 'X gives 1.41, the clean slab V', '결함 표면은 1.41, 깨끗한 표면은 V'
        if len(gap) > 80 or LONE_NUM.search(gap) or names_in(gap):
            return False
        sep = GAP_SEP.match(gap)
        return bool(sep and not GAP_VERB.search(gap[sep.end():])
                    or (h := headword(back(a, 30))) and h == headword(text[max(s, c - 30):c]))

    def cmp_words(gap):                                         # 견주는 말. 자리를 말하는 above·below('adsorbs 2.1 above the Fe site')는 뺀다
        return [m for m in COMPW.finditer(gap) if not (m.group(0).lower() in ("above", "below") and not re.match(
            r"\s*(?:that|those|(?:the\s+)?(?:(?:[\w-]+\s+){0,3}?(?:energ\w*|values?)\b[^,;]*)?$)", gap[m.end():], re.I))]

    def compared(gap):                                          # '1.41 is much larger than the PBE-D3 adsorption energy of V'
        if len(gap) > 120 or LONE_NUM.search(gap):           # 견주는 말 뒤에만 이름이 있고 그 뒤로 마디가 끊기지 않는다
            return False
        cw = cmp_words(gap)
        return bool(cw and not names_in(gap[:cw[-1].start()])
                    and not re.search(r"[,;]|\b(?:and|while|whereas|but)\b", gap[cw[-1].end():], re.I))

    out = []
    for ch in chains:
        nums = [t for t in ch if t[2] is None]
        if not nums:
            continue
        vals = [t for t in ch if t[2] is not None]
        if vals:                                                # (1) 값과 나란히 놓인 숫자
            if (ch[-1][2] is None and not NEXT_OK.match(text, ch[-1][1])
                    or ch[0][2] is None and not PREV_OK.search(text, max(s, ch[0][0] - 30), ch[0][0])):
                continue
            for p, q, _ in nums:
                nxt = next((v for v in vals if v[0] > p), None)
                src = nxt or vals[-1]
                if bad(p) or (label(src[1]) and not label(q)):
                    continue
                out.append((p, q, src[2]["unit"], "뒤" if nxt else "앞"))
            continue
        if not NEXT_OK.match(text, ch[-1][1]) or not PREV_OK.search(text, max(s, ch[0][0] - 30), ch[0][0]):
            continue                                            # (2) 에너지 이름이 다스리는 마디의 숫자
        p0 = ch[0][0]
        if not head_name(last_clause(text[max(s, p0 - 300):p0])):
            continue
        src = (next((g for g in gs if g["start"] > p0 and not governs(text[max(s, g["start"] - 300):g["start"]])), None)
               or next((g for g in reversed(gs) if g["start"] < p0 and not governs(text[max(s, g["start"] - 300):g["start"]])), None))
        if src:                                                 # 'The ratio of ... to the interaction energy is 0.62'은 빼고
            out += [(p, q, src["unit"], "뒤" if src["start"] > p else "앞") for p, q, _ in nums if not bad(p) and not dimless(p, q)]
    got, left = {p for p, *_ in out}, []                        # 빌리지 못한 숫자: 에너지로 보이면 '읽지 못한 줄'로 알린다
    skip = {t[0] for ch in chains if any(t[2] is None and bad(t[0]) for t in ch) for t in ch}   # 'weights were 0.3 and 0.7'
    chained = {t[0] for ch in chains if any(t[2] is not None for t in ch) for t in ch}
    for k in bare:
        p, q = k.start(), k.end()
        if (p in got or p in skip or bad(p) or UNITISH.match(text, q) or OTHERU.match(text, q) or NOT_NEXT.match(text, q)
                or re.match(r"[-+]?(?:19|20)\d\d\.", k.group(0))
                or re.search(r"(?:CP2K|VASP|ESPRESSO|QE|Gaussian|ORCA|GPAW|ABINIT|SIESTA|CASTEP|aims|Python|ASE|pymatgen)\s*$",
                             back(p, 20), re.I) or dimless(p, q)):
            continue                                            # 판 번호·연도·다른 물리량
        nxt = next((g for g in gs if g["start"] >= q), None)
        prv = next((g for g in reversed(gs) if g["end"] <= p), None)
        if (p in chained or ESYM_END.search(back(p))            # 값과 한 줄로 이어진 숫자, 'E_b = 1.41'
                or head_name(last_clause(text[max(s, p - 300):p]))   # 'the adsorption energy is 1.41'
                or nxt and gap_ok(p, q, nxt["start"], nxt["end"]) or prv and gap_ok(prv["start"], prv["end"], p, q)
                or nxt and not LONE_NUM.search(text[q:nxt["start"]]) and not names_in(text[q:nxt["start"]])
                and (cmp_words(text[q:nxt["start"]]) or re.match(r"\s*\)?\s*(?:보다|에\s*비해|와\s*비교|과\s*비교)",
                                                                       text[nxt["end"]:nxt["end"] + 12]))
                or nxt and compared(text[q:nxt["start"]])):
            left.append(p)                                      # 값과 견주는 숫자('1.41 is larger than ... -0.218 eV')
    seen = set(left)
    for ch in chains:                                           # 숫자끼리 이은 목록은 하나가 에너지면 모두 알린다
        if any(t[0] in seen for t in ch):
            more = [t[0] for t in ch if t[2] is None and t[0] not in got and t[0] not in seen and not bad(t[0])
                    and not dimless(t[0], t[1])]
            left += more
            seen.update(more)
    return [{"start": p, "end": q, "nstart": p, "nums": text[p:q], "unit": u, "lone": w} for p, q, u, w in out], left


def audit_text(text, is_tex, off, path, E, results, unread):
    from bisect import bisect_left, bisect_right
    norm = lambda x: " ".join(x.replace("\u200b", " ").split())
    nls = [m.start() for m in re.finditer("\n", text)]
    line_of = lambda p: off + bisect_left(nls, p) + 1
    B = boundaries(text)
    bst, ben = [x[0] for x in B], [x[1] for x in B]

    def sentence(a, b):
        i, j = bisect_right(ben, a), bisect_left(bst, b)
        return (ben[i - 1] if i else 0), (bst[j] + 1 if j < len(bst) else len(text))

    def inside(spans):                                          # 위치가 구간들 안에 드는지 빠르게 묻는 함수
        merged = []
        for s, e in sorted(spans):
            if merged and s <= merged[-1][1]:
                merged[-1][1] = max(merged[-1][1], e)
            else:
                merged.append([s, e])
        st = [x[0] for x in merged]
        return lambda p: (i := bisect_right(st, p) - 1) >= 0 and p < merged[i][1]

    groups = [{"start": m.start(), "end": m.end(), "nstart": m.start("nums"), "nums": m.group("nums"),
               "unit": unit_of(m.group("unit"))} for m in QTY.finditer(text)]
    qspans = [(g["start"], g["end"]) for g in groups]
    in_q = inside(qspans)
    cells = tables(text, is_tex)
    cst = [c["s"] for c in cells]

    def cell_at(p):
        i = bisect_right(cst, p) - 1
        return cells[i] if i >= 0 and p < cells[i]["e"] else None

    spans = list(qspans)
    for c in cells:                                             # 단위가 머리 칸에만 있는 열
        hu = next((m for r in HEAD_U if (m := r.search(c["head"]))), None)
        if hu:
            spans.append(c["hsp"])
        elif c["row"] and (hu := next((m for r in HEAD_U[:2] if (m := r.search(c["row"]))), None)):
            spans.append(c["rsp"])                              # 단위를 행 이름 칸에 적은 표('E_ads (eV) & -0.227')
        else:
            continue
        for k in re.finditer(r"(?<![\w.^])[-+]?\d+(?:\.\d+)?(?:\(\d+\))?(?![\w.])", text[c["s"]:c["e"]]):
            p = c["s"] + k.start()
            if not in_q(p):
                groups.append({"start": p, "end": c["s"] + k.end(), "nstart": p, "nums": k.group(0),
                               "unit": unit_of(hu.group("unit")), "htail": (hu.group("tail") or "").strip()})
                spans.append((p, c["s"] + k.end()))
    in_cell = inside([(c["s"], c["e"]) for c in cells] + [c["hsp"] for c in cells])
    # 단위가 같은 문장의 다른 값에만 붙은 숫자('1.41 for A and -0.218 eV for B'): 그 값의 단위로 읽는다
    bysent = {}
    for g in groups:
        if not in_cell(g["start"]):
            bysent.setdefault(sentence(g["start"], g["end"]), []).append(g)
    in_sp = inside(spans)
    lone, left = [], []
    for (s, e), gs in bysent.items():
        bare = [k for k in BARE.finditer(text, s, e) if not in_sp(k.start()) and not in_cell(k.start())]
        if bare:
            got, rest = borrow(text, s, e, sorted(gs, key=lambda g: g["start"]), bare)
            lone += got
            left += rest
    groups += lone
    spans += [(g["start"], g["end"]) for g in lone]
    groups.sort(key=lambda g: g["start"])
    in_s = inside(spans)
    miss = [m.start() for m in LOOSE.finditer(text) if not in_s(m.start())] + left
    miss += [m.start() for m in re.finditer("\ue000", text)]   # md_tables가 칸을 자르지 못한 표 행
    for i, _ in qspans:
        w = max(0, i - 14)
        if (m := re.search(r"(\d)\)?\s*(?:[;&-]|또는|내지|\([^)]*\),?)?\s*$", text[w:i])) and not in_s(w + m.start(1)):
            miss.append(i)
    unread += [f"{os.path.basename(path)}:{n}" for n in sorted({line_of(i) for i in miss})]

    sent = {}                                                   # 문장마다 한 번만 구한다
    def info(s, e):
        if (s, e) not in sent:
            raw = text[s:e]
            ctx = norm(raw)
            sent[(s, e)] = {"ctx": ctx, "raw": raw, "cites": [(s + m.start(), s + m.end()) for m in re.finditer("«CITE»", raw)],
                            "ups": [], "nums": [], "names": names_in(unparen(ctx))}
        return sent[(s, e)]

    for g in groups:
        g["cell"] = cell_at(g["start"])
        if g["cell"]:
            continue
        g["se"] = sentence(g["start"], g["end"])
        S = info(*g["se"])
        for n, k in enumerate(ks := list(re.finditer(NUM_T, g["nums"]))):
            pos = g["nstart"] + k.start()
            if ("." not in k.group(0) and k.group(0)[0] not in "+-" and n < len(ks) - 1
                    and REFNO.search(text[max(0, pos - 40):pos])):
                continue                                        # 'Fig. 3, -0.2 eV' 의 3
            S["nums"].append((pos, g["nstart"] + k.end()))
        if u_here(g["unit"], norm(text[max(g["se"][0], g["start"] - 600):g["start"]])):
            S["ups"].extend(g["nstart"] + k.start() for k in re.finditer(NUM_T, g["nums"]))
    for (s, e), S in sent.items():
        S["pair"] = pairing(text, s, e, S["nums"], bool(RESP.search(S["raw"]))) if len(S["nums"]) > 1 else {}

    for g in groups:
        unit, c = g["unit"], g["cell"]
        if c:
            cs, ce = c["s"], c["e"]
            ctx = norm(c["row"] + " | " + c["head"] + " | " + text[cs:ce])
            pre, post = norm(c["row"] + " " + c["head"] + " " + text[cs:g["start"]]), norm(text[g["end"]:ce])
            cite = "imm" if "«CITE»" in text[cs:ce] else "att" if "«CITE»" in c["head"] else None
            nm = cell_name(norm(text[cs:g["start"]]), norm(c["head"]), norm(c["row"]))
            S = None
        else:
            s, e = g["se"]
            S = sent[(s, e)]
            ctx, pre, post = S["ctx"], norm(text[max(s, g["start"] - 600):g["start"]]), norm(text[g["end"]:min(e, g["end"] + 300)])
            cite = attach(text, S["cites"], g)
            nm = named(pre, post, S["names"])
        tail = PER.match(text, g["end"]) if not g.get("htail") else None
        per = re.sub(r"\s*\^\s*", "^", " ".join((g.get("htail") or (tail.group(0) if tail else "")).split()))
        pb = None if per else (per_before(c["row"], unit, False) or per_before(c["head"], unit, False)
                                or per_before(text[c["s"]:g["start"]], unit) if c else per_before(text[g["se"][0]:g["start"]], unit))
        expo_ = re.search(r"(?:\^|\d[eE])\s*[-+]?\s*$", text[max(0, g["start"] - 8):g["start"]])
        ks = list(re.finditer(NUM_T, g["nums"]))
        for n, k in enumerate(ks):
            before = g["nums"][:k.start()].rstrip()
            pos = g["nstart"] + k.start()
            num, line = re.sub(r"\(\d+\)$", "", k.group(0)), line_of(pos)
            if ("." not in num and num[0] not in "+-" and n < len(ks) - 1
                    and REFNO.search(text[max(0, pos - 40):pos])):
                continue                                        # 'Fig. 3, -0.2 eV' 의 3
            pair = ubound = None
            if S is not None and pos in S["ups"]:
                u = sorted(S["ups"])
                ubound = u_bind(S["raw"], pos - s, g["end"] - s, [x - s for x in u], len(ks) == 1, E)
            elif S is not None and pos in S["pair"]:
                pair = S["pair"][pos]
            if expo_:
                v, why = "확인 필요", "지수 표기는 읽지 못한다. 직접 확인"
            elif re.search(r"\d,\d", g["nums"]):
                v, why = "확인 필요", "숫자 사이 쉼표가 소수점인지 목록 구분인지 모른다. 직접 확인"
            elif per:
                v, why = "확인 필요", f"단위가 {unit} {per}이다. 나눈 기준(원자·셀·길이)을 직접 확인"
            elif before.endswith("±"):
                v, why = "확인 필요", "불확도 값. 계산 방법을 확인"
            else:
                if before.endswith("/") and num.startswith("+"):
                    num = num[1:]
                v, why = judge(num, unit, E, ctx, pre, post, pair, cite, ubound, nm)
                if unit == "a.u." and v in ("근거 없음", "불일치"):
                    v, why = "확인 필요", "a.u.를 하트리로 보고 대조했지만 맞는 값이 없다(에너지가 아닌 값일 수 있음)"
                elif unit == "a.u." and v == "일치":
                    why += " (a.u.를 하트리로 읽음)"
                if pb and v == "일치":                          # 나눈 기준은 일치만 확인 필요로 낮춘다. 다른 판정은 그대로 두고 이유만 붙인다
                    v, why = "확인 필요", f"{why} — 값 앞에 나눈 기준이 있다({pb}). 나눈 기준(원자·분자·셀)을 직접 확인"
                elif pb:
                    why += f" (값 앞에 나눈 기준도 있다: {pb})"
            if g.get("lone"):
                why += f" (단위가 없어 같은 문장 {g['lone']} 값의 단위 {unit}로 읽었다)"
            results.append({"file": path, "line": line, "value": num, "unit": unit, "verdict": v,
                            "detail": why, "context": ctx[:200]})


PANDOC = "pandoc {} -t markdown -o paper.md 로 바꾼다"
DOCS = [  # (첫 바이트, 글로 읽히는 파일이면 봐줄지, 무엇, 어떻게)
    (rb"(?s)PK\x03\x04.{26}mimetype.{0,64}?application/hwp\+zip", False, "HWPX 문서", "한글에서 텍스트(UTF-8)로 저장한다"),
    (rb"PK\x03\x04", False, "Word(.docx)·ODT 같은 압축 문서", PANDOC),
    (rb"%PDF-\d\.\d", True, "PDF", "PDF 대신 원본(.tex, .docx 등)을 넘긴다"),
    (rb"\xd0\xcf\x11\xe0\xa1\xb1\x1a\xe1", False, "옛 Word(.doc)·HWP 문서",
     "Word에서 .docx로 저장해 pandoc으로 바꾸거나, 한글에서 텍스트(UTF-8)로 저장한다"),
    (rb"HWP Document File", True, "HWP 문서", "한글에서 텍스트(UTF-8)로 저장한다"),
    (rb"\{\\rtf1", False, "RTF 문서", PANDOC)]
BOMS = [(codecs.BOM_UTF32_LE, "utf-32"), (codecs.BOM_UTF32_BE, "utf-32"), (codecs.BOM_UTF8, "utf-8-sig"),
        (codecs.BOM_UTF16_LE, "utf-16"), (codecs.BOM_UTF16_BE, "utf-16")]


def wide(b):
    """BOM 없는 UTF-16·UTF-32를 NUL 바이트 자리로 짐작한다. 아니면 None."""
    h = b[:4096]
    n = len(h) // 4
    if not n:
        return None
    c = [h[k::4].count(0) for k in range(4)]
    if c[2] > 0.9 * n and c[3] > 0.9 * n:                       # BMP 글자는 UTF-32의 위 두 바이트가 0
        return "utf-32-le"
    if c[0] > 0.9 * n and c[1] > 0.9 * n:
        return "utf-32-be"
    odd, even = c[1] + c[3], c[0] + c[2]                        # ASCII 글자는 UTF-16의 한 바이트가 0
    if odd > 2 * even and odd > n / 2:
        return "utf-16-le"
    if even > 2 * odd and even > n / 2:
        return "utf-16-be"
    return None


def decode(b, codec, path):
    """(글, 설명). 읽지 못한 글자는 바꿔 읽고 그 수를 설명에 적는다."""
    try:
        return b.decode(codec), None
    except UnicodeError:
        pass
    try:
        text = b.decode(codec, errors="replace")
    except (UnicodeError, LookupError):
        sys.exit(f"{path}: {codec}로 읽지 못했다. --encoding 을 바꿔 다시 실행")
    return text, f"{codec}로 읽지 못한 글자 {text.count(chr(0xFFFD))}개를 바꿔 읽었다"


def read_manuscript(path, enc):
    """원고 글과, 인코딩을 짐작했거나 읽지 못한 글자가 있으면 그 설명. BOM이 있으면 그것을 따르고(--encoding 보다 먼저),
    없으면 --encoding, 그것도 없으면 UTF-8, 안 되면 CP949로 읽는다. CP949는 ASCII 바이트를 한글의 둘째 바이트로 삼키지
    않거나, 삼킨 수의 10배 이상 한글이 있을 때만 받는다(아니면 Latin-1 같은 다른 인코딩일 수 있어 UTF-8로 바꿔 읽는다). 문서 파일(docx·PDF·HWP)은 글로 바꿔
    넘기라고 하고 멈춘다. 줄 끝(CRLF, CR)은 LF로 맞춘다."""
    try:
        b = Path(path).read_bytes()
    except OSError as e:
        sys.exit(f"원고를 읽지 못했다: {path} ({e.strerror})")
    def text_like(codecs_):
        """첫 바이트가 문서 서명인데 실제로는 글 파일인가(첫 줄이 '%PDF-1.5 …' 주석인 .tex 등). 어떤 바이트든 풀리는
        인코딩(latin-1 등)도 있으므로, 풀린 글에 제어 문자가 없고 PDF 구조(끝의 startxref·%%EOF, endobj)가 없어야 한다."""
        if b"\x00" in b[:4096] or b"endobj" in b or re.search(rb"startxref|%%EOF", b[-2048:]):
            return False
        for c in codecs_:
            try:
                return not re.search(r"[\x00-\x08\x0b\x0e-\x1f\x7f-\x9f]", b.decode(c))
            except (UnicodeError, LookupError):
                pass
        return False
    for magic, lenient, what, how in DOCS:
        if re.match(magic, b) and not (lenient and text_like([enc] if enc else ["utf-8", "cp949"])):
            sys.exit(f"{path}: {what}는 읽지 않는다. 글 파일로 바꿔 다시 넘긴다({how.format(Path(path).name)})")
    bom = next((e for m, e in BOMS if b.startswith(m)), None)
    if bom or enc:
        text, note = decode(b, bom or enc, path)
        w = None if bom else wide(b)
        used = enc
        if enc in ("utf-16", "utf-32"):                         # BOM이 없으면 파이썬이 고른 바이트 순서로 읽는다
            used = enc + ("-le" if b"A\x00\x00\x00"[:2 if enc == "utf-16" else 4].decode(enc) == "A" else "-be")
        if w and codecs.lookup(w).name != used:
            note = f"{note}; NUL 바이트 자리로 보아 {w}일 수 있다" if note else f"NUL 바이트 자리로 보아 {w}일 수 있다"
    elif b"\x00" in b[:4096]:
        w = wide(b)
        sys.exit(f"{path}: BOM 없는 {w.upper()}로 보인다. UTF-8로 저장해 다시 넘기거나 --encoding {w} 로 지정한다" if w
                 else f"{path}: 글 파일이 아니다(NUL 바이트가 있다). UTF-8로 저장한 글 파일을 넘긴다")
    else:
        text, note = decode(b, "utf-8", path)
        if note:
            try:
                ko = b.decode("cp949")
                eaten = len(re.findall(rb"[\x00-\x7f]", b)) - len(re.findall(r"[\x00-\x7f]", ko))
                if eaten == 0 or len(re.findall("[가-힣]", ko)) >= 10 * eaten:
                    text, note = ko, "UTF-8이 아니어서 CP949(EUC-KR)로 짐작해 읽었다"
            except UnicodeError:
                pass
            if note.startswith("utf-8로"):
                note = note.replace("utf-8로", "UTF-8로", 1)
    if "\x00" in text and "NUL" not in (note or ""):
        nul = f"NUL 글자 {text.count(chr(0))}개가 있다(글 파일이 아니거나 인코딩이 틀렸을 수 있다)"
        note = f"{note}; {nul}" if note else nul
    return text.replace("\ufeff", "").replace("\r\n", "\n").replace("\r", "\n"), note


def cmd_audit(a):
    led = load(a.ledger)
    E = evidence(led)
    results, unread, inc, enc_notes = [], [], [], []
    for path in a.manuscript:
        raw, note = read_manuscript(path, a.encoding)
        if note:
            enc_notes.append(f"{path}({note})")
        is_tex = path.lower().endswith(".tex")
        base = decomment(raw, is_tex)
        found = re.findall(r"\\(?:input|include|subfile|InputIfFileExists)\s*\{([^}]+)\}", base)
        found += [d.strip() + f.strip() for d, f in
                  re.findall(r"\\(?:sub)?(?:import|includefrom|inputfrom)\*?\s*\{([^}]*)\}\s*\{([^}]+)\}", base)]
        found += re.findall(r"\\input[ \t]+([^\s{}\\]+)", base) if is_tex else []
        inc += [x for x in found if not any(Path(y).stem == Path(x).stem for y in a.manuscript)]
        body, notes = footnotes(base) if is_tex else (base, [])
        for seg, off in [(body, 0)] + notes:
            audit_text(clean(seg, is_tex), is_tex, off, path, E, results, unread)
    order = ["사용 불가 값", "이름 틀림", "불일치", "근거 없음", "확인 필요", "문헌값", "일치"]
    results.sort(key=lambda r: (order.index(r["verdict"]), r["file"], r["line"]))
    print(table(["판정", "위치", "값", "근거·이유"],
                [[r["verdict"], f"{os.path.basename(r['file'])}:{r['line']}", f"{r['value']} {r['unit']}", r["detail"]]
                 for r in results]) if results else "에너지 단위가 붙은 값을 찾지 못했다.")
    c = [f"{o} {n}" for o in order if (n := sum(r["verdict"] == o for r in results))]
    print(f"\n값 {len(results)}개: " + ", ".join(c))
    unread = list(dict.fromkeys(unread))
    inc = list(dict.fromkeys(inc))
    if unread:
        print("\n**에너지 단위가 있지만 일부 숫자를 읽지 못한 줄(직접 확인):** " + ", ".join(unread))
    if inc:
        print("\n**읽지 않은 포함 파일(함께 넘겨 다시 실행):** " + ", ".join(inc))
    if enc_notes:
        print("\n**인코딩을 짐작했거나 글자가 깨진 원고(깨진 글자 탓에 이름이나 값을 놓쳤을 수 있다. UTF-8로 저장하거나 --encoding 으로 "
              "지정해 다시 실행):** " + ", ".join(enc_notes))
    print("\n검사하지 않은 것: 그림 속 숫자, 길이·각도·전하, 글로 쓴 주장. 표는 첫 줄을 머리로 보고 열마다 이름·단위를 붙인다.")
    if a.output:
        try:
            Path(a.output).write_text(json.dumps(results, ensure_ascii=False, indent=1), encoding="utf-8")
        except OSError as e:
            sys.exit(f"결과를 쓰지 못했다: {a.output} ({e.strerror})")
    if a.strict and (inc or unread or enc_notes or any(r["verdict"] in order[:4] for r in results)):
        sys.exit(1)


def encoding(x):
    try:
        info = codecs.lookup(x)
    except LookupError:
        raise argparse.ArgumentTypeError(f"모르는 인코딩: {x}")
    try:
        if not getattr(info, "_is_text_encoding", True):
            raise LookupError
        b"ab\xff".decode(info.name, errors="replace")
        probe = "The energy is -0.227 eV (Table 1).\n\\ref{t} \\SI{1}{\\eV} $x$ ~ % {y} +- \\u0041\n"   # ASCII 글(LaTeX 포함)은 그대로 읽혀야 한다
        if not info.name.startswith(("utf-16", "utf-32")) and probe.encode().decode(info.name) != probe:
            raise LookupError
    except (LookupError, UnicodeError, ValueError, TypeError):
        raise argparse.ArgumentTypeError(f"글 인코딩이 아니다: {x}")
    return info.name


def positive(x):
    v = float(x)
    if not v > 0:
        raise argparse.ArgumentTypeError("0보다 큰 수여야 한다")
    return v


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)
    q = sub.add_parser("scan", help="출력 파일·폴더를 읽어 장부를 만들거나 갱신")
    q.add_argument("paths", nargs="+")
    q.add_argument("-o", "--ledger", default="dft_evidence.json")
    q.set_defaults(fn=cmd_scan)
    q = sub.add_parser("show", help="장부를 다시 보여 줌")
    q.add_argument("ledger")
    q.add_argument("--ids")
    q.set_defaults(fn=lambda a: print_ledger(load(a.ledger), a.ids))
    q = sub.add_parser("derive", help="차이값을 만들고 전제를 검사")
    q.add_argument("ledger")
    q.add_argument("name")
    q.add_argument("formula", help="예: 'r3 - r1 - 2*r2'")
    q.add_argument("--kind", choices=KINDS, required=True)
    q.add_argument("--per", type=positive, default=1, help="나눌 수(화학식 단위, 분자 수 등)")
    q.set_defaults(fn=cmd_derive)
    q = sub.add_parser("drop", help="장부에서 계산을 빼거나(--restore 로) 되살림. 출력 파일은 건드리지 않는다")
    q.add_argument("ledger")
    q.add_argument("ids", help="쉼표로 구분한 계산 ID")
    q.add_argument("--restore", action="store_true")
    q.set_defaults(fn=cmd_drop)
    q = sub.add_parser("settings", help="Methods에 쓸 설정 정리")
    q.add_argument("ledger")
    q.add_argument("--ids", help="쉼표로 구분한 계산 ID")
    q.set_defaults(fn=cmd_settings)
    q = sub.add_parser("audit", help="원고의 에너지 값을 장부와 대조")
    q.add_argument("ledger")
    q.add_argument("manuscript", nargs="+")
    q.add_argument("-o", "--output", help="결과 JSON 경로")
    q.add_argument("--encoding", type=encoding, help="원고 인코딩(예: cp949). 주지 않으면 BOM, UTF-8, CP949 차례로 짐작")
    q.add_argument("--strict", action="store_true", help="문제가 있으면 종료 코드 1")
    q.set_defaults(fn=cmd_audit)
    a = p.parse_args()
    a.fn(a)


if __name__ == "__main__":
    main()
