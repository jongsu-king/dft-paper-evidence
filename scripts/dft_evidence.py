#!/usr/bin/env python3
"""CP2K·Quantum ESPRESSO 출력을 논문 근거 장부로 바꾸고, 원고의 에너지 값을 장부와 대조한다.

  scan      출력 파일을 읽어 에너지, 수렴 상태, 설정을 장부(JSON)에 적는다
  derive    장부의 계산들로 차이값(상호작용·흡착·상대 에너지 등)을 만들고 전제를 검사한다
  settings  Methods 문단에 쓸 공통 설정과 서로 다른 설정을 보여 준다
  audit     원고(.tex/.md/.txt)의 에너지 값을 장부와 대조한다

출력 파일과 원고는 읽기만 한다. 쓰는 파일은 -o 로 지정한 것뿐이다. 표준 라이브러리만 쓴다.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import sys
from datetime import datetime
from pathlib import Path

HA_EV = 27.211386245988
RY_EV = HA_EV / 2
KJMOL_EV = 1 / 96.48533212331
KCAL_EV = 4.184 * KJMOL_EV
UNIT_EV = {"eV": 1.0, "meV": 1e-3, "Ha": HA_EV, "mHa": HA_EV * 1e-3, "Ry": RY_EV,
           "mRy": RY_EV * 1e-3, "kJ/mol": KJMOL_EV, "kcal/mol": KCAL_EV}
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
            "_kind": None, "_labels": {}, "_aborted": False, "_spin": "전체", "_xyz": [], "_in_xyz": False}


def element_of(label):
    m = re.match(r"([A-Z][a-z]?)", label)
    return m.group(1) if m else label


OPT_LIMIT = {"maximum step size": "max_step_bohr", "RMS step size": "rms_step_bohr",
             "maximum gradient": "max_grad_Ha_bohr", "RMS gradient": "rms_grad_Ha_bohr"}
ATOM = re.compile(r"\s+\d+\s+(\d+)\s+([A-Z][a-z]?)\s+\d+((?:\s+-?\d+\.\d+){3})\s+(-?\d+\.\d+)")


def cp2k_line(r, line, n):
    s = r["settings"]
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
    if line.startswith(" CP2K| version string:"):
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
        m = re.search(r"Atomic kind:\s+(\S+)\s+Number of atoms:\s+(\d+)", line)
        if m:
            r["_kind"] = m.group(1)
            r["_labels"][m.group(1)] = int(m.group(2))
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
        elif "E(Fermi)" in line and line.rstrip().endswith("eV"):
            r["fermi_eV"] = fl(line.split()[-2])
        elif "Band gap" in line and line.rstrip().endswith("eV") and not r.get("_kp"):   # k점별 직접 갭은 전체 갭이 아니다
            r["gaps_eV"][r["_spin"]] = fl(line.split()[-2])
    elif "HOMO - LUMO gap [eV]" in line:
        v = re.search(r":\s*(" + NUM + r")\s*$", line)
        if v:
            r["_hl"] = r.get("_hl", 0) + 1                      # 스핀 분극이면 알파, 베타 순서로 나온다
            r["gaps_eV"]["전체" if s.get("spin") != "UKS" else ("베타", "알파")[r["_hl"] % 2]] = fl(v.group(1))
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
        r["_aborted"] = True


def qe_line(r, line, n):
    s = r["settings"]
    if "number of atoms/cell" in line:
        r["natoms"] = int(line.split("=")[1])
    elif "Exchange-correlation" in line and "=" in line:
        s["functional"] = line.split("=", 1)[1].split("(")[0].strip()
    elif "kinetic-energy cutoff" in line:
        s["ecutwfc_Ry"] = fl(re.search(NUM, line.split("=")[1]).group(0))
    elif "charge density cutoff" in line:
        s["ecutrho_Ry"] = fl(re.search(NUM, line.split("=")[1]).group(0))
    elif "convergence threshold" in line and "scf" not in s:
        s["conv_thr_Ry"] = fl(re.search(NUM, line.split("=")[1]).group(0))
    elif "number of k points=" in line:
        s["n_kpoints"] = int(re.search(r"=\s*(\d+)", line).group(1))
        m = re.search(r"(\S+ smearing).*?width \(Ry\)=\s*(" + NUM + ")", line)
        if m:
            s["smearing"] = f"{m.group(1)} {m.group(2)} Ry"
    elif "DFT-D3" in line or "Grimme-D3" in line:
        s["dispersion"] = "DFT-D3"
    elif "PseudoPot." in line:
        m = re.search(r"for\s+(\S+)\s+read from file", line)
        r["_kind"] = m.group(1) if m else None
    elif r["_kind"] and line.strip().lower().endswith(".upf"):
        s.setdefault("potential", {})[r["_kind"]] = os.path.basename(line.strip())
        r["_kind"] = None
    elif re.match(r"\s+\d+\s+\S+\s+tau\(\s*\d+\)", line):
        lab = line.split()[1]
        r["_labels"][lab] = r["_labels"].get(lab, 0) + 1
    elif "BFGS Geometry Optimization" in line and "End of" not in line:
        r["run_type"] = "relax"
    elif "convergence has been achieved in" in line:
        r["_scf"] = True
    elif "convergence NOT achieved" in line:
        r["_scf"] = False
        r["n_scf_bad"] += 1
    elif line.startswith("!") and "total energy" in line:
        r["energy_Ha"], r["energy_line"] = fl(re.search(NUM, line.split("=")[1]).group(0)) / 2, n
        r["n_energies"] += 1
        r["_escf"] = None                                       # QE는 수렴 문구가 에너지 뒤에 나온다
    elif re.match(r"\s+total energy\s+=", line):
        r["_last_total"], r["_last_total_line"] = fl(re.search(NUM, line.split("=")[1]).group(0)) / 2, n
    elif "the Fermi energy is" in line:
        r["fermi_eV"] = fl(re.search(r"is\s+(" + NUM + ")", line).group(1))
    elif "highest occupied, lowest unoccupied level" in line:
        a, b = re.findall(NUM, line.split(":")[1])[:2]
        r["gaps_eV"]["전체"] = round(fl(b) - fl(a), 6)
    elif "bfgs converged in" in line or "bfgs converged" in line:
        r["_opt"] = "done"
    elif "maximum number of steps has been reached" in line:
        r["_opt"] = "max_steps"
    elif "bfgs failed" in line:
        r["_opt"] = "failed"
    elif "JOB DONE." in line:
        r["ended"] = "JOB DONE"
    if r["code"] == "QE" and r["_scf"] is not None and r["energy_line"] and r["_escf"] is None:
        r["_escf"] = r["_scf"]
        r["_scf"] = None


def finish(r, n_runs, idx):
    """상태를 정한다. 근거 없는 낙관을 피하려고, 모르는 것은 모두 check 로 둔다."""
    reasons, notes = [], []
    status = "usable"
    labels = dict(r["_labels"])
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
        r["start_key"] = hashlib.sha1(key.encode()).hexdigest()[:12]
    else:
        for k, v in labels.items():
            r["elements"][element_of(k)] = r["elements"].get(element_of(k), 0) + v
    if r["code"] == "QE" and r["run_type"] is None:
        r["run_type"] = "scf"
    rt = (r["run_type"] or "").upper()
    is_opt = rt in ("GEO_OPT", "CELL_OPT", "RELAX", "VC-RELAX")

    if r["energy_Ha"] is None:
        if r["_last_total"] is not None:
            r["energy_Ha"], r["energy_line"] = r["_last_total"], r["_last_total_line"]
            reasons.append("최종 에너지 줄이 없다(값은 SCF 중간의 마지막 값)")
        else:
            reasons.append("에너지가 한 번도 출력되지 않았다")
        status = "unusable"
    elif r["_escf"] is False:
        status = "unusable"
    elif r["_escf"] is None:
        status = worst(status, "check")
        reasons.append("마지막 에너지의 SCF 수렴 문구를 찾지 못했다")
    if r["_escf"] is False or r["_aborted"] or (r["energy_Ha"] is not None and r["_scf"] is False):
        status = "unusable"
        reasons.append("SCF 미수렴")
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
    elif rt not in ("ENERGY", "ENERGY_FORCE", "WFN_OPT", "SCF", ""):
        status = worst(status, "check")
        reasons.append(f"{rt} 실행은 자동 판정하지 않는다")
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
    if r["elements"] and r["natoms"] and labels and sum(labels.values()) != r["natoms"]:
        notes.append("원자 종류별 합과 전체 원자 수가 다름")
    r["optimized"] = bool(is_opt and r["_opt"] == "done")
    r["status"], r["reasons"], r["notes"] = status, reasons, notes
    r["energy_eV"] = None if r["energy_Ha"] is None else r["energy_Ha"] * HA_EV
    for k in [k for k in r if k.startswith("_")]:
        del r[k]
    return r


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


def find_outputs(paths):
    out = []
    for p in map(Path, paths):
        if p.is_file():
            out.append(p.resolve())
        elif p.is_dir():
            for root, _, files in os.walk(p):
                out += [Path(root, f).resolve() for f in files
                        if f.lower().endswith((".out", ".log", ".pwo")) and not f.startswith(".")]
        else:
            sys.exit(f"없는 경로: {p}")
    return sorted(set(out))


# ---------------------------------------------------------------- 장부

def load(path):
    with open(path, encoding="utf-8") as fh:
        return json.load(fh)


def save(led, path):
    tmp = f"{path}.tmp"
    with open(tmp, "w", encoding="utf-8") as fh:
        json.dump(led, fh, ensure_ascii=False, indent=1)
    os.replace(tmp, path)


def table(head, rows):
    esc = lambda x: str(x).replace("|", "\\|").replace("\n", " ")
    return "\n".join(["| " + " | ".join(head) + " |", "|" + "---|" * len(head)]
                     + ["| " + " | ".join(map(esc, r)) + " |" for r in rows])


def cmd_scan(a):
    led = load(a.ledger) if os.path.exists(a.ledger) else {"records": [], "derived": []}
    old = {(r["file"], r["run_index"]): r for r in led["records"]}
    nxt = max([led.get("next_id", 1)] + [1 + int(r["id"][1:]) for r in led["records"]]
              + [1 + int(t["id"][1:]) for d in led["derived"] for t in d["terms"]])
    files = find_outputs(a.paths)
    rescanned = {str(f) for f in files}
    recs = [r for r in led["records"] if r["file"] not in rescanned]
    skipped, changed = 0, []
    for f in files:
        runs = parse_file(f)
        skipped += not runs
        for i, r in enumerate(runs):
            r["run_index"] = i
            prev = old.get((r["file"], i))
            if prev:
                r["id"] = prev["id"]
                if (prev["energy_Ha"], prev["status"]) != (r["energy_Ha"], r["status"]):
                    changed.append(f"{r['id']}: {LABEL[prev['status']]} {prev['energy_Ha']} → "
                                   f"{LABEL[r['status']]} {r['energy_Ha']}")
            else:
                r["id"] = f"r{nxt}"
                nxt += 1
            r["mtime"] = datetime.fromtimestamp(f.stat().st_mtime).isoformat(timespec="seconds")
            recs.append(r)
    for r in recs:
        if r["file"] not in rescanned and not os.path.exists(r["file"]):
            r["status"] = worst(r["status"], "check")
            if "원본 파일이 없다" not in r["reasons"]:
                r["reasons"].append("원본 파일이 없다")
                changed.append(f"{r['id']}: 원본 파일이 없다({r['file']})")
    gone = {r["id"] for r in led["records"]} - {r["id"] for r in recs}
    changed += [f"{i}: 파일에서 이 실행이 사라졌다" for i in sorted(gone)]
    led["next_id"] = nxt                                        # 사라진 ID를 다른 계산에 다시 주지 않는다
    led["records"] = sorted(recs, key=lambda r: int(r["id"][1:]))
    led["updated"] = datetime.now().isoformat(timespec="seconds")
    ids = {r["id"]: r for r in led["records"]}
    for d in led["derived"]:
        if all(t["id"] in ids for t in d["terms"]):
            d.update(evaluate(d["name"], d["kind"], d["terms"], d["per"], ids))
        else:
            d["status"] = "unusable"
            d["reasons"] = ["재료가 된 계산이 장부에서 사라졌다"]
    save(led, a.ledger)
    print_ledger(led, only=None)
    if skipped:
        print(f"\nCP2K·QE(pw.x) 출력이 아닌 파일 {skipped}개는 건너뜀")
    if changed:
        print("\n지난 검사 뒤 바뀐 계산:\n- " + "\n- ".join(changed))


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
    rows = []
    for r in recs:
        e = "-" if r["energy_Ha"] is None else f"{r['energy_Ha']:.8f}"
        rows.append([r["id"], f"{os.path.relpath(r['file'], root)}:{r['energy_line'] or '-'}",
                     r["run_type"] or "?", composition(r["elements"]) or r["natoms"] or "?", e, LABEL[r["status"]],
                     "; ".join(r["reasons"] + r["notes"] + (
                         [f"{', '.join(tw)}와(과) 시작 구조·설정이 같음: 독립된 계산이 아닐 수 있음"]
                         if (tw := twins(r, led["records"])) else [])) or "-"])
    print(table(["ID", "파일:행", "종류", "조성", "에너지 (Ha)", "상태", "이유·메모"], rows))
    c = {k: sum(r["status"] == k for r in recs) for k in RANK}
    print(f"\n계산 {len(recs)}개: " + ", ".join(f"{LABEL[k]} {v}" for k, v in c.items()))
    if led["derived"]:
        print("\n### 차이값\n")
        print(table(["이름", "종류", "식", "eV", "kJ/mol", "상태", "이유·메모"],
                    [[d["name"], d["kind"], formula(d), f"{d['value_eV']:.6f}",
                      f"{d['value_eV'] / KJMOL_EV:.3f}", LABEL[d["status"]],
                      "; ".join(d["reasons"] + d["notes"]) or "-"] for d in led["derived"]
                     if d.get("value_eV") is not None]))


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


def twins(r, recs):
    return [x["id"] for x in recs if same_start(r, x)]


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
        "hf_potential": "HF 퍼텐셜", "solvent_permittivity": "용매 유전율", "efield_au": "전기장"}
SOFT = {"k_grid": "k점 격자", "n_kpoints": "k점 수", "smearing_K": "전자 온도", "smearing": "스미어링",
        "cell_A": "셀 크기", "periodicity": "주기성", "poisson": "푸아송 풀이", "eps_scf": "eps_scf",
        "conv_thr_Ry": "conv_thr"}
PER_KIND = {"basis": "기저", "potential": "퍼텐셜", "U_eV": "U"}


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

    bad = [f"{v}({' / '.join(str(r['settings'].get(k, '없음')) for _, r in rs)})" for k, v in HARD.items() if differ(k)]
    for k, v in PER_KIND.items():                               # 종류 이름이 아니라 원소로 묶는다(Cu_up, Cu1 ...)
        seen = {}
        for _, r in rs:
            own, per_el = r["settings"].get(k, {}), {}
            for lab in set(r["settings"].get("basis", {})) | set(own):
                if not re.search("ghost", lab, re.I) and (k == "U_eV" or lab in own):
                    per_el.setdefault(element_of(lab), set()).add(own.get(lab, 0.0))
            for el, x in per_el.items():
                seen.setdefault(el, set()).add("·".join(map(str, sorted(x))))
        bad += [f"{el} {v}({' / '.join(sorted(x))})" for el, x in seen.items() if len(x) > 1]
    um = {r["settings"]["plus_u_method"] for _, r in rs if "plus_u_method" in r["settings"]}
    if len(um) > 1:
        bad.append(f"DFT+U 방식({' / '.join(sorted(um))})")
    if any(r["code"] == "QE" for _, r in rs):
        status = worst(status, "check")
        reasons.append("QE 출력에서는 U, 셀, 전하를 읽지 않는다. 입력에서 같은지 확인")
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
    if kind in ("adsorption", "binding"):
        sp = [r["id"] for r in refs if not r["optimized"]]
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
    if kind == "interaction":
        notes.append("조각이 복합체 안의 구조 그대로인지는 검사하지 않았다")
        gh = [bool(r.get("ghosts")) for r in refs]
        if any(gh) and not all(gh):
            status = "unusable"
            reasons.append("유령 원자가 있는 조각과 없는 조각을 섞었다(BSSE를 반만 보정)")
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
        if k in PER_KIND:
            merged, clash = {}, False
            for r in rs:
                for lab, v in r["settings"].get(k, {}).items():
                    clash |= merged.get(lab, v) != v
                    merged[lab] = v
            if not clash:
                rows_same.append([k, ", ".join(f"{x}: {y}" for x, y in merged.items())])
                continue
        vals = {}
        for r in rs:
            v = r["settings"].get(k)
            vals.setdefault("기록 없음" if v is None else json.dumps(v, ensure_ascii=False), []).append(r["id"])
        if len(vals) == 1:
            rows_same.append([k, next(iter(vals))])
        else:
            rows_diff.append([k, "; ".join(f"{v} ← {', '.join(i)}" for v, i in vals.items())])
    print("### 공통 설정\n\n" + table(["항목", "값"], rows_same))
    if any(r["settings"].get("periodicity", "NONE") != "NONE" and "k_scheme" not in r["settings"] for r in rs):
        print("\n주기 계산인데 k점 격자 기록이 없다. KPOINTS 절이 없으면 Γ점만 쓴 것이니 입력에서 확인해 본문에 적는다.")
    if rows_diff:
        print("\n### 계산마다 다른 설정\n\n" + table(["항목", "값 ← 계산"], rows_diff))
    print("\n### 출력만으로 알 수 없어 따로 확인할 것\n\n"
          "- 구조 출처, 슬랩 두께, 진공 두께, 고정한 원자\n- 컷오프·k점·셀 크기 수렴 시험\n"
          "- BSSE 보정, 쌍극자 보정\n- 진동수 계산(극소점 확인), 영점 에너지"
          + ("" if any("opt_limits" in r["settings"] for r in rs) else "\n- 구조 최적화 기준(힘·변위)"))
    dois = [d for r in rs for d in r["dois"]]
    if dois:
        print("\n### 프로그램이 출력에 적은 참고문헌 DOI\n\n쓴 방법에 해당하는 것만 골라 서지 정보를 확인한 뒤 인용한다.\n\n- "
              + "\n- ".join(dict.fromkeys(dois)))
    bad = [r["id"] for r in rs if r["status"] != "usable"]
    if bad:
        print(f"\n주의: {', '.join(bad)}은(는) 결과로 쓸 수 있는 상태가 아니다.")


# ---------------------------------------------------------------- 원고 대조

U_RE = (r"(?P<unit>kJ\s*/\s*mol|kJ\s*mol\s*\^?\s*-\s*1|kcal\s*/\s*mol|kcal\s*mol\s*\^?\s*-\s*1|"
        r"meV|eV|mHa|Ha(?:rtrees?)?|hartrees?|mRy|Ry(?:dbergs?)?)(?![A-Za-z])")
NUM_T = r"[-+]?\d+(?:\.\d+)?(?:\(\d+\))?"
QTY = re.compile(r"(?<![\w.])(?P<nums>" + NUM_T + r"(?:\s*(?:±|,\s*and|,|and|to|or|vs\.?|/|–|과|와|및|에서|~)\s*"
                 + NUM_T + r")*)\s*\)?\s*(?:\([^)\d]*\)\s*)?" + U_RE)
TERMS = {"ads": r"(?:ad|physi|chemi)sorption|adsorb|E\s*_?\s*ads?\b|binding energ|흡착|결합\s*에너지",
         "interaction": r"interaction energ|E\s*_?\s*int\b|상호작용\s*에너지", "deformation": r"deformation|변형",
         "gap": r"\bgap|갭", "fermi": r"fermi|페르미", "total": r"total energ|전체\s*에너지|총\s*에너지"}
KNAME = {"ads": "흡착·결합 에너지", "interaction": "상호작용 에너지", "deformation": "변형 에너지", "gap": "갭",
         "fermi": "페르미 준위", "total": "전체 에너지"}
CUE = re.compile(r"report|previous|literature|experiment|reference value|보고|문헌|선행|실험", re.I)
OWN = re.compile(r"\bour\b|\bwe\b|this (?:work|study)|본 연구|우리|calculated|computed", re.I)
LOOSE = re.compile(r"(?<![A-Za-z])(?:kJ|kcal|m?eV|m?Ry|m?Ha|hartree|a\.u\.|E_?\s?h(?![A-Za-z]))|\\(?:SI|qty)\w*")


def named(before, whole):
    """값 바로 앞에서 가장 가까운 물리량 이름. 앞에 없으면 문장에 하나만 있을 때 그것."""
    last = [(m.start(), k) for k, p in TERMS.items() for m in re.finditer(p, before, re.I)]
    if last:
        return max(last)[1]
    all_ = [k for k, p in TERMS.items() if re.search(p, whole, re.I)]
    return all_[0] if len(all_) == 1 else None


def clean(text, is_tex):
    """줄 수는 그대로 두고 LaTeX 표기를 걷어 낸다."""
    keep = lambda new: lambda m: new + "\n" * m.group(0).count("\n")
    if is_tex:
        text = re.sub(r"(?<!\\)%.*", "", text)
    text = text.replace(r"\pm", "±").replace("+/-", "±").replace("+-", "±").replace(r"\textminus", "-")
    text = re.sub(r"(?<!\\)\\[()]", "$", text)
    text = re.sub("[\u2010-\u2012\u2212\uff0d]", "-", text).replace("---", "\u2014").replace("--", "\u2013")
    text = re.sub(r"(?<![\d)])(\$|=|\()\s*[-\u2013]\s*(?:\\[,;:! ]|\\num|[{$]|\s)*(?=\d)", r"\1-", text)
    text = re.sub(r"(?<![\w.)\]$])\u2013(?=\d)", "-", text)       # 앞에 숫자가 없는 짧은 줄표는 음수 부호
    if is_tex:
        text = re.sub(r"\\(?:SI|qty)\s*(?:\[[^\]]*\])?\{([^{}]*)\}\s*\{([^{}]*)\}", r"\1 \2", text)
        for x, y in ((r"\kilo\joule\per\mole", "kJ/mol"), (r"\milli\electronvolt", "meV"), (r"\meV", "meV"),
                     (r"\electronvolt", "eV"), (r"\eV", "eV"), (r"\hartree", "Ha"), (r"\rydberg", "Ry"),
                     (r"\pm", "±")):
            text = text.replace(x, y)
    text = re.sub(r"\\(?:cite\w*|autocite|textcite)\s*(?:\[[^\]]*\])*\{[^}]*\}", keep("«CITE»"), text)
    text = re.sub(r"\[@[^\]]+\]", keep("«CITE»"), text)
    text = re.sub(r"\\(?:ref|eqref|label|autoref|cref|includegraphics)\s*(?:\[[^\]]*\])?\{[^}]*\}", keep(" "), text)
    text = re.sub(r"\\(?:mathrm|text|textrm|rm|mathit|operatorname|textbf|emph)\b", "", text)
    text = re.sub(r"\\[,;:! ]", " ", text)
    text = text.replace("\u2212", "-").replace("\u2013", "–").replace("--", "–").replace("\u00a0", " ")
    text = text.replace("\u207b\u00b9", "^-1")
    return re.sub(r"[${}~*]", " ", text)


def pool(led):
    items = []
    for r in led["records"]:
        src = f"{r['id']} ({os.path.basename(r['file'])}:{r['energy_line']})"
        if r["energy_eV"] is not None:
            items.append((r["energy_eV"], f"{src} 전체 에너지", r["status"], "total", "; ".join(r["reasons"])))
        for x, nm in [(r["fermi_eV"], "페르미 준위")] + [(g, f"갭({k})") for k, g in r["gaps_eV"].items()]:
            if x is not None:
                items.append((x, f"{src} {nm}", r["status"], "fermi" if nm.startswith("페") else "gap", "; ".join(r["reasons"])))
    for d in led["derived"]:
        if d.get("value_eV") is not None:
            items.append((d["value_eV"], f"{d['name']} = {formula(d)}", d["status"], d["kind"], "; ".join(d["reasons"])))
    return items


def cutoffs(led):
    out = {}
    for r in led["records"]:
        for k in ("cutoff_Ry", "rel_cutoff_Ry", "ecutwfc_Ry", "ecutrho_Ry"):
            if k in r["settings"]:
                out.setdefault(r["settings"][k], {}).setdefault(k[:-3], []).append(r["id"])
    return {c: ", ".join(f"{k} ({v[0]}" + (f" 외 {len(v) - 1}개)" if len(v) > 1 else ")") for k, v in d.items())
            for c, d in out.items()}


def hubbard(led):
    return {u: lab for r in led["records"] for lab, u in r["settings"].get("U_eV", {}).items()}


def judge(num, unit, items, cuts, us, ctx, before):
    dec = len(num.split(".")[1]) if "." in num else 0
    sig = len(num.lstrip("+-").replace(".", "").lstrip("0"))
    val, half = float(num), 0.5 * 10 ** -dec
    f = UNIT_EV[unit]

    if unit in ("Ry", "Ha"):
        in_ry = val * (2 if unit == "Ha" else 1)
        hit = [v for c, v in cuts.items() if abs(c - in_ry) < 1e-6]
        if hit:
            c = re.findall(r"(rel\w*|상대)?[\s_-]*(?:cutoff|컷오프)", before, re.I)
            txt = ", ".join(hit)
            if c and bool(c[-1]) != ("rel_cutoff" in txt) and not re.search(r"(?<!rel_)cutoff.*rel_cutoff", txt):
                return "확인 필요", f"본문과 다른 종류의 컷오프와 같은 값: {txt}"
            return "일치", "컷오프 " + txt
        twice = [v for c, v in cuts.items() if abs(c - 2 * in_ry) < 1e-6]
        if twice and unit == "Ry":
            return "불일치", (f"출력의 a.u.(Hartree) 값을 Ry로 적은 것으로 보임. 실제 {2 * val:g} Ry: "
                           + ", ".join(twice))

    if unit == "eV" and re.search(r"\bU\b|U_|Hubbard", ctx) and val in us:
        return "일치", f"U({us[val]}) 설정값"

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
        name = named(before, ctx)
        listed = re.search(r"respectively|각각", ctx) and any(re.search(TERMS[k], ctx, re.I) for k in kinds if k in TERMS)
        if name and kinds <= set(TERMS) and name not in kinds and not listed:
            return "이름 틀림", f"{names} — 장부에서는 {'·'.join(KNAME[k] for k in sorted(kinds))}인데 본문은 {KNAME[name]}(이)라고 부름"
        if not name and kinds == {"fermi"}:
            return "확인 필요", names + " — 페르미 준위와 우연히 같은 값일 수 있음"
        if len(good) != len(hits):
            return "확인 필요", names + " — 쓸 수 없는 계산과도 같은 값이라 출처를 구분해야 함"
        if len(hits) > 1 and len({h[3] for h in hits}) + len({round(h[0], 9) for h in hits}) > 2 or sig < 2:
            return "확인 필요", names + " — 자릿수가 적거나 후보가 여럿이라 출처를 단정할 수 없음"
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
                    if u != unit and abs(i[0] / g - val) <= half:
                        return "불일치", f"단위가 틀린 듯: {i[1]} = {i[0] / g:.{dec}f} {u}{tag(i)}"
    if "«CITE»" in ctx:
        if CUE.search(ctx) and not OWN.search(ctx):
            return "문헌값", "인용이 붙은 값. 장부가 아니라 인용한 논문에서 확인"
        return "근거 없음", "장부에 없음. 문장에 인용이 있으니 본인 값인지 인용한 값인지 먼저 구분"
    return "근거 없음", "장부에 같은 값이 없음"


ABBR = re.compile(r"(?:Figs?|Eqs?|Refs?|Tab|approx|ca|al|vs|conf|No|i\.e|e\.g)$")


def sentence(text, a, b):
    """(문장 전체, 값 앞부분)"""
    s = max((m.end() for m in re.finditer(r"[.!?。]\s|\n\s*\n", text[:a])
             if not ABBR.search(text[max(0, m.start() - 8):m.start()])), default=0)
    e = next((b + m.end() for m in re.finditer(r"[.!?。](?:\s|$)|\n\s*\n", text[b:])
              if not ABBR.search(text[max(0, b + m.start() - 8):b + m.start()])), len(text))
    return text[s:e], text[s:a]


def cmd_audit(a):
    led = load(a.ledger)
    items, cuts, us = pool(led), cutoffs(led), hubbard(led)
    results, unread, inc = [], [], []
    for path in a.manuscript:
        raw = Path(path).read_text(encoding="utf-8", errors="replace")
        text = clean(raw, path.lower().endswith(".tex"))
        inc += [x for x in re.findall(r"\\(?:input|include|subfile)\{([^}]+)\}", re.sub(r"(?<!\\)%.*", "", raw))
                if not any(Path(y).stem == Path(x).stem for y in a.manuscript)]
        spans = [m.span() for m in QTY.finditer(text)]
        miss = [m.start() for m in LOOSE.finditer(text) if not any(i <= m.start() < j for i, j in spans)]
        miss += [i for i, _ in spans if re.search(r"\d\)?\s*(?:[;&-]|또는|내지|\([^)]*\),?)?\s*$", text[max(0, i - 14):i])]
        unread += [f"{os.path.basename(path)}:{n}" for n in sorted({text.count(chr(10), 0, i) + 1 for i in miss})]
        for m in QTY.finditer(text):
            unit = re.sub(r"\s+", "", m.group("unit"))
            low = unit.lower()
            unit = ("kJ/mol" if low.startswith("kj") else "kcal/mol" if low.startswith("kcal")
                    else "Ha" if low in ("ha", "hartree", "hartrees") else "Ry" if low.startswith("ry") else unit)
            ctx, pre = (" ".join(x.split()) for x in sentence(text, m.start(), m.end()))
            tail = re.match(r"\s*(?:/|per\b|\\per)\s*\\?\s*[^\s.,;)]+", text[m.end():])
            expo = re.search(r"(?:\^|\d[eE])\s*[-+]?\s*$", text[max(0, m.start() - 8):m.start()])
            nums = m.group("nums")
            for k in re.finditer(NUM_T, nums):
                before = nums[:k.start()].rstrip()
                num, line = k.group(0), text.count("\n", 0, m.start("nums") + k.start()) + 1
                num = re.sub(r"\(\d+\)$", "", num)
                if expo:
                    v, why = "확인 필요", "지수 표기는 읽지 못한다. 직접 확인"
                elif tail:
                    v, why = "확인 필요", f"단위가 {unit}{tail.group(0).strip()}이다. 나눈 기준(원자·셀·길이)을 직접 확인"
                elif before.endswith("±"):
                    v, why = "확인 필요", "불확도 값. 계산 방법을 확인"
                else:
                    if before.endswith("/") and num.startswith("+"):
                        num = num[1:]
                    v, why = judge(num, unit, items, cuts, us, ctx, pre)
                results.append({"file": path, "line": line, "value": num, "unit": unit, "verdict": v,
                                "detail": why, "context": ctx[:200]})
    order = ["사용 불가 값", "이름 틀림", "불일치", "근거 없음", "확인 필요", "문헌값", "일치"]
    results.sort(key=lambda r: (order.index(r["verdict"]), r["file"], r["line"]))
    print(table(["판정", "위치", "값", "근거·이유"],
                [[r["verdict"], f"{os.path.basename(r['file'])}:{r['line']}", f"{r['value']} {r['unit']}", r["detail"]]
                 for r in results]) if results else "에너지 단위가 붙은 값을 찾지 못했다.")
    c = [f"{o} {n}" for o in order if (n := sum(r["verdict"] == o for r in results))]
    print(f"\n값 {len(results)}개: " + ", ".join(c))
    if unread:
        print("\n**에너지 단위가 있지만 일부 숫자를 읽지 못한 줄(직접 확인):** " + ", ".join(unread))
    if inc:
        print("\n**읽지 않은 포함 파일(함께 넘겨 다시 실행):** " + ", ".join(inc))
    print("\n검사하지 않은 것: 표 머리에만 단위가 있는 숫자, 그림 속 숫자, 길이·각도·전하, 글로 쓴 주장.")
    if a.output:
        Path(a.output).write_text(json.dumps(results, ensure_ascii=False, indent=1), encoding="utf-8")
    if a.strict and (inc or any(r["verdict"] in order[:4] for r in results)):
        sys.exit(1)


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
    q.add_argument("--per", type=float, default=1, help="나눌 수(화학식 단위, 분자 수 등)")
    q.set_defaults(fn=cmd_derive)
    q = sub.add_parser("settings", help="Methods에 쓸 설정 정리")
    q.add_argument("ledger")
    q.add_argument("--ids", help="쉼표로 구분한 계산 ID")
    q.set_defaults(fn=cmd_settings)
    q = sub.add_parser("audit", help="원고의 에너지 값을 장부와 대조")
    q.add_argument("ledger")
    q.add_argument("manuscript", nargs="+")
    q.add_argument("-o", "--output", help="결과 JSON 경로")
    q.add_argument("--strict", action="store_true", help="문제가 있으면 종료 코드 1")
    q.set_defaults(fn=cmd_audit)
    a = p.parse_args()
    a.fn(a)


if __name__ == "__main__":
    main()
