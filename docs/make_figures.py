"""Draw the README pictures from examples/water-dimer. Needs matplotlib and Pillow
(the tool itself needs neither).

    python docs/make_figures.py

Runs the walkthrough of the README in a temporary folder and plots what the ledger
and the audit say. The outputs in the example are synthetic, not real calculations.
"""
import json
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Circle, FancyBboxPatch, Rectangle  # noqa: E402
from PIL import Image  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
INK, GRAY, LINE, BLUE = "#191919", "#666666", "#d9d9d9", "#257de0"
HA = 27211.386245988  # meV
# verdict printed by the tool: (English, fill, edge)
VERDICT = {"일치": ("match", "#e3f5e6", "#0aac23"), "확인 필요": ("check", "#fff3d6", "#f2a600"),
           "문헌값": ("literature value", "#efefef", "#9a9a9a"), "근거 없음": ("no evidence", "#fdeadf", "#f18a59"),
           "불일치": ("mismatch", "#fdeadf", "#f18a59"), "이름 틀림": ("wrong name", "#fdeadf", "#f18a59"),
           "사용 불가 값": ("unusable value", "#fbe0e0", "#dc3c3d")}
plt.rcParams.update({"font.family": ["Helvetica Neue", "Apple SD Gothic Neo", "Arial", "NanumGothic", "DejaVu Sans"],
                     "font.size": 11, "text.color": INK, "axes.labelcolor": GRAY, "xtick.color": GRAY, "ytick.color": GRAY,
                     "axes.edgecolor": LINE, "savefig.facecolor": "white"})


def walkthrough(work):
    """README section 4, plus an audit of E_int written with different digits (section 10.5)."""
    shutil.copytree(ROOT / "examples" / "water-dimer", work, dirs_exist_ok=True)
    tool = lambda *a: subprocess.run([sys.executable, str(ROOT / "scripts" / "dft_evidence.py"), *a], cwd=work, check=True, capture_output=True)
    tool("scan", "runs", "-o", "ledger.json")
    for name, formula, kind in (("E_int", "r2 - r3 - r4", "interaction"), ("E_b", "r1 - 2*r5", "binding"),
                                ("E_def", "r3 + r4 - 2*r5", "deformation"), ("E_b_draft", "r1 - 2*r6", "binding")):
        tool("derive", "ledger.json", name, formula, "--kind", kind)
    digits = ["−0.23", "−0.227", "−0.2271", "−0.228", "−0.226"]
    (work / "digits.md").write_text("\n\n".join("The interaction energy is %s eV." % d for d in digits), encoding="utf-8")
    for name in ("paper", "digits"):
        tool("audit", "ledger.json", name + ".md", "-o", name + ".json")
    load = lambda name: json.loads((work / (name + ".json")).read_text(encoding="utf-8"))
    ledger = load("ledger")
    return {"runs": {r["id"]: r for r in ledger["records"]}, "derived": {d["name"]: d for d in ledger["derived"]},
            "paper": load("paper"), "digits": load("digits"), "text": (work / "paper.md").read_text(encoding="utf-8").splitlines(),
            "outputs": {p.stem: p.read_text(encoding="utf-8") for p in (work / "runs").glob("*.out")}}


def save(fig, name):
    path = ROOT / "docs" / "images" / (name + ".png")
    fig.savefig(path, dpi=160)
    plt.close(fig)
    Image.open(path).convert("RGB").quantize(256).save(path, optimize=True)


def pill(ax, x, y, w, verdict, lang):
    english, fc, ec = VERDICT[verdict]
    ax.add_patch(FancyBboxPatch((x, y - 1.75), w, 3.5, boxstyle="round,pad=0,rounding_size=0.8", fc=fc, ec=ec, lw=1.1))
    ax.text(x + w / 2, y, english if lang == "en" else verdict, ha="center", va="center", fontsize=10)


def audited_manuscript(data, lang):
    why = {4: ("the cutoff in the ledger", "장부의 컷오프"), 6: ("E_int", "E_int"), 8: ("this is E_int, not a binding energy", "결합 에너지가 아니라 E_int"),
           10: ("from r6, which never finished", "끝나지 않은 계산 r6의 값"), 12: ("opposite sign: E_def is +0.0091", "부호 반대: E_def는 +0.0091"),
           14: ("“per molecule”, yet equal to E_int", "분자당이라는데 E_int와 같음"), 16: ("E_b has no thermal correction", "E_b에는 열 보정이 없음"),
           18: ("not in the ledger", "장부에 없음"), 20: ("check it in the cited paper", "인용한 논문에서 확인"), 24: ("E_int and E_b", "E_int, E_b")}
    fig, ax = plt.subplots(figsize=(10, 4.7))
    fig.subplots_adjust(0, 0, 1, 1)
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 47)
    ax.axis("off")
    for x, text in ((2, ("paper.md", "paper.md")), (57.5, ("Verdict", "판정")), (72.5, ("Ledger", "장부"))):
        ax.text(x, 44, text[lang == "ko"], fontsize=12, fontweight="bold", va="center")
    lines = sorted({v["line"] for v in data["paper"]})
    for k, number in enumerate(lines):
        y = 39.4 - 4.15 * k
        values = [v for v in data["paper"] if v["line"] == number]
        ax.plot([2, 98], [y + 2.08] * 2, color="#ececec", lw=0.8)
        ax.text(3.6, y, str(number), color=GRAY, fontsize=9, va="center", ha="right")
        x, rest = 5, data["text"][number - 1]
        for value in sorted(values, key=lambda v: data["text"][number - 1].find(v["value"].replace("-", "−"))):
            shown = value["value"].replace("-", "−")
            before, rest = rest.split(shown, 1)
            for part, marked in ((before, False), (shown, True)):
                t = ax.text(x, y, part, fontsize=9.6, va="center", fontweight="bold" if marked else "normal")
                end = ax.transData.inverted().transform(t.get_window_extent(fig.canvas.get_renderer()))[1][0]
                if marked:
                    rest, end = rest.lstrip(), end + 0.7 * rest.startswith(" ")
                    ax.add_patch(Rectangle((x - 0.25, y - 1.3), t.get_window_extent().width / fig.bbox.width * 100 + 0.5, 2.6, color=VERDICT[value["verdict"]][1], zorder=0))
                x = end + 0.55 * (len(part) > len(part.rstrip()))
        ax.text(x, y, rest, fontsize=9.6, va="center")
        assert len({v["verdict"] for v in values}) == 1
        pill(ax, 57.5, y, 13.5, values[0]["verdict"], lang)
        ax.text(72.5, y, why[number][lang == "ko"], fontsize=9.8, va="center", color=INK)
    save(fig, "audited-manuscript." + lang)


def molecule(ax, atoms, x, y, scale):
    cx, cy = (sum(a[i] for a in atoms) / len(atoms) for i in (1, 2))
    for element, ax_, ay in sorted(atoms, reverse=True):
        r, color = (0.52, "#e0524d") if element == "O" else (0.33, "#f4f4f4")
        ax.add_patch(Circle((x + scale * (ax_ - cx), y + scale * (ay - cy)), scale * r, fc=color, ec="#7a7a7a", lw=0.8, zorder=5))


def energies(data, lang):
    i = lang == "ko"
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(10, 4.6), gridspec_kw={"width_ratios": [1, 1.6]})
    fig.subplots_adjust(left=0.065, right=0.99, top=0.9, bottom=0.13, wspace=0.1)
    steps = {n: [float(e) for e in re.findall(r"energy \[hartree\]\s+(\S+)", data["outputs"][n])] for n in ("water_opt", "water_opt_short")}
    zero = steps["water_opt"][-1]
    for name, color, state in (("water_opt", BLUE, ("r5  completed", "r5  완료")), ("water_opt_short", "#dc3c3d", ("r6  stopped at the\nstep limit", "r6  단계 한도에\n걸려 멈춤"))):
        ys = [HA * (e - zero) for e in steps[name]]
        ax.plot([1, 2], ys, color=color, lw=2, marker="o", ms=8, mec="white", mew=1.5, clip_on=False, zorder=4)
        ax.text(2.09, ys[-1] + (0.95 if ys[-1] else 0.15), state[i] + "\n%.1f meV" % abs(ys[-1]), va="center", fontsize=10, linespacing=1.35,
                bbox=dict(fc="white", ec="none", pad=1.5))
    ax.set(xlim=(0.85, 2.95), ylim=(-0.7, 7.2), xticks=[1, 2], yticks=[0, 2, 4, 6])
    ax.set_xlabel(("Energy printed", "출력된 에너지 순번")[i])
    ax.set_ylabel(("Energy above the r5 result (meV)", "r5 최종값보다 높은 정도 (meV)")[i])
    ax.set_title(("Two optimisations of one H₂O", "같은 H₂O의 최적화 두 개")[i], loc="left", fontsize=12, fontweight="bold")
    ax.grid(axis="y", color="#ececec", lw=0.8)
    ax.set_axisbelow(True)
    ax.tick_params(length=0)
    e = {k: 1000 * d["value_eV"] for k, d in data["derived"].items()}
    levels = [(0, (0.2, 2.3), ("2 × relaxed H₂O  (2·r5)", "따로 이완한 H₂O 두 개 (2·r5)")), (e["E_def"], (3.6, 5.9), ("fragments as cut from the dimer  (r3 + r4)", "이합체에서 잘라 낸 조각 (r3 + r4)")),
              (e["E_b"], (3.6, 5.9), ("dimer  (r1, r2)", "이합체 (r1, r2)"))]
    for value, (a, b), _ in levels:
        bx.plot([a, b], [value] * 2, color=INK, lw=2.4, solid_capstyle="butt")
    bx.text(0.2, 13, levels[0][2][i], va="center", fontsize=10)
    bx.text(6.85, e["E_def"] + 13, levels[1][2][i], va="center", ha="right", fontsize=10)
    bx.text(3.6, e["E_b"] - 13, levels[2][2][i], va="center", fontsize=10)
    down = dict(arrowstyle="-|>", color=BLUE, lw=1.8, shrinkA=0, shrinkB=0)
    bx.plot([2.3, 3.6], [0, 0], color=LINE, lw=1)
    bx.annotate("", (5.6, e["E_b"]), (5.6, e["E_def"]), arrowprops=down)
    bx.text(5.72, -70, "E_int\n%.1f meV" % e["E_int"], fontsize=10.5, va="center")
    bx.annotate("", (0.5, e["E_b"]), (0.5, 0), arrowprops=down)
    bx.plot([0.3, 3.6], [e["E_b"]] * 2, color=LINE, lw=1)
    bx.text(0.64, -110, "E_b = E_int + E_def\n%.1f meV" % e["E_b"], fontsize=10.5, va="center")
    bx.text(2.3, -13, "E_def  +%.1f meV" % e["E_def"], fontsize=10.5, va="center")
    for child in bx.texts:
        child.set_text(child.get_text().replace("-", "−"))
    atoms = {k: [(el, x, y) for el, x, y, *_ in data["runs"][k]["xyz"]] for k in ("r2", "r3", "r4")}
    inset = fig.add_axes([0.655, 0.27, 0.2, 0.42])
    inset.set(xlim=(0, 10), ylim=(0, 10), aspect="equal")
    inset.axis("off")
    molecule(inset, atoms["r3"], 1.8, 8.1, 1.15)
    molecule(inset, atoms["r4"], 8.0, 8.1, 1.15)
    molecule(inset, atoms["r2"], 5, 1.7, 1.15)
    inset.annotate("", (5, 4.2), (5, 6.4), arrowprops=dict(arrowstyle="-|>", color="#9a9a9a", lw=1.2))
    bx.set(xlim=(0, 6.9), ylim=(-250, 45), xticks=[], yticks=[])
    bx.set_title(("Which difference is which energy", "어떤 차이가 어떤 에너지인가")[i], loc="left", fontsize=12, fontweight="bold")
    for a in (ax, bx):
        for side in ("top", "right", "left", *(("bottom",) if a is bx else ())):
            a.spines[side].set_visible(False)
    save(fig, "energies." + lang)


def digits(data, lang):
    i = lang == "ko"
    exact = 1000 * data["derived"]["E_int"]["value_eV"]
    fig, ax = plt.subplots(figsize=(10, 3.5))
    fig.subplots_adjust(left=0.02, right=0.98, top=0.86, bottom=0.17)
    for k, v in enumerate(sorted(data["digits"], key=lambda v: v["line"])):
        value, places = 1000 * float(v["value"]), len(v["value"].split(".")[1])
        half = 1000 * 0.5 * 10 ** -places
        _, fc, ec = VERDICT[v["verdict"]]
        ax.barh(k, 2 * half, left=value - half, height=0.42, color=fc, edgecolor=ec, lw=1.1, zorder=3)
        ax.plot(value, k, "o", color=ec, ms=5, zorder=4)
        ax.text(-240.6, k, v["value"].replace("-", "−") + " eV", va="center", fontsize=11.5)
        ax.text(-236.9, k, VERDICT[v["verdict"]][0] if not i else v["verdict"], va="center", fontsize=11)
    ax.plot([exact] * 2, [-0.5, len(data["digits"]) - 0.5], color=BLUE, lw=1.8, zorder=5)
    ax.text(exact, -0.78, (("ledger: %.6f eV", "장부: %.6f eV")[i] % (exact / 1000)).replace("-", "−"), ha="center", va="center", fontsize=10.5)
    ax.set(xlim=(-240.8, -223.5), ylim=(len(data["digits"]) - 0.5, -1.1), yticks=[], xticks=[-235, -230, -225])
    ax.set_xticklabels(["−0.235", "−0.230", "−0.225"])
    ax.set_xlabel(("Range covered by the written digits (eV)", "적은 자릿수가 나타내는 범위 (eV)")[i])
    ax.set_title(("How many digits you write decides what can match", "적은 자릿수가 맞는 범위를 정한다")[i], loc="left", fontsize=12, fontweight="bold")
    ax.tick_params(length=0)
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    save(fig, "digits." + lang)


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        result = walkthrough(Path(tmp))
    for language in ("en", "ko"):
        audited_manuscript(result, language)
        energies(result, language)
        digits(result, language)
