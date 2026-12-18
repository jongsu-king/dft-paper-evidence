"""원고 대조 3차 검토(2026-12-18)에서 나온 결함의 회귀 시험. 실행: python3 -m unittest tests/test_review3_audit.py

시험 이름의 fNN은 검토 결과 파일의 index다. test_r2_로 시작하는 시험은 고친 뒤 2차 검증에서 남은 사례다.
한 번의 audit 호출에 원고 파일 여러 개를 넘겨 빠르게 돈다."""
import json, re, subprocess, sys, tempfile, time, unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from test_dft_evidence import S, cp2k, QE, OK, DONE, MAXS  # noqa: E402

REL = " QS| Relative density cutoff [a.u.]:                               30.0"
EPS = "    eps_scf:                                                   {}"
TEMP = "                        Electronic temperature [K]:                       {}"


def run(*a, code=None):
    r = subprocess.run([sys.executable, str(S), *map(str, a)], capture_output=True, text=True)
    if code is not None and r.returncode != code:
        raise AssertionError(f"exit {r.returncode} != {code}\n{r.stdout}\n{r.stderr}")
    return r


def ledger(d, derive=(), **files):
    d.mkdir()
    for k, v in files.items():
        (d / f"{k}.out").write_text(v)
        for inp in re.findall(r"Input file name\s+(\S+)", v):
            (d / inp).write_text("&GLOBAL\n  PROJECT x\n&END GLOBAL\n")
    led = d / "led.json"
    run("scan", d, "-o", led, code=0)
    ids = {Path(r["file"]).stem: r["id"] for r in json.loads(led.read_text())["records"]}
    for name, formula, kind in derive:
        run("derive", led, name, formula.format(**ids), "--kind", kind, code=0)
    return led


class Review3(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.t = tempfile.TemporaryDirectory()
        cls.d = d = Path(cls.t.name)
        w, dd = {"O": 1, "H": 2}, {"O": 2, "H": 4}
        mo = {"": [[(-5.0, 2.0), (1.0, 2.0), (3.5, 0.0)], [(-4.0, 2.0), (1.4, 2.0), (2.9, 0.0)]]}
        # E_int = -0.227, E_ads = -0.218, E_bad = 1.407(쓸 수 없는 계산에서 나옴), 갭 1.5 eV, CUTOFF 400 Ry
        cls.C = ledger(d / "c", derive=(("E_int", "{dimer} - {fa} - {fb}", "interaction"),
                                        ("E_ads", "{dimer} - 2*{mono}", "adsorption"),
                                        ("E_bad", "{dimer} - 2*{bad}", "adsorption")),
                       dimer=cp2k("dimer", "GEO_OPT", dd, [-34.448287663682], DONE),
                       fa=cp2k("fa", "ENERGY", w, [-17.219988490715]), fb=cp2k("fb", "ENERGY", w, [-17.219951984389]),
                       mono=cp2k("mono", "GEO_OPT", w, [-17.220137930816], DONE),
                       bad=cp2k("bad", "GEO_OPT", w, [-17.1, -17.25], MAXS),
                       feo=cp2k("feo", "ENERGY", {"Fe": 1, "O": 1}, [-100.0], u={"Fe": 5.0}),
                       kp=cp2k("kp", "ENERGY", {"Si": 2}, [-7.9], mo=mo))
        # ecutwfc 50, ecutrho 400 Ry, conv_thr 1e-8 Ry, Marzari-Vanderbilt 0.02 Ry, 갭 0.61 eV
        cls.Q = ledger(d / "q", si=QE % ("8.00", "0.00000001", OK, "   JOB DONE.\n"))
        # CUTOFF 400, REL_CUTOFF 60 Ry
        cls.R = ledger(d / "r", w=cp2k("w", "ENERGY", w, [-17.2], cutoff=200.0).replace(
            " QS| Density cutoff [a.u.]:                         200.0", " QS| Density cutoff [a.u.]:                         200.0\n" + REL))
        # Fe U = 5, Co U = 3 eV
        cls.U = ledger(d / "u", feo=cp2k("feo", "ENERGY", {"Fe": 1, "O": 1}, [-100.0], u={"Fe": 5.0}),
                       coo=cp2k("coo", "ENERGY", {"Co": 1, "O": 1}, [-90.0], u={"Co": 3.0}))
        # EPS_SCF: 쓸 수 있는 계산 1e-6, 쓸 수 없는 계산 1e-5. 전자 온도 300 K, 1000 K
        cls.T = ledger(d / "t", sa=cp2k("sa", "ENERGY", w, [-17.2], tail=[EPS.format("1.0E-06"), TEMP.format("300.0")]),
                       sb=cp2k("sb", "GEO_OPT", w, [-17.1, -17.2], MAXS, tail=[EPS.format("1.0E-05"), TEMP.format("1000.0")]))
        cls.T1 = ledger(d / "t1", sb=cp2k("sb", "GEO_OPT", w, [-17.1, -17.2], MAXS, tail=[EPS.format("1.0E-05")]))
        cls.n = 0

    @classmethod
    def tearDownClass(cls):
        cls.t.cleanup()

    def audit(self, led, texts, ext="tex", strict=False):
        """texts를 파일 하나씩으로 써서 audit 한 번에 넘긴다. [(파일마다 결과 목록)], 표준 출력, 종료 코드."""
        type(self).n += 1
        d = self.d / f"m{self.n}"
        d.mkdir()
        paths = []
        for i, t in enumerate(texts):
            p = d / f"t{i}.{ext}"
            p.write_text(t, encoding="utf-8")
            paths.append(p)
        r = run("audit", led, *paths, "-o", d / "o.json", *(["--strict"] if strict else []))
        self.assertIn(r.returncode, (0, 1), r.stderr)
        res = json.loads((d / "o.json").read_text())
        return [[x for x in res if x["file"] == str(p)] for p in paths], r.stdout, r.returncode

    def check(self, led, cases, ext="tex"):
        """cases: {글: 기대 판정 목록(값 순서와 무관)}"""
        got, _, _ = self.audit(led, list(cases), ext)
        for (text, want), res in zip(cases.items(), got):
            self.assertEqual(sorted(x["verdict"] for x in res), sorted(want),
                             f"{text!r}\n" + "; ".join(f"{x['value']} {x['verdict']} {x['detail'][:80]}" for x in res))

    def by_value(self, led, text, ext="tex"):
        got, _, _ = self.audit(led, [text], ext)
        return {x["value"]: x["verdict"] for x in got[0]}

    def test_f00_unit_after_later_value(self):
        self.check(self.C, {
            "The adsorption energy is $1.41$ for the defective slab and $-0.218$ eV for the clean slab.": ["사용 불가 값", "일치"],
            "The adsorption energies are $1.41$ (defective), $-0.218$ (clean), and $-0.218$ eV (stepped).":
                ["사용 불가 값", "일치", "일치"],
            "The adsorption energy is from 1.41 on the defective surface to -0.218 eV on the clean surface.": ["사용 불가 값", "일치"],
            "The adsorption energy is 1.41 (PBE) vs. -0.218 eV (PBE-D3).": ["사용 불가 값", "일치"],
            "The interaction energies are -0.30 (A), -0.227 (B), and -0.40 eV (C).": ["근거 없음", "일치", "근거 없음"],
            # 단위를 빌려 오지 않는 숫자: 다른 마디, 기호 = 값, 판 번호, 길이
            r"At a coverage of $\theta = 0.25$, the adsorption energy is $-0.218$ eV.": ["일치"],
            "Using CP2K version 2026.2, the adsorption energy is $-0.218$ eV.": ["일치"],
            r"The O--H bond is 0.97 \AA{} and the adsorption energy is $-0.218$ eV.": ["일치"]})
        self.check(self.C, {"흡착 에너지는 결함 표면에서 1.41, 깨끗한 표면에서 -0.218 eV이다.": ["사용 불가 값", "일치"]}, "md")
        _, out, code = self.audit(self.C, ["The adsorption energy is $1.41$ for A and $-0.218$ eV for B."], strict=True)
        self.assertEqual(code, 1, out)

    def test_f01_table_row_labels(self):
        tex = ("\\begin{tabular}{lc}\n\\hline\nQuantity & Value (eV) \\\\\n\\hline\n$E_\\mathrm{ads}$ & $-0.227$ \\\\\n"
               "$E_\\mathrm{int}$ & $-0.218$ \\\\\nBand gap & 1.5 \\\\\n\\hline\n\\end{tabular}\n")
        self.assertEqual(self.by_value(self.C, tex), {"-0.227": "이름 틀림", "-0.218": "이름 틀림", "1.5": "일치"})
        md = "| Quantity | PBE-D3 (eV) |\n|---|---|\n| Adsorption energy | -0.227 |\n| Interaction energy | -0.218 |\n"
        self.assertEqual(self.by_value(self.C, md, "md"), {"-0.227": "이름 틀림", "-0.218": "이름 틀림"})
        md = "| Quantity | PBE-D3 (eV) |\n|---|---|\n| Interaction energy | -0.227 |\n| Adsorption energy | -0.218 |\n"
        self.assertEqual(self.by_value(self.C, md, "md"), {"-0.227": "일치", "-0.218": "일치"})

    def test_f02_names_after_values(self):
        self.check(self.C, {
            "Values of $-0.227$ and $-0.218$ eV are obtained for the adsorption and interaction energies, respectively.":
                ["이름 틀림", "이름 틀림"],
            "Values of $-0.227$ and $-0.218$ eV are obtained for the interaction and adsorption energies, respectively.":
                ["일치", "일치"],
            "The interaction energies of A and B are $-0.30$ and $-0.40$ eV, respectively, and the adsorption energy is $-0.227$ eV.":
                ["근거 없음", "근거 없음", "이름 틀림"],
            "We obtain $-0.227$ eV for the adsorption energy, which is larger than the interaction energy.": ["이름 틀림"],
            "As the adsorption energy is weak, we find $-0.227$ eV for the interaction energy.": ["일치"]})
        self.check(self.C, {"-0.227 eV와 -0.218 eV는 각각 흡착 에너지와 상호작용 에너지이다.": ["이름 틀림", "이름 틀림"],
                            "-0.227 eV와 -0.218 eV는 각각 상호작용 에너지와 흡착 에너지이다.": ["일치", "일치"]}, "md")

    def test_f03_subject_name(self):
        self.check(self.C, {
            r"The adsorption energy, $E_\mathrm{ads} = E_\mathrm{def} + E_\mathrm{int}$, is $-0.227$ eV.": ["이름 틀림"],
            "The adsorption energy, which is dominated by the interaction energy, is $-0.227$ eV.": ["이름 틀림"],
            "The adsorption energy of water at the oxygen vacancy is $-0.218$ eV.": ["일치"],
            "The adsorption energy of water along the diffusion path is $-0.218$ eV.": ["일치"],
            "The binding energy relative to the total energy of the isolated molecules is $-0.218$ eV.": ["일치"],
            "Compared to the adsorption energy, the interaction energy is $-0.227$ eV.": ["일치"],
            "The vacancy formation energy is $-0.218$ eV.": ["확인 필요"]})
        self.check(self.C, {"물의 흡착 에너지는 산소 빈자리(vacancy)에서 -0.218 eV이다.": ["일치"],
                            "흡착 에너지와 비교하면 상호작용 에너지는 -0.227 eV이다.": ["일치"]}, "md")

    def test_f04_cutoff_kind_after_value(self):
        self.check(self.Q, {
            "Cutoffs of 400 and 50 Ry were used for the wave functions and charge density, respectively.": ["불일치", "불일치"],
            "The cutoffs were 400 Ry for the wave functions and 50 Ry for the charge density.": ["불일치", "불일치"],
            "Kinetic energy cutoffs of 50 and 400 Ry were used for the wave functions and charge density, respectively.":
                ["일치", "일치"],
            "Kinetic energy cutoffs of 50 Ry (wavefunctions) and 400 Ry (charge density) were used.": ["일치", "일치"],
            "The cutoffs were 50 Ry for the wave functions and 400 Ry for the charge density.": ["일치", "일치"]})
        self.check(self.R, {r"Plane-wave cutoffs of 400 Ry (CUTOFF) and 60 Ry (REL\_CUTOFF) were used.": ["일치", "일치"],
                            r"Plane-wave cutoffs of 60 Ry (CUTOFF) and 400 Ry (REL\_CUTOFF) were used.": ["불일치", "불일치"]})

    def test_f05_escaped_underscore(self):
        self.check(self.R, {r"REL\_CUTOFF was set to 400 Ry.": ["불일치"], r"A \texttt{REL\_CUTOFF} of 400 Ry was used.": ["불일치"],
                            r"A \texttt{REL\_CUTOFF} of 60 Ry was used.": ["일치"]})
        self.check(self.Q, {r"conv\_thr was set to $10^{-6}$ Ry.": ["불일치"], r"\texttt{conv\_thr} was $10^{-8}$ Ry.": ["일치"]})
        self.check(self.T, {r"EPS\_SCF was set to $10^{-6}$ Ha.": ["확인 필요"]})    # 장부에 값이 둘(f15)

    def test_f06_per_unit(self):
        self.check(self.C, {
            "The interaction energy is $-0.227$ eV atom$^{-1}$.": ["확인 필요"],
            "The interaction energy is $-0.227$~eV~molecule$^{-1}$.": ["확인 필요"],
            "The interaction energy is $-0.227$ eV (per atom).": ["확인 필요"],
            r"The interaction energy is \SI{-0.227}{eV.atom^{-1}}.": ["확인 필요"],
            "\\begin{tabular}{lc}\nSystem & $E_\\mathrm{int}$ / eV per atom \\\\\ndimer & $-0.227$ \\\\\n\\end{tabular}": ["확인 필요"],
            "\\begin{tabular}{lc}\nSystem & $E_\\mathrm{int}$ / eV atom$^{-1}$ \\\\\ndimer & $-0.227$ \\\\\n\\end{tabular}": ["확인 필요"],
            "The interaction energy is $-0.227$ eV.": ["일치"]})
        self.check(self.C, {"The interaction energy is −0.227 eV atom^−1^.": ["확인 필요"]}, "md")
        self.check(self.Q, {r"The force convergence criterion was 0.05 eV \AA$^{-1}$.": ["확인 필요"]})
        _, out, code = self.audit(self.C, [r"The interaction energy is \SI{-0.227}{eV.atom^{-1}}."], strict=True)
        self.assertNotIn("읽지 못한 줄", out)

    def test_f07_free_energy(self):
        self.check(self.C, {
            r"The Gibbs free energy of adsorption, $\Delta G_\mathrm{ads}$, is $-0.218$ eV.": ["이름 틀림"],
            "The adsorption free energy is $-0.218$ eV.": ["이름 틀림"],
            "The binding free energy is $-0.218$ eV.": ["이름 틀림"],
            r"$\Delta G_\mathrm{ads} = -0.218$ eV.": ["이름 틀림"],
            "The interaction free energy is $-0.218$ eV.": ["이름 틀림"],
            r"$\Delta E_\mathrm{ads} = -0.218$ eV.": ["일치"]})
        self.check(self.C, {"흡착 자유 에너지는 -0.218 eV이다.": ["이름 틀림"]}, "md")

    def test_f08_name_variants(self):
        self.check(self.C, {r"$E_{\mathrm{binding}} = -0.227$ eV.": ["이름 틀림"], r"$E^{\mathrm{ads}} = -0.227$ eV.": ["이름 틀림"],
                            r"$E_{\mathrm{adsorption}} = -0.227$ eV.": ["이름 틀림"], "The energy of adsorption is $-0.227$ eV.": ["이름 틀림"],
                            "The energy of interaction is $-0.227$ eV.": ["일치"], r"$E^{\mathrm{int}} = -0.227$ eV.": ["일치"]})
        self.check(self.C, {"E^ads^ = −0.227 eV.": ["이름 틀림"]}, "md")

    def test_f09_sentence_splitter(self):
        self.check(self.C, {
            "The adsorption energies of H$_2$O, NH$_3$, CH$_3$OH, etc. lie between $-0.30$ and $-0.227$ eV.": ["근거 없음", "이름 틀림"],
            "\\begin{align}\nE_\\mathrm{ads} &= E_\\mathrm{dimer} - 2E_\\mathrm{mono} \\\\\n&= -0.227~\\mathrm{eV}\n\\end{align}": ["이름 틀림"],
            "The adsorption energy (Dr. X, private comm.) is $-0.227$ eV.": ["이름 틀림"],
            "The adsorption energy is\\\\ $-0.227$ eV.": ["이름 틀림"],
            "We studied H$_2$O, NH$_3$, etc. The interaction energy is $-0.227$ eV.": ["일치"]})

    def test_f10_markdown_bullets(self):
        got, _, _ = self.audit(self.C, ["Summary:\n\n- 0.227 eV is the magnitude of the interaction energy\n"
                                        "- 0.218 eV is the magnitude of the adsorption energy\n",
                                        "Key results:\n\n-   1.5 eV is the band gap of bulk Si.\n"
                                        "-   0.227 eV is the interaction energy (positive = repulsive).\n",
                                        "1. The interaction energy is -0.227 eV.\n2. The adsorption energy is -0.218 eV.\n"], "md")
        self.assertEqual({x["value"]: (x["verdict"], x["line"]) for x in got[0]}, {"0.227": ("불일치", 3), "0.218": ("불일치", 4)})
        self.assertEqual({x["value"]: x["verdict"] for x in got[1]}, {"1.5": "일치", "0.227": "불일치"})
        self.assertEqual({x["value"]: x["verdict"] for x in got[2]}, {"-0.227": "일치", "-0.218": "일치"})

    def test_f11_setting_words(self):
        self.check(self.Q, {
            "Using cold smearing, the diffusion barrier is 0.27 eV.": ["근거 없음"],
            "Using Marzari-Vanderbilt smearing, the band gap is 0.61 eV.": ["일치"],
            "The band gap is 0.61 eV without smearing.": ["일치"],
            "A Gaussian smearing of 0.02 Ry was used.": ["일치"],
            "The SCF convergence threshold was $10^{-8}$ Ry and the energy convergence threshold for relaxation was $10^{-4}$ Ry.":
                ["일치", "확인 필요"],
            r"The \texttt{etot\_conv\_thr} was $10^{-4}$ Ry.": ["확인 필요"],
            "Smearing of 0.02 Ry, a cutoff of 400 Ry and a convergence threshold of $10^{-8}$ Ry were used.": ["일치", "일치", "일치"]})
        self.check(self.C, {
            "Using DFT+U, we obtain $-0.227$ eV for the interaction energy.": ["일치"],
            "Using PBE+$U$, we obtain $-0.227$ eV for the interaction energy.": ["일치"],
            "With a 400 Ry cutoff, the interaction energy is $-8.35$ mHa.": ["일치", "일치"],
            "The adsorption energy is $1.41$ eV without smearing.": ["사용 불가 값"]})

    def test_f12_u_bound_to_element(self):
        self.check(self.U, {
            "We used $U = 3$ eV for Fe and $U = 5$ eV for Co.": ["불일치", "불일치"],
            "U values of 5.0 and 3.0 eV were applied to Co and Fe, respectively.": ["불일치", "불일치"],
            "Hubbard U corrections of 3 eV (Fe) and 5 eV (Co) were used.": ["불일치", "불일치"],
            "Hubbard U corrections of 5 eV (Fe) and 3 eV (Co) were used.": ["일치", "일치"],
            r"A $U_\mathrm{eff}$ of 5 eV was applied to the Fe 3d and O 2p states.": ["불일치"],
            r"A $U_\mathrm{eff}$ of 5 eV was applied to the Fe 3d states.": ["일치"]})
        self.check(self.U, {"Fe와 Co의 U는 각각 3 eV와 5 eV로 두었다.": ["불일치", "불일치"]}, "md")

    def test_f13_line_numbers(self):
        md = ("The adsorption of water on the surface has been studied extensively in\nearlier work \\[12, 13\\]. Density functional\n"
              "calculations predicted strong binding \\[14,\n15, 16\\]. The pathway was examined by several groups \\[17,\n18\\].\n\n"
              "Our calculated interaction energy is −0.227 eV for the water dimer. The\nbarrier for proton transfer is 0.83 eV.\n")
        got, _, _ = self.audit(self.C, [md, "Intro line.\nAs shown before [12,\n13], line three.\nLine four.\nThe barrier is 0.83 eV.\n"], "md")
        self.assertEqual(sorted((x["value"], x["line"]) for x in got[0]), [("-0.227", 7), ("0.83", 8)])
        self.assertEqual([x["line"] for x in got[1]], [5])
        tex = ["Intro line.\nAs shown before$^{12,\n13}$, line three.\nLine four.\nThe barrier is 0.83 eV.\n",
               "Intro line.\nAs shown\\textsuperscript{12,\n13}, line three.\nLine four.\nThe barrier is 0.83 eV.\n",
               "Intro line.\nData from \\href{https://x.org}{the\nrepository}.\nLine four.\nThe barrier is 0.83 eV.\n",
               "Intro.\nThe value is \\num{\n0.5} eV here.\nLine.\nThe barrier is 0.83 eV.\n",
               "Intro.\nThe interaction energy is \\SI{-0.227}{\n\\electronvolt}.\nLine.\nThe barrier is 0.83 eV.\n"]
        got, _, _ = self.audit(self.C, tex)
        self.assertEqual([sorted((x["value"], x["line"]) for x in g) for g in got],
                         [[("0.83", 5)], [("0.83", 5)], [("0.83", 5)], [("0.5", 3), ("0.83", 5)], [("-0.227", 2), ("0.83", 5)]])

    def test_f14_cite_after_period(self):
        self.check(self.C, {r"A value of $-0.35$ eV was reported.$^{12}$": ["문헌값"],
                            r"A value of $-0.35$ eV was reported.\textsuperscript{12}": ["문헌값"],
                            r"A value of $-0.35$ eV was reported.\cite{x} We find $-0.227$ eV for the interaction energy.":
                                ["문헌값", "일치"],
                            r"The interaction energy is $-0.35$ eV. \cite{x} reported a different value.": ["근거 없음"]})
        self.check(self.C, {"A value of -0.35 eV was reported.^12^": ["문헌값"],
                            "A value of -0.35 eV was reported^12^.": ["문헌값"]}, "md")

    def test_f15_settings_several_values(self):
        self.check(self.T, {r"The SCF convergence criterion was $10^{-5}$ Ha.": ["확인 필요"],
                            "A Fermi--Dirac smearing of 2 mHa was used.": ["불일치"],
                            "A Fermi--Dirac smearing of 0.95 mHa was used.": ["확인 필요"]})   # 300 K, 1000 K 두 값
        got, _, _ = self.audit(self.T1, [r"The SCF convergence criterion was $10^{-5}$ Ha."])
        self.assertEqual([x["verdict"] for x in got[0]], ["확인 필요"])
        self.assertIn("쓸 수 없는 계산", got[0][0]["detail"])

    def test_f16_speed(self):
        para = (r"The interaction energy of configuration %d is $-0.%03d$~eV, which is weaker than reported~\cite{r%d}."
                "\nSmearing of 0.01 Ry, a cutoff of 400 Ry and a threshold of $10^{-8}$ Ry were used in step %d.\n"
                "\\begin{tabular}{lcc}\nSystem & $E_\\mathrm{ads}$ (eV) & $E_\\mathrm{int}$ (eV) \\\\\nA & $-0.227$ & $-0.218$ \\\\\n"
                "\\end{tabular}\n\n")
        long = "".join(para % (i, i % 1000, i, i) for i in range(1100))                  # 약 8000줄
        pgf = ("\\addplot coordinates {" + " ".join(f"({i / 100:.2f},{(i % 37) / 10:.3f})" for i in range(6000))
               + "};\nThe interaction energy is -0.227 eV.\n")
        one = "The values are " + ", ".join(f"-0.{i % 1000:03d} eV" for i in range(3000)) + " and nothing else\n"
        for text in (long, pgf, one):
            t0 = time.time()
            got, _, _ = self.audit(self.C, [text])
            self.assertLess(time.time() - t0, 8, len(text))
        self.assertEqual(len(got[0]), 3000)

    def test_f17_includes(self):
        text = ("\\documentclass{article}\n\\usepackage{import}\n\\begin{document}\n\\import{sections/}{results}\n"
                "\\subimport{sections/}{methods}\n\\input sections/si\n\\includegraphics{fig}\n\\end{document}\n")
        _, out, code = self.audit(self.C, [text], strict=True)
        self.assertEqual(code, 1, out)
        line = next(x for x in out.splitlines() if "포함 파일" in x)
        for name in ("sections/results", "sections/methods", "sections/si"):
            self.assertIn(name, line)
        self.assertNotIn("fig", line)

    def test_f18_respectively_with_extra_numbers(self):
        self.check(self.C, {
            "The interaction and adsorption energies are $-0.227$ and $-0.218$ eV ($-21.9$ and $-21.0$ kJ/mol), respectively.":
                ["일치"] * 4,
            "The adsorption and interaction energies are $-0.227$ and $-0.218$ eV ($-21.9$ and $-21.0$ kJ/mol), respectively.":
                ["이름 틀림"] * 4,
            "The interaction and adsorption energies are $-0.227$ and $-0.218$ eV, respectively, at a cutoff of 400 Ry.":
                ["일치"] * 3})

    def test_f19_pandoc_tables(self):
        multi = ("  --------------------------------------------------------------\n"
                 "  System               E_ads (eV)           E_int (eV)\n"
                 "  -------------------- -------------------- --------------------\n"
                 "  water dimer on       -0.227               -0.218\n  Pt(111) surface\n\n"
                 "  CO                   1.41                 -0.30\n"
                 "  --------------------------------------------------------------\n\nText after.\n")
        simple = "Intro.\n\n  System      E_ads (eV)    E_int (eV)\n  ---------- ------------ ------------\n" \
                 "  dimer          -0.227        -0.218\n  CO               1.41         -0.30\n\nAfter.\n"
        grid = ("+-----------+----------+\n| System    | E_ads    |\n|           | (eV)     |\n+===========+==========+\n"
                "| dimer     | -0.227   |\n|           |          |\n| second    |          |\n+-----------+----------+\n"
                "| CO        | 1.41     |\n+-----------+----------+\n\nAfter.\n")
        html = ("<table>\n<thead>\n<tr>\n<th><p>System</p></th>\n<th><p>E_ads (eV)</p></th>\n</tr>\n</thead>\n<tbody>\n"
                "<tr>\n<td><p>dimer</p></td>\n<td><p>-0.227</p></td>\n</tr>\n<tr>\n<td><p>CO</p></td>\n<td><p>1.41</p></td>\n"
                "</tr>\n</tbody>\n</table>\n\nAfter.\n")
        rows = ("  -------------------------------------\n  Quantity          Value (eV)\n  ----------------- -----------------\n"
                "  Adsorption        -0.227\n  energy\n\n  Interaction       -0.218\n  energy\n"
                "  -------------------------------------\n")
        got, out, _ = self.audit(self.C, [multi, simple, grid, html, rows], "md")
        want = [{("-0.227", 4): "이름 틀림", ("-0.218", 4): "이름 틀림", ("1.41", 7): "사용 불가 값", ("-0.30", 7): "근거 없음"},
                {("-0.227", 5): "이름 틀림", ("-0.218", 5): "이름 틀림", ("1.41", 6): "사용 불가 값", ("-0.30", 6): "근거 없음"},
                {("-0.227", 5): "이름 틀림", ("1.41", 9): "사용 불가 값"},
                {("-0.227", 11): "이름 틀림", ("1.41", 15): "사용 불가 값"},
                {("-0.227", 4): "이름 틀림", ("-0.218", 7): "이름 틀림"}]
        self.assertEqual([{(x["value"], x["line"]): x["verdict"] for x in g} for g in got], want)
        self.assertNotIn("읽지 못한 줄", out)

    # ---- 2차 검증(2026-12-18)에서 남은 사례
    def test_r2_f00_bare_numbers(self):
        C, U_, N = "사용 불가 값", "일치", "이름 틀림"
        self.check(self.C, {
            "For the defective slab the adsorption energy is 1.41, while for the clean slab it is -0.218 eV.": [C, U_],
            "The adsorption energy on the defective slab (1.41) differs from that on the clean slab ($-0.218$ eV).": [C, U_],
            "The adsorption energy is $-0.218$ eV on the clean slab and 1.41 on the defective slab.": [C, U_],
            "An adsorption energy of 1.41 for the defective slab compares with $-0.218$ eV for the clean one.": [C, U_],
            # 에너지가 아닌 숫자는 단위를 빌리지 않는다
            "The weights were 0.3 and 0.7, giving $-0.218$ eV.": [U_],
            "PBE gives 0.95 for the ratio and $-0.218$ eV for the adsorption energy.": [U_],
            "Bader charges of 0.35 and 0.42 $e$ and energies of $-0.218$ eV were obtained.": [U_],
            "The adsorption energy at a coverage of 0.25 is $-0.218$ eV.": [U_],
            "The adsorption energy (VASP 5.4) is $-0.218$ eV.": [U_],
            "The adsorption energy is $-0.218$ eV, and the coverage is 0.25.": [U_]})
        self.check(self.C, {"흡착 에너지는 결함 표면에서 1.41이고 깨끗한 표면에서 -0.218 eV이다.": [C, U_],
                            "흡착 에너지는 결함 표면에서 1.41이며, 깨끗한 표면에서 -0.218 eV이다.": [C, U_],
                            "흡착 에너지는 -0.218 eV(깨끗한 표면)와 1.41(결함 표면)이다.": [C, U_],
                            "흡착 에너지는 깨끗한 표면에서 -0.218 eV, 결함 표면에서 1.41이다.": [C, U_],
                            "흡착 에너지는 덮임률 0.25 ML에서 -0.218 eV이다.": [U_]}, "md")
        _, out, code = self.audit(self.C, ["The weights were 0.3 and 0.7, giving $-0.218$ eV."], strict=True)
        self.assertEqual(code, 0, out)

    def test_r2_f02_names_after_values(self):
        N, U_ = "이름 틀림", "일치"
        self.check(self.C, {
            "$-0.227$ eV and $-0.218$ eV are the adsorption and interaction energies.": [N, N],
            "$-0.227$ eV and $-0.218$ eV are the interaction and adsorption energies.": [U_, U_],
            "We computed $-0.227$ and $-0.218$ eV as the adsorption and interaction energies.": [N, N],
            r"We obtain $-0.227$ and $-0.218$ eV for $E_\mathrm{ads}$ and $E_\mathrm{int}$, respectively.": [N, N],
            r"We obtain $-0.227$ and $-0.218$ eV for $E_\mathrm{int}$ and $E_\mathrm{ads}$, respectively.": [U_, U_],
            r"$E_\mathrm{ads}$ and $E_\mathrm{int}$ are $-0.227$ and $-0.218$ eV, respectively.": [N, N],
            "The adsorption and interaction energies are $-0.227$ and $-0.218$ eV.": [N, N],
            "The interaction energy of the dimer and the adsorption energy are $-0.227$ and $-0.218$ eV.": [U_, U_],
            r"$E_\mathrm{ads}$/$E_\mathrm{int}$ = $-0.227$/$-0.218$ eV.": [N, N],
            "We report $-0.227$ eV (adsorption) and $-0.218$ eV (interaction).": [N, N],
            "The adsorption and interaction energies lie between $-0.30$ and $-0.20$ eV.": ["근거 없음", "근거 없음"],
            "The adsorption and interaction energies are both $-0.227$ eV.": ["확인 필요"]})
        self.check(self.C, {"흡착 에너지와 상호작용 에너지는 -0.227 eV와 -0.218 eV이다.": [N, N],
                            "상호작용 에너지와 흡착 에너지는 -0.227 eV와 -0.218 eV이다.": [U_, U_]}, "md")

    def test_r2_f03_comma_phrases_and_comparisons(self):
        N, U_ = "이름 틀림", "일치"
        self.check(self.C, {
            "The adsorption energy, like the interaction energy, is $-0.227$ eV.": [N],
            "The adsorption energy, as opposed to the interaction energy, is $-0.227$ eV.": [N],
            "The adsorption energy, i.e. the interaction energy plus deformation, is $-0.227$ eV.": [N],
            "The adsorption energy, and not the interaction energy, is $-0.227$ eV.": [N],
            "The adsorption energy, mirroring the interaction energy, is $-0.227$ eV.": [N],
            "The adsorption energy---like the interaction energy---is $-0.227$ eV.": [N],
            "The interaction energy, unlike the adsorption energy, is $-0.227$ eV.": [U_],
            "The interaction energy is stronger than the adsorption energy ($-0.227$ eV).": [N],
            "The interaction energy is stronger than the adsorption energy of $-0.227$ eV.": [N],
            "The interaction energy exceeds the adsorption energy ($-0.227$ eV) by a small margin.": [N],
            "The adsorption energy ($-0.218$ eV) is weaker than the interaction energy ($-0.227$ eV).": [U_, U_],
            "The interaction energy ($-0.227$ eV) is close to the adsorption energy ($-0.218$ eV).": [U_, U_],
            "The band gap (1.5 eV) is larger than the interaction energy ($-0.227$ eV) in magnitude.": [U_, U_],
            "Our adsorption energy is weaker than the interaction energy, $-0.227$ eV.": [U_],
            "The adsorption energy is smaller than the interaction energy, which is $-0.227$ eV.": [U_],
            "The adsorption ($-0.218$ eV) and interaction ($-0.227$ eV) energies are similar.": [U_, U_]})
        self.check(self.C, {"상호작용 에너지가 아니라 흡착 에너지가 -0.227 eV이다.": [N],
                            "상호작용 에너지와 달리 흡착 에너지는 -0.227 eV이다.": [N],
                            "흡착 에너지와 달리 상호작용 에너지는 -0.227 eV이다.": [U_],
                            "상호작용 에너지는 흡착 에너지(-0.227 eV)보다 강하다.": [N],
                            "흡착 에너지(-0.218 eV)는 상호작용 에너지(-0.227 eV)보다 약하다.": [U_, U_]}, "md")

    def test_r2_f04_density_without_charge(self):
        M, U_ = "불일치", "일치"
        self.check(self.Q, {
            "Cutoffs of 400 and 50 Ry were used for the wave functions and the density, respectively.": [M, M],
            "We used 400 Ry and 50 Ry cutoffs for the wave functions and density, respectively.": [M, M],
            "Cutoffs of 400 and 50 Ry were used for the wave functions and electron density, respectively.": [M, M],
            "Cutoffs of 50 and 400 Ry were used for the wave functions and the density, respectively.": [U_, U_],
            "Kinetic energy cutoffs of 50 and 400 Ry were used for the wave functions and charge density.": [U_, U_]})
        # 컷오프 말이 없는 문장의 'density'는 이름 목록에 넣지 않는다
        self.assertEqual(self.by_value(self.C, "The adsorption energies at low and high density are $-0.30$ and $-0.218$ eV, "
                                               "respectively."), {"-0.30": "근거 없음", "-0.218": U_})

    def test_r2_f06_siunitx_per_headers(self):
        X = "확인 필요"
        tab = "\\begin{tabular}{lc}\nSystem & %s \\\\\ndimer & %s \\\\\n\\end{tabular}\n"
        texts = [tab % (r"{$E_\mathrm{int}$ / \si{\electronvolt\per\atom}}", "$-0.227$"),
                 tab % (r"{$E_\mathrm{int}$ / \si{\milli\electronvolt\per\atom}}", "$-227$"),
                 tab % (r"$E_\mathrm{int}$ (\si{\electronvolt\per\atom})", "$-0.227$"),
                 tab % (r"$E_\mathrm{int}$ (\si{eV.atom^{-1}})", "$-0.227$"),
                 tab % (r"$E_\mathrm{int}$ / eV$\cdot$atom$^{-1}$", "$-0.227$"),
                 r"The interaction energy is \SI{-0.227}{\electronvolt\per\atom}."]
        got, out, _ = self.audit(self.C, texts, strict=True)
        self.assertEqual([[x["verdict"] for x in g] for g in got], [[X]] * len(texts))
        self.assertNotIn("읽지 못한 줄", out)
        self.assertEqual(self.by_value(self.C, tab % (r"{$E_\mathrm{int}$ / \si{\electronvolt}}", "$-0.227$")), {"-0.227": "일치"})

    def test_r2_f07_free_energy_forms(self):
        N, U_ = "이름 틀림", "일치"
        self.check(self.C, {"∆G~ads~ = −0.218 eV.": [N], "Δ*G*~ads~ = −0.218 eV.": [N], "𝛥G~ads~ = −0.218 eV.": [N],
                            "흡착 깁스 에너지는 -0.218 eV이다.": [N], "The adsorption enthalpy is −0.218 eV.": [N]}, "md")
        self.check(self.C, {"The interaction energy, without free-energy corrections, is $-0.227$ eV.": [U_],
                            "The adsorption energy, without free-energy corrections, is $-0.218$ eV.": [U_],
                            "The adsorption energy without free-energy corrections is $-0.218$ eV.": [U_],
                            "The adsorption energy including free-energy corrections is $-0.218$ eV.": [N]})

    def test_r2_f08_pandoc_subscripts(self):
        N, U_ = "이름 틀림", "일치"
        self.check(self.C, {"E~b~ = −0.227 eV.": [N], "*E*~b~ = −0.227 eV.": [N], "E~bind~ = −0.227 eV.": [N],
                            "E~B~ = −0.227 eV.": [N], "E<sub>b</sub> = −0.227 eV.": [N], "E~int~ = −0.227 eV.": [U_],
                            "A value of −0.35 eV was reported<sup>12</sup>.": ["문헌값"]}, "md")
        self.check(self.C, {r"$E_{\textup{ads}} = -0.227$ eV.": [N]})

    def test_r2_f11_setting_word_modifies_name(self):
        F, U_ = "근거 없음", "일치"
        self.check(self.Q, {
            "The diffusion barrier obtained with cold smearing is 0.27 eV.": [F],
            "The diffusion barrier, computed with cold smearing, is 0.27 eV.": [F],
            "The barrier (cold smearing) is 0.27 eV.": [F],
            "The band gap obtained with cold smearing is 0.61 eV.": [U_],
            "The band gap, computed with Marzari--Vanderbilt smearing, is 0.61 eV.": [U_],
            "The band gap (Marzari-Vanderbilt smearing) is 0.61 eV.": [U_],
            "The reaction energy with the tighter convergence threshold is 0.27 eV.": [F],
            # 설정어가 값을 다스리는 꼴은 그대로
            "The total energy was converged with a threshold of $10^{-8}$ Ry.": [U_],
            "The total energy convergence threshold was $10^{-8}$ Ry.": [U_]})

    def test_r2_f12_u_label_before_value(self):
        M, U_ = "불일치", "일치"
        self.check(self.U, {
            "Hubbard corrections (Fe: 3 eV, Co: 5 eV) were applied.": [M, M],
            "Hubbard $U$ values were Fe = 3 eV and Co = 5 eV.": [M, M],
            "Hubbard corrections (Fe: 5 eV, Co: 3 eV) were applied.": [U_, U_],
            "Hubbard $U$ values were Fe = 5 eV and Co = 3 eV.": [U_, U_],
            "We applied U of 3 eV on Fe and 5 eV on Co.": [M, M],
            "U = 3 eV (Fe 3d) and 5 eV (Co 3d).": [M, M],
            "U = 5 eV (Fe 3d) and 3 eV (Co 3d).": [U_, U_],
            # 원소가 여럿인데 짝을 모르면 일치라고 하지 않는다
            "Hubbard $U$ values of 5 and 3 eV were applied to Fe and Co.": ["확인 필요", "확인 필요"]})

    def test_r2_f18_attached_conversions(self):
        N, U_, X = "이름 틀림", "일치", "확인 필요"
        self.check(self.C, {
            "The interaction and adsorption energies are $-0.227$ eV ($-21.9$ kJ/mol) and $-0.218$ eV ($-21.0$ kJ/mol), "
            "respectively.": [U_] * 4,
            "The adsorption and interaction energies are $-0.227$ eV ($-21.9$ kJ/mol) and $-0.218$ eV ($-21.0$ kJ/mol), "
            "respectively.": [N] * 4,
            "The adsorption and interaction energies are $-0.227$~eV [$-21.9$~kJ/mol] and $-0.218$~eV [$-21.0$~kJ/mol], "
            "respectively.": [N] * 4,
            r"The adsorption and interaction energies are \SI{-0.227}{\electronvolt} (\SI{-21.9}{\kilo\joule\per\mole}) and "
            r"\SI{-0.218}{\electronvolt} (\SI{-21.0}{\kilo\joule\per\mole}), respectively.": [N] * 4,
            r"The interaction and adsorption energies are $-0.227 \pm 0.005$ and $-0.218 \pm 0.004$ eV, respectively.":
                [U_, U_, X, X],
            r"The adsorption and interaction energies are $-0.227 \pm 0.005$ and $-0.218 \pm 0.004$ eV, respectively.":
                [N, N, X, X],
            "With a 400 Ry cutoff, the interaction and adsorption energies are $-0.227$ and $-0.218$ eV, respectively.":
                [U_, U_, U_]})
        self.check(self.C, {"흡착 에너지와 상호작용 에너지는 각각 -0.227 eV(-21.9 kJ/mol)와 -0.218 eV(-21.0 kJ/mol)이다.": [N] * 4,
                            "상호작용 에너지와 흡착 에너지는 각각 -0.227 eV(-21.9 kJ/mol)와 -0.218 eV(-21.0 kJ/mol)이다.": [U_] * 4},
                   "md")

    # ---- 3차 검증(2026-12-18, 합친 뒤)에서 남은 사례
    def test_r3_value_first_names(self):
        N, U_ = "이름 틀림", "일치"
        self.check(self.C, {
            "Unlike the adsorption energy, $-0.218$ eV is the interaction energy here.": [N],
            "Compared with the adsorption energy, $-0.227$ eV is the interaction energy.": [U_],
            "As for the interaction energy, $-0.218$ eV is the adsorption energy.": [U_],
            "$-0.227$ eV is the interaction energy, $-0.218$ eV the adsorption energy.": [U_, U_],
            "$-0.227$ eV is the adsorption energy, $-0.218$ eV the interaction energy.": [N, N],
            "We computed $-0.227$ eV, the adsorption energy, and $-0.218$ eV, the interaction energy.": [N, N],
            "We computed $-0.227$ eV, the interaction energy, and $-0.218$ eV, the adsorption energy.": [U_, U_],
            "The interaction energy is $-0.227$ eV, the adsorption energy is $-0.218$ eV.": [U_, U_],
            "$E_\\mathrm{int} = -0.227$ eV, the adsorption energy being slightly smaller.": [U_]})
        self.check(self.C, {"-0.227 eV는 흡착 에너지, -0.218 eV는 상호작용 에너지이다.": [N, N],
                            "-0.227 eV는 상호작용 에너지, -0.218 eV는 흡착 에너지이다.": [U_, U_],
                            "자유 에너지 보정 전의 흡착 에너지는 -0.218 eV이다.": [U_]}, "md")

    def test_r3_cutoff_words_after_value(self):
        M_, U_ = "불일치", "일치"
        self.check(self.Q, {
            "A 400 Ry cutoff for the wavefunctions and a 50 Ry cutoff for the charge density were used.": [M_, M_],
            "We used a 400 Ry wavefunction cutoff and a 50 Ry charge-density cutoff.": [M_, M_],
            "The wavefunctions were expanded with a 400 Ry cutoff and the density with a 50 Ry cutoff.": [M_, M_],
            "Wave functions were expanded in plane waves up to 400 Ry, and the charge density up to 50 Ry.": [M_, M_],
            "We used a 50 Ry wavefunction cutoff and a 400 Ry density cutoff.": [U_, U_],
            "A 50 Ry cutoff for the wavefunctions and a 400 Ry cutoff for the charge density were used.": [U_, U_]})
        self.check(self.R, {"A 60 Ry CUTOFF and a 400 Ry REL\\_CUTOFF were used.": [M_, M_],
                            "A 400 Ry CUTOFF and a 60 Ry REL\\_CUTOFF were used.": [U_, U_]})

    def test_r3_per_formula_unit_and_tables(self):
        X = "확인 필요"
        self.check(self.C, {"The formation energy is $-0.227$ eV f.u.$^{-1}$.": [X],
                            "It is $-0.227~\\mathrm{eV\\,f.u.^{-1}}$.": [X],
                            "It is $-0.227$ eV (H$_2$O)$^{-1}$.": [X],
                            "\\begin{tabular}{lcc}\n & PBE & PBE-D3 \\\\\n$E_\\mathrm{ads}$ (eV) & $-0.227$ & 1.41 \\\\\n"
                            "\\end{tabular}": ["이름 틀림", "사용 불가 값"]})
        self.check(self.C, {"The formation energy is −0.227 eV f.u.⁻¹.": [X],
                            "| Term | eV |\n|---|---|\n| E_int | -0.227 |\n| E_ads | -0.218 |": ["일치", "일치"]}, "md")

    def test_r3_u_list_without_respectively(self):
        got, _, _ = self.audit(self.U, ["For Fe and Co, $U$ = 3 and 5 eV were used.", "Fe and Co: $U$ = 3 and 5 eV.",
                                        "For Fe and Co, $U$ = 5 and 3 eV were used, respectively."])
        self.assertTrue(all(x["verdict"] != "일치" for x in got[0] + got[1]), got[:2])
        self.assertEqual([x["verdict"] for x in got[2]], ["일치", "일치"])
        got, _, _ = self.audit(self.U, ["Fe와 Co에 U 값으로 3 eV와 5 eV를 썼다."], "md")
        self.assertTrue(got[0] and all(x["verdict"] != "일치" for x in got[0]), got)

    def test_r3_unborrowed_numbers_are_listed(self):
        for text in ("The defective slab gives 1.41, the clean slab $-0.218$ eV.",
                     "We obtain 1.41 (PBE) versus $-0.218$ eV (PBE-D3) for the adsorption energy.",
                     "PBE predicts 1.41 for the defective slab and $-0.218$ eV for the clean slab."):
            got, out, code = self.audit(self.C, [text], strict=True)
            self.assertTrue(any(x["value"] == "1.41" for x in got[0]) or "읽지 못한 줄" in out, text)
            self.assertEqual(code, 1, out)
        got, out, code = self.audit(self.C, ["흡착 에너지는 결함 표면 1.41, 깨끗한 표면 -0.218 eV이다."], "md", strict=True)
        self.assertEqual(code, 1, out)
        for text in ("PBE0 with 0.25 exact exchange gives an adsorption energy of $-0.218$ eV.",
                     "The Pearson correlation is 0.98, and the adsorption energy is $-0.218$ eV.",
                     "Using CP2K 2026.2, the adsorption energy is $-0.218$ eV.",
                     "With 0.25 ML coverage and a 3.92 \\AA{} lattice constant, the adsorption energy is $-0.218$ eV.",
                     "The adsorption energy is $-0.218$ eV, about 0.5 of the interaction energy."):
            _, out, code = self.audit(self.C, [text], strict=True)
            self.assertNotIn("읽지 못한 줄", out, text)

if __name__ == "__main__":
    unittest.main()
