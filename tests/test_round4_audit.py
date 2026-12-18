"""원고 대조 4차 수정(2026-12-18)의 회귀 시험. 실행: python3 -m unittest tests/test_round4_audit.py

item1 단위 없는 소수, item2 값 뒤 쉼표 이름, item3 한글 꾸밈 마디의 머리 이름, item4 값 앞의 나눈 기준,
item5 밀도 컷오프 낱말, item6 U(원소, 원소) = 값, 값, item7 한글·한자 칸이 있는 pandoc 표."""
import json, sys, tempfile, time, unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from test_dft_evidence import QE, OK, DONE, MAXS, cp2k  # noqa: E402
from test_review3_audit import run, ledger  # noqa: E402

UNREAD = "읽지 못한 줄"


class Round4(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.t = tempfile.TemporaryDirectory()
        cls.d = d = Path(cls.t.name)
        w, dd = {"O": 1, "H": 2}, {"O": 2, "H": 4}
        # E_int = -0.227, E_ads = -0.218, E_bad = 1.407(쓸 수 없는 계산), 이합체 전체 에너지 -34.448288 Ha, CUTOFF 400 Ry
        cls.C = ledger(d / "c", derive=(("E_int", "{dimer} - {fa} - {fb}", "interaction"),
                                        ("E_ads", "{dimer} - 2*{mono}", "adsorption"),
                                        ("E_bad", "{dimer} - 2*{bad}", "adsorption")),
                       dimer=cp2k("dimer", "GEO_OPT", dd, [-34.448287663682], DONE),
                       fa=cp2k("fa", "ENERGY", w, [-17.219988490715]), fb=cp2k("fb", "ENERGY", w, [-17.219951984389]),
                       mono=cp2k("mono", "GEO_OPT", w, [-17.220137930816], DONE),
                       bad=cp2k("bad", "GEO_OPT", w, [-17.1, -17.25], MAXS))
        # ecutwfc 50, ecutrho 400 Ry
        cls.Q = ledger(d / "q", si=QE % ("8.00", "0.00000001", OK, "   JOB DONE.\n"))
        # Fe U = 5, Co U = 3 eV
        cls.U = ledger(d / "u", feo=cp2k("feo", "ENERGY", {"Fe": 1, "O": 1}, [-100.0], u={"Fe": 5.0}),
                       coo=cp2k("coo", "ENERGY", {"Co": 1, "O": 1}, [-90.0], u={"Co": 3.0}))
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

    def unread_files(self, out):
        """'읽지 못한 줄' 목록에 오른 파일 이름(t0.tex 꼴)."""
        line = next((ln for ln in out.splitlines() if UNREAD in ln), "")
        return {x.split(":")[0].strip() for x in line.split("**")[-1].split(",") if ":" in x}

    def check(self, led, cases, ext="tex"):
        """cases: {글: 기대 판정 목록(값 순서와 무관)}"""
        got, _, _ = self.audit(led, list(cases), ext)
        for (text, want), res in zip(cases.items(), got):
            self.assertEqual(sorted(x["verdict"] for x in res), sorted(want),
                             f"{text!r}\n" + "; ".join(f"{x['value']} {x['verdict']} {x['detail'][:80]}" for x in res))

    def by_value(self, led, text, ext="tex"):
        got, _, _ = self.audit(led, [text], ext)
        return {x["value"]: x["verdict"] for x in got[0]}

    # ------------------------------------------------------------------ item 1
    def test_item1_noise_not_unread(self):
        """에너지가 아닌 단위 없는 소수는 '읽지 못한 줄'에 올리지 않는다(값은 모두 일치, --strict 0)."""
        tex = [
            "At 0.25 coverage the adsorption energy is $-0.218$ eV.",
            "The correlation coefficient between the two sets is 0.98, and the interaction energy is $-0.227$ eV.",
            r"Upon adsorption the O--H bond elongates from 0.97 to 0.99 \AA, and the interaction energy is $-0.227$ eV.",
            r"Li$_{0.5}$CoO$_2$ has an interaction energy of $-0.227$ eV.",
            r"For Fe$_{0.75}$Co$_{0.25}$O the interaction energy is $-0.227$ eV.",
            r"The lattice was strained by 2.5\% and the adsorption energy is $-0.218$ eV.",
            r"The Bader charge on O is $-1.12$ $|e|$ and the adsorption energy is $-0.218$ eV.",
            r"The H--O--H angle is \ang{104.5} and the adsorption energy is $-0.218$ eV.",
            "The two configurations were weighted 0.7 and 0.3, and the adsorption energy is $-0.218$ eV.",
            "The dipole moment of 1.85 D and the interaction energy of $-0.227$ eV agree with experiment.",
            "The bond order is 1.5 and the interaction energy is $-0.227$ eV.",
            "The ELF value at the bond midpoint is 0.85 and the interaction energy is $-0.227$ eV.",
            "Data are available at doi:10.5281/zenodo.12345, and the interaction energy is $-0.227$ eV.",
            "The probability is 0.62, lower than for the clean slab ($-0.218$ eV).",
            "The site occupation is 0.5 at 300 K, while the adsorption energy is $-0.218$ eV.",
            "Using 0.5 as the occupation threshold, the adsorption energy is $-0.218$ eV.",
            "PBE0 with 0.25 exact exchange gives an interaction energy of $-0.227$ eV.",
            "Calculations used CP2K v2024.1 and the interaction energy is $-0.227$ eV.",
        ]
        md = [
            "피복률은 0.25이고 흡착 에너지는 -0.218 eV이다.",
            "상관계수는 0.98이고 흡착 에너지는 -0.218 eV이다.",
            "혼합 비율은 0.4로 두었고, 흡착 에너지는 -0.218 eV이다.",
            "분산 보정의 기여 비율은 0.62이며 상호작용 에너지는 -0.227 eV이다.",
            "결합 길이는 0.97에서 0.99 Å으로 늘고 상호작용 에너지는 -0.227 eV이다.",
            "바데르 전하는 -0.12이고 흡착 에너지는 -0.218 eV이다.",
            "결합 차수는 1.5이고 상호작용 에너지는 -0.227 eV이다.",
        ]
        for texts, ext in ((tex, "tex"), (md, "md")):
            got, out, code = self.audit(self.C, texts, ext, strict=True)
            self.assertNotIn(UNREAD, out, out)
            self.assertEqual(code, 0, out)
            for t, res in zip(texts, got):
                self.assertTrue(res and all(x["verdict"] == "일치" for x in res), f"{t!r}: {res}")

    def test_item1_ratio_does_not_borrow_ev(self):
        """규칙 (2)가 비율에 eV를 빌려주지 않는다."""
        t = ("The ratio of the dispersion contribution to the total interaction energy is 0.62, "
             "and the interaction energy itself is $-0.227$ eV.")
        got, out, code = self.audit(self.C, [t], strict=True)
        self.assertEqual({x["value"]: x["verdict"] for x in got[0]}, {"-0.227": "일치"})
        self.assertNotIn(UNREAD, out)
        self.assertEqual(code, 0)

    def test_item1_energy_symbol_forms(self):
        """에너지 기호 = 뒤의 소수(E_b, E_\\mathrm{b}, ΔE, E(defect), E_1, E_a)는 단위를 빌려 판정하거나 읽지 못한 줄에 올린다."""
        tex = [
            "The binding energy is $E_b = 1.41$ for the defective slab and $-0.218$ eV for the clean slab.",
            r"$E_\mathrm{b} = 1.41$ (defective) and $-0.218$ eV (clean).",
            r"We find $\Delta E = 1.41$ on the defective slab and $\Delta E = -0.218$ eV on the clean slab.",
            "$E_a = 1.41$ for the defective slab and $E_a = -0.218$ eV for the clean slab.",
            "E(defect) = 1.41 and E(clean) = $-0.218$ eV.",
            "$E_1 = 1.41$ and $E_2 = -0.218$ eV.",
            "The binding energy on the defective slab is $E_b = 1.41$; on the clean slab it is $-0.218$ eV.",
            "Our PBE value of 1.41 is much larger than the PBE-D3 adsorption energy of $-0.218$ eV.",
        ]
        md = ["결함 표면에서 ΔE = 1.41, 깨끗한 표면에서 ΔE = -0.218 eV이다.",
              "흡착 에너지는 결함 표면 1.41, 깨끗한 표면 -0.218 eV이다."]
        for texts, ext in ((tex, "tex"), (md, "md")):
            got, out, code = self.audit(self.C, texts, ext, strict=True)
            listed = self.unread_files(out)
            self.assertEqual(code, 1, out)
            for i, (t, res) in enumerate(zip(texts, got)):
                vals = {x["value"]: x["verdict"] for x in res}
                self.assertEqual(vals.get("-0.218"), "일치", t)
                self.assertTrue(vals.get("1.41") == "사용 불가 값" or f"t{i}.{ext}" in listed, f"{t!r}: {vals} {listed}")

    def test_item1_symbol_borrows_unit(self):
        """값과 한 줄로 이어진 기호 = 소수는 그 값의 단위를 빌린다."""
        self.check(self.C, {
            "The binding energy is $E_b = 1.41$ for the defective slab and $-0.218$ eV for the clean slab.":
                ["사용 불가 값", "일치"],
            r"We find $\Delta E = 1.41$ on the defective slab and $\Delta E = -0.218$ eV on the clean slab.":
                ["사용 불가 값", "일치"],
            "E(defect) = 1.41 and E(clean) = $-0.218$ eV.": ["사용 불가 값", "일치"]})

    def test_item1_other_symbol_still_skipped(self):
        """에너지가 아닌 기호 = 숫자('θ = 0.25', 'R^2 = 0.98')는 여전히 빌리지도 알리지도 않는다."""
        texts = [r"At a coverage of $\theta = 0.25$, the adsorption energy is $-0.218$ eV.",
                 r"The fit gives $R^2 = 0.98$, and the interaction energy is $-0.227$ eV."]
        got, out, code = self.audit(self.C, texts, strict=True)
        self.assertNotIn(UNREAD, out)
        self.assertEqual(code, 0, out)

    # ------------------------------------------------------------------ item 2
    def test_item2_value_first_needs_unnamed_clause(self):
        """값 뒤 쉼표 이름(app)은 값의 마디에 이름이 없을 때만 그 값의 이름이다."""
        self.check(self.C, {
            "The adsorption energy is $-0.227$ eV, the interaction energy, by contrast, was not computed.": ["이름 틀림"],
            "The interaction energy is $-0.227$ eV, the adsorption energy, in contrast, is $-0.218$ eV.": ["일치", "일치"],
            "We obtain $-0.227$ eV, the interaction energy of the water dimer.": ["일치"],
            "We obtain $-0.227$ eV, the adsorption energy of the water dimer.": ["이름 틀림"]})

    # ------------------------------------------------------------------ item 3
    def test_item3_korean_head_noun(self):
        """한글 꾸밈 마디: 마지막 은·는 이름 → 마지막 이·가 이름 → 마지막 이름."""
        self.check(self.C, {
            "상호작용 에너지를 포함한 흡착 에너지는 -0.227 eV이다.": ["이름 틀림"],
            "상호작용 에너지가 대부분을 차지하는 흡착 에너지는 -0.227 eV이다.": ["이름 틀림"],
            "상호작용 에너지와 변형 에너지를 더한 흡착 에너지는 -0.227 eV이다.": ["이름 틀림"],
            "변형 에너지를 뺀 상호작용 에너지는 -0.227 eV이다.": ["일치"],
            "변형 에너지를 고려한 흡착 에너지 값은 -0.218 eV이다.": ["일치"],
            "상호작용 에너지가 큰 흡착 에너지가 -0.218 eV로 나왔다.": ["일치"],
            "흡착 에너지의 상호작용 에너지 성분은 -0.227 eV이다.": ["일치"],
            "흡착 에너지는 -0.218 eV이다.": ["일치"]}, "md")

    def test_item3_korean_coordinated_subject(self):
        """'X와 Y는 V'처럼 다른 이름을 나란히 놓은 주어는 어느 쪽인지 모른다."""
        self.check(self.C, {"상호작용 에너지와 흡착 에너지는 모두 -0.227 eV이다.": ["확인 필요"],
                            "흡착 에너지와 상호작용 에너지는 모두 -0.227 eV이다.": ["확인 필요"]}, "md")

    def test_item3_english_unchanged(self):
        self.check(self.C, {
            "The interaction energy of the water dimer, including the deformation energy, is $-0.227$ eV.": ["일치"],
            "The adsorption energy, i.e. the interaction energy corrected for deformation, is $-0.227$ eV.": ["이름 틀림"]})

    # ------------------------------------------------------------------ item 4
    def test_item4_per_before_value(self):
        """값 앞에 쓴 나눈 기준은 확인 필요."""
        tex = {
            "The interaction energy per atom is $-0.227$ eV.": ["확인 필요"],
            "The per-atom interaction energy is $-0.227$ eV.": ["확인 필요"],
            "The interaction energy per water molecule is $-0.227$ eV.": ["확인 필요"],
            "The interaction energy, normalised per atom, is $-0.227$ eV.": ["확인 필요"],
            ("\\begin{tabular}{lc}\nQuantity & Value (eV) \\\\\nInteraction energy per molecule & $-0.227$ \\\\\n"
             "Adsorption energy & $-0.218$ \\\\\n\\end{tabular}\n"): ["확인 필요", "일치"],
            "\\begin{tabular}{lc}\nSystem & $E_\\mathrm{int}$ per atom (eV) \\\\\ndimer & $-0.227$ \\\\\n\\end{tabular}\n":
                ["확인 필요"]}
        md = {
            "원자당 상호작용 에너지는 -0.227 eV이다.": ["확인 필요"],
            "상호작용 에너지는 원자당 -0.227 eV이다.": ["확인 필요"],
            "상호작용 에너지는 분자 하나당 -0.227 eV이다.": ["확인 필요"],
            "| Quantity | Value (eV) |\n|---|---|\n| Interaction energy per molecule | -0.227 |\n| Adsorption energy | -0.218 |\n":
                ["확인 필요", "일치"]}
        self.check(self.C, tex)
        self.check(self.C, md, "md")
        got, _, _ = self.audit(self.C, ["The interaction energy per atom is $-0.227$ eV."])
        self.assertIn("per atom", got[0][0]["detail"])

    def test_item4_not_a_normalisation(self):
        """kJ/mol·kcal/mol의 'per mole', 'per cent', 앞 숫자의 단위 꼬리, 'as per'는 나눈 기준이 아니다."""
        self.check(self.C, {
            "The interaction energy per mole is $-21.9$ kJ/mol.": ["일치"],
            "The interaction energy per mole of water is $-5.24$ kcal/mol.": ["일치"],
            "The dispersion share is 45 per cent; the interaction energy is $-0.227$ eV.": ["일치"],
            "The cohesive energy is 4.5 eV per atom and the interaction energy is $-0.227$ eV.": ["확인 필요", "일치"],
            "At 0.25 ML per cell the interaction energy is $-0.227$ eV.": ["일치"],
            "As per our convention, the interaction energy is $-0.227$ eV.": ["일치"],
            "Computed as per Eq. 2, the interaction energy is $-0.227$ eV.": ["일치"],
            "The superoxide interaction energy is $-0.227$ eV.": ["일치"]})
        self.check(self.C, {"| | eV | kJ/mol |\n|---|---|---|\n| E_int | -0.227 | -21.9 |\n": ["일치", "일치"]}, "md")

    # ------------------------------------------------------------------ item 5
    def test_item5_density_words_not_cutoff(self):
        """'density functional', 'density of states', 'charge density difference'는 밀도 컷오프 낱말이 아니고,
        밀도 낱말 뒤에 에너지 이름이 있거나 값이 컷오프처럼 생기지 않았으면(음수, 소수 여러 자리) 컷오프로 보지 않는다."""
        self.check(self.C, {
            "The density functional theory total energy of the dimer is $-34.448288$ Ha.": ["일치"],
            "The total energy at the converged density is $-34.448288$ Ha.": ["일치"],
            "From the density of states, the total energy of the dimer is $-34.448288$ Ha.": ["일치"],
            "The charge density difference plot was computed for the dimer, whose total energy is $-34.448288$ Ha.":
                ["일치"]})

    def test_item5_cutoff_clauses_kept(self):
        """컷오프를 말하는 문장의 마디 낱말 규칙은 그대로다."""
        self.check(self.Q, {
            "The wave functions were expanded in plane waves up to 50 Ry and the charge density up to 400 Ry.":
                ["일치", "일치"],
            "The wave functions were expanded in plane waves up to 400 Ry and the charge density up to 50 Ry.":
                ["불일치", "불일치"]})

    # ------------------------------------------------------------------ item 6
    def test_item6_u_list_pairs_by_order(self):
        self.check(self.U, {
            "$U$(Fe, Co) = 5, 3 eV.": ["일치", "일치"],
            "$U$(Fe, Co) = 3, 5 eV.": ["불일치", "불일치"],
            "$U_\\mathrm{Fe}$, $U_\\mathrm{Co}$ = 5, 3 eV.": ["일치", "일치"],
            "A Hubbard $U$ of 5 eV was applied to Fe.": ["일치"]})

    def test_item6_u_list_count_mismatch(self):
        """원소 수와 값 수가 다르면 짝짓지 않는다."""
        res = self.by_value(self.U, "$U$(Fe, Co, Ni) = 5, 3 eV.")
        self.assertNotIn("일치", res.values(), res)
        self.assertNotIn("불일치", res.values(), res)

    # ------------------------------------------------------------------ item 7
    K3_MULTI = (
        "  ---------------------------------------------------------------\n"
        "  계              설명            흡착 에너지     비고\n"
        "                                  (eV)            \n"
        "  --------------- --------------- --------------- ---------------\n"
        "  물 이합체       결함 없는       -0.218          PBE-D3\n"
        "                  깨끗한 표면                     \n"
        "                  위의 물 분자 두                 \n"
        "                  개                              \n"
        "\n"
        "  결함 표면 CO    산소 빈자리     1.41            미수렴\n"
        "\n"
        "  水二聚体        清洁表面        -0.30           参考\n"
        "  ---------------------------------------------------------------\n")
    K3_GRID = (
        "+--------------+--------------+--------------+--------------+\n"
        "| 계           | 설명         | 흡착 에너지  | 비고         |\n"
        "|              |              | (eV)         |              |\n"
        "+==============+==============+==============+==============+\n"
        "| 물 이합체    | 결함 없는    | -0.218       | PBE-D3       |\n"
        "|              | 깨끗한 표면  |              |              |\n"
        "+--------------+--------------+--------------+--------------+\n"
        "| 결함 표면 CO | 산소 빈자리  | 1.41         | 미수렴       |\n"
        "+--------------+--------------+--------------+--------------+\n"
        "| 水二聚体     | 清洁表面     | -0.30        | 参考         |\n"
        "+--------------+--------------+--------------+--------------+\n")
    K4_SIMPLE = (
        "  계            상호작용 에너지 (eV)   흡착 에너지 (eV)\n"
        "  ----------- ---------------------- ------------------\n"
        "  물 이합체                   -0.218             -0.227\n"
        "  결함 표면                     1.41              -0.30\n")

    def test_item7_pandoc_tables_with_wide_cells(self):
        """pandoc 표는 화면 너비로 칸을 맞춘다. 한글·한자 칸이 있어도 같은 열을 읽는다."""
        for t in (self.K3_MULTI, self.K3_GRID):
            got, out, code = self.audit(self.C, [t], "md", strict=True)
            self.assertEqual({x["value"]: x["verdict"] for x in got[0]},
                             {"-0.218": "일치", "1.41": "사용 불가 값", "-0.30": "근거 없음"}, t)
            self.assertEqual(code, 1)
        # 열 머리가 값의 이름: 상호작용 열의 -0.218(장부는 흡착), 흡착 열의 -0.227(장부는 상호작용)
        self.assertEqual(self.by_value(self.C, self.K4_SIMPLE, "md"),
                         {"-0.218": "이름 틀림", "-0.227": "이름 틀림", "1.41": "사용 불가 값", "-0.30": "근거 없음"})

    def test_item7_ascii_tables_unchanged(self):
        t = ("  System        Interaction energy (eV)   Adsorption energy (eV)\n"
             "  ----------- ------------------------- ------------------------\n"
             "  dimer                          -0.227                   -0.218\n")
        self.assertEqual(self.by_value(self.C, t, "md"), {"-0.227": "일치", "-0.218": "일치"})

    # ------------------------------------------------------------------ 2차 검증 뒤 수정
    def test_r2_item1_condition_words_do_not_hide_energy(self):
        """피복률·전하·무게·거리·격자 상수 낱말이 조건(전치사구, 꾸밈말, '에서')일 뿐이면 단위 없는 에너지를 버리지 않는다."""
        tex = [
            "At 0.25 ML coverage the adsorption energy is 1.41, while at 0.5 ML it is $-0.218$ eV.",
            "The Boltzmann-weighted adsorption energy is 1.41 on the defective slab, while on the clean slab it is $-0.218$ eV.",
            "For the charged cell the adsorption energy is 1.41, whereas the neutral cell gives $-0.218$ eV.",
            "In the high-coverage limit the adsorption energy is 1.41, compared with $-0.218$ eV at low coverage.",
            "At full coverage the adsorption energy is 1.41, while at low coverage it is $-0.218$ eV.",
            "At the PBE lattice constant the adsorption energy is 1.41, while at the experimental one it is $-0.218$ eV.",
            "In the charged supercell the adsorption energy is 1.41; in the neutral one it is $-0.218$ eV.",
            "The adsorption energy at 0.25 ML coverage is 1.41, while at 0.5 ML it is $-0.218$ eV.",
            "The adsorption energy calculated at the experimental lattice constant is 1.41, "
            "compared with $-0.218$ eV at the PBE lattice constant.",
            "The adsorption energy is 1.41 at full coverage, while at low coverage it is $-0.218$ eV.",
            "The adsorption energy is 1.41 (full coverage), while it is $-0.218$ eV at low coverage.",
        ]
        md = ["흡착 에너지는 높은 피복률에서 1.41이고, 낮은 피복률에서는 -0.218 eV이다.",
              "전하를 띤 셀에서 흡착 에너지는 1.41이고, 중성 셀에서는 -0.218 eV이다.",
              "피복률이 높을 때 흡착 에너지는 1.41이고, 낮을 때는 -0.218 eV이다."]
        for texts, ext in ((tex, "tex"), (md, "md")):
            got, out, code = self.audit(self.C, texts, ext, strict=True)
            self.assertEqual(code, 1, out)
            for t, res in zip(texts, got):
                self.assertEqual({x["value"]: x["verdict"] for x in res}, {"1.41": "사용 불가 값", "-0.218": "일치"}, t)

    def test_r2_item1_dimensionless_head_still_skipped(self):
        """비율·분율·계수·전하가 숫자의 머리면(이름이 그 뒤 전치사구 안에 있거나 이름 바로 뒤에 붙으면) 여전히 빌리지도 알리지도 않는다."""
        tex = [
            "The fraction of the adsorption energy due to dispersion is 0.41, and the adsorption energy is $-0.218$ eV.",
            "The correlation coefficient between the adsorption energy and the d-band centre is 0.93, "
            "and the adsorption energy is $-0.218$ eV.",
            "The ratio between the interaction and adsorption energies is 0.62, and the adsorption energy is $-0.218$ eV.",
            "The interaction energy ratio is 0.62, and the interaction energy itself is $-0.227$ eV.",
            "In the adsorption energy calculations the Bader charge on O is 0.35, and the adsorption energy is $-0.218$ eV.",
            r"The H$_2$O molecule adsorbs 2.1 above the Fe site with an adsorption energy of $-0.218$ eV.",
        ]
        md = ["흡착 에너지의 비율은 0.62이며, 상호작용 에너지는 -0.227 eV이다.",
              "흡착 에너지 대비 전하 이동량은 0.12이고, 흡착 에너지는 -0.218 eV이다.",
              "흡착 에너지 계산에서 O의 바데르 전하는 0.35이고 흡착 에너지는 -0.218 eV이다."]
        for texts, ext in ((tex, "tex"), (md, "md")):
            got, out, code = self.audit(self.C, texts, ext, strict=True)
            self.assertNotIn(UNREAD, out, out)
            self.assertEqual(code, 0, out)
            for t, res in zip(texts, got):
                self.assertTrue(res and all(x["verdict"] == "일치" for x in res), f"{t!r}: {res}")

    def test_r2_item1_above_as_comparison(self):
        """'above the PBE-D3 value of V'처럼 값과 견주는 above는 여전히 알린다."""
        got, out, code = self.audit(self.C, ["Our PBE value of 1.41 is well above the PBE-D3 value of $-0.218$ eV."],
                                    strict=True)
        self.assertEqual(code, 1)
        self.assertTrue(any(x["value"] == "1.41" for x in got[0]) or "t0.tex" in self.unread_files(out), out)

    def test_r2_item3_korean_head_without_particle(self):
        """머리 이름에 은·는·이·가가 없어도 꾸밈 마디 뒤의 이름이 머리다. 주제어가 여럿이면 값에 가까운 것."""
        self.check(self.C, {
            "상호작용 에너지를 포함한 흡착 에너지로 -0.227 eV를 얻었다.": ["이름 틀림"],
            "상호작용 에너지를 포함한 흡착 에너지 -0.227 eV는 실험값과 맞는다.": ["이름 틀림"],
            "상호작용 에너지를 포함한 흡착 에너지를 계산하면 -0.227 eV이다.": ["이름 틀림"],
            "상호작용 에너지는 포함하지 않은 흡착 에너지는 -0.227 eV이다.": ["이름 틀림"],
            "상호작용 에너지는 계산하지 않았으나 흡착 에너지는 -0.227 eV이다.": ["이름 틀림"],
            "흡착 에너지는 계산하지 않았으나 상호작용 에너지는 -0.227 eV이다.": ["일치"],
            "흡착 에너지 계산에서 상호작용 에너지 -0.227 eV를 얻었다.": ["일치"],
            "-0.227 eV의 상호작용 에너지를 포함한 흡착 에너지가 계산되었다.": ["일치"],
            "-0.227 eV는 흡착 에너지보다 작은 상호작용 에너지이다.": ["확인 필요"],
            "-0.227 eV는 흡착 에너지가 아니라 상호작용 에너지이다.": ["일치"],
            "-0.227 eV는 상호작용 에너지가 아니라 흡착 에너지이다.": ["이름 틀림"]}, "md")

    def test_r2_item4_per_covers_value_list(self):
        """나눈 기준 하나가 값 목록 전체에 걸리면 모든 값이 확인 필요."""
        self.check(self.C, {
            "The interaction energies per molecule are $-0.227$ eV (dimer) and $-0.227$ eV (trimer).":
                ["확인 필요", "확인 필요"],
            "Per molecule, the interaction energy is $-0.227$ eV for the dimer and $-0.227$ eV for the trimer.":
                ["확인 필요", "확인 필요"],
            "The interaction energies per molecule are $-0.227$ eV (dimer), $-0.227$ eV (trimer), "
            "and $-0.227$ eV (tetramer).": ["확인 필요"] * 3,
            "The interaction energy per molecule is $-0.227$ eV, and the adsorption energy is $-0.218$ eV.":
                ["확인 필요", "일치"],
            "The interaction energy divided by the number of atoms is $-0.227$ eV.": ["확인 필요"]})
        self.check(self.C, {
            "분자당 흡착 에너지는 A 자리에서 -0.218 eV, B 자리에서 -0.218 eV이다.": ["확인 필요", "확인 필요"],
            "수소 결합당 상호작용 에너지는 -0.227 eV이다.": ["확인 필요"],
            "H2O당 상호작용 에너지는 -0.227 eV이다.": ["확인 필요"],
            "이온당 상호작용 에너지는 -0.227 eV이다.": ["확인 필요"],
            "단량체당 상호작용 에너지는 -0.227 eV이다.": ["확인 필요"],
            "결합 하나당 상호작용 에너지는 -0.227 eV이다.": ["확인 필요"],
            "단위 면적당 상호작용 에너지는 -0.227 eV이다.": ["확인 필요"],
            "분자당으로 환산한 상호작용 에너지는 -0.227 eV이다.": ["확인 필요"],
            "상호작용 에너지를 원자 수로 나누면 -0.227 eV이다.": ["확인 필요"]}, "md")

    def test_r2_item4_counted_per_is_not_normalisation(self):
        """수를 센 말에 딸린 'per X'('one molecule per unit cell'), 'per Boys and Bernardi', '셀당 물 분자 하나',
        '해당'은 값의 나눈 기준이 아니다."""
        self.check(self.C, {
            "At a coverage of one molecule per unit cell, the adsorption energy is $-0.218$ eV.": ["일치"],
            "A grid with 4 k-points per direction was used, and the interaction energy is $-0.227$ eV.": ["일치"],
            "With 2 water molecules per cell, the adsorption energy is $-0.218$ eV.": ["일치"],
            "The interaction energy, computed per Boys and Bernardi, is $-0.227$ eV.": ["일치"],
            r"The adsorption energy (one H$_2$O per $2\times2$ cell) is $-0.218$ eV.": ["일치"]})
        self.check(self.C, {
            "셀당 물 분자 하나를 놓았을 때 흡착 에너지는 -0.218 eV이다.": ["일치"],
            "단위 셀당 분자 하나를 흡착시켰고, 흡착 에너지는 -0.218 eV이다.": ["일치"],
            "해당 흡착 에너지는 -0.218 eV이다.": ["일치"]}, "md")

    def test_r2_item5_swapped_cutoffs_without_cutoff_word(self):
        """컷오프 낱말이 없어도 파동함수·밀도 마디의 컷오프 꼴 값은 그 종류로 대조한다(바뀐 짝은 불일치)."""
        self.check(self.Q, {
            "The wave functions were described with 400 Ry and the charge density with 50 Ry.": ["불일치", "불일치"],
            "The wave functions were represented using 400 Ry and the charge density using 50 Ry.": ["불일치", "불일치"],
            "For the wave functions we used 400 Ry, and for the charge density 50 Ry.": ["불일치", "불일치"],
            "The wave functions were described with 400.00 Ry and the charge density with 50.00 Ry.":
                ["불일치", "불일치"],
            "Wave functions: 400 Ry; density: 50 Ry.": ["불일치", "불일치"],
            "The wave functions were described with 50 Ry and the charge density with 400 Ry.": ["일치", "일치"]})
        self.check(self.Q, {"파동함수는 400 Ry, 전하 밀도는 50 Ry로 두었다.": ["불일치", "불일치"],
                            "파동함수에는 400 Ry, 전하 밀도에는 50 Ry를 썼다.": ["불일치", "불일치"]}, "md")
        self.check(self.C, {"The basis set was DZVP-MOLOPT and the electron density converged to give a total energy "
                            "of $-34.448288$ Ha.": ["일치"]})

    # ------------------------------------------------------------------ 속도
    def test_speed_8000_lines(self):
        """8000줄 원고도 몇 초 안에 끝난다."""
        lines = ["The adsorption energy is $1.41$ for A and $-0.218$ eV for B.", "",
                 "상호작용 에너지를 포함한 흡착 에너지는 -0.227 eV이다.", "",
                 "The interaction energy per atom is $-0.227$ eV, and the coverage is 0.25.", ""] * 1334
        p = self.d / "big.tex"
        p.write_text("\n".join(lines[:8000]), encoding="utf-8")
        t0 = time.time()
        run("audit", self.C, p, "-o", self.d / "big.json")
        self.assertLess(time.time() - t0, 10)


if __name__ == "__main__":
    unittest.main()
