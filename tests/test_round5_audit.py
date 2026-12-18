"""원고 대조 5차 수정(2026-12-19)의 회귀 시험. 실행: python3 -m unittest tests/test_round5_audit.py

A1 한글 이음 어미에서 마디를 끊고, 'X가 아닌 Y이다'와 'X가 V인'(값의 주어)을 읽는다.
A2 kJ/mol·kcal/mol에서 'per molecule'은 'per mole'이 아니다.
A3 값 앞의 나눈 기준은 일치만 확인 필요로 낮추고, 값의 마디·값을 부르는 이름 쪽에서만 찾는다. 수를 센 말과 관용구는 뺀다.
A4 글자 수로 칸을 맞춘 한글 표도 읽고, 어느 모양에도 맞지 않는 행은 읽지 못한 줄로 알린다.
3차 검증 뒤: 'Y가 [형용사 관형형] V'의 주어, and로 이어진 앞 구의 나눈 기준, 열 줄을 넘친 한글 행 이름의 숫자(읽지 못한 줄).
2차 검증 뒤: 값 앞 이음 어미와 주제('X는 Y가 A고 Z가 B해서 V'), 쉼표 앞 구의 나눈 기준('Per molecule, we find ...'),
'per step atom', 두 모양에 다 맞는 표 행(칸 글이 열 끝에 붙는 쪽, 정하지 못하면 읽지 못한 줄), 열 사이로 넘친 행 이름."""
import sys
import unittest
from pathlib import Path
from unicodedata import east_asian_width

sys.path.insert(0, str(Path(__file__).parent))
import test_round4_audit as r4  # noqa: E402  (Round4를 이 모듈 이름 공간에 두지 않아 그 시험을 다시 돌리지 않는다)

UNREAD = r4.UNREAD
F, OK, NAME, BAD, NONE = "확인 필요", "일치", "이름 틀림", "사용 불가 값", "근거 없음"


def dpad(s, n):
    """화면 너비로 채운다(pandoc). 한글·한자는 두 칸."""
    return s + " " * (n - sum(2 if east_asian_width(c) in "WF" else 1 for c in s))


def cpad(s, n):
    """글자 수로 채운다(str.ljust, wcwidth 없는 tabulate, 손으로 쓴 표)."""
    return s.ljust(n)


def grid(rows, widths, pads):
    """격자 표. pads는 줄마다 채우는 함수(머리 줄, 행들 차례)."""
    border = "+" + "+".join("-" * (w + 2) for w in widths) + "+"
    line = lambda cells, pad: "| " + " | ".join(pad(c, w) for c, w in zip(cells, widths)) + " |"
    out = [border, line(rows[0], pads[0]), border.replace("-", "=")]
    for r, pad in zip(rows[1:], pads[1:]):
        out += [line(r, pad), border]
    return "\n".join(out) + "\n"


def simple(rows, widths, pad, multi=False):
    """단순 표(multi면 위아래 줄이 있고 행 사이가 빈 줄인 여러 줄 표)."""
    line = lambda cells: "  ".join(pad(c, w) for c, w in zip(cells, widths))
    rule = "  ".join("-" * w for w in widths)
    full = "-" * len(rule)
    body = [line(r) for r in rows[1:]]
    if multi:
        return "\n".join([full, line(rows[0]), rule] + "\n\n".join(body).split("\n") + [full]) + "\n\n"
    return "\n".join([line(rows[0]), rule] + body) + "\n\n"


KO = [["구조", "흡착 에너지 (eV)", "비고"], ["물 이합체", "-0.218", "수렴"], ["결함 표면 일산화탄소", "1.41", "미수렴"]]
WANT = {"-0.218": OK, "1.41": BAD}


class Round5(unittest.TestCase):
    setUpClass = classmethod(r4.Round4.setUpClass.__func__)
    tearDownClass = classmethod(r4.Round4.tearDownClass.__func__)
    audit, unread_files, check, by_value = r4.Round4.audit, r4.Round4.unread_files, r4.Round4.check, r4.Round4.by_value
    n = 0

    # ------------------------------------------------------------------ A1
    def test_a1_korean_connective_ends_clause(self):
        """-고·-며·-으나·-는데·-어서·-면서에서 마디가 끝난다. 앞 마디의 은·는 이름보다 값의 'X가 V'가 먼저다."""
        self.check(self.C, {
            "상호작용 에너지는 계산하지 않았고 흡착 에너지가 -0.227 eV이다.": [NAME],
            "상호작용 에너지는 다음 절에서 다루며 흡착 에너지가 -0.227 eV이다.": [NAME],
            "상호작용 에너지는 구하지 않았으나 흡착 에너지가 -0.227 eV이다.": [NAME],
            "상호작용 에너지는 표면마다 다른데 흡착 에너지가 -0.227 eV이다.": [NAME],
            "흡착 에너지는 계산하지 않았고 상호작용 에너지가 -0.227 eV이다.": [OK],
            "흡착 에너지는 다음 절에서 다루며 상호작용 에너지가 -0.227 eV이다.": [OK],
            "흡착 에너지는 구하지 않았으나 상호작용 에너지가 -0.227 eV이다.": [OK],
            "흡착 에너지는 표면마다 다른데 상호작용 에너지가 -0.227 eV이다.": [OK],
            "흡착 에너지는 결함 표면에서 계산하면서 상호작용 에너지가 -0.227 eV로 나왔다.": [OK],
            "상호작용 에너지는 흡착 에너지보다 커서 -0.218 eV에 이른다.": [NAME],
            "흡착 에너지는 상호작용 에너지보다 커서 -0.218 eV에 이른다.": [OK],
            "흡착 에너지는 계산하지 않았고 상호작용 에너지는 표면마다 다른데 -0.227 eV이다.": [OK],
            "상호작용 에너지는 계산하지 않았고 흡착 에너지는 표면마다 다른데 -0.227 eV이다.": [NAME],
            "결함 표면에서 흡착 에너지는 -0.218 eV이고 상호작용 에너지는 -0.227 eV이다.": [OK, OK]}, "md")

    def test_a1_negated_name_and_copula(self):
        """'V는 X가 아닌 Y이다': 부정한 X는 이름이 아니고, 이다 앞 마지막 이름이 술어다."""
        self.check(self.C, {
            "-0.227 eV는 상호작용 에너지가 아닌 흡착 에너지이다.": [NAME],
            "-0.227 eV는 흡착 에너지가 아닌 상호작용 에너지이다.": [OK],
            "-0.227 eV는 상호작용 에너지가 큰 흡착 에너지이다.": [NAME],
            "-0.227 eV는 흡착 에너지가 큰 상호작용 에너지이다.": [OK],
            "-0.227 eV는 흡착 에너지가 아니라 상호작용 에너지이다.": [OK]}, "md")

    def test_a1_subject_of_relative_clause(self):
        """'X는 Y가 V인 구조에서': 값 바로 앞의 'Y가'가 값의 이름이다. 'X와 Y가 V로'는 어느 쪽인지 모른다."""
        self.check(self.C, {
            "상호작용 에너지는 흡착 에너지가 -0.227 eV인 구조에서 가장 낮다.": [NAME],
            "흡착 에너지는 상호작용 에너지가 -0.227 eV인 구조에서 가장 낮다.": [OK],
            "상호작용 에너지는 흡착 에너지가 약 -0.227 eV일 때 가장 낮다.": [NAME],
            "흡착 에너지와 상호작용 에너지가 -0.227 eV로 같다.": [F]}, "md")

    def test_a1_adverbial_clause_is_not_subject(self):
        """쉼표로 묶은 'Y와 마찬가지로', 'Y를 포함하여'는 주어 마디가 아니다."""
        self.check(self.C, {
            "흡착 에너지는, 상호작용 에너지와 마찬가지로, -0.227 eV이다.": [NAME],
            "흡착 에너지는, 상호작용 에너지를 포함하여, -0.218 eV이다.": [OK],
            "상호작용 에너지는, 흡착 에너지를 포함하여, -0.218 eV이다.": [NAME],
            "흡착 에너지는 계산하지 않았고, 상호작용 에너지는 -0.227 eV이다.": [OK]}, "md")

    def test_a1_english_unchanged(self):
        self.check(self.C, {
            "The interaction energy was not computed, and the adsorption energy is $-0.227$ eV.": [NAME],
            "The adsorption energy was not computed, and the interaction energy is $-0.227$ eV.": [OK],
            "The value $-0.227$ eV is the interaction energy, not the adsorption energy.": [OK],
            "The interaction energy, unlike the adsorption energy, is $-0.227$ eV.": [OK]})

    # ------------------------------------------------------------------ A2
    def test_a2_per_molecule_with_kj_mol(self):
        """kJ/mol·kcal/mol 값 앞의 'per molecule'은 나눈 기준이다. 'per mol(e)'만 뺀다."""
        self.check(self.C, {
            "The interaction energy per water molecule is $-21.9$ kJ/mol.": [F],
            "The interaction energy per molecule amounts to $-21.9$ kJ/mol.": [F],
            "Per molecule, the interaction energy is $-21.9$ kJ mol$^{-1}$.": [F],
            "The interaction energy per water molecule is $-5.24$ kcal/mol.": [F],
            "The interaction energy per mole of dimer is $-21.9$ kJ mol$^{-1}$.": [OK],
            "The interaction energy per mol of dimer is $-21.9$ kJ/mol.": [OK],
            "The interaction energy is $-5.24$ kcal/mol.": [OK]})

    # ------------------------------------------------------------------ A3
    def test_a3_per_does_not_mask_verdicts(self):
        """나눈 기준은 일치만 확인 필요로 낮춘다. 사용 불가 값·이름 틀림·근거 없음은 그대로 두고 이유만 붙인다."""
        got, out, code = self.audit(self.C, ["Per molecule, the adsorption energy is $1.41$ eV."], strict=True)
        self.assertEqual([x["verdict"] for x in got[0]], [BAD])
        self.assertIn("사용 불가", got[0][0]["detail"])
        self.assertIn("Per molecule", got[0][0]["detail"])
        self.assertEqual(code, 1)
        self.check(self.C, {
            "The adsorption energy per atom is $-0.227$ eV.": [NAME],
            "The interaction energy per atom is $-0.5$ eV.": ["근거 없음"],
            "The interaction energies per molecule are $-0.227$ eV (dimer) and $-0.218$ eV (trimer).": [F, NAME],
            "The number of water molecules per cell was increased to four, giving an interaction energy of "
            "$-0.218$ eV.": [NAME]})
        self.check(self.C, {"분자당 상호작용 에너지는 이량체에서 -0.227 eV, 삼량체에서 -0.218 eV이다.": [F, NAME]}, "md")

    def test_a3_per_in_other_clause_is_ignored(self):
        """다른 마디의 'per X'는 값의 나눈 기준이 아니다."""
        texts = ["One oxygen vacancy per supercell was created, and the adsorption energy is 1.41 eV.",
                 "One vacancy per supercell was created, and the adsorption energy is 1.41 eV.",
                 "A single vacancy per supercell was created, and the adsorption energy is 1.41 eV.",
                 "Grimme's D3 correction, as implemented per default in CP2K, gives an adsorption energy of 1.41 eV.",
                 "The cost per SCF cycle was low, and the adsorption energy is 1.41 eV."]
        got, out, code = self.audit(self.C, texts, strict=True)
        self.assertEqual(code, 1)
        for t, res in zip(texts, got):
            self.assertEqual([x["verdict"] for x in res], [BAD], t)
            self.assertNotIn("나눈 기준", res[0]["detail"], t)
        self.check(self.C, {
            "The dimer sits in a box with 10 \\AA{} of vacuum per side, and the interaction energy is $-0.227$ eV.": [OK],
            "One oxygen vacancy per supercell was created, and the interaction energy is $-0.227$ eV.": [OK],
            "The number of water molecules per cell was increased to four, giving an interaction energy of "
            "$-0.227$ eV.": [OK],
            "The cost per SCF cycle was low, and the interaction energy is $-0.227$ eV.": [OK],
            "We used 4 cores per node and the interaction energy is $-0.227$ eV.": [OK],
            "With two molecules per cell, the interaction energy is $-0.227$ eV.": [OK]})
        self.check(self.C, {"분자당 흡착 에너지는 계산하지 않았고 상호작용 에너지는 -0.227 eV이다.": [OK],
                            "셀당 물 분자 두 개를 놓고 상호작용 에너지는 -0.227 eV이다.": [OK]}, "md")

    def test_a3_per_attached_to_the_name_still_flagged(self):
        """값의 마디나 값을 부르는 이름 쪽(앞의 쉼표 구, 이름 없는 한글 앞 마디, 에너지 전체를 말하는 앞 마디)에 쓴
        나눈 기준은 여전히 확인 필요."""
        self.check(self.C, {
            "The interaction energy per atom is $-0.227$ eV.": [F],
            "The per-atom interaction energy is $-0.227$ eV.": [F],
            "The interaction energy, normalised per atom, is $-0.227$ eV.": [F],
            "Per molecule, the interaction energy is $-0.227$ eV.": [F],
            "The interaction energy is, per molecule, $-0.227$ eV.": [F],
            "The interaction energy, which is computed per molecule, is $-0.227$ eV.": [F],
            "For two molecules per cell, the interaction energy per molecule is $-0.227$ eV.": [F],
            "All energies are given per atom, and the interaction energy is $-0.227$ eV.": [F]})
        self.check(self.C, {"원자당으로 환산하면 상호작용 에너지는 -0.227 eV이다.": [F],
                            "분자 수로 나누고 평균하면 상호작용 에너지는 -0.227 eV이다.": [F],
                            "상호작용 에너지를 원자 수로 나누면 -0.227 eV이다.": [F]}, "md")

    # ------------------------------------------------------------------ A4
    def table_ok(self, t):
        got, out, code = self.audit(self.C, [t], "md", strict=True)
        self.assertEqual({x["value"]: x["verdict"] for x in got[0]}, WANT, t)
        self.assertNotIn(UNREAD, out, t)
        self.assertEqual(code, 1)

    def test_a4_tables_padded_by_characters(self):
        """글자 수로 칸을 맞춘 한글 격자·단순·여러 줄 표도 값을 읽는다."""
        self.table_ok(grid([r[:2] for r in KO], [11, 11], [cpad] * 3))
        self.table_ok(simple(KO, [11, 11, 3], cpad))
        self.table_ok(simple(KO, [11, 11, 3], cpad, multi=True))

    def test_a4_tables_padded_by_display_width(self):
        """pandoc처럼 화면 너비로 맞춘 표는 그대로 읽는다. 머리와 행의 맞춘 방식이 달라도 줄마다 맞는 쪽을 쓴다."""
        self.table_ok(grid([r[:2] for r in KO], [21, 19], [dpad] * 3))
        self.table_ok(simple(KO, [21, 19, 6], dpad))
        self.table_ok(simple(KO, [21, 19, 6], dpad, multi=True))
        self.table_ok(grid([r[:2] for r in KO], [21, 19], [dpad, cpad, dpad]))
        zh = [["系", "E_ads (eV)"], ["水二聚体", "-0.218"], ["缺陷表面CO", "1.41"]]
        self.table_ok(simple(zh, [30, 30], dpad, multi=True))
        self.table_ok(simple(zh, [12, 10], cpad))

    def test_a4_rows_that_fit_neither_are_unread(self):
        """행의 '|'가 테두리 '+' 열에 없거나 열 사이 빈칸에 글이 있으면(어느 쪽으로 맞춰도) 그 행을 읽지 못한 줄로 알린다."""
        ragged = grid([r[:2] for r in KO], [11, 11], [cpad] * 3).replace("| 1.41        |", "| 1.41 |")
        overlap = simple(KO, [11, 11, 3], cpad).replace("결함 표면 일산화탄소  1.41", "결함 표면 일산화탄소 위 1.41")
        badhead = grid([r[:2] for r in KO], [11, 11], [cpad] * 3).replace("| 구조          |", "| 구조 |")
        for t, want in ((ragged, {"-0.218": OK}), (overlap, {"-0.218": OK}), (badhead, {})):
            got, out, code = self.audit(self.C, [t], "md", strict=True)
            self.assertEqual({x["value"]: x["verdict"] for x in got[0]}, want, t)
            self.assertIn("t0.md", self.unread_files(out), t)
            self.assertEqual(code, 1)

    # ------------------------------------------------------------------ 2차 검증 뒤(2026-12-19)
    def test_r2_korean_topic_reaches_main_predicate(self):
        """'X는 Y가 A고 Z가 B해서 V이다': 값 앞 이음 어미('작아서', '작아')도 마디 끝이고, 주제 X가 V의 주어다.
        주제 마디가 제 술어로 닫혔고('X는 계산하지 않았고') 뒤에 다른 주어가 있으면 어느 쪽인지 모른다. 주제가 앞 값으로
        끝났으면('X는 V1이고 Y가 커서 V2') 뒤 주어가 V2의 주어다. '-면'은 값의 마디다."""
        self.check(self.C, {
            "흡착 에너지는 변형 에너지가 크고 상호작용 에너지가 작아서 -0.227 eV이다.": [NAME],
            "흡착 에너지는 변형 에너지가 작고 상호작용 에너지가 커서 -0.227 eV에 이른다.": [NAME],
            "흡착 에너지는 결합이 짧고 상호작용 에너지가 커서 -0.227 eV이다.": [NAME],
            "흡착 에너지는 표면이 평평하며 상호작용 에너지가 작아 -0.227 eV이다.": [NAME],
            "흡착 에너지는 변형 에너지가 크지만 상호작용 에너지가 더 커서 -0.227 eV이다.": [NAME],
            "흡착 에너지는 상호작용 에너지가 크고 변형 에너지가 작아서 -0.218 eV이다.": [OK],
            "상호작용 에너지는 변형 에너지가 크고 흡착 에너지가 작아서 -0.227 eV이다.": [OK],
            "흡착 에너지는 계산하지 않았고 상호작용 에너지가 커서 -0.227 eV이다.": [F],
            "흡착 에너지를 구하고 나서 상호작용 에너지를 계산하면 -0.227 eV이다.": [OK],
            "흡착 에너지는 따로 구했고, 이합체의 상호작용 에너지를 계산하면 -0.227 eV이다.": [OK],
            "상호작용 에너지는 표 3에 실었으나 흡착 에너지가 -0.227 eV임은 본문에 적는다.": [NAME],
            "흡착 에너지는 PBE-D3로 계산했고 -0.218 eV이다.": [OK],
            "흡착 에너지는 -0.218 eV이고 상호작용 에너지가 커서 -0.227 eV이다.": [OK, OK],
            "흡착 에너지는 표면이 평평해서 -0.218 eV이고 상호작용 에너지가 커서 -0.227 eV이다.": [OK, OK]}, "md")

    def test_r2_per_lead_phrase_before_other_head(self):
        """쉼표로 붙은 앞 구의 나눈 기준은 값의 마디가 이름으로 시작하지 않아도 본다. 다른 이름의 마디는 넘지 않는다."""
        self.check(self.C, {
            "Per molecule, the BSSE-corrected interaction energy is $-0.227$ eV.": [F],
            "Normalised per atom, the water--surface interaction energy is $-0.227$ eV.": [F],
            "Per molecule, we find an interaction energy of $-0.227$ eV.": [F],
            "When normalised per atom, the calculations give an interaction energy of $-0.227$ eV.": [F],
            "Expressed per molecule, our calculations yield an interaction energy of $-0.227$ eV.": [F],
            "On a per-atom basis, we obtain an interaction energy of $-0.227$ eV.": [F],
            "Per molecule, we find an adsorption energy of 1.41 eV.": [BAD],
            "While the adsorption energy per atom is small, the interaction energy is $-0.227$ eV.": [OK],
            "One oxygen vacancy per supercell was created, and the interaction energy is $-0.227$ eV.": [OK],
            "The interaction energy per step atom is $-0.227$ eV.": [F],
            "The interaction energy per step site is $-0.227$ eV.": [F],
            "The cost per SCF step is small, and the interaction energy is $-0.227$ eV.": [OK],
            "We performed 100 steps per run; the interaction energy is $-0.227$ eV.": [OK]})
        self.check(self.C, {
            "분자당으로 환산하면, 상호작용 에너지는 -0.227 eV이다.": [F],
            "분자당으로 환산하여 상호작용 에너지는 -0.227 eV이다.": [F],
            "분자당으로 환산하면 우리 계산의 상호작용 에너지는 -0.227 eV이다.": [F],
            "물 분자당으로 보면, 상호작용 에너지는 -0.227 eV이다.": [F],
            "원자당 흡착 에너지는 작고 상호작용 에너지는 -0.227 eV이다.": [OK],
            "셀당 물 분자 두 개를 넣었고, 상호작용 에너지는 -0.227 eV이다.": [OK]}, "md")

    def test_r2_table_row_fitting_both_layouts(self):
        """두 모양에 다 맞는 행은 칸 글이 열 끝·가운데에 붙는 쪽으로 읽는다(영어 머리 + 글자 수로 맞춘 한글 행).
        표의 줄들이 어느 쪽인지 알려 주지 못하면 읽지 못한 줄로 알린다."""
        rows = [["CO on Ni(111), top site", "-0.218", ""], ["결함 표면 일산화탄소", "-0.227", ""]]
        head = ["Structure", "E_ads (eV)", "E_int (eV)"]
        w = [23, 12, 12]
        line = lambda cells, pad: "  ".join((pad(c, n) if j == 0 else c.rjust(n)) for j, (c, n) in enumerate(zip(cells, w)))
        for pad, want in ((cpad, {"-0.218": OK, "-0.227": NAME}), (dpad, {"-0.218": OK, "-0.227": OK})):
            t = "\n".join([line(head, cpad), "  ".join("-" * n for n in w)] + [line(r, pad).rstrip() for r in rows]) + "\n\n"
            if pad is dpad:                                     # E_int 열에 둔 값(화면 너비로 맞춤)
                t = t.replace(line(rows[1], dpad).rstrip(), dpad(rows[1][0], 23) + "  " + " " * 12 + "  " + "-0.227".rjust(12))
            got, out, code = self.audit(self.C, [t], "md", strict=True)
            self.assertEqual({x["value"]: x["verdict"] for x in got[0]}, want, t)
            self.assertNotIn(UNREAD, out, t)
        tie = ("Structure                 Interaction energy (eV)   E_ads (eV)\n"
               "-----------------------   -----------------------   ----------\n"
               "결함 표면 일산화탄소" + " " * 32 + "-0.227\n"
               "CO on Ni(111), top site                    -0.218\n\n")
        got, out, code = self.audit(self.C, [tie], "md", strict=True)
        self.assertEqual({x["value"]: x["verdict"] for x in got[0]}, {"-0.218": NAME}, tie)
        self.assertIn("t0.md", self.unread_files(out))
        self.assertEqual(code, 1)

    def test_r2_label_overflowing_into_gap(self):
        """앞 칸 글이 열 사이로 넘쳤어도 다음 열 앞에 빈칸이 남으면 행을 읽는다. 빈칸이 없으면 읽지 못한 줄."""
        t = ("Structure   E_ads (eV)   E_int (eV)\n"
             "---------   ----------   ----------\n"
             "물 이합체          -0.218       -0.227\n"
             "결함 표면 일산화탄소  1.41\n\n")
        self.assertEqual(self.by_value(self.C, t, "md"), {"-0.218": OK, "-0.227": OK, "1.41": BAD})
        full = ("구조          흡착 에너지 (eV)\n"
                "----------  -----------\n"
                "물 이합체        -0.218\n"
                "결함 표면 일산화탄소의 흡착 1.41\n\n")
        got, out, code = self.audit(self.C, [full], "md", strict=True)
        self.assertEqual({x["value"]: x["verdict"] for x in got[0]}, {"-0.218": OK})
        self.assertIn("t0.md", self.unread_files(out))

    def test_a4_ascii_tables_unchanged(self):
        """두 칸 글자가 없는 표는 모양을 따지지 않는다(열 사이로 넘친 머리, 칸 안의 '|')."""
        t = ("System        Adsorption energy (eV)\n"
             "-----------  -----------\n"
             "water dimer   -0.218\n"
             "defect CO     1.41\n\n")
        self.table_ok(t)
        g = grid([["System", "E_ads (eV)"], ["water dimer", "-0.218"], ["defect CO", "1.41"]], [11, 11], [cpad] * 3)
        self.table_ok(g)

    # ------------------------------------------------------------------ 3차 검증 뒤(2026-12-19)
    def test_r3_korean_subject_before_a_modifier(self):
        """'Y가 [꾸밈말] V'에서 V는 Y의 값이다. 앞에 다른 주제('X는')가 있으면 그 주제와 Y 사이에 주제의 값이 있을 때만
        그렇다. 이음 어미로 닫혀 보여도('X는 부록에 정리했고, Y가 가장 낮은 V'), 주제 마디 안에 다른 주어가 있어도
        ('X는 물이 두 개일 때 구했으며 Y가'), 같은 마디에 주제가 있어도('X는 Y가 가장 낮은 V인 구조에서') 어느 쪽인지 정하지
        않는다. 이음 어미('작아서')면 전처럼 주제의 값이다."""
        self.check(self.C, {
            "상호작용 에너지는 물이 두 개일 때 구했으며 흡착 에너지가 그보다 작은 -0.227 eV였다.": [F],
            "흡착 에너지는 물이 두 개일 때 구했으며 상호작용 에너지가 그보다 작은 -0.227 eV였다.": [F],
            "흡착 에너지는 부록에 정리했고, 상호작용 에너지가 가장 낮은 -0.227 eV이다.": [F],
            "상호작용 에너지는 부록에 정리했고, 흡착 에너지가 가장 낮은 -0.227 eV이다.": [F],
            "상호작용 에너지는 두 물 분자가 가까워질수록 커지며, 흡착 에너지가 이보다 약간 작은 -0.227 eV이다.": [F],
            "상호작용 에너지는 BSSE 보정에 민감하며, 흡착 에너지가 이보다 약간 작은 -0.227 eV이다.": [F],
            "상호작용 에너지는 흡착 에너지가 가장 낮은 -0.227 eV인 구조에서 최소이다.": [F],
            "흡착 에너지는 변형 에너지가 크고 상호작용 에너지가 작아서 -0.227 eV이다.": [NAME],
        }, "md")

    def test_r3_per_lead_joined_by_and(self):
        """주어 없는 앞 구가 and로 이어져도 그 안의 나눈 기준을 본다. 주어가 있는 다른 마디의 'per'는 보지 않는다."""
        self.check(self.C, {
            "Normalised per molecule and corrected for BSSE, the interaction energy is $-0.227$ eV.": [F],
            "Per molecule and with BSSE correction, the interaction energy is $-0.227$ eV.": [F],
            "Averaged over three configurations and normalised per molecule, the interaction energy is $-0.227$ eV.": [F],
            "Dividing by the number of molecules and correcting for BSSE gives an interaction energy of $-0.227$ eV.": [F],
            "We divide by the number of water molecules and obtain an interaction energy of $-0.227$ eV.": [F],
            "One oxygen vacancy per supercell was created, and the adsorption energy is 1.41 eV.": [BAD],
            "The model contains one water molecule per unit cell and the interaction energy is $-0.227$ eV.": [OK],
        })

    def test_r3_overflowing_label_keeps_its_number(self):
        """화면 너비로 맞춘 손으로 쓴 단순 표에서 한글 행 이름이 열 줄보다 길어 숫자가 행 이름 칸에 합쳐지면, 그 행을 버리지 않고
        읽지 못한 줄로 알린다(다른 방식은 모양이 맞지 않아 쓰지 않는다)."""
        t = ("구조            흡착 에너지 (eV)  비고\n--------------  ----------------  ------\n"
             "물 이합체       -0.218            수렴\n결함이 있는 표면 1.41             미수렴\n\n")
        got, out, code = self.audit(self.C, [t], "md", strict=True)
        self.assertEqual({x["value"]: x["verdict"] for x in got[0]}, {"-0.218": OK}, t)
        self.assertIn("t0.md", self.unread_files(out), t)
        self.assertEqual(code, 1)

    def test_r3_notes_with_decimals_keep_their_column(self):
        """비고 칸에 한글과 소수가 함께 있어도('수렴 0.01') 값을 옆 열로 옮기지 않는다(pandoc 표)."""
        t = ("  구조         상호작용 에너지 (eV)   비고\n  ------------ ---------------------- --------------\n"
             "  물 이합체    -0.218                 수렴 0.01\n  결함 표면    1.41                   힘 0.02 Å 미만\n\n")
        got, out, code = self.audit(self.C, [t], "md", strict=True)
        self.assertEqual({x["value"]: x["verdict"] for x in got[0]}, {"-0.218": NAME, "1.41": BAD}, t)

    def test_r4_korean_topic_cut_by_a_bare_comma(self):
        """제 술어로 닫히지 않은 주제('X는 Ni(111) 표면에서,', 'X는,', 'X는 표면 위에서', 'X는 세 구조 가운데,', 'X는 …하면',
        'X는 W가 작고')가 앞에 있으면 어느 쪽인지 정하지 않는다. 'Y가 가장 작은 V의 X′'도 그렇다. 이음 어미로 닫힌
        마디('민감하고,')는 전처럼 Y."""
        self.check(self.C, {
            "상호작용 에너지는 Ni(111) 표면에서, 흡착 에너지가 가장 낮은 -0.227 eV였다.": [F],
            "흡착 에너지는 Ni(111) 표면에서, 상호작용 에너지가 가장 낮은 -0.227 eV였다.": [F],
            "상호작용 에너지는, 흡착 에너지가 가장 낮은 -0.227 eV였다.": [F],
            "상호작용 에너지는 Pt 표면 위에서 흡착 에너지가 가장 낮은 -0.227 eV였다.": [F],
            "상호작용 에너지는 세 구조 가운데, 흡착 에너지가 가장 낮은 -0.227 eV였다.": [F],
            "상호작용 에너지는 BSSE 보정을 하면 흡착 에너지가 가장 큰 -0.227 eV였다.": [F],
            "상호작용 에너지는 계산을 통해서 흡착 에너지가 가장 낮은 -0.227 eV였다.": [F],
            "흡착 에너지는 변형 에너지가 작고 상호작용 에너지가 큰 -0.218 eV였다.": [F],
            "상호작용 에너지는 크지만, 흡착 에너지가 가장 작은 -0.218 eV의 상호작용 에너지를 얻었다.": [F],
            "상호작용 에너지는 BSSE 보정에 민감하고, 흡착 에너지가 그와 비슷한 -0.227 eV였다.": [F],
        }, "md")

    def test_r5_korean_topic_open_through_modifiers(self):
        """주제 마디 안의 다른 주어(괄호 기호·Δ·아래 첨자·'도'), 꾸밈말 안의 이음 어미('보정하고 … 더한 조건에서',
        '고정하면서'), 토씨 같은 동사('사용해서', '제외하고', '안정하다고 알려진'), 값 뒤의 다른 이름('V 수준의 X′')은
        어느 쪽인지 정하지 않는다. 이음 어미로 닫혀 보이는 주제('작았고,', '민감한 반면', '…에 있고', '다음과 같았다:')도
        그렇다. 주제가 제 값을 가졌으면('X는 V1이며', 'X는 V1로,') Y다. 마디에 자유 에너지가 있으면 전처럼 자유 에너지로
        읽고, 값 뒤에서 견주는 이름('V로 X′와 비슷했다')은 값의 이름이 아니다."""
        self.check(self.C, {
            "흡착 에너지는 변형 에너지(E_def)가 작고 상호작용 에너지가 가장 큰 -0.227 eV였다.": [F],
            "흡착 에너지는 ΔE_def가 작고 상호작용 에너지가 가장 큰 -0.227 eV였다.": [F],
            "흡착 에너지는 변형 에너지도 작고 상호작용 에너지가 가장 큰 -0.227 eV였다.": [F],
            "흡착 에너지는 PBE-D3를 사용해서 최적화한 구조 가운데 상호작용 에너지가 가장 큰 -0.227 eV였다.": [F],
            "흡착 에너지는 hollow 자리를 제외하고 상호작용 에너지가 가장 큰 -0.227 eV였다.": [F],
            "흡착 에너지는 선행 연구에서 가장 안정하다고 알려진 top 자리에서 상호작용 에너지가 가장 큰 -0.227 eV였다.": [F],
            "흡착 에너지는 BSSE를 보정하고 영점 에너지를 더한 조건에서 상호작용 에너지가 가장 큰 -0.227 eV였다.": [F],
            "흡착 에너지는 아래 두 층을 고정하면서 최적화한 구조 가운데 상호작용 에너지가 가장 큰 -0.227 eV였다.": [F],
            "흡착 에너지는 자리마다, 상호작용 에너지가 가장 큰 -0.227 eV였다.": [F],
            "흡착 에너지는 그 반면 상호작용 에너지가 가장 큰 -0.227 eV였다.": [F],
            "변형 에너지는 세 자리 모두 작았고, 상호작용 에너지가 가장 큰 -0.227 eV 수준의 흡착 에너지를 보였다.": [F],
            "변형 에너지는 세 자리 모두 작았고, 상호작용 에너지가 가장 큰 -0.227 eV의 CO 흡착 에너지를 보였다.": [F],
            "흡착 에너지는 BSSE에 민감한 반면, 상호작용 에너지가 가장 작은 -0.227 eV였다.": [F],
            "흡착 에너지는 세 자리 모두 작았고, 상호작용 에너지가 가장 작은 -0.218 eV였다.": [F],
            "흡착 에너지는 Pt 원자 바로 위에 있고 두 수소가 위를 향한 배치에서 상호작용 에너지가 가장 큰 -0.227 eV였다.": [F],
            "흡착 에너지는 선행 연구에서 제안되었으나 아직 확인되지 않은 bridge 배치에서 상호작용 에너지가 가장 큰 -0.227 eV였다.": [F],
            "흡착 에너지는 전하 이동은 크지 않았고, 상호작용 에너지가 가장 큰 -0.227 eV였다.": [F],
            "물 분자의 흡착 에너지는 세 자리에서 다음과 같았다: 상호작용 에너지가 가장 큰 -0.227 eV(top), -0.20 eV(bridge).": [F, NONE],
            "흡착 에너지는 -0.218 eV이고 상호작용 에너지가 가장 작은 -0.227 eV였다.": [OK, OK],
            "흡착 에너지는 -0.218 eV로, 상호작용 에너지가 이보다 약간 작은 -0.227 eV였다.": [OK, OK],
            "자유 에너지 보정을 더한 흡착 에너지가 가장 낮은 -0.218 eV였다.": [NAME],
            "변형 에너지는 세 자리 모두 작았고, 흡착 에너지가 가장 큰 -0.218 eV(Fig. 3b)의 상호작용 에너지를 보였다.": [F],
            "흡착 에너지가 가장 큰 -0.227 eV로 세 자리 가운데 최고 수준의 상호작용 에너지를 보였다.": [F],
            "흡착 에너지가 가장 큰 -0.218 eV로 상호작용 에너지와 비슷했다.": [OK],
            "흡착 에너지가 가장 큰 -0.227 eV로 상호작용 에너지와 비슷했다.": [NAME],
            "흡착 자유 에너지는 0.25 ML 덮임률에서 상호작용 에너지가 가장 낮은 -0.227 eV였다.": [NAME],
            "흡착 에너지와 변형 에너지는 0.25 ML 덮임률에서 상호작용 에너지가 가장 낮은 -0.227 eV였다.": [F],
            "흡착 에너지가 가장 낮은 -0.218 eV인 top 자리의 상호작용 에너지는 -0.30 eV였다.": [OK, NONE],
            "변형 에너지가 이보다 약간 작은 -0.227 eV를 상호작용 에너지로 보고했다.": [F],
            "흡착 에너지가 가장 낮은 −0.218 eV인 경우 상호작용 에너지는 −0.227 eV였다.": [OK, OK],
            "top 자리는 흡착 에너지가 가장 낮은 −0.218 eV인 반면 상호작용 에너지는 bridge 자리에서 가장 컸다.": [OK],
        }, "md")

    def test_r5_per_counts_stay_within_three_words(self):
        """수를 센 말과 per 사이는 세 낱말까지만 셈으로 본다. 네 낱말이면 나눈 기준일 수 있다('the average adsorption energy of
        the four water molecules simultaneously adsorbed per supercell', 'water on Pt(111) with water adsorbed per site')."""
        self.check(self.C, {
            "At full coverage, the adsorption energy of four molecules on the terrace per molecule is -0.218 eV.": [F],
            "The interaction energy of one water dimer on graphene per molecule is -0.227 eV.": [F],
            "When one water molecule is adsorbed per supercell, the adsorption energy is -0.218 eV.": [F],
            "When one molecule is adsorbed per supercell, the adsorption energy is -0.218 eV.": [OK],
            "For the 3×3 supercell with one molecule per cell, the adsorption energy is -0.218 eV.": [OK],
            "The average adsorption energy of the four water molecules simultaneously adsorbed per supercell is -0.218 eV.": [F],
            "The adsorption energy on Pt(111) with water adsorbed per site is -0.218 eV.": [F],
            "The interaction energy for one activation and two per molecule is -0.227 eV.": [F],
            "With one Li atom intercalated per formula unit, the adsorption energy is -0.218 eV.": [OK],
            "The adsorption energy of four Li atoms symmetrically adsorbed per Li is -0.218 eV.": [F]})

    def test_r4_per_count_with_a_placement_participle(self):
        """'one water molecule adsorbed per unit cell'처럼 놓인 꼴이 붙은 수를 센 말의 per는 나눈 기준이 아니다.
        'one dimer normalised per atom'은 나눈 기준이다."""
        self.check(self.C, {
            "With one water molecule adsorbed per unit cell, the adsorption energy is $-0.218$ eV.": [OK],
            "When one molecule is adsorbed per unit cell, the adsorption energy is $-0.218$ eV.": [OK],
            "For one dimer normalised per atom, the interaction energy is $-0.227$ eV.": [F]})

    def test_r4_strain_labels_padded_by_characters(self):
        """str.ljust로 맞춘 표의 행 이름이 소수로 끝나도('인장 변형률 1.5', '피복 0.5') 값은 제 열에서 읽고, 읽지 못한 줄도 없다."""
        rows = [["구조", "상호작용 에너지 (eV)", "흡착 에너지 (eV)", "비고"],
                ["일산화탄소 표면 피복 0.5", "-0.227", "", "수렴"],
                ["인장 변형률 1.5", "", "-0.218", "수렴"],
                ["압축 변형률 -1.0", "1.41", "", "미수렴"]]
        want = {"-0.227": OK, "-0.218": OK, "1.41": BAD}
        site = [["구조", "Site", "흡착 에너지 (eV)"], ["압축 변형률 -1.0", "top", "-0.218"], ["인장 변형률 1.0", "fcc", "—"]]
        t1 = "\n".join(" ".join(cpad(c, w) for c, w in zip(r, [16, 4, 11])) for r in site[:1]) + "\n" + \
            " ".join("-" * w for w in [16, 4, 11]) + "\n" + "\n".join(" ".join(cpad(c, w) for c, w in zip(r, [16, 4, 11]))
                                                            for r in site[1:]) + "\n\n"
        got, out, code = self.audit(self.C, [t1], "md", strict=True)     # 한 칸 띄운 표, 행 이름 뒤에 글 열('Site')
        self.assertEqual({x["value"]: x["verdict"] for x in got[0]}, {"-0.218": OK}, t1)
        self.assertNotIn(UNREAD, out, t1)
        for t in (simple(rows, [16, 14, 11, 3], cpad), simple(rows, [16, 14, 11, 3], cpad, multi=True)):
            got, out, code = self.audit(self.C, [t], "md", strict=True)
            self.assertEqual({x["value"]: x["verdict"] for x in got[0]}, want, t)
            self.assertNotIn(UNREAD, out, t)

    def test_r4_overflow_with_a_shifted_note_is_unread(self):
        """화면 너비로 맞춘 표에서 넘친 행 이름에 값이 붙어 비고가 에너지 열로 밀리면 다른 열로 읽지 않고 읽지 못한 줄로 알린다."""
        t = ("계산 구조                E_int (eV) E_ads (eV)   수렴 여부\n-------------------- ---------- ---------- ---------\n"
             "결함 표면 일산화탄소 1.41         -0.227   단계 한도\n산소 빈자리 근처 CO         -0.218                  300 K\n\n")
        got, out, code = self.audit(self.C, [t], "md", strict=True)
        self.assertEqual({x["value"]: x["verdict"] for x in got[0]}, {"-0.218": NAME}, t)   # -0.227을 E_int로 읽지 않는다
        self.assertIn("t0.md", self.unread_files(out), t)
        self.assertEqual(code, 1)


if __name__ == "__main__":
    unittest.main()
