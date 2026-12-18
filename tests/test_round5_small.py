"""다섯 번째 검토(2026-12-18)에서 나온 결함의 시험. 실행: python3 tests/test_round5_small.py

1. 한 입력 파일을 셋 이상이 읽었을 때 QE 버전 메모는 쌍마다 본다. 버전이 같은 두 출력의 대칭 연산 수가 다르면 확인 필요다.
2. 잘린 PROJECT(40바이트 이상, 깨진 UTF-8 끝 글자)의 CP2K 입력 찾기는 폴더 표로 먼저 거르고 남은 후보만 다시 읽는다.
"""
import importlib.util, json, os, re, sys, tempfile, unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from test_dft_evidence import cp2k, DONE, S                      # noqa: E402
import test_round4_qe as Q4                                   # noqa: E402
from test_round4_qe import qe, pw_in, LIST2, K_LIST, K_GAM      # noqa: E402

spec = importlib.util.spec_from_file_location("dft_evidence_r5s", S)
M = importlib.util.module_from_spec(spec)
spec.loader.exec_module(M)

v61 = lambda t: t.replace("Program PWSCF v.7.2", "Program PWSCF v.6.1", 1)


class Q1(unittest.TestCase):
    """같은 입력을 읽은 셋 이상의 QE 출력: 대칭 연산 수 차이를 버전 탓으로 돌리는 것은 버전이 다른 쌍에만."""
    setUp, tearDown, run_, scan = Q4.R.setUp, Q4.R.tearDown, Q4.R.run_, Q4.R.scan

    def derive(self, f, name="X"):
        out = self.run_("derive", self.led, name, f, "--kind", "other")
        return out, next(x for x in json.loads(self.led.read_text())["derived"] if x["name"] == name)

    def test_same_version_pair_with_different_symmetry_needs_a_check(self):
        # a·b는 v.6.1로 같은데 대칭 연산 수가 다르다(24 / 4), c는 v.7.2. k점 수·목록과 격자는 모두 같다
        r = self.scan({"si.in": pw_in(LIST2)}, a=v61(qe(K_LIST, 24, "si.in")), b=v61(qe(K_LIST, 4, "si.in")),
                      c=qe(K_LIST, 24, "si.in"))
        a, b, c = (r[k]["id"] for k in "abc")
        out, d = self.derive(f"{a} + {b} - 2*{c}")
        self.assertEqual(d["status"], "check", out)                     # 고치기 전에는 사용 가능(메모만)
        self.assertNotIn("대칭 연산 수만 다르다", out)
        self.assertIn(f"같은 입력 파일(si.in)을 읽은 {a}, {b}, {c}의 출력에서 대칭 연산 수가 다르다", out)
        self.assertIn(f"QE 버전이 같은 쌍도 다르다({a}·{b} v.6.1)", out)
        self.assertNotIn("QE 버전(v.6.1 / v.7.2)이 달라", out)          # 버전 탓으로 돌리지 않는다
        self.assertIn("입력 파일이 이 계산의 것이 아닐 수 있으니", out)
        out, d = self.derive(f"{b} - {c}", name="bc")                  # 버전이 다른 쌍만 보면 전처럼 메모
        self.assertEqual(d["status"], "usable", out)
        self.assertIn("대칭 연산 수만 다르다", out)
        out, d = self.derive(f"{a} - {b}", name="ab")                  # 버전이 같은 쌍은 전처럼 확인 필요
        self.assertEqual(d["status"], "check", out)
        self.assertNotIn("QE 버전", " ".join(d["reasons"]))

    def test_every_differing_pair_has_different_versions(self):
        # a(v.6.1, 24)와 b·c(v.7.2, 48): 대칭이 다른 쌍은 모두 버전이 다르다
        r = self.scan({"si.in": pw_in(LIST2)}, a=v61(qe(K_LIST, 24, "si.in")), b=qe(K_LIST, 48, "si.in"),
                      c=qe(K_LIST, 48, "si.in"))
        a, b, c = (r[k]["id"] for k in "abc")
        out, d = self.derive(f"{a} + {b} - 2*{c}")
        self.assertEqual(d["status"], "usable", out)
        self.assertEqual(d["reasons"], [], out)
        self.assertIn(f"대칭 연산 수만 다르다({a} 24개 / {b} 48개 / {c} 48개). QE 버전(v.6.1 / v.7.2)이 달라 그럴 수 있고", out)

    def test_same_version_pair_with_other_differences(self):
        # 버전이 같은 a·b가 k점 수까지 다르면 버전 탓 문장 대신 그 쌍을 적는다
        r = self.scan({"si.in": pw_in(LIST2)}, a=v61(qe(K_LIST, 24, "si.in")), b=v61(qe(K_GAM, 4, "si.in")),
                      c=qe(K_LIST, 24, "si.in"))
        a, b, c = (r[k]["id"] for k in "abc")
        out, d = self.derive(f"{a} + {b} - 2*{c}")
        self.assertEqual(d["status"], "check", out)
        self.assertIn(f"QE 버전이 같은 쌍도 다르다({a}·{b} v.6.1)", out)
        self.assertNotIn("대칭을 달리 찾았을 수도 있지만", out)
        out, d = self.derive(f"{b} - {c}", name="bc")                  # 버전이 다른 쌍은 전처럼 버전도 적는다
        self.assertEqual(d["status"], "check", out)
        self.assertIn("QE 버전(v.6.1 / v.7.2)이 달라 대칭을 달리 찾았을 수도 있지만", out)


def long_folder(d, names, rt="GEO_OPT"):
    """출력과 입력이 한 폴더에 많이 있다. 출력은 PROJECT를 40바이트, 입력 이름을 50바이트에서 자른다(실제 CP2K처럼 바이트로)."""
    d.mkdir(parents=True, exist_ok=True)
    outs = []
    for i, name in enumerate(names):
        inp = d / f"{name}.inp"
        lst = " ".join(str(k) for k in range(1, i % 5 + 2))
        inp.write_text(f"&GLOBAL\n  PROJECT {name}\n  RUN_TYPE {rt}\n&END GLOBAL\n&MOTION\n &CONSTRAINT\n  &FIXED_ATOMS\n"
                       f"   LIST {lst}\n  &END FIXED_ATOMS\n &END CONSTRAINT\n&END MOTION\n")
        t = cp2k("@P@", rt, {"H": 8}, [-1.1, -1.17], DONE).encode()
        t = re.sub(rb"(Input file name)\s+\S+", lambda m: m.group(1) + b" " * 8 + str(inp).encode()[:50], t)
        out = d / f"{name}.out"
        out.write_bytes(t.replace(b"@P@", name.encode()[:40]))
        os.utime(out, (2e9, 2e9))                                       # 출력이 입력보다 나중
        outs.append(out)
    return outs


class D1(unittest.TestCase):
    """잘린 PROJECT의 입력 찾기: 출력마다 같은 RUN_TYPE의 입력을 모두 다시 읽지 않는다(결과는 같다)."""

    def setUp(self):
        self.t = tempfile.TemporaryDirectory()
        self.d = Path(self.t.name) / ("a_rather_long_directory_name_made_by_a_job_script_" + "x" * 20)
        self.calls, orig = [0], M.inp_global

        def counted(p):
            self.calls[0] += 1
            return orig(p)
        M.inp_global = counted
        self.addCleanup(setattr, M, "inp_global", orig)

    def tearDown(self):
        self.t.cleanup()

    def check(self, names):
        outs = long_folder(self.d, names)
        fixed = [M.parse_file(o)[0]["settings"]["fixed_atoms"] for o in outs]
        self.assertEqual(fixed, [i % 5 + 1 for i in range(len(names))])
        self.assertLess(self.calls[0], 3 * len(names) + 10, self.calls[0])   # 고치기 전에는 출력 수의 제곱

    def test_long_ascii_project(self):
        self.check([f"r{i:05d}_adsorption_on_Cu111_p4x4_slab_with_CO_ontop" for i in range(300)])

    def test_korean_project_cut_inside_a_character(self):
        names = [f"{i:05d}_구리표면_일산화탄소_흡착_구조최적화" for i in range(300)]
        self.assertGreater(len(names[0].encode()), 40)
        self.assertRaises(UnicodeDecodeError, names[0].encode()[:40].decode)   # 40바이트가 글자 중간이다
        self.check(names)

    def test_shared_prefix_is_still_ambiguous(self):
        names = [f"Cu111_p4x4_4L_fixbottom2_CO_ontop_relax_PBE_site{i:04d}" for i in range(4)]
        outs = long_folder(self.d, names)
        got = M.parse_file(outs[0])[0]["settings"]["fixed_atoms"]
        self.assertIn("가운데 어느 것인지 모름", got)
        self.assertIn(", ".join(f"{n}.inp" for n in names), got)       # 후보는 파일 이름 순서

    def test_cut_project_edited_in_place_is_read_again(self):
        names = [f"r{i:05d}_adsorption_on_Cu111_p4x4_slab_with_CO_ontop" for i in range(3)]
        outs = long_folder(self.d, names)
        fixed = lambda o: M.parse_file(o)[0]["settings"]["fixed_atoms"]
        self.assertEqual(fixed(outs[0]), 1)
        inp = self.d / f"{names[0]}.inp"
        inp.write_text(inp.read_text().replace(names[0], "zzz_other_project"))   # 다른 PROJECT로 그 자리에서 고친다
        self.assertIn("인 입력을 찾지 못함", fixed(outs[0]))              # 같은 출력을 다시 읽는다: 폴더를 다시 읽는다
        inp.write_text(inp.read_text().replace("zzz_other_project", names[0]))
        self.assertEqual(fixed(outs[0]), 1)
        other = self.d / f"{names[1]}.inp"
        other.write_text(other.read_text().replace(names[1], names[0]))  # 다른 입력이 그 자리에서 같은 PROJECT가 된다
        self.assertIn("가운데 어느 것인지 모름", fixed(outs[0]))

    def test_stale_table_candidate_is_dropped_for_another_output(self):
        names = [f"r{i:05d}_adsorption_on_Cu111_p4x4_slab_with_CO_ontop" for i in range(3)]
        outs = long_folder(self.d, names)
        fixed = lambda o: M.parse_file(o)[0]["settings"]["fixed_atoms"]
        self.assertEqual(fixed(outs[0]), 1)                             # 폴더 표를 만든다
        inp = self.d / f"{names[1]}.inp"
        inp.write_text(inp.read_text().replace(names[1], "zzz_other_project"))   # 표에는 아직 옛 PROJECT
        self.assertIn("인 입력을 찾지 못함", fixed(outs[1]))              # 다른 출력도 표의 후보를 다시 읽고 버린다


if __name__ == "__main__":
    unittest.main()
