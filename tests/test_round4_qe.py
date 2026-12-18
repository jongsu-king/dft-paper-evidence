"""QE 파서 네 번째 검토(2026-12-18)에서 나온 결함의 시험. 실행: python3 tests/test_round4_qe.py

1. 같은 입력 파일을 읽은 두 출력은 구조와 k점이 같아야 한다. 대칭이 달라도 그 입력을 둘 다 믿지 않는다.
2. Hubbard U의 둘째 채널(배경, Fe-3p 또는 Fe-3p-3s)은 원소로 묶을 때 오비탈까지 견준다.
3. 적는 방식이 다른 입력(automatic·목록·gamma)이라도 격자와 대칭 연산 수가 같은데 출력 목록이 다르면 격자가 다르다고 쓴다.
4. 같은 방식의 목록(tpiba·crystal)이 다른데 대칭이 다르거나 모르면 단정하지 않는다.
줄 형식은 pw.x 소스(summary.f90, hubbard.f90)와 공식 test-suite 기준 출력으로 확인했다.
"""
import json, subprocess, sys, tempfile, unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from test_dft_evidence import QE, OK, S  # noqa: E402

DONE = "   JOB DONE.\n"
THR = "     convergence threshold     =      1.0E-08\n"
KLINE = "     number of k points=    10  Marzari-Vanderbilt smearing, width (Ry)=  0.0200"
SMEAR = "  Marzari-Vanderbilt smearing, width (Ry)=  0.0200"
RECIP = ("     reciprocal axes: (cart. coord. in units 2 pi/alat)\n"
         "               b(1) = ( -1.000000 -1.000000  1.000000 )\n"
         "               b(2) = (  1.000000  1.000000  1.000000 )\n"
         "               b(3) = ( -1.000000  1.000000 -1.000000 )\n")
K_LIST = [(0.25, 0.25, 0.25, 0.5), (0.25, 0.25, 0.75, 1.5)]         # 2x2x2 이동 격자를 24개 대칭으로 줄인 목록
K_AUTO = [(-0.25, 0.25, 0.25, 0.5), (0.25, -0.25, 0.75, 1.5)]       # 같은 격자를 automatic으로 적은 출력
K_LOW = [(-0.25, 0.25, 0.25, 0.5), (-0.75, 0.75, -0.25, 0.5),       # 같은 격자를 2개 대칭으로 줄인 목록
         (0.25, 0.75, 0.75, 0.5), (-0.25, 1.25, 0.25, 0.5)]
K_GAM = [(0.0, 0.0, 0.0, 2.0)]


def klines(pts):
    """summary.f90 형식의 k점 수와 데카르트 목록(2π/alat)."""
    return (f"     number of k points={len(pts):6d}{SMEAR}\n"
            "                       cart. coord. in units 2pi/alat\n"
            + "".join(f"        k({i:5d}) = ({x:12.7f}{y:12.7f}{z:12.7f}), wk ={w:12.7f}\n"
                      for i, (x, y, z, w) in enumerate(pts, 1))).rstrip("\n")


def qe(pts=None, nsym=None, read=None, summary="", recip=True):
    """기본 Si 출력에 입력 이름, 대칭 연산 수, 역격자, k점 목록을 끼운다."""
    head = (f"     Reading input from {read}\n\n" if read else "") + summary
    head += (f"     {nsym} Sym. Ops. (no inversion) found\n" if nsym else "") + (RECIP if recip else "")
    t = (QE % ("8.00", "0.00000001", OK, DONE)).replace(THR, THR + head, 1)
    return t.replace(KLINE, klines(pts), 1) if pts else t


def pw_in(kcard):
    return f" &system\n    ibrav=2, nat=2, ntyp=1,\n    ecutwfc = 50.0\n /\n{kcard}\n"


LIST2 = "K_POINTS tpiba\n 2\n 0.25 0.25 0.25 1.0\n 0.25 0.25 0.75 3.0"
LIST4 = "K_POINTS tpiba\n 4\n -0.25 0.25 0.25 1.0\n -0.75 0.75 -0.25 1.0\n 0.25 0.75 0.75 1.0\n -0.25 1.25 0.25 1.0"


class R(unittest.TestCase):
    def setUp(self):
        self.t = tempfile.TemporaryDirectory()
        self.d = Path(self.t.name)
        self.led = self.d / "led.json"

    def tearDown(self):
        self.t.cleanup()

    def run_(self, *a, code=0):
        r = subprocess.run([sys.executable, str(S), *map(str, a)], capture_output=True, text=True)
        self.assertEqual(r.returncode, code, r.stdout + r.stderr)
        return r.stdout

    def scan(self, inputs=None, **files):
        for k, v in (inputs or {}).items():                    # 입력을 먼저 쓴다(출력보다 나중에 바뀐 입력은 읽지 않는다)
            (self.d / k).write_text(v)
        for k, v in files.items():
            (self.d / f"{k}.out").write_text(v)
        self.run_("scan", self.d, "-o", self.led)
        return {Path(r["file"]).stem: r for r in json.loads(self.led.read_text())["records"]}

    def derive(self, a, b, kind="other", name="X"):
        out = self.run_("derive", self.led, name, f"{a['id']} - {b['id']}", "--kind", kind)
        return out, next(x for x in json.loads(self.led.read_text())["derived"] if x["name"] == name)

    # 1. 같은 입력 파일을 읽었는데 대칭이 다르다(입력이 한쪽 계산의 것이 아니다)
    def test_shared_input_file_with_different_symmetry(self):
        r = self.scan({"si.in": pw_in(LIST2)}, k2=qe(K_LIST, 24, "si.in"), k1low=qe(K_GAM, 4, "si.in"))
        x = r["k2"]["qe_extra"]
        self.assertEqual(x["input_file"], str((self.d / "si.in").resolve()))
        self.assertEqual((x["k_n"], r["k1low"]["qe_extra"]["k_n"]), (2, 1))
        self.assertEqual(x["k_input_sig"], r["k1low"]["qe_extra"]["k_input_sig"])   # 둘 다 si.in의 목록을 읽었다
        out, d = self.derive(r["k1low"], r["k2"], "relative")
        self.assertEqual(d["status"], "check", out)
        self.assertIn(f"같은 입력 파일(si.in)을 읽은 {r['k1low']['id']}, {r['k2']['id']}의 출력에서", out)
        self.assertIn(f"대칭 연산 수 {r['k1low']['id']} 4개 / {r['k2']['id']} 24개", out)
        self.assertIn("입력 파일이 이 계산의 것이 아닐 수 있으니", out)
        self.assertEqual(sum("k점" in x for x in d["reasons"]), 1, out)   # 같은 내용을 두 번 쓰지 않는다

    def test_shared_input_file_same_outputs_and_separate_files(self):
        r = self.scan({"si.in": pw_in(LIST2), "a.in": pw_in(LIST2), "b.in": pw_in(LIST2)},
                      run1=qe(K_LIST, 24, "si.in"), run2=qe(K_LIST, 24, "si.in"),   # 한 입력으로 두 번 돌린 계산
                      a=qe(K_LIST, 24, "a.in"), b=qe(K_GAM, 4, "b.in"))
        out, d = self.derive(r["run1"], r["run2"])                   # other: 같은 계산 경고(쌍둥이)는 보지 않는다
        self.assertEqual(d["status"], "usable", out)
        self.assertNotIn("같은 입력 파일", out)
        out, d = self.derive(r["a"], r["b"], "relative", name="ab")   # 다른 파일이면 대칭이 다를 때 목록이 달라도 된다
        self.assertNotIn("같은 입력 파일", out)
        self.assertNotIn("k점", " ".join(d["reasons"]), out)
        out, d = self.derive(r["run1"], r["a"], name="ra")
        self.assertEqual(d["status"], "usable", out)

    def test_shared_input_file_without_symmetry_line(self):
        r = self.scan({"si.in": pw_in(LIST2)}, p=qe(K_LIST, None, "si.in"), q=qe(K_GAM, None, "si.in"))
        out, d = self.derive(r["p"], r["q"], "relative")
        self.assertEqual(d["status"], "check", out)
        self.assertIn("k점 수·k점 목록이 다르다", out)

    # 2. Hubbard 배경 채널
    def test_hubbard_background_channel_kept_apart(self):
        hub = lambda *ls: ("     Hubbard projectors: atomic\n"
                           "     Hubbard parameters of DFT+U (Dudarev formulation) in eV:\n"
                           + "".join(f"     U(Si-{o}) = {u:7.4f}\n" for o, u in ls))
        old = ("     Simplified LDA+U calculation (l_max = 1) with parameters (eV):\n"
               "     atomic species    L          U    alpha       J0     beta\n"
               "        Si             1     5.0000   0.0000   0.0000   0.0000\n\n"
               "     Atomic wfc used for LDA+U Projector are NOT orthogonalized\n")
        r = self.scan(one=qe(summary=hub(("3p", 5.0), ("3s", 2.0))), two=qe(summary=hub(("3p", 5.0), ("3s-3d", 2.0))),
                      one2=qe(summary=hub(("3p", 5.0), ("3s", 2.0))), main=qe(summary=hub(("3p", 5.0))),
                      main2=qe(summary=hub(("3p", 5.0))), old=qe(summary=old))
        self.assertEqual(r["one"]["settings"]["U_eV"], {"Si": 5.0, "Si-3s": 2.0})   # 장부의 칸은 그대로
        out, d = self.derive(r["one"], r["two"])
        self.assertEqual(d["status"], "unusable", out)
        self.assertIn("Si U(2.0(3s) · 5.0 / 2.0(3s-3d) · 5.0)", out)
        s = self.run_("settings", self.led, "--ids", f"{r['one']['id']},{r['two']['id']}")
        self.assertIn(f"Si 2.0(3s) · 5.0 ← {r['one']['id']}; 2.0(3s-3d) · 5.0 ← {r['two']['id']}", s)
        self.assertNotIn("| U_eV | Si:", s)
        out, d = self.derive(r["one"], r["one2"], name="same")       # 같은 채널, 같은 값
        self.assertEqual(d["status"], "usable", out)
        out, d = self.derive(r["one"], r["main"], name="bg")         # 배경 채널이 한쪽에만 있다
        self.assertEqual(d["status"], "unusable", out)
        self.assertIn("Si U(2.0(3s) · 5.0 / 5.0)", out)
        for k in ("main2", "old"):                                    # 보통 U(버전마다 다른 줄)는 그대로 같다
            out, d = self.derive(r["main"], r[k], name=k)
            self.assertEqual(d["status"], "usable", out)
        s = self.run_("settings", self.led, "--ids", f"{r['main']['id']},{r['old']['id']}")
        self.assertIn("| U_eV | Si: 5.0 |", s)

    # 3. 다른 방식으로 적은 입력, 격자와 대칭 연산 수가 같고 출력 목록이 다르다
    def test_different_kinds_same_symmetry_assert_mesh_differs(self):
        r = self.scan({"auto.in": pw_in("K_POINTS automatic\n 2 2 2 1 1 1"), "gam.in": pw_in("K_POINTS gamma"),
                       "lst.in": pw_in(LIST2), "glow.in": pw_in("K_POINTS gamma")},
                      auto=qe(K_AUTO, 24), gam=qe(K_GAM, 24), lst=qe(K_LIST, 24), glow=qe(K_GAM, 4))
        out, d = self.derive(r["auto"], r["gam"])
        self.assertEqual(d["status"], "check", out)
        self.assertIn("k점 격자가 다르다(입력 K_POINTS: 2x2x2, 이동 1 1 1 / Γ점(gamma); "
                      "격자와 대칭 연산 수가 같은데 출력 k점 목록이 다르다)", out)
        self.assertNotIn("대칭이 다르면", out)
        out, d = self.derive(r["lst"], r["gam"], name="lg")
        self.assertEqual(d["status"], "check", out)
        self.assertIn("k점 격자가 다르다(입력 K_POINTS: 2점 목록(tpiba) / Γ점(gamma); 격자와 대칭 연산 수가 같은데", out)
        out, d = self.derive(r["auto"], r["glow"], name="sym")         # 대칭이 다르면 전처럼 확인만 부탁한다
        self.assertEqual(d["status"], "check", out)
        self.assertIn("k점을 다른 방식으로 적었다", out)
        self.assertIn("대칭이 다르면 같은 격자도 목록이 다르다", out)
        out, d = self.derive(r["auto"], r["lst"], name="same")         # 같은 격자를 다르게 적었다
        self.assertEqual(d["status"], "usable", out)

    # 4. 같은 방식의 목록인데 내용이 다르다
    def test_same_kind_lists_hedged_unless_symmetry_matches(self):
        r = self.scan({"base.in": pw_in(LIST2), "low.in": pw_in(LIST4), "nos.in": pw_in(LIST4),
                       "same.in": pw_in(LIST4), "a2.in": pw_in("K_POINTS automatic\n 2 2 2 1 1 1"),
                       "a4.in": pw_in("K_POINTS automatic\n 4 4 4 0 0 0")},
                      base=qe(K_LIST, 24), low=qe(K_LOW, 2), nos=qe(K_LOW, None, recip=False), same=qe(K_LOW, 24),
                      a2=qe(K_AUTO, 24), a4=qe(K_LOW, 2))
        out, d = self.derive(r["low"], r["base"], "relative")
        self.assertEqual(d["status"], "check", out)
        self.assertIn("k점 목록이 다르다(입력 K_POINTS: 4점 목록(tpiba) / 2점 목록(tpiba)). "
                      "대칭이 달라 줄인 목록일 수 있으니 같은 격자인지 확인", out)
        self.assertNotIn("k점 격자가 다르다", out)
        out, d = self.derive(r["nos"], r["base"], "relative", name="nos")   # 대칭을 모른다
        self.assertEqual(d["status"], "check", out)
        self.assertIn("대칭이 다르면 같은 격자도 줄인 목록이 다르니 같은 격자인지 확인", out)
        self.assertNotIn("k점 격자가 다르다", out)
        out, d = self.derive(r["same"], r["base"], "relative", name="same")  # 격자와 대칭 연산 수가 같다
        self.assertEqual(d["status"], "check", out)
        self.assertIn("k점 격자가 다르다(입력 K_POINTS: 4점 목록(tpiba) / 2점 목록(tpiba); 격자와 대칭 연산 수가 같은데", out)
        out, d = self.derive(r["a4"], r["a2"], "relative", name="auto")      # automatic끼리는 대칭과 상관없이 단정한다
        self.assertEqual(d["status"], "check", out)
        self.assertIn("k점 격자가 다르다(입력 K_POINTS: 4x4x4 / 2x2x2, 이동 1 1 1)", out)

    # 두 번째 검토(2026-12-18): 버전이 달라 대칭 연산 수만 다른 출력, 한 종류에서 빠진 배경 채널
    def test_shared_input_version_changes_only_symmetry(self):
        v61 = lambda t: t.replace("Program PWSCF v.7.2", "Program PWSCF v.6.1", 1)
        r = self.scan({"si.in": pw_in(LIST2)}, old=v61(qe(K_LIST, 24, "si.in")), new=qe(K_LIST, 48, "si.in"),
                      same=qe(K_LIST, 24, "si.in"), oldk=v61(qe(K_GAM, 4, "si.in")))
        out, d = self.derive(r["old"], r["new"])                     # 같은 입력, 다른 버전, k점은 같다
        self.assertEqual(d["status"], "usable", out)
        self.assertEqual(d["reasons"], [], out)
        self.assertIn("대칭 연산 수만 다르다", out)
        self.assertIn("QE 버전(v.6.1 / v.7.2)이 달라 그럴 수 있고", out)
        out, d = self.derive(r["same"], r["new"], name="same")       # 같은 버전이면 같은 입력에서 대칭이 같아야 한다
        self.assertEqual(d["status"], "check", out)
        self.assertIn("대칭 연산 수가 다르다", out)
        self.assertNotIn("QE 버전(", out)
        out, d = self.derive(r["oldk"], r["new"], name="oldk")       # 버전이 달라도 k점 수가 다르면 확인을 부탁한다
        self.assertEqual(d["status"], "check", out)
        self.assertIn("QE 버전(v.6.1 / v.7.2)이 달라 대칭을 달리 찾았을 수도 있지만, 입력 파일이 이 계산의", out)

    def test_hubbard_background_missing_on_one_kind(self):
        two = lambda t: (t.replace("        Si             4.00    28.08600     Si( 1.00)\n",
                                   "        Si1            4.00    28.08600     Si( 1.00)\n"
                                   "        Si2            4.00    28.08600     Si( 1.00)\n", 1)
                         .replace("Si  tau(   1)", "Si1 tau(   1)", 1).replace("Si  tau(   2)", "Si2 tau(   2)", 1))
        hub = lambda *ls: ("     Hubbard projectors: atomic\n"
                           "     Hubbard parameters of DFT+U (Dudarev formulation) in eV:\n"
                           + "".join(f"     U({k}-{o}) = {u:7.4f}\n" for k, o, u in ls))
        full = (("Si1", "3p", 5.0), ("Si1", "3s", 2.0), ("Si2", "3p", 5.0), ("Si2", "3s", 2.0))
        r = self.scan(full=two(qe(summary=hub(*full))), full2=two(qe(summary=hub(*full))),
                      asym=two(qe(summary=hub(*full[:3]))), asym2=two(qe(summary=hub(*full[:3]))))
        self.assertEqual(r["asym"]["kind_element"], {"Si1": "Si", "Si2": "Si"})
        out, d = self.derive(r["full"], r["asym"])                   # Si2의 3s 배경 줄을 빠뜨렸다
        self.assertEqual(d["status"], "unusable", out)
        self.assertIn("0.0(3s) · 2.0(3s) · 5.0", out)
        s = self.run_("settings", self.led, "--ids", f"{r['full']['id']},{r['asym']['id']}")
        self.assertNotIn("| U_eV | Si:", s)
        self.assertIn(f"2.0(3s) · 5.0 ← {r['full']['id']}", s)
        self.assertIn(f"0.0(3s) · 2.0(3s) · 5.0 ← {r['asym']['id']}", s)
        for a, b in (("full", "full2"), ("asym", "asym2")):          # 같은 배치면 그대로 같다
            out, d = self.derive(r[a], r[b], name=a)
            self.assertEqual(d["status"], "usable", out)


if __name__ == "__main__":
    unittest.main()
