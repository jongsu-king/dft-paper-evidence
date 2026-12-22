"""세 번째 검토(차이값·CP2K 입력)에서 나온 결함의 회귀 시험. 실행: python3 tests/test_review3_derive.py"""
import importlib.util, json, math, os, random, re, subprocess, sys, tempfile, time, unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from test_dft_evidence import cp2k, DONE, S                      # noqa: E402

spec = importlib.util.spec_from_file_location("dft_evidence_r3", S)
M = importlib.util.module_from_spec(spec)
spec.loader.exec_module(M)

FIX = "&MOTION\n &CONSTRAINT\n  &FIXED_ATOMS\n{}\n  &END FIXED_ATOMS\n &END CONSTRAINT\n&END MOTION\n"
FREE = "&GLOBAL\n  PROJECT x\n&END GLOBAL\n"
GLOB = "&GLOBAL\n  PROJECT {}\n  RUN_TYPE GEO_OPT\n&END GLOBAL\n"


def started(path):
    """CP2K 2026.2 머리의 PROGRAM STARTED IN 줄: 37자씩 끊고 첫 조각은 오른쪽에 붙인다."""
    c = [path[i:i + 37] for i in range(0, len(path), 37)]
    return "\n".join(["  **** **  *******  **  PROGRAM STARTED IN " + c[0].rstrip().rjust(37)] + [" " * 43 + x for x in c[1:]])


def ran_in(txt, path):
    return txt.replace("\n", "\n" + started(str(path)) + "\n", 1)
named = lambda txt, name: re.sub(r"(Input file name)\s+\S+", lambda m: m.group(1) + " " * 8 + name, txt)


class R3(unittest.TestCase):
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

    def write(self, sub="", **files):
        """{이름: 내용}. 이름에 점이 없으면 .out 이다. 입력은 직접 준다(scan 도우미처럼 덮어쓰지 않는다)."""
        d = self.d / sub
        d.mkdir(parents=True, exist_ok=True)
        for k, v in files.items():
            (d / (k if "." in k else f"{k}.out")).write_text(v)
        return d

    def scan(self, *paths):
        self.run_("scan", *(paths or (self.d,)), "-o", self.led)
        return {Path(r["file"]).stem: r for r in json.loads(self.led.read_text())["records"]}

    def derive(self, name, f, kind, *extra):
        out = self.run_("derive", self.led, name, f, "--kind", kind, *extra)
        return out, next(x for x in json.loads(self.led.read_text())["derived"] if x["name"] == name)

    def fixed(self, text, name="t.inp", **inc):
        for k, v in inc.items():
            (self.d / k.replace("_", ".")).write_text(v)
        p = self.d / name
        p.write_text(text)
        return M.cp2k_fixed(p)

    # 0. 한쪽 계산에 없는 원소는 설정 차이가 아니다
    def test_absent_element_is_not_a_setting_difference(self):
        opt = dict(opt=DONE)
        self.write(slab=cp2k("slab", "GEO_OPT", {"Pt": 4}, [-100.0, -100.1], **opt),
                   co=cp2k("co", "GEO_OPT", {"C": 1, "O": 1}, [-21.6, -21.7], **opt),
                   cplx=cp2k("cplx", "GEO_OPT", {"Pt": 4, "C": 1, "O": 1}, [-121.8, -121.9], **opt),
                   cplxu=cp2k("cplxu", "GEO_OPT", {"Pt": 4, "C": 1, "O": 1}, [-121.8, -121.9], u={"Pt": 2.0}, **opt),
                   cplxnb=re.sub(r"(Atomic kind: O .*\n)\s+Orbital Basis Set.*\n", r"\1",
                                 cp2k("cplxnb", "GEO_OPT", {"Pt": 4, "C": 1, "O": 1}, [-121.8, -121.9], **opt)),
                   cplx_hf=cp2k("cplx_hf", "ENERGY", {"F": 1, "H": 3, "O": 1}, [-42.0616]),
                   water=cp2k("water", "ENERGY", {"O": 1, "H": 2}, [-17.2196]),
                   hf=cp2k("hf", "ENERGY", {"F": 1, "H": 1}, [-24.8411]),
                   **{k + ".inp": FREE for k in ("slab", "co", "cplx", "cplxu", "cplxnb")})
        r = self.scan()
        i = {k: v["id"] for k, v in r.items()}
        out, d = self.derive("Eads", f"{i['cplx']} - {i['slab']} - {i['co']}", "adsorption")
        self.assertEqual(d["status"], "usable", out)
        self.assertNotIn("없음", out)
        out, d = self.derive("Eint", f"{i['cplx_hf']} - {i['water']} - {i['hf']}", "interaction")
        self.assertEqual(d["status"], "usable", out)
        out, d = self.derive("U", f"{i['cplxu']} - {i['slab']} - {i['co']}", "adsorption")
        self.assertEqual(d["status"], "unusable", out)                  # 둘 다 Pt가 있고 U가 다르다
        self.assertIn("Pt U(0.0 / 2.0)", out)
        self.assertNotIn("C U", out)
        out, d = self.derive("nb", f"{i['cplxnb']} - {i['slab']} - {i['co']}", "adsorption")
        self.assertEqual(d["status"], "unusable", out)                  # 있는 원소에 기저가 없으면 여전히 차이
        self.assertIn("O 기저(DZVP-MOLOPT-SR-GTH / 없음)", out)
        out = self.run_("settings", self.led, "--ids", f"{i['cplx']},{i['slab']},{i['co']}")
        self.assertNotIn("기록 없음", out)
        self.assertIn("C: DZVP-MOLOPT-SR-GTH", out.split("계산마다 다른")[0])
        out = self.run_("settings", self.led, "--ids", f"{i['cplxnb']},{i['co']}")
        self.assertIn(f"없음 ← {i['cplxnb']}", out.split("계산마다 다른")[1])

    # 1·2. CP2K 입력 전처리(@INCLUDE, @SET, @IF)
    def test_preprocessor_fixed_atoms(self):
        self.assertEqual(self.fixed(FIX.format("   @INCLUDE fix.inc"), fix_inc="LIST 1 2\n"), 2)
        self.assertEqual(self.fixed(FIX.format("   @INCLUDE 'fix.inc' ")), 2)
        self.assertEqual(self.fixed("@INCLUDE motion.inc\n&FORCE_EVAL\n&END\n", motion_inc=FIX.format("LIST 1..16")), 16)
        self.assertIsInstance(self.fixed(FIX.format("   @INCLUDE nothere.inc")), str)
        self.assertIsInstance(self.fixed("@INCLUDE loop.inc\n", loop_inc="@INCLUDE loop.inc\n"), str)
        off = "@SET FIX {}\n&MOTION\n@IF {}\n &CONSTRAINT\n  &FIXED_ATOMS\n   LIST 1..16\n  &END\n &END\n@ENDIF\n&END\n"
        self.assertEqual(self.fixed(off.format(0, "${FIX}")), 0)
        self.assertEqual(self.fixed(off.format(1, "${FIX}")), 16)
        self.assertEqual(self.fixed(off.format(1, "$FIX")), 16)
        self.assertEqual(self.fixed(off.format(0, "( ${FIX} == 1 )")), 0)
        self.assertEqual(self.fixed(off.format(0, "${FIX} /= 1")), 16)
        self.assertEqual(self.fixed(off.format("yes", "${FIX}")), 16)
        self.assertEqual(self.fixed("@SET N 8\n" + FIX.format("   LIST 1..${N}")), 8)
        self.assertIsInstance(self.fixed(FIX.format("   LIST 1..${N-4}")), str)         # 기본값: cp2k -E N=… 로 바뀔 수 있다
        self.assertEqual(self.fixed("@INCLUDE v.inc\n" + FIX.format("   LIST 1..${N}"), v_inc="@SET N 6\n"), 6)
        self.assertIsInstance(self.fixed(FIX.format("   LIST 1..${N}")), str)            # 정의되지 않은 변수
        self.assertIsInstance(self.fixed("@IF 0\n" + FIX.format("   LIST 1")), str)       # 거짓인데 @ENDIF 없음
        self.assertIsInstance(self.fixed("@WHATEVER x\n" + FIX.format("   LIST 1")), str)
        self.assertEqual(self.fixed("! @INCLUDE gone.inc\n# ${X}\n" + FIX.format("   LIST 1 2")), 2)
        sub = self.d / "sub"                                               # 실행 폴더 기준 상대 경로
        sub.mkdir()
        (sub / "fix.inc").write_text("LIST 1 2 3\n")
        (sub / "c.inp").write_text(FIX.format("   @INCLUDE sub/fix.inc"))
        self.assertEqual(M.cp2k_fixed(sub / "c.inp", self.d), 3)
        self.assertIsInstance(M.cp2k_fixed(sub / "c.inp"), str)

    def test_include_and_if_reach_derive(self):
        mk = lambda n, at, e: cp2k(n, "GEO_OPT", at, [e + 0.1, e], DONE)
        w, d = {"O": 1, "H": 2}, {"O": 2, "H": 4}
        tmpl = "@SET FIX {}\n&MOTION\n@IF ${{FIX}}\n &CONSTRAINT\n  &FIXED_ATOMS\n   LIST 1 2\n  &END FIXED_ATOMS\n" \
               " &END CONSTRAINT\n@ENDIF\n&END MOTION\n"
        self.write("inc", cplx=mk("cplx", d, -34.4473), slab=mk("slab", w, -17.2203), mol=mk("mol", w, -17.2200),
                   **{"cplx.inp": FIX.format("      @INCLUDE fix_bottom.inc"), "fix_bottom.inc": "      LIST 1 2\n",
                      "slab.inp": FREE, "mol.inp": FREE})
        self.write("ifads", cplx=mk("cplx", d, -34.4473), slab=mk("slab", w, -17.2203), mol=mk("mol", w, -17.2200),
                   **{"cplx.inp": tmpl.format(1), "slab.inp": tmpl.format(0), "mol.inp": FREE})
        for sub in ("inc", "ifads"):
            if self.led.exists():
                self.led.unlink()
            r = self.scan(self.d / sub)
            self.assertEqual([r[k]["settings"]["fixed_atoms"] for k in ("cplx", "slab", "mol")], [2, 0, 0], sub)
            out, x = self.derive("Eads", f"{r['cplx']['id']} - {r['slab']['id']} - {r['mol']['id']}", "adsorption")
            self.assertEqual(x["status"], "check", out)
            self.assertIn("고정 원자 수가 맞지 않는다", out)

    # 3. 출력보다 나중에 바뀐 입력
    def test_input_newer_than_output(self):
        mk = lambda n, at, e: cp2k(n, "GEO_OPT", at, [e + 0.1, e], DONE)
        w, d = {"O": 1, "H": 2}, {"O": 2, "H": 4}
        fix = FIX.format("   LIST 1 2")
        self.write(cplx=mk("cplx", d, -34.4473), slab=mk("slab", w, -17.2203), mol=mk("mol", w, -17.2200),
                   **{"cplx.inp": fix, "slab.inp": fix, "mol.inp": FREE})
        t = time.time() - 1000
        for k in ("cplx", "slab", "mol"):
            os.utime(self.d / f"{k}.inp", (t, t))
            os.utime(self.d / f"{k}.out", (t + 100, t + 100))
        os.utime(self.d / "slab.inp", (t + 500, t + 500))               # 실행한 뒤 고쳤다
        r = self.scan()
        self.assertEqual(r["cplx"]["settings"]["fixed_atoms"], 2)
        self.assertIsInstance(r["slab"]["settings"]["fixed_atoms"], str)
        self.assertIn("지금 입력 2개", r["slab"]["settings"]["fixed_atoms"])
        out, x = self.derive("Eads", f"{r['cplx']['id']} - {r['slab']['id']} - {r['mol']['id']}", "adsorption")
        self.assertEqual(x["status"], "check", out)
        self.assertIn("출력보다 나중에 바뀌어", out)
        (self.d / "cplx.inp").write_text(FIX.format("   @INCLUDE f.inc"))   # @INCLUDE 파일이 나중에 바뀌어도 같다
        (self.d / "f.inc").write_text("LIST 1 2\n")
        os.utime(self.d / "cplx.inp", (t, t))
        self.led.unlink()
        r = self.scan()
        self.assertIn("f.inc", r["cplx"]["settings"]["fixed_atoms"])

    # 5. 잘린 절대 경로
    def test_truncated_input_path(self):
        long = "a_rather_long_directory_name_made_by_a_job_script_" + "x" * 20
        sub = self.d / long
        sub.mkdir()
        for k, at in (("cplx", {"O": 2, "H": 4}), ("slab", {"O": 1, "H": 2})):
            (sub / f"{k}.out").write_text(named(cp2k(k, "GEO_OPT", at, [-1.0, -1.1], DONE), str(sub / f"{k}.inp")[:50]))
            (sub / f"{k}.inp").write_text(GLOB.format(k) + FIX.format("   LIST 1"))
        (sub / "other.inp").write_text(FREE)
        (sub / "rel.out").write_text(named(cp2k("rel", "GEO_OPT", {"O": 1, "H": 2}, [-1.0, -1.1], DONE),
                                           f"{long}/rel.inp"[:50]))
        (sub / "rel.inp").write_text(GLOB.format("rel") + FIX.format("   LIST 1 2"))
        r = self.scan(sub)
        self.assertEqual([r[k]["settings"]["fixed_atoms"] for k in ("cplx", "slab", "rel")], [1, 1, 2])

    # 6·8. 조각 수백 벌, 원자 수천 개
    def test_many_copies_and_large_cluster(self):
        n = 600
        grid = [("Ar", 2.8 * i, 2.8 * j, 2.8 * k) for i in range(9) for j in range(9) for k in range(9)][:n]
        self.write(clus=cp2k("clus", "ENERGY", {"Ar": n}, [-21.01 * n], xyz=grid),
                   atom=cp2k("atom", "ENERGY", {"Ar": 1}, [-21.0], xyz=[("Ar", 0.0, 0.0, 0.0)]))
        r = self.scan()
        out, x = self.derive("Ecoh", f"{r['clus']['id']} - {n}*{r['atom']['id']}", "interaction", "--per", str(n))
        self.assertEqual(x["status"], "usable", out)
        self.assertIn("모두 덮는다", out)
        out, x = self.derive("less", f"{r['clus']['id']} - {n - 1}*{r['atom']['id']}", "other")
        self.assertNotIn("Traceback", out)
        random.seed(1)
        mols = []
        for i in range(10):
            for j in range(10):
                for k in range(10):
                    c, th = (3.0 * i, 3.0 * j, 3.0 * k), random.uniform(0, 2 * math.pi)
                    mols.append((i, [("O", *c), ("H", c[0] + 0.96 * math.cos(th), c[1] + 0.96 * math.sin(th), c[2]),
                                     ("H", c[0] + 0.96 * math.cos(th + 1.824), c[1] + 0.96 * math.sin(th + 1.824), c[2])]))
        big = lambda name, ms, e: cp2k(name, "ENERGY", {"O": len(ms), "H": 2 * len(ms)}, [e],
                                       xyz=[a for _, m in ms for a in m])
        self.write("w", whole=big("whole", mols, -17000.5), fa=big("fa", [m for m in mols if m[0] < 5], -8500.0),
                   fb=big("fb", [m for m in mols if m[0] >= 5], -8500.0))
        self.led.unlink()
        r = self.scan(self.d / "w")
        t0 = time.time()
        out, x = self.derive("Eint", f"{r['whole']['id']} - {r['fa']['id']} - {r['fb']['id']}", "interaction")
        self.assertLess(time.time() - t0, 10)                           # 고치기 전에는 40초 가까이 걸렸다
        self.assertEqual(x["status"], "usable", out)
        self.assertIn("모두 덮는다", out)

    def test_covers_unit(self):
        whole = [["H", float(i), 0.0, 0.0, 0] for i in range(4)]
        one = lambda i: frozenset([i])
        self.assertTrue(M.covers([(4, [one(i) for i in range(4)])], whole))
        self.assertFalse(M.covers([(3, [one(i) for i in range(4)])], whole))
        self.assertFalse(M.covers([(2, [frozenset([0, 1])])], whole))       # 같은 자리를 두 번
        self.assertTrue(M.covers([(1, [frozenset([1, 2])]), (2, [one(0), one(3), one(1)])], whole))
        pairs = [frozenset([i, j]) for i in range(4) for j in range(i + 1, 4)]
        self.assertTrue(M.covers([(2, pairs)], whole))
        whole = [["H", float(i), 0.0, 0.0, 0] for i in range(40)]      # 39번을 덮을 수 없다. 예전엔 끝없이 찾았다(지금은 바로 안다)
        self.assertIs(M.covers([(20, [frozenset([i, j]) for i in range(39) for j in range(i + 1, 39)])], whole, limit=50), False)

    # 7. 원자 하나짜리 기준
    def test_single_atom_reference(self):
        self.write(pt13=cp2k("pt13", "GEO_OPT", {"Pt": 13}, [-276.1, -276.2], DONE),
                   atom=cp2k("atom", "ENERGY", {"Pt": 1}, [-21.0]),
                   o2=cp2k("o2", "ENERGY", {"O": 2}, [-31.8]), opt=cp2k("opt", "GEO_OPT", {"Pt": 13, "O": 2}, [-308.0, -308.1], DONE),
                   **{"pt13.inp": FREE, "opt.inp": FREE})
        r = self.scan()
        out, x = self.derive("Eb", f"{r['pt13']['id']} - 13*{r['atom']['id']}", "binding", "--per", "13")
        self.assertEqual(x["status"], "usable", out)
        self.assertNotIn("이완 계산이 아니다", out)
        out, x = self.derive("Eo2", f"{r['opt']['id']} - {r['pt13']['id']} - {r['o2']['id']}", "adsorption")
        self.assertIn(f"기준 {r['o2']['id']}이(가) 이완 계산이 아니다", out)        # 분자 기준은 여전히 묻는다

    # 9. drop 한 뒤 같은 파일에 새 실행
    def test_drop_then_rerun_same_file(self):
        w = {"O": 1, "H": 2}
        self.write(a=cp2k("a", "ENERGY", w, [-17.2]), b=cp2k("b", "ENERGY", w, [-17.3], scf=False))
        r = self.scan()
        self.run_("drop", self.led, r["b"]["id"])
        b = self.d / "b.out"
        b.write_text(cp2k("b", "ENERGY", w, [-17.25]))
        os.utime(b, (time.time() + 5, time.time() + 5))
        out = self.run_("scan", self.d, "-o", self.led)
        self.assertIn(f"{r['b']['id']}: drop 으로 뺀 뒤 b.out의 이 실행이 바뀌었다", out)
        self.assertNotIn(r["b"]["id"], {x["id"] for x in json.loads(self.led.read_text())["records"]})
        self.run_("drop", self.led, r["b"]["id"], "--restore")
        back = {x["id"]: x for x in json.loads(self.led.read_text())["records"]}[r["b"]["id"]]
        self.assertEqual((back["status"], back["energy_Ha"]), ("usable", -17.25))

    # 2차 검증 1. ${VAR-기본값}은 cp2k -E VAR=… 로 바뀌었을 수 있다(출력에 남지 않는다)
    def test_default_value_may_be_overridden(self):
        iff = lambda c: f"&MOTION\n@IF {c}\n &CONSTRAINT\n  &FIXED_ATOMS\n   LIST 1 2\n  &END FIXED_ATOMS\n &END CONSTRAINT\n" \
                        "@ENDIF\n&END MOTION\n"
        self.assertIsInstance(self.fixed(iff("${FIX-0}")), str)                    # 검증자 재현(cp2k -E FIX=1 이면 2개)
        self.assertIsInstance(self.fixed(iff("${FIX-1}")), str)
        self.assertEqual(self.fixed("@SET FIX 1\n" + iff("${FIX-0}")), 2)
        self.assertEqual(self.fixed("@SET FIX 0\n" + iff("${FIX-1}")), 0)
        self.assertIsInstance(self.fixed("@SET N ${N-2}\n" + FIX.format("   LIST 1..${N}")), str)
        self.assertIsInstance(self.fixed("@SET N ${N-2}\n" + FIX.format("   LIST 1..$N")), str)
        self.assertEqual(self.fixed("@SET N ${N-2}\n@SET N 3\n" + FIX.format("   LIST 1..${N}")), 3)
        self.assertEqual(self.fixed("&FORCE_EVAL\n CUTOFF ${CUT-400}\n&END\n" + FIX.format("   LIST 1 2")), 2)
        self.assertIsInstance(self.fixed(FIX.format("   LIST 1\n@IF ${X-0}\n   LIST 2\n@ENDIF")), str)   # 절 안의 거짓 @IF
        self.assertIsInstance(self.fixed("@IF ${X-0}\n@INCLUDE more.inc\n@ENDIF\n" + FIX.format("   LIST 1")), str)
        self.assertEqual(self.fixed("@IF ${X-0}\n@SET Y 1\n@ENDIF\n" + FIX.format("   LIST 1")), 1)

    # 2차 검증 2. 절대 경로로 실행하면 @INCLUDE 는 실행 폴더(PROGRAM STARTED IN)에서 찾는다
    def test_include_from_run_folder(self):
        c = self.d / "case"
        (c / "sub").mkdir(parents=True)
        (c / "fix.inc").write_text("LIST 1 2 3 4 5\n")
        (c / "sub" / "fix.inc").write_text("LIST 1 2\n")
        (c / "sub" / "cplx.inp").write_text(GLOB.format("cplx") + FIX.format("   @INCLUDE fix.inc"))
        out = cp2k("cplx", "GEO_OPT", {"O": 2, "H": 4}, [-1.0, -1.1], DONE)
        for name, run, want in ((str(c / "sub" / "cplx.inp"), c, 5),           # 검증자 재현(cp2k 2026.2 는 5개)
                                ("cplx.inp", c / "sub", 2), ("sub/cplx.inp", c, 5)):
            (c / "sub" / "cplx.out").write_text(ran_in(named(out, name[:50]), run))
            self.assertEqual(M.started_in({"file": c / "sub" / "cplx.out", "start_line": 1}), str(run))
            self.assertEqual(self.scan(c)["cplx"]["settings"]["fixed_atoms"], want, name)
            self.led.unlink()
        (c / "sub" / "cplx.out").write_text(named(out, str(c / "sub" / "cplx.inp")[:50]))   # 실행 폴더를 모른다
        self.assertIn("실행 폴더를 몰라", self.scan(c)["cplx"]["settings"]["fixed_atoms"])
        self.led.unlink()
        far = "/nonexistent_cluster/u1/run7"                                        # 옮긴 자료: 입력 위치에서 거꾸로 짚는다
        (c / "sub" / "cplx.out").write_text(ran_in(named(out, far + "/sub/cplx.inp"), far))
        self.assertEqual(self.scan(c)["cplx"]["settings"]["fixed_atoms"], 5)
        self.led.unlink()
        (c / "sub" / "cplx.out").write_text(ran_in(named(out, far + "/cplx.inp"), far))
        self.assertEqual(self.scan(c)["cplx"]["settings"]["fixed_atoms"], 2)

    def test_started_in_wrapping(self):
        for path in ("/a/b", "/" + "x" * 36 + " y/z", "/private/tmp/runner-501/s/12345678901" + "2/scr" + "q" * 31 + " /a b/ cc",
                     "/Users/someone/Library/Application Support/Studio/scratch-workspaces/0a1b2c3d-4e5f/calc"):
            f = self.d / "s.out"
            f.write_text(ran_in(cp2k("s", "ENERGY", {"H": 2}, [-1.0]), path))
            self.assertEqual(M.started_in({"file": f, "start_line": 1}), path)

    # 2차 검증 3·5. 잘린 입력 이름: PROJECT·RUN_TYPE이 같은 입력이 하나뿐일 때만 쓴다
    def test_truncated_name_after_moving(self):
        mk = lambda n, at, e: cp2k(n, "GEO_OPT", at, [e + 0.1, e], DONE)
        w, d = {"O": 1, "H": 2}, {"O": 2, "H": 4}
        cut = "/scratch/u1234567/projects/CO_on_Cu111/runs_2026/abs/x.inp"[:50]   # 클러스터에서 옮겨 온 출력
        outs = {"cplx": mk("cplx", d, -34.4473), "slab": mk("slab", w, -17.2203), "mol": mk("mol", w, -17.2200)}
        inps = {"cplx.inp": GLOB.format("cplx") + FIX.format("   LIST 1"),
                "slab.inp": "&GLOBAL\n PROJECT_NAME slab\n RUN_TYPE geometry_optimization\n&END\n" + FIX.format("   LIST 1"),
                "mol.inp": GLOB.format("mol"), "other.in": GLOB.format("other")}
        self.write("a", **{k: named(v, cut) for k, v in outs.items()}, **inps)
        r = self.scan(self.d / "a")
        self.assertEqual([r[k]["settings"]["fixed_atoms"] for k in ("cplx", "slab", "mol")], [1, 1, 0])
        out, x = self.derive("Eads", f"{r['cplx']['id']} - {r['slab']['id']} - {r['mol']['id']}", "adsorption")
        self.assertEqual(x["status"], "usable", out)
        self.led.unlink()
        self.write("c", **{k + "_run1": named(v, cut) for k, v in outs.items()}, **inps)   # 출력 이름이 입력과 다르다
        r = self.scan(self.d / "c")
        self.assertEqual([r[k + "_run1"]["settings"]["fixed_atoms"] for k in ("cplx", "slab", "mol")], [1, 1, 0])
        self.led.unlink()
        e = self.d / ("e" + "x" * 45)                                        # 실행한 자리 그대로, 같은 PROJECT 입력 둘
        e.mkdir()                                                            # 임시 폴더가 짧은 Linux에서도 이름이 잘리게 길게 짓는다
        here = lambda k: named(outs[k], str(e / f"{k}.inp")[:50])
        self.assertGreater(len(str(e / "mol.inp")), 50)                    # 머리에는 잘린 이름이 적힌다
        self.write(e.name, cplx=here("cplx"), slab=here("slab"), mol=here("mol"),
                   **{"cplx.inp": GLOB.format("cplx"), "slab.inp": GLOB.format("slab"), "mol.inp": GLOB.format("mol"),
                      "slab_fix.inp": GLOB.format("slab") + FIX.format("   LIST 1")})
        r = self.scan(e)
        self.assertIn("slab.inp, slab_fix.inp 가운데 어느 것인지 모름", r["slab"]["settings"]["fixed_atoms"])
        self.assertEqual(r["cplx"]["settings"]["fixed_atoms"], 0)
        out, x = self.derive("Eads", f"{r['cplx']['id']} - {r['slab']['id']} - {r['mol']['id']}", "adsorption")
        self.assertEqual(x["status"], "check", out)
        self.led.unlink()
        self.write("f", slab=named(outs["slab"], cut), **{"slab.inp": GLOB.format("slab2")})   # PROJECT 가 다르다
        self.assertIn("찾지 못함", self.scan(self.d / "f")["slab"]["settings"]["fixed_atoms"])
        self.led.unlink()
        long = "p" * 30 + "_" + "q" * 39                                       # 출력은 PROJECT 도 앞 40자만 적는다
        self.write("g", **{"lp": named(mk(long[:40], w, -17.0), cut), "lp.inp": GLOB.format(long) + FIX.format("   LIST 1 2")})
        self.assertEqual(self.scan(self.d / "g")["lp"]["settings"]["fixed_atoms"], 2)

    # 3차 검증: CP2K는 입력 이름을 50바이트, 실행 폴더를 37바이트씩 끊는다(한글은 글자 중간에서 잘린다)
    def test_korean_paths_are_cut_by_bytes(self):
        def head(path):
            c = [path[i:i + 37] for i in range(0, len(path), 37)]
            return b"\n".join([b"  **** **  *******  **  PROGRAM STARTED IN " + c[0].rstrip().rjust(37)]
                              + [b" " * 43 + x for x in c[1:]])
        f = self.d / "s.out"
        path = "/" + "a" * 35 + "/가나다라마바사/아자차카타파하"                     # 37바이트 경계가 '가' 가운데
        f.write_bytes(cp2k("s", "ENERGY", {"H": 2}, [-1.0]).encode().replace(b"\n", b"\n" + head(path.encode()) + b"\n", 1))
        self.assertEqual(M.started_in({"file": f, "start_line": 1}), path)
        sub = self.d / "내 논문 작업" / "계산 폴더"                                  # cp2k -i "내 논문 작업/계산 폴더/....inp"
        sub.mkdir(parents=True)
        (self.d / "fix.inc").write_text("LIST 1\n")                                 # @INCLUDE는 실행 폴더 기준
        for k, fix in (("slab", "   @INCLUDE fix.inc"), ("mol", None)):
            rel = next(x for j in range(3) if (x := f"내 논문 작업/계산 폴더/{'a' * j}수소 분자 고정 원자 하나 {k}.inp")
                       and len(x.encode()[:50].decode("utf-8", "ignore").encode()) < 50)
            (self.d / rel).write_text(GLOB.format(k) + (FIX.format(fix) if fix else ""))
            body = cp2k(k, "GEO_OPT", {"O": 1, "H": 2}, [-1.0, -1.1], DONE).encode()
            body = re.sub(rb"(Input file name)\s+\S+", lambda m: m.group(1) + b" " * 8 + rel.encode()[:50], body)
            (sub / f"{k}.out").write_bytes(body.replace(b"\n", b"\n" + head(str(self.d).encode()) + b"\n", 1))
        r = self.scan(sub)
        self.assertEqual([r[k]["settings"]["fixed_atoms"] for k in ("slab", "mol")], [1, 0])

    def test_components_to_fix(self):
        mk = lambda n, at, e: cp2k(n, "GEO_OPT", at, [e + 0.1, e], DONE)
        self.write(cplx=mk("cplx", {"O": 2, "H": 4}, -34.4), slab=mk("slab", {"O": 1, "H": 2}, -17.2),
                   mol=mk("mol", {"O": 1, "H": 2}, -17.1),
                   **{"cplx.inp": GLOB.format("cplx") + FIX.format("   COMPONENTS_TO_FIX Z\n   LIST 1 2"),
                      "slab.inp": GLOB.format("slab") + FIX.format("   LIST 1 2"), "mol.inp": GLOB.format("mol")})
        r = self.scan()
        self.assertIn("COMPONENTS_TO_FIX", r["cplx"]["settings"]["fixed_atoms"])
        self.assertEqual(r["slab"]["settings"]["fixed_atoms"], 2)
        out, x = self.derive("Eads", f"{r['cplx']['id']} - {r['slab']['id']} - {r['mol']['id']}", "adsorption")
        self.assertEqual(x["status"], "check", out)
        self.assertIn("방향만 고정", out)

    def test_overflowed_energy_does_not_abort_scan(self):
        bad = cp2k("bad", "ENERGY", {"O": 1, "H": 2}, [-17.2]).replace(
            " ENERGY| Total FORCE_EVAL", "  Total energy:                                    *************************\n"
                                         " ENERGY| Total FORCE_EVAL", 1)
        self.write(bad=bad, ok=cp2k("ok", "ENERGY", {"O": 1, "H": 2}, [-17.2]),
                   **{"bad.inp": FREE, "ok.inp": FREE})
        r = self.scan()
        self.assertEqual(r["ok"]["status"], "usable")
        self.assertEqual(r["bad"]["status"], "unusable")
        self.assertIn("발산", " ".join(r["bad"]["reasons"]))

if __name__ == "__main__":
    unittest.main()
