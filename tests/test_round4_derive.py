"""네 번째 검토(차이값·CP2K 입력)에서 나온 결함의 회귀 시험. 실행: python3 tests/test_round4_derive.py"""
import importlib.util, itertools, json, os, random, re, subprocess, sys, tempfile, time, unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from test_dft_evidence import cp2k, DONE, S                      # noqa: E402

spec = importlib.util.spec_from_file_location("dft_evidence_r4", S)
M = importlib.util.module_from_spec(spec)
spec.loader.exec_module(M)

ZNUM = {"H": 1, "O": 8, "F": 9, "Cl": 17}
SR, GTH = "DZVP-MOLOPT-SR-GTH", "DZVP-MOLOPT-GTH"
POT = {"H": "GTH-PBE-q1", "O": "GTH-PBE-q6", "F": "GTH-PBE-q7"}


def cpk(name, kinds, xyz, e):
    """CP2K 2026.2 꼴의 단일점 출력. kinds: [(종류, 원소, 기저, 유령인가)], xyz: [(종류, x, y, z)].
    유령 종류는 퍼텐셜 줄이 없고 좌표 블록의 Z(eff)가 0이다(실제 CP2K 출력과 같다)."""
    t = ["  **** **** ******  **  PROGRAM STARTED AT               2026-12-16 10:00:00.000",
         " CP2K| version string:                                       CP2K version 2026.2",
         f" GLOBAL| Project name                                             {name}",
         " GLOBAL| Run type                                                 ENERGY",
         f" CP2K| Input file name                                            {name}.inp",
         " FUNCTIONAL| PBE:", " QS| Density cutoff [a.u.]:                         200.0"]
    info = {lab: (el, ghost) for lab, el, _, ghost in kinds}
    for i, (lab, el, basis, ghost) in enumerate(kinds, 1):
        t += [f"  {i}. Atomic kind: {lab:<36s}Number of atoms:       {sum(a[0] == lab for a in xyz)}",
              f"     Orbital Basis Set                                        {basis}"]
        if not ghost:
            t.append(f"     GTH Potential information for                                    {POT[el]}")
    t += [f"                             - Atoms:                    {len(xyz)}", "",
          " MODULE QUICKSTEP: ATOMIC COORDINATES IN ANGSTROM", "",
          "   Atom Kind Element         X             Y             Z       Z(eff)     Mass"]
    labs = [k[0] for k in kinds]
    for i, (lab, x, y, z) in enumerate(xyz, 1):
        el, ghost = info[lab]
        zeff = 0.0 if ghost else {"H": 1.0, "O": 6.0, "F": 7.0}[el]
        t.append(f"  {i:5d} {labs.index(lab) + 1:4d} {el:2s} {ZNUM[el]:5d}  {x:12.6f}  {y:12.6f}  {z:12.6f}  {zeff:7.4f}  {1.0:7.4f}")
    t += ["", "  *** SCF run converged in     8 steps ***",
          f" ENERGY| Total FORCE_EVAL ( QS ) energy [hartree]            {e}",
          "  **** **** ******  **  PROGRAM ENDED AT                 2026-12-16 10:01:00.000"]
    return "\n".join(t) + "\n"


# HF···H2O (실제 CP2K 2026.2 시험 계산 cp/hfcp 와 같은 좌표)
WATER = [("O", 3.0, 4.5, 4.5), ("H", 3.96, 4.5, 4.5), ("H", 2.76, 5.43, 4.5)]
HF = [("F", 5.7, 4.5, 4.5), ("H", 6.62, 4.5, 4.5)]


def counterpoise(f_ghost=SR, h_ghost=SR, h_real=SR):
    """복합체, 유령 물을 둔 HF, 유령 HF를 둔 물. f_ghost·h_ghost는 물 계산의 유령 F·H 기저, h_real은 그 계산의 진짜 H 기저."""
    cplx = cpk("cplx", [("O", "O", SR, 0), ("H", "H", SR, 0), ("F", "F", SR, 0)],
               WATER + [("F", *HF[0][1:]), ("H", *HF[1][1:])], -42.06158488)
    hf = cpk("hf_cp", [("O_gh", "O", SR, 1), ("H_gh", "H", SR, 1), ("F", "F", SR, 0), ("H", "H", SR, 0)],
             [("O_gh", *WATER[0][1:]), ("H_gh", *WATER[1][1:]), ("H_gh", *WATER[2][1:])] + HF, -24.84165526)
    water = cpk("water_cp", [("O", "O", SR, 0), ("H", "H", h_real, 0), ("F_gh", "F", f_ghost, 1), ("H_gh", "H", h_ghost, 1)],
                WATER + [("F_gh", *HF[0][1:]), ("H_gh", *HF[1][1:])], -17.21991690)
    return dict(cplx=cplx, hf_cp=hf, water_cp=water)


class R4(unittest.TestCase):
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

    def cp(self, sub, **kw):
        r = self.scan(self.write(sub, **counterpoise(**kw)))
        return r, f"{r['cplx']['id']} - {r['hf_cp']['id']} - {r['water_cp']['id']}"

    # 1. 평형추 보정: 유령 원자의 기저도 그 원소의 기저로 비교한다
    def test_ghost_basis_differs_from_complex(self):
        r, f = self.cp("fdiff", f_ghost=GTH)
        self.assertEqual(r["water_cp"]["ghosts"], 2)
        out, x = self.derive("Ecp", f, "interaction")
        self.assertEqual(x["status"], "unusable", out)                  # 고치기 전에는 사용 가능
        self.assertIn(f"F 기저({GTH} / {SR})", out)
        self.assertNotIn("퍼텐셜", out)                                  # 유령에 퍼텐셜이 없는 것은 차이가 아니다
        out = self.run_("settings", self.led)
        same, diff = out.split("계산마다 다른")
        self.assertIn(f"F {SR} ← {r['cplx']['id']}, {r['hf_cp']['id']}; {GTH} ← {r['water_cp']['id']}", diff)
        self.assertIn(f"| basis | H: {SR}, O: {SR} |", same)
        self.assertIn("F: GTH-PBE-q7, H: GTH-PBE-q1, O: GTH-PBE-q6", same)

    def test_ghost_basis_same_as_complex_stays_usable(self):
        r, f = self.cp("same")
        out, x = self.derive("Ecp", f, "interaction")
        self.assertEqual(x["status"], "usable", out)
        self.assertNotIn("기저", "".join(x["reasons"]))
        self.assertIn("모두 덮는다", out)
        out = self.run_("settings", self.led)
        self.assertNotIn("계산마다 다른", out)
        self.assertIn(f"| basis | F: {SR}, H: {SR}, O: {SR} |", out)
        self.assertNotIn("없음", out)

    def test_ghost_h_basis_differs_inside_fragment(self):
        r, f = self.cp("hdiff", h_ghost=GTH)                           # 진짜 H는 SR, 유령 H만 다른 기저
        out, x = self.derive("Ecp", f, "interaction")
        self.assertEqual(x["status"], "unusable", out)
        self.assertIn(f"H 기저({GTH} · {SR} / {SR})", out)

    def test_ghost_only_fragment_set_is_still_compared_when_real_atoms_differ(self):
        r, f = self.cp("hreal", h_real=GTH, h_ghost=GTH)                # 물의 H 전체가 다른 기저(예전에도 잡던 경우)
        out, x = self.derive("Ecp", f, "interaction")
        self.assertEqual(x["status"], "unusable", out)
        self.assertIn(f"H 기저({GTH} / {SR})", out)

    # 2. settings: 한 원소의 기저만 다를 때 다른 원소의 기저가 사라지지 않는다
    def test_settings_keeps_identical_elements(self):
        h = lambda t: re.sub(r"(Atomic kind: H .*\n)\s+Orbital Basis Set.*\n", r"\1     Orbital Basis Set   " + GTH + "\n", t)
        self.write(cplx=cp2k("cplx", "ENERGY", {"Cl": 1, "H": 3, "O": 1}, [-32.0]),
                   hcl=h(cp2k("hcl", "ENERGY", {"Cl": 1, "H": 1}, [-15.0])),
                   h2o=cp2k("h2o", "ENERGY", {"O": 1, "H": 2}, [-17.0]))
        r = self.scan()
        out = self.run_("settings", self.led)
        same, diff = out.split("계산마다 다른")
        self.assertIn(f"| basis | Cl: {SR}, O: {SR} |", same)          # 고치기 전에는 어디에도 없었다
        self.assertIn(f"| basis | H {SR} ← {r['cplx']['id']}, {r['h2o']['id']}; {GTH} ← {r['hcl']['id']} |", diff)
        self.assertNotIn("H: ", same.split("| basis |")[1].split("\n")[0])

    # 3. 잘린 입력 이름이 많은 평평한 폴더: 폴더를 출력마다 다시 읽지 않는다
    def test_flat_folder_with_cut_input_names_is_fast(self):
        n, d = 1000, self.d / ("flat_folder_with_a_long_name_" + "x" * 30)
        d.mkdir()
        for i in range(n):
            name = f"run{i:05d}"
            t = cp2k(name, "GEO_OPT", {"H": 2}, [-1.1, -1.17], DONE)
            full = str(d / f"{name}.inp")
            (d / f"{name}.out").write_text(re.sub(r"(Input file name)\s+\S+", lambda m: m.group(1) + " " * 8 + full[:50], t))
            (d / f"{name}.inp").write_text(f"&GLOBAL\n  PROJECT {name}\n  RUN_TYPE GEO_OPT\n&END GLOBAL\n&MOTION\n  &CONSTRAINT\n"
                                           f"    &FIXED_ATOMS\n      LIST 1{' 2' * (i % 2)}\n    &END FIXED_ATOMS\n"
                                           "  &END CONSTRAINT\n&END MOTION\n")
        self.assertGreaterEqual(len(full), 51)                          # 이름이 정말 잘린다
        t0 = time.time()
        r = self.scan(d)
        self.assertLess(time.time() - t0, 6)                            # 고치기 전에는 1000개에 10초쯤(2000개 41초)
        self.assertEqual([r[f"run{i:05d}"]["settings"]["fixed_atoms"] for i in range(n)], [1 + i % 2 for i in range(n)])

    def test_cut_name_ambiguity_survives_the_folder_cache(self):
        d = self.d / ("a_rather_long_directory_name_made_by_a_job_script_" + "x" * 20)
        d.mkdir()
        for k in ("a", "b"):
            t = cp2k(k, "GEO_OPT", {"H": 2}, [-1.1, -1.17], DONE)
            (d / f"{k}.out").write_text(re.sub(r"(Input file name)\s+\S+", lambda m: m.group(1) + " " * 8 + str(d / "x.inp")[:50], t))
        (d / "a1.inp").write_text("&GLOBAL\n  PROJECT a\n  RUN_TYPE GEO_OPT\n&END GLOBAL\n")
        (d / "a2.inp").write_text("&GLOBAL\n  PROJECT a\n  RUN_TYPE GEO_OPT\n&END GLOBAL\n")
        (d / "b.inp").write_text("&GLOBAL\n  PROJECT b\n  RUN_TYPE GEO_OPT\n&END GLOBAL\n" + "&MOTION\n &CONSTRAINT\n"
                                 "  &FIXED_ATOMS\n   LIST 1\n  &END FIXED_ATOMS\n &END CONSTRAINT\n&END MOTION\n")
        (d / "c.inp").write_text("&GLOBAL\n  PROJECT b\n  RUN_TYPE ENERGY\n&END GLOBAL\n")
        r = self.scan(d)
        self.assertIn("a1.inp, a2.inp 가운데 어느 것인지 모름", r["a"]["settings"]["fixed_atoms"])
        self.assertEqual(r["b"]["settings"]["fixed_atoms"], 1)

    # 4. 같은 조각 여러 벌: 한 벌이 어긋나면 벌 수와 상관없이 확인 필요
    def dimers(self, sub, n, bad, ids=1):
        xyz = []
        for i in range(n):
            x, y, z = 3.0 * (i % 10), 3.0 * ((i // 10) % 10), 3.0 * (i // 100)
            xyz += [("H", x, y, z), ("H", x, y, z + 0.74)]
        if bad >= 0:
            el, x, y, z = xyz[2 * bad + 1]
            xyz[2 * bad + 1] = (el, x, y, z + 0.05)
        files = {"b_cl": cp2k("b_cl", "ENERGY", {"H": 2 * n}, [-1.17 * n - 0.5], xyz=xyz)}
        for k in range(ids):
            files[f"a_h2{k}"] = cp2k(f"a_h2{k}", "ENERGY", {"H": 2}, [-1.17], xyz=[("H", 0, 0, 0), ("H", 0, 0, 0.74)])
        r = self.scan(self.write(sub, **files))
        return r

    def test_many_copies_with_one_distorted(self):
        for n in (5, 20, 25, 200):
            for bad in (0, n - 1):
                self.led.unlink(missing_ok=True)
                r = self.dimers(f"d{n}_{bad}", n, bad)
                t0 = time.time()
                out, x = self.derive("Eint", f"{r['b_cl']['id']} - {n}*{r['a_h20']['id']}", "interaction")
                self.assertLess(time.time() - t0, 5)
                self.assertEqual(x["status"], "check", out)             # 고치기 전에는 20벌부터 사용 가능
                self.assertIn("모두 덮지 않는다", out)
            self.led.unlink()
            r = self.dimers(f"ok{n}", n, -1)
            out, x = self.derive("Eint", f"{r['b_cl']['id']} - {n}*{r['a_h20']['id']}", "interaction")
            self.assertEqual(x["status"], "usable", out)
            self.assertIn("모두 덮는다", out)

    def test_same_fragment_under_two_ids(self):
        r = self.dimers("two_ok", 24, -1, ids=2)
        f = f"{r['b_cl']['id']} - 12*{r['a_h20']['id']} - 12*{r['a_h21']['id']}"
        out, x = self.derive("Eint", f, "interaction")
        self.assertEqual(x["status"], "usable", out)
        self.assertIn("모두 덮는다", out)
        self.led.unlink()
        r = self.dimers("two_bad", 24, 23, ids=2)
        f = f"{r['b_cl']['id']} - 12*{r['a_h20']['id']} - 12*{r['a_h21']['id']}"
        t0 = time.time()
        out, x = self.derive("Eint", f, "interaction")
        self.assertLess(time.time() - t0, 5)
        self.assertEqual(x["status"], "check", out)
        self.assertIn("모두 덮지 않는다", out)

    def test_search_limit_is_check_not_usable(self):
        r = self.dimers("lim", 20, -1)
        led = json.loads(self.led.read_text())
        ids = {x["id"]: x for x in led["records"]}
        terms = M.parse_terms(f"{r['b_cl']['id']} - 20*{r['a_h20']['id']}")
        real = M.covers
        try:
            M.covers = lambda *a, **k: None                             # 한도를 넘은 것처럼
            d = M.evaluate("Eint", "interaction", terms, 1, ids)
        finally:
            M.covers = real
        self.assertEqual(d["status"], "check", d)
        self.assertIn("끝까지 검사하지 못했다", " ".join(d["reasons"]))
        d = M.evaluate("Eint", "interaction", terms, 1, ids)
        self.assertEqual(d["status"], "usable", d)

    def test_covers_limit_and_bounds(self):
        whole = [["H", float(i), 0.0, 0.0, 0] for i in range(40)]
        odd = [frozenset([i, j]) for i in range(19) for j in range(i + 1, 19)] + \
              [frozenset([i, j]) for i in range(19, 40) for j in range(i + 1, 40)]   # 홀수 원자 무리 둘: 덮을 수 없다
        t0 = time.time()
        self.assertIsNone(M.covers([(20, odd)], whole, limit=50))
        self.assertIsNone(M.covers([(20, odd)], whole))
        self.assertLess(time.time() - t0, 5)
        self.assertIs(M.covers([(20, [frozenset([2 * i, 2 * i + 1]) for i in range(19)])], whole), False)   # 자리 19곳에 20벌
        many = [["Ar", float(i), 0.0, 0.0, 0] for i in range(3000)]
        self.assertTrue(M.covers([(3000, [frozenset([i]) for i in range(3000)])], many))             # 되부름 없이
        two = [frozenset([0, 1]), frozenset([2, 3])]                    # 같은 분자를 다른 ID로 두 번
        self.assertTrue(M.covers([(1, two), (1, list(reversed(two)))], whole[:4]))
        self.assertIs(M.covers([(2, [frozenset([0, 1])]), (1, [frozenset([2, 3])])], whole[:6]), False)

    def test_covers_matches_brute_force(self):
        random.seed(4)
        for _ in range(1500):
            n = random.randint(1, 8)
            whole = [["H", 0.0, 0.0, 0.0, int(random.random() < 0.1)] for _ in range(n)]
            frags = []
            for _ in range(random.randint(1, 3)):
                size = min(random.randint(1, 3), n)
                frags.append((random.randint(1, 3), list({frozenset(random.sample(range(n), size))
                                                          for _ in range(random.randint(0, 6))})))
            total = frozenset(i for i, a in enumerate(whole) if not a[4])
            want = any(sum(map(len, ps)) == len(total) and frozenset().union(*ps) == total
                       for combo in itertools.product(*(itertools.combinations(o, k) for k, o in frags))
                       for ps in [[p for c in combo for p in c]])
            self.assertEqual(M.covers(frags, whole, limit=10 ** 6), want, (frags, whole))


TZ = "TZV2P-MOLOPT-GTH"
WAT = [a[1:] for a in WATER]
HFX = [a[1:] for a in HF]


def two_kinds(w_real=("Hw", SR), w_gh=("Hf_gh", TZ), h_real=("Hf", TZ), h_gh=("Hw_gh", SR)):
    """복합체는 물의 H(Hw)에 SR, HF의 H(Hf)에 TZV2P를 쓴다. 평형추 보정 조각의 진짜·유령 H 종류(이름, 기저)를 바꿔 본다
    (실제 CP2K 2026.2 시험 계산 rv4_derive/v1/swap 과 같은 꼴)."""
    cplx = cpk("cplx", [("O", "O", SR, 0), ("Hw", "H", SR, 0), ("F", "F", SR, 0), ("Hf", "H", TZ, 0)],
               [("O", *WAT[0]), ("Hw", *WAT[1]), ("Hw", *WAT[2]), ("F", *HFX[0]), ("Hf", *HFX[1])], -42.06)
    water = cpk("water_cp", [("O", "O", SR, 0), (w_real[0], "H", w_real[1], 0), ("F_gh", "F", SR, 1), (w_gh[0], "H", w_gh[1], 1)],
                [("O", *WAT[0]), (w_real[0], *WAT[1]), (w_real[0], *WAT[2]), ("F_gh", *HFX[0]), (w_gh[0], *HFX[1])], -17.22)
    hf = cpk("hf_cp", [("O_gh", "O", SR, 1), (h_gh[0], "H", h_gh[1], 1), ("F", "F", SR, 0), (h_real[0], "H", h_real[1], 0)],
             [("O_gh", *WAT[0]), (h_gh[0], *WAT[1]), (h_gh[0], *WAT[2]), ("F", *HFX[0]), (h_real[0], *HFX[1])], -24.84)
    return dict(cplx=cplx, hf_cp=hf, water_cp=water)


def rows(nrow, ncol, seed):
    """0.74 Å 간격 H 줄(줄 사이 3 Å)을 섞은 순서로. H2 조각은 줄마다 한 가지로만 덮인다."""
    xyz = [["H", 0.74 * c, 3.0 * r, 0.0, 0] for r in range(nrow) for c in range(ncol)]
    random.Random(seed).shuffle(xyz)
    return xyz


class R4b(unittest.TestCase):
    """두 번째 검증에서 나온 것: 한 원소의 두 종류가 기저를 맞바꾼 평형추 보정, 섞인 순서의 줄, 그 자리에서 고친 입력."""
    setUp, tearDown, run_, write, scan, derive = R4.setUp, R4.tearDown, R4.run_, R4.write, R4.scan, R4.derive

    def two(self, sub, **kw):
        r = self.scan(self.write(sub, **two_kinds(**kw)))
        return r, f"{r['cplx']['id']} - {r['hf_cp']['id']} - {r['water_cp']['id']}"

    # 1. 한 원소의 두 종류가 기저를 맞바꾸면 원소로 묶은 값은 같아 보인다: 같은 자리 원자끼리 비교한다
    def test_swapped_kinds_are_caught_by_site(self):
        r, f = self.two("swap", w_real=("Hw", TZ), w_gh=("Hf_gh", SR))    # 물의 H에 TZV2P, 유령 HF의 H에 SR
        self.assertEqual(r["cplx"]["xyz_kind"], ["O", "Hw", "Hw", "F", "Hf"])
        out, x = self.derive("Ecp", f, "interaction")
        self.assertEqual(x["status"], "unusable", out)                  # 고치기 전에는 사용 가능
        self.assertIn(f"H 기저(같은 자리 원자가 {r['water_cp']['id']} {TZ} / {r['cplx']['id']} {SR})", out)

    def test_swapped_kinds_with_the_same_names_are_caught_by_site(self):
        r, f = self.two("swapname", w_real=("Hf", TZ), w_gh=("Hw", SR))  # 종류 이름마다 값은 복합체와 같지만 원자가 바뀌었다
        out, x = self.derive("Ecp", f, "interaction")
        self.assertEqual(x["status"], "unusable", out)
        self.assertIn("H 기저(같은 자리 원자가", out)

    def test_two_kinds_in_the_right_place_stay_usable(self):
        r, f = self.two("ok")
        out, x = self.derive("Ecp", f, "interaction")
        self.assertEqual(x["status"], "usable", out)
        self.assertIn("같은 자리 원자끼리 비교했다(모두 같다): H 기저", out)
        self.assertIn("모두 덮는다", out)

    def test_two_kinds_without_atom_kinds_need_a_check(self):
        for sub, kw in (("old_swap", dict(w_real=("Hw", TZ), w_gh=("Hf_gh", SR))), ("old_ok", {})):
            self.led.unlink(missing_ok=True)
            r, f = self.two(sub, **kw)
            ids = {x["id"]: x for x in json.loads(self.led.read_text())["records"]}
            for x in ids.values():                                      # 원자마다 종류를 적지 않던 장부
                x.pop("xyz_kind", None)
            d = M.evaluate("Ecp", "interaction", M.parse_terms(f), 1, ids)
            self.assertEqual(d["status"], "check", d)
            self.assertIn("같은 원자에 같은 값을 썼는지 출력으로 확인하지 못했다", " ".join(d["reasons"]))

    def test_two_kinds_in_relative_energies(self):
        def h4(name, dz, labs):
            xyz = [(labs[0], 0, 0, 0), (labs[0], 0, 0, 0.74), (labs[1], 0, 3 + dz, 0), (labs[1], 0, 3 + dz, 0.74)]
            return cpk(name, [(labs[0], "H", SR, 0), (labs[1], "H", TZ, 0)], xyz, -2.3 - dz)
        r = self.scan(self.write("rel", a=h4("a", 0.0, ("Ha", "Hb")), b=h4("b", 0.5, ("Ha", "Hb")), c=h4("c", 1.0, ("H1", "H2"))))
        out, x = self.derive("dE", f"{r['b']['id']} - {r['a']['id']}", "relative")
        self.assertEqual(x["status"], "usable", out)                    # 종류 이름마다 기저가 같다
        out, x = self.derive("dE2", f"{r['c']['id']} - {r['a']['id']}", "relative")
        self.assertEqual(x["status"], "check", out)                     # 이름이 달라 어느 원자에 어느 기저인지 모른다
        self.assertIn(f"H 기저({SR} · {TZ})", out)

    # 2. 섞인 순서의 줄: 덮을 방법이 가장 적은 원자부터 고르면 바로 정해진다
    def test_shuffled_rows_decide_quickly(self):
        h2 = [["H", 0.0, 0.0, 0.0, 0], ["H", 0.74, 0.0, 0.0, 0]]
        for nrow, ncol, seed in ((20, 20, 0), (50, 10, 3), (10, 50, 7), (100, 30, 1)):
            whole = rows(nrow, ncol, seed)
            opts = M.placements(h2, whole)
            t0 = time.time()
            self.assertIs(M.covers([(nrow * ncol // 2, opts)], whole, limit=nrow * ncol // 2 + 5), True, (nrow, ncol))
            self.assertLess(time.time() - t0, 2)
            bad = [a[:] for a in whole]
            bad[0][1] += 0.05                                           # 한 원자가 어긋나면 덮을 수 없다
            self.assertIs(M.covers([(nrow * ncol // 2, M.placements(h2, bad))], bad), False)

    def test_shuffled_rows_derive(self):
        xyz = [tuple(a[:4]) for a in rows(20, 20, 0)]
        r = self.scan(self.write("rows", a_h2=cp2k("a_h2", "ENERGY", {"H": 2}, [-1.17], xyz=[("H", 0, 0, 0), ("H", 0.74, 0, 0)]),
                                 b_rows=cp2k("b_rows", "ENERGY", {"H": 400}, [-240.0], xyz=xyz)))
        out, x = self.derive("E", f"{r['b_rows']['id']} - 200*{r['a_h2']['id']}", "interaction")
        self.assertEqual(x["status"], "usable", out)                    # 고치기 전에는 경우가 너무 많아 확인 필요
        self.assertIn("모두 덮는다", out)

    # 3. 한 프로세스에서 입력을 그 자리에서 고치고 다시 읽으면 새 내용을 쓴다
    def test_input_edited_in_place_is_read_again(self):
        d = self.d / ("a_rather_long_directory_name_made_by_a_job_script_" + "x" * 20)
        d.mkdir()
        t = cp2k("run1", "GEO_OPT", {"H": 2}, [-1.1, -1.17], DONE)
        out = d / "run1.out"
        out.write_text(re.sub(r"(Input file name)\s+\S+", lambda m: m.group(1) + " " * 8 + str(d / "x.inp")[:50], t))
        inp, other = d / "a_run1.inp", d / "b.inp"
        put = lambda p, proj, lst: p.write_text(f"&GLOBAL\n  PROJECT {proj}\n  RUN_TYPE GEO_OPT\n&END GLOBAL\n&MOTION\n"
                                                f" &CONSTRAINT\n  &FIXED_ATOMS\n   LIST {lst}\n  &END FIXED_ATOMS\n"
                                                " &END CONSTRAINT\n&END MOTION\n")
        put(inp, "run1", "1 2")
        put(other, "zzz", "1")
        os.utime(out, (2e9, 2e9))                                       # 출력이 입력보다 나중
        fixed = lambda: M.parse_file(out)[0]["settings"]["fixed_atoms"]
        self.assertEqual(fixed(), 2)
        put(inp, "other", "1 2 3")                                      # 다른 PROJECT로 그 자리에서 고친다
        self.assertIn("PROJECT run1, RUN_TYPE GEO_OPT인 입력을 찾지 못함", fixed())   # 고치기 전에는 3
        put(inp, "run1", "1 2")
        self.assertEqual(fixed(), 2)
        put(other, "run1", "1")                                         # 다른 입력이 그 자리에서 같은 PROJECT가 된다
        self.assertIn("a_run1.inp, b.inp 가운데 어느 것인지 모름", fixed())


if __name__ == "__main__":
    unittest.main()
