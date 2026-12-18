"""QE 파서 세 번째 검토(2026-12-18)에서 나온 결함의 시험. 실행: python3 tests/test_review3_qe.py

줄 형식은 pw.x 소스의 FORMAT 문(electrons.f90, summary.f90, vcsmd.f90, dynamics_module.f90, makov_payne.f90,
fcp_module.f90, hubbard.f90, exx_base.f90, add_bfield.f90, report_mag.f90)과 공식 test-suite 기준 출력으로 확인했다.
두 번째 묶음(같은 날 재검토): k점은 입력의 K_POINTS와 출력 목록으로 견주고, 입력이 없으면 줄인 수가 다를 때 알린다.
자화 구속은 종류·목표·구속 에너지를, 외력은 한 일과 입력의 ATOMIC_FORCES를, 옛 버전 EXX는 k+q점 줄을 읽는다.
"""
import json, subprocess, sys, tempfile, unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from test_dft_evidence import QE, OK, S  # noqa: E402

DONE = "   JOB DONE.\n"
BANG = "!    total energy              =     -22.80000000 Ry"
THR = "     convergence threshold     =      1.0E-08\n"
RY_KBAR = 27.211386245988 / 2 * 1.602176634e-19 / (0.529177210903e-10) ** 3 / 1e8


def qe(tail=DONE, summary="", conv=OK, acc="0.00000001", nelec="8.00", kline=None, energy=None):
    """기본 Si 출력(test_dft_evidence.QE)에 줄을 끼운다. summary는 요약 끝, tail은 에너지 뒤에 들어간다."""
    t = QE % (nelec, acc, conv, tail)
    t = t.replace(THR, THR + summary, 1)
    if kline is not None:
        t = t.replace("     number of k points=    10  Marzari-Vanderbilt smearing, width (Ry)=  0.0200", kline, 1)
    if energy is not None:
        t = t.replace(BANG, energy, 1)
    return t


SMEAR = "  Marzari-Vanderbilt smearing, width (Ry)=  0.0200"
RECIP = ("     reciprocal axes: (cart. coord. in units 2 pi/alat)\n"
         "               b(1) = ( -1.000000 -1.000000  1.000000 )\n"
         "               b(2) = (  1.000000  1.000000  1.000000 )\n"
         "               b(3) = ( -1.000000  1.000000 -1.000000 )\n")
K_LIST = [(0.25, 0.25, 0.25, 0.5), (0.25, 0.25, 0.75, 1.5)]         # pw_scf/scf.out(2점 tpiba 목록)
K_AUTO = [(-0.25, 0.25, 0.25, 0.5), (0.25, -0.25, 0.75, 1.5)]       # pw_scf/scf-kauto.out(2 2 2 1 1 1): 같은 점을 다르게 적음
K_CRYS = [(0.25, 0.25, 0.25, 0.5), (0.25, 0.75, 0.75, 1.5)]         # pw_scf/scf-kcrys.out(crystal 목록)
K_OTHER = [(0.25, 0.25, 0.25, 0.5), (0.5, 0.0, 0.0, 1.5)]           # 수는 같고 다른 점


def klines(pts, n=None):
    """summary.f90 형식의 k점 수와 데카르트 목록(2π/alat)."""
    return (f"     number of k points={len(pts) if n is None else n:6d}{SMEAR}\n"
            "                       cart. coord. in units 2pi/alat\n"
            + "".join(f"        k({i:5d}) = ({x:12.7f}{y:12.7f}{z:12.7f}), wk ={w:12.7f}\n"
                      for i, (x, y, z, w) in enumerate(pts, 1))).rstrip("\n")


def pw_in(kcard, extra=""):
    return f" &system\n    ibrav=2, nat=2, ntyp=1,\n    ecutwfc = 50.0\n /\n{kcard}\n{extra}"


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

    def scan(self, **files):
        for k, v in files.items():
            (self.d / f"{k}.out").write_text(v)
        self.run_("scan", self.d, "-o", self.led)
        return {Path(r["file"]).stem: r for r in json.loads(self.led.read_text())["records"]}

    def derived(self, name):
        return next(x for x in json.loads(self.led.read_text())["derived"] if x["name"] == name)

    def derive(self, a, b, kind="relative", name="X"):
        out = self.run_("derive", self.led, name, f"{a['id']} - {b['id']}", "--kind", kind)
        return out, self.derived(name)

    def test_nan_scf_does_not_abort_scan(self):
        nan = qe(energy="     total energy              =              NaN Ry", acc="             NaN",
                 conv="convergence NOT achieved after 100 iterations: stopping", tail="")
        bang = qe(energy="!    total energy              =              NaN Ry")
        stars = qe(kline="     number of k points=******")             # I6 칸이 넘친 줄: 형식이 뜻밖이다
        r = self.scan(good=qe(), nan=nan, bang=bang, stars=stars)
        self.assertEqual(r["good"]["status"], "usable")                # 다른 파일도 장부에 들어간다
        for k in ("nan", "bang"):
            self.assertEqual(r[k]["status"], "unusable", k)
            self.assertIn("SCF 발산", " ".join(r[k]["reasons"]))
        self.assertIsNone(r["bang"]["energy_Ha"])
        self.assertEqual(r["stars"]["status"], "check")
        self.assertIn("읽지 못한 줄", " ".join(r["stars"]["reasons"]))

    def test_qcutz_line_is_parsed(self):
        q = ("     A smooth kinetic-energy cutoff is imposed at      20.0000 Ry\n"
             "     height of the smooth step-function =             150.0000 Ry\n"
             "     width of the smooth step-function  =               2.0000 Ry\n")
        r = self.scan(plain=qe(), qcutz=qe(summary=q))
        s = r["qcutz"]["settings"]
        self.assertEqual((r["qcutz"]["status"], s["ecutwfc_Ry"]), ("usable", 50.0))
        self.assertEqual(s["modified_ekin"], "ecfixed 20 Ry, qcutz 150 Ry, q2sigma 2 Ry")
        out, d = self.derive(r["qcutz"], r["plain"])
        self.assertEqual(d["status"], "unusable")
        self.assertIn("qcutz", out)

    def test_vcsmd_fire_damped_restarts(self):
        thr = lambda e: (f"     energy convergence thresh.=      {e}\n     force convergence thresh. =      1.0E-03\n"
                         "     press convergence thresh. =      5.0E-01\n")
        step = "\n     Entering Dynamics;  it =     2   time =  0.00484 pico-seconds\n"
        maxit = "\n     Maximum number of iterations reached, stopping\n" + DONE
        pr = ("\n     Parrinello-Rahman Damped Cell Dynamics Minimization:\n"
              "     convergence achieved, Efinal=   -22.80000000\n" + DONE)
        fire = "\n     Entering FIRE :        iteration =     3\n"
        damp = "\n     Entering Dynamics:    iteration =     3\n"
        verlet = ("\n     Entering Dynamics:    iteration =     3\n                           time     =   0.0010 "
                  "pico-seconds\n\n     The maximum number of steps has been reached.\n\n"
                  "     End of molecular dynamics calculation\n" + DONE)
        r = self.scan(prdone=qe(summary=thr("1.0E-04"), tail=step + pr),
                      vcrestart=qe(summary=thr("1.0E-04"), tail=step + maxit),
                      vcmd=qe(summary=thr("0.0E+00"), tail=step + maxit),
                      fire=qe(summary=thr("1.0E-04"), tail=fire), damped=qe(tail=damp), verlet=qe(tail=verlet))
        got = {k: (v["run_type"], v["status"]) for k, v in r.items()}
        self.assertEqual(got, {"prdone": ("vc-relax", "usable"), "vcrestart": ("vc-relax", "unusable"),
                               "vcmd": ("vc-md", "check"), "fire": ("relax", "unusable"),
                               "damped": ("relax", "unusable"), "verlet": ("md", "check")})
        self.assertIn("단계 한도", " ".join(r["vcrestart"]["reasons"]))
        self.assertIn("완료 문구 없음", " ".join(r["fire"]["reasons"]))

    def test_makov_payne_is_not_a_hard_setting(self):
        mp = ("\n     *********    MAKOV-PAYNE CORRECTION    *********\n\n"
              "     Makov-Payne correction with Madelung constant =   2.8373\n\n"
              "     Makov-Payne correction     0.15014000 Ry =  2.043 eV (1st order, 1/a0)\n"
              "                               -0.00000000 Ry = -0.000 eV (2nd order, 1/a0^3)\n"
              "                                0.15014000 Ry =  2.043 eV (total)\n\n"
              "!    Total+Makov-Payne energy  =     -22.64986000 Ry\n")
        r = self.scan(plain=qe(), mp=qe(tail=mp + DONE), ion=qe(nelec="7.00", tail=mp + DONE))
        self.assertNotIn("isolated", r["mp"]["settings"])
        self.assertIn("makov_payne", r["mp"]["settings"])
        self.assertAlmostEqual(r["mp"]["energy_Ha"], -11.4)          # '!' total energy 그대로
        _, d = self.derive(r["mp"], r["plain"])
        self.assertEqual(d["status"], "usable")
        self.assertIn("-11.32493000 Ha", " ".join(r["ion"]["notes"]))

    def test_target_pressure(self):
        vol = "     unit-cell volume          =     270.0000 (a.u.)^3\n"

        def vc(p):
            h = -22.8 + p / RY_KBAR * 270.0
            return qe(summary=vol, tail=(f"\n     number of bfgs steps      =    0\n\n     enthalpy           new  =  "
                                         f"   {h:.10f} Ry\n\n"
                                         "     bfgs converged in   1 scf cycles and   0 bfgs steps\n\n"
                                         f"     End of BFGS Geometry Optimization\n\n     Final enthalpy           =  "
                                         f"   {h:.10f} Ry\n" + DONE))
        r = self.scan(p0=vc(0.0), p500=vc(500.0), q500=vc(500.0))
        self.assertEqual([r[k]["run_type"] for k in ("p0", "p500")], ["vc-relax", "vc-relax"])
        self.assertNotIn("press_kbar", r["p0"]["settings"])
        self.assertEqual(r["p500"]["settings"]["press_kbar"], 500.0)
        self.assertIn("목표 압력 500 kbar", " ".join(r["p500"]["notes"]))
        out, d = self.derive(r["p500"], r["p0"])
        self.assertEqual(d["status"], "unusable")
        self.assertIn("목표 압력", out)
        out, d = self.derive(r["p500"], r["q500"], name="same")
        self.assertIn("ΔH", " ".join(d["notes"]))
        self.assertIn("목표 압력", self.run_("settings", self.led, "--ids", r["p0"]["id"]))

    def test_constraints_and_external_forces(self):
        ext = "     External forces energy    =      -0.48664735 Ry\n"
        lam = "     constraint energy (Ry) =      0.04110302\n     lambda                    =       1.00 Ry\n"
        bf = "     Magnetic field            =   0.0000000   0.0000000   0.1000000 Ry\n"
        r = self.scan(plain=qe(), ext=qe(tail=ext + DONE), cons=qe(tail=lam + DONE), bf=qe(tail=bf + DONE))
        self.assertEqual(r["cons"]["settings"]["mag_constraint"], "원자 자기 모멘트 또는 방향(구분 못함) 구속, λ = 1 Ry")
        self.assertEqual(r["bf"]["settings"]["bfield"], "외부 자기장 (0 0 0.1) Ry")
        out, d = self.derive(r["ext"], r["plain"])
        self.assertEqual(d["status"], "unusable")
        self.assertIn("외력", out)
        out, d = self.derive(r["cons"], r["plain"], name="c")
        self.assertEqual(d["status"], "check")
        self.assertIn("자화 구속", out)
        _, d = self.derive(r["bf"], r["plain"], name="b")
        self.assertEqual(d["status"], "unusable")

    def test_exx_fock_cutoff_and_qmesh(self):
        f = lambda c, q: (f"     cutoff for Fock operator  =     {c:8.4f}  Ry\n",
                          f"     EXX: q-point mesh:     {q}    {q}    {q}\n")
        a, b, c = f(160, 1), f(80, 1), f(160, 2)
        r = self.scan(a=qe(summary=a[0], tail=a[1] + DONE), b=qe(summary=b[0], tail=b[1] + DONE),
                      c=qe(summary=c[0], tail=c[1] + DONE))
        self.assertEqual((r["a"]["settings"]["ecutfock_Ry"], r["c"]["settings"]["exx_qmesh"]), (160.0, "2x2x2"))
        out, d = self.derive(r["a"], r["b"], "other")
        self.assertEqual(d["status"], "unusable")
        self.assertIn("ecutfock", out)
        out, d = self.derive(r["a"], r["c"], "other", name="q")
        self.assertEqual(d["status"], "check")
        self.assertIn("EXX q점", out)

    def test_fcp_target_potential(self):
        fcp = lambda mu: (f"\n     >>>> FCP Relaxation is activated <<<<<\n     Initial Total Charge =     0.000000 e\n"
                          f"     Target Fermi Energy  =    {mu:9.6f} Ry\n                          =    "
                          f"{mu * 13.605693:9.6f} eV\n")
        r = self.scan(m=qe(summary=fcp(-0.30)), p=qe(summary=fcp(-0.36)), q=qe(summary=fcp(-0.30)))
        self.assertEqual(r["m"]["settings"]["fcp"], "FCP, 목표 페르미 준위 -4.08171 eV")
        self.assertIsNone(r["m"]["settings"]["charge"])               # 전자 수가 계산 중에 바뀐다
        self.assertIn("전하는 비교하지 않는다", " ".join(r["m"]["notes"]))
        out, d = self.derive(r["m"], r["p"], "other")
        self.assertEqual(d["status"], "unusable")
        self.assertIn("FCP", out)
        _, d = self.derive(r["m"], r["q"], "other", name="same")
        self.assertNotIn("전하", " ".join(d["reasons"]))

    def test_spin_soc_and_occupations(self):
        soc = "     Noncollinear calculation with spin-orbit\n\n"
        nosoc = "     Noncollinear calculation without spin-orbit\n\n"
        lsda = ("\n     Starting magnetic structure \n     atomic species   magnetization\n"
                "        Si           0.500\n\n")
        tet = "     number of k points=    10 (tetrahedron method)"
        opt = "     [opt_tetra]  Optimized tetrahedron method is used.\n"
        fixed = "     number of k points=    10"
        r = self.scan(soc=qe(summary=soc), nosoc=qe(summary=nosoc), lsda=qe(summary=lsda), plain=qe(),
                      tet=qe(summary=opt, kline=tet), fixed=qe(kline=fixed),
                      fixmag=qe(summary=lsda, nelec="8.00 (up:   5.00, down:   3.00)"))
        s = {k: v["settings"] for k, v in r.items()}
        self.assertEqual((s["soc"]["spin_orbit"], s["soc"]["spin_treatment"]), ("스핀-궤도 결합", "비공선 스핀"))
        self.assertNotIn("spin_orbit", s["nosoc"])
        self.assertEqual([s[k]["spin_treatment"] for k in ("lsda", "plain", "fixmag")],
                         ["스핀 분극(공선)", "스핀 비편극", "스핀 분극(공선), 총 자화 2 고정"])
        self.assertEqual((s["tet"]["smearing"], s["fixed"]["smearing"]), ("사면체법(optimized)", "고정 점유"))
        out, d = self.derive(r["soc"], r["nosoc"])
        self.assertEqual(d["status"], "unusable")
        self.assertIn("스핀-궤도", out)
        out, d = self.derive(r["lsda"], r["plain"], name="sp")
        self.assertEqual(d["status"], "check")                        # 스핀 분극 차이는 확인 필요로만 둔다
        self.assertIn("스핀 처리", out)
        out = self.run_("settings", self.led, "--ids", f"{r['soc']['id']},{r['tet']['id']}")
        self.assertIn("spin_orbit", out)
        self.assertIn("사면체법", out)

    def test_kpoints_compare_mesh_not_irreducible_count(self):
        inp = lambda mesh, nat=2: (f" &system\n    ibrav=2, nat={nat}, ntyp=1,\n    ecutwfc = 50.0\n /\n"
                                   f"K_POINTS {{automatic}}\n {mesh}\n")
        (self.d / "a.in").write_text(inp("4 4 4 1 1 1"))
        (self.d / "renamed.in").write_text(inp("4 4 4 1 1 1"))          # 출력이 적은 입력 이름
        (self.d / "c.in").write_text(inp("8 8 8 0 0 0"))
        (self.d / "d.in").write_text(inp("8 8 8 0 0 0", nat=3))        # 다른 계산의 입력: 쓰지 않는다
        k32 = "     number of k points=    32  Marzari-Vanderbilt smearing, width (Ry)=  0.0200"
        r = self.scan(a=qe(), b=qe(kline=k32).replace(THR, THR + "     Reading input from renamed.in\n", 1),
                      c=qe(), d=qe(kline=k32), e=qe(kline=k32))
        s = {k: v.get("qe_extra", {}).get("k_input") for k, v in r.items()}
        self.assertEqual(s, {"a": "4x4x4, 이동 1 1 1", "b": "4x4x4, 이동 1 1 1", "c": "8x8x8", "d": None, "e": None})
        out, d = self.derive(r["a"], r["b"])                          # 대칭 때문에 k점 수만 다르다
        self.assertEqual(d["status"], "usable", out)
        out, d = self.derive(r["a"], r["c"], name="mesh")
        self.assertEqual(d["status"], "check")
        self.assertIn("k점 격자", out)
        out, d = self.derive(r["d"], r["e"], name="none")             # 격자를 모르면 k점 수를 비교하지 않는다
        self.assertNotIn("k점", " ".join(d["reasons"]))
        self.assertIn("K_POINTS", self.run_("settings", self.led, "--ids", r["d"]["id"]))

    def test_kpoints_without_inputs_or_written_differently(self):
        r = self.scan(lst=qe(summary=RECIP, kline=klines(K_LIST)), auto=qe(summary=RECIP, kline=klines(K_AUTO)),
                      crys=qe(summary=RECIP, kline=klines(K_CRYS)), other=qe(summary=RECIP, kline=klines(K_OTHER)),
                      gam=qe(summary=RECIP, kline=klines([(0, 0, 0, 2.0)])),
                      cnt=qe(summary=RECIP, kline=klines(K_LIST, n=10)))   # 수만 바꾼 줄: 목록이 덜 나와 지문이 없다
        out, d = self.derive(r["gam"], r["lst"], "other")              # 입력이 없으면 줄인 수라도 견준다
        self.assertEqual(d["status"], "check", out)
        self.assertIn("대칭으로 줄인 k점 수가 다르다", out)
        self.assertIn("입력에서 같은 격자인지 확인", out)
        out, d = self.derive(r["cnt"], r["lst"], "other", name="cnt")
        self.assertEqual(d["status"], "check", out)
        for k in ("auto", "crys"):                                     # 회전·역격자 이동으로 겹치는 목록
            out, d = self.derive(r[k], r["lst"], "other", name=k)
            self.assertEqual(d["status"], "usable", out)
        out, d = self.derive(r["other"], r["lst"], "other", name="o")
        self.assertEqual(d["status"], "check", out)
        self.assertIn("출력의 k점 목록이 다르다", out)
        out, d = self.derive(r["auto"], r["lst"], name="rel")         # 같은 계산을 다르게 적은 것: 쌍둥이 경고는 그대로
        self.assertIn("시작 구조와 설정이 같다", out)

    def test_kpoints_inputs_written_differently_or_same_kind_differs(self):
        (self.d / "lst.in").write_text(pw_in("K_POINTS\n 2\n 0.25 0.25 0.25 1.0\n 0.25 0.25 0.75 3.0"))
        (self.d / "auto.in").write_text(pw_in("K_POINTS automatic\n 2 2 2 1 1 1"))
        (self.d / "crys.in").write_text(pw_in("K_POINTS {crystal}\n 2\n 0.0 0.25 0.0 1.0\n 0.25 0.75 0.25 3.0"))
        (self.d / "auto4.in").write_text(pw_in("K_POINTS automatic\n 4 4 4 0 0 0"))   # 같은 방식인데 다른 격자
        (self.d / "lst2.in").write_text(pw_in("K_POINTS\n 2\n 0.25 0.25 0.25 1.0\n 0.5 0.0 0.0 3.0"))
        r = self.scan(**{k: qe(summary=RECIP, kline=klines(K_LIST if k != "auto" else K_AUTO))
                         for k in ("lst", "auto", "crys", "auto4", "lst2")})
        self.assertEqual(r["crys"]["qe_extra"]["k_input"], "2점 목록(crystal)")
        for k in ("auto", "crys"):
            out, d = self.derive(r[k], r["lst"], "other", name=k)
            self.assertEqual(d["status"], "usable", out)
        out, d = self.derive(r["auto4"], r["auto"], "other", name="a4")
        self.assertEqual(d["status"], "check", out)
        self.assertIn("k점 격자가 다르다(입력 K_POINTS: 4x4x4 / 2x2x2, 이동 1 1 1)", out)
        out, d = self.derive(r["lst2"], r["lst"], "other", name="l2")  # 점 수가 같은 목록도 내용으로 견준다
        self.assertEqual(d["status"], "check", out)
        self.assertIn("목록 내용이 다르다", out)
        out = self.run_("settings", self.led, "--ids", f"{r['auto']['id']},{r['lst']['id']}")
        self.assertIn("k_points(입력)", out)
        self.assertIn("2x2x2, 이동 1 1 1 ← " + r["auto"]["id"], out)
        self.assertIn("n_kpoints(대칭으로 줄인 수)", out)
        (self.d / "nl_a.in").write_text(pw_in("K_POINTS automatic\n 2 2 2 1 1 1"))
        (self.d / "nl_b.in").write_text(pw_in("K_POINTS\n 2\n 0.25 0.25 0.25 1.0\n 0.25 0.25 0.75 3.0"))
        r = self.scan(nl_a=qe(), nl_b=qe())                           # 출력에 목록이 없다(100개 이상일 때처럼)
        out, d = self.derive(r["nl_a"], r["nl_b"], "other", name="nl")
        self.assertEqual(d["status"], "check", out)
        self.assertIn("k점을 다른 방식으로 적었다", out)
        self.assertIn("출력에 k점 목록이 없어", out)

    def test_constraint_kind_target_and_penalty(self):
        nc = "     Noncollinear calculation without spin-orbit\n\n"
        lsda = "\n     Starting magnetic structure \n     atomic species   magnetization\n        Si           0.500\n\n"
        lam = "     lambda                    =       1.00 Ry\n"
        ce = lambda e: f"     constraint energy (Ry) = {e:15.8f}\n"
        mom = "     constrained moment :     3.984779    0.000000    0.348623\n"
        ang = "     constrained theta [deg] :    90.000000\n"
        col = "     atom    1 (R=0.302)  charge=  6.6512  magn=  2.1234   constr=  1.0000\n"
        tot = ("\n     Constraint on the polar angle of the magnetization\n"
               "     theta (target):   30.00000     (  45.00000)\n"
               "     E_constraint:      0.000123456 (lambda:    1.000000000)\n")
        r = self.scan(atom=qe(summary=nc, tail=ce(0.0363) + mom + lam + DONE),
                      atom2=qe(summary=nc, tail=ce(1.3374) + mom + lam + DONE),
                      dirn=qe(summary=nc, tail=ce(0.0) + ang + lam + DONE),
                      col=qe(summary=lsda, tail=ce(0.01) + col + lam + DONE),
                      tot=qe(summary=nc, tail=tot + DONE), plain=qe(summary=nc))
        s = {k: v["settings"].get("mag_constraint") for k, v in r.items()}
        self.assertEqual(s, {"atom": "원자 자기 모멘트 구속(목표 3.985 0 0.349), λ = 1 Ry",
                             "atom2": "원자 자기 모멘트 구속(목표 3.985 0 0.349), λ = 1 Ry",
                             "dirn": "원자 자화 방향 구속(목표 극각 90°), λ = 1 Ry",
                             "col": "원자 자기 모멘트 구속(목표 1), λ = 1 Ry",
                             "tot": "총 자화 극각 구속(목표 극각 45°), λ = 1 Ry", "plain": None})
        self.assertIn("구속 에너지(0.0363 Ry)를 '!' 에너지에 더하지 않는다", " ".join(r["atom"]["notes"]))
        out, d = self.derive(r["dirn"], r["atom"], "other")            # 방향 구속과 모멘트 구속은 다른 설정
        self.assertEqual(d["status"], "check", out)
        self.assertIn("자화 구속", " ".join(d["reasons"]))
        out, d = self.derive(r["atom"], r["atom2"], "other", name="pen")
        self.assertEqual(d["status"], "usable", out)
        self.assertIn("구속 에너지 " + r["atom"]["id"] + " 0.0363 Ry, " + r["atom2"]["id"] + " 1.3374 Ry", out)

    def test_external_forces_work_and_input(self):
        ext = lambda e: f"     External forces energy    = {e:17.8f} Ry\n"
        f1 = "ATOMIC_FORCES\n Si 0.0 0.0 0.1\n Si 0.0 0.0 -0.1\n"
        f2 = "ATOMIC_FORCES\n Si 0.0 0.0 0.2\n Si 0.0 0.0 -0.2\n"
        r = self.scan(a=qe(tail=ext(-0.48664735) + DONE), b=qe(tail=ext(-0.97329470) + DONE))
        out, d = self.derive(r["a"], r["b"], "other")                  # 외력 값은 출력에 없다
        self.assertEqual(d["status"], "check", out)
        self.assertIn("외력(ATOMIC_FORCES) 값은 출력에 없어", out)
        self.assertIn(f"{r['a']['id']} -0.486647 Ry, {r['b']['id']} -0.973295 Ry", out)
        self.assertIn("외력(ATOMIC_FORCES)이 한 일이 들어 있다", " ".join(r["a"]["notes"]))
        for k, f in (("c", f1), ("d", f1), ("e", f2)):
            (self.d / f"{k}.in").write_text(pw_in("K_POINTS automatic\n 2 2 2 0 0 0", f))
        r = self.scan(c=qe(tail=ext(-0.4) + DONE), d=qe(tail=ext(-0.5) + DONE), e=qe(tail=ext(-0.9) + DONE))
        out, d = self.derive(r["c"], r["d"], "other", name="same")    # 입력의 외력이 같으면 메모만 남긴다
        self.assertEqual(d["status"], "usable", out)
        self.assertIn("외력이 한 일", out)
        out, d = self.derive(r["c"], r["e"], "other", name="diff")
        self.assertEqual(d["status"], "check", out)

    def test_exx_qmesh_of_older_versions(self):
        hyb = "     EXX-fraction              =        0.20\n"
        bang = "!!   total energy              =     -22.80000000 Ry"
        same = "     EXX: grid of k+q points same as grid of k-points\n"
        grid8 = "     EXX: setup a grid of 8 q-points centered on each k-point\n"
        new1 = "     EXX: q-point mesh:     1    1    1\n" + same
        new2 = "     EXX: q-point mesh:     2    2    2\n     EXX: setup a grid of 16 q-points centered on each k-point\n"
        r = self.scan(**{k: qe(summary=hyb + v, energy=bang) for k, v in
                         (("old1", same), ("old8", grid8), ("new1", new1), ("new2", new2))})
        q = {k: v["settings"].get("exx_qmesh") for k, v in r.items()}
        self.assertEqual(q, {"old1": "1x1x1", "old8": "k+q점 8개(q 격자는 출력에 없음)", "new1": "1x1x1",
                             "new2": "2x2x2"})
        out, d = self.derive(r["old1"], r["new1"], "other")            # 6.x와 7.x의 같은 q 격자
        self.assertEqual(d["status"], "usable", out)
        out, d = self.derive(r["old8"], r["old1"], "other", name="q")
        self.assertEqual(d["status"], "check", out)
        self.assertIn("EXX q점 격자", out)
        self.assertIn("EXX q점 격자(nqx1", self.run_("settings", self.led, "--ids", r["old8"]["id"]))
        self.assertNotIn("EXX q점 격자(nqx1", self.run_("settings", self.led, "--ids", r["new2"]["id"]))

    def test_hubbard_j0_kept_apart_from_j(self):
        dud = lambda j0: ("     Hubbard projectors: atomic\n"
                          "     Hubbard parameters of DFT+U (Dudarev formulation) in eV:\n"
                          "     U(Si-3p)   =  5.0000\n" + (f"     J0(Si-3p)  =  {j0:.4f}\n" if j0 else ""))
        lie = ("     Hubbard projectors: atomic\n     Hubbard parameters of DFT+U (Liechtenstein formulation) in eV:\n"
               "     U(Si-3d)   =  2.2000\n     J(Si-3d)   =  1.7500\n     B(Si-3d)   =  0.2009\n")
        old = ("     Simplified LDA+U calculation (l_max = 1) with parameters (eV):\n"
               "     atomic species    L          U    alpha       J0     beta\n"
               "        Si             1     5.0000   0.0000   1.0000   0.0000\n\n")
        r = self.scan(j0=qe(summary=dud(1.0)), noj0=qe(summary=dud(0)), lie=qe(summary=lie), old=qe(summary=old))
        s = {k: v["settings"] for k, v in r.items()}
        self.assertEqual(s["j0"]["J0_eV"], {"Si": 1.0})
        self.assertNotIn("J_eV", s["j0"])
        self.assertEqual((s["old"].get("J0_eV"), s["old"].get("J_eV")), ({"Si": 1.0}, None))
        self.assertEqual((s["lie"]["J_eV"], s["lie"]["hubbard_BE_eV"]), ({"Si": 1.75}, {"Si": "B 0.2009"}))
        out, d = self.derive(r["j0"], r["noj0"])
        self.assertEqual(d["status"], "unusable")
        self.assertIn("J0", out)
        self.assertIn("J0_eV", self.run_("settings", self.led, "--ids", r["j0"]["id"]))

    # 3차 검증: 같은 이름의 입력을 여러 출력이 함께 쓰면(옮기면서 시각이 같아짐) 입력을 믿지 않는다
    def test_stale_shared_input_with_different_k_lists(self):
        (self.d / "si.in").write_text(pw_in("K_POINTS\n 2\n 0.25 0.25 0.25 1.0\n 0.25 0.25 0.75 3.0"))
        read = "     Reading input from si.in\n\n     48 Sym. Ops., with inversion, found\n" + RECIP
        r = self.scan(k2=qe(summary=read, kline=klines(K_LIST)), k1=qe(summary=read, kline=klines([(0.0, 0.0, 0.0, 2.0)])))
        self.assertEqual(r["k1"]["qe_extra"].get("k_input_sig"), r["k2"]["qe_extra"].get("k_input_sig"))
        out, d = self.derive(r["k1"], r["k2"], "other")
        self.assertEqual(d["status"], "check", out)
        self.assertIn("입력 파일이 이 계산의 것이 아닐 수 있으니", out)

if __name__ == "__main__":
    unittest.main()
