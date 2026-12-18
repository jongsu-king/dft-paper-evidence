"""실행: python3 tests/test_dft_evidence.py"""
import json, re, subprocess, sys, tempfile, unittest
from pathlib import Path

S = Path(__file__).resolve().parent.parent / "scripts" / "dft_evidence.py"


def cp2k(name, run, atoms, energies, opt=None, end=True, cutoff=200.0, scf=True, outer=None, xyz=None, u=None, mo=None,
         basis="DZVP-MOLOPT-SR-GTH", kind=None, gamma=False, tail=()):
    t = [f"  **** **** ******  **  PROGRAM STARTED AT               2026-12-16 10:00:00.000",
         " CP2K| version string:                                       CP2K version 2026.2",
         f" GLOBAL| Project name                                             {name}",
         f" GLOBAL| Run type                                                 {run}",
         f" CP2K| Input file name                                            {name}.inp",
         " FUNCTIONAL| PBE:", f" QS| Density cutoff [a.u.]:                         {cutoff}"]
    for i, (el, n) in enumerate(atoms.items(), 1):
        t += [f"  {i}. Atomic kind: {el}                                     Number of atoms:       {n}",
              f"     Orbital Basis Set                                        {basis}"]
        if u and el in u:
            t.append(f"     U(eff) [eV]:                                                 {u[el]:.6f}")
    t.append(f"                             - Atoms:                    {sum(atoms.values())}")
    if xyz:                                                     # CP2K 2026.2 좌표 블록과 같은 칸
        t += [" MODULE QUICKSTEP: ATOMIC COORDINATES IN ANGSTROM", "",
              "  Atom Kind Element       X           Y           Z          Z(eff)       Mass", ""]
        kinds = list(atoms)
        t += [f"  {i:6d} {kinds.index((kind or {}).get(el, el)) + 1:5d} {el:2s} {8 if el == 'O' else 1:4d}  {x:10.6f}  {y:10.6f}  {z:10.6f}"
              f"  {6.0 if el == 'O' else 1.0:10.4f}  {15.9994 if el == 'O' else 1.008:11.4f}"
              for i, (el, x, y, z) in enumerate(xyz, 1)] + [""]
    for spin, rows in (mo or {}).items():                       # k점 고유값 표(CP2K 2026.2 형식)
        for k, kp in enumerate(rows, 1):
            t += [f" MO| {spin}EIGENVALUES AND OCCUPATION NUMBERS" + ("" if gamma else f" FOR K POINT {k}"), " MO|",
                  " MO|  Index      Eigenvalue [a.u.]        Eigenvalue [eV]             Occupation"]
            t += [f" MO|   {i:4d}         {e / 27.211386:14.6f}        {e:14.6f}          {o:12.6f}" for i, (e, o) in enumerate(kp, 1)]
            if gamma:
                h = max(e for e, o in kp if o > 0)
                t.append(f" MO| E(Fermi):           {h / 27.211386:.6f} a.u.         {h:.6f} eV")
    for i, e in enumerate(energies):
        ok = scf or i < len(energies) - 1
        t.append("  *** SCF run converged in     8 steps ***" if ok else "  Leaving inner SCF loop after reaching     4 steps.")
        if outer:
            t.append(outer)
        t.append(f" ENERGY| Total FORCE_EVAL ( QS ) energy [hartree]            {e}")
    if opt:
        t.append(opt)
    t += list(tail)
    if end:
        t.append("  **** **** ******  **  PROGRAM ENDED AT                 2026-12-16 10:01:00.000")
    return "\n".join(t) + "\n"


DONE = " ***                    GEOMETRY OPTIMIZATION COMPLETED                      ***"
MAXS = " *** MAXIMUM NUMBER OF OPTIMIZATION STEPS REACHED ***"
# pw.x 7.x 출력 형식(공식 test-suite 기준 출력과 소스의 FORMAT 문으로 확인한 줄)
QE = """     Program PWSCF v.7.2 starts on 16Dec2026 at 10:00:00
     lattice parameter (alat)  =      10.2000  a.u.
     number of atoms/cell      =            2
     number of electrons       =         %s
     kinetic-energy cutoff     =      50.0000  Ry
     charge density cutoff     =     400.0000  Ry
     convergence threshold     =      1.0E-08
     Exchange-correlation= PBE
                           (   1   4   3   4   0   0   0)

     crystal axes: (cart. coord. in units of alat)
               a(1) = (  -0.500000   0.000000   0.500000 )
               a(2) = (   0.000000   0.500000   0.500000 )
               a(3) = (  -0.500000   0.500000   0.000000 )

     atomic species   valence    mass     pseudopotential
        Si             4.00    28.08600     Si( 1.00)

     site n.     atom                  positions (alat units)
         1           Si  tau(   1) = (   0.0000000   0.0000000   0.0000000  )
         2           Si  tau(   2) = (   0.2500000   0.2500000   0.2500000  )

     number of k points=    10  Marzari-Vanderbilt smearing, width (Ry)=  0.0200
     highest occupied, lowest unoccupied level (ev):     6.2000    6.8100
!    total energy              =     -22.80000000 Ry
     estimated scf accuracy    <       %s Ry
     %s
%s"""
OK = "convergence has been achieved in  9 iterations"


class T(unittest.TestCase):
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
            for inp in re.findall(r"Input file name\s+(\S+)", v):    # 고정 원자 없는 입력
                (self.d / inp).write_text("&GLOBAL\n  PROJECT x\n&END GLOBAL\n")
        self.run_("scan", self.d, "-o", self.led)
        return {Path(r["file"]).stem: r for r in json.loads(self.led.read_text())["records"]}

    def test_status(self):
        w = {"O": 1, "H": 2}
        r = self.scan(
            good=cp2k("good", "ENERGY", w, [-17.2]), relaxed=cp2k("relaxed", "GEO_OPT", w, [-17.1, -17.2], DONE),
            maxed=cp2k("maxed", "GEO_OPT", w, [-17.1, -17.2], MAXS), killed=cp2k("killed", "GEO_OPT", w, [-17.1], end=False),
            badscf=cp2k("badscf", "ENERGY", w, [-17.2], scf=False), noend=cp2k("noend", "ENERGY", w, [-17.2], end=False),
            rescued=cp2k("rescued", "ENERGY", w, [-17.2], scf=False, outer="  outer SCF loop converged in   2 iterations or   24 steps"),
            early=cp2k("early", "GEO_OPT", w, [-17.1, -17.2], DONE).replace("*** SCF run converged in     8 steps ***", "Leaving inner SCF loop after reaching     4 steps.", 1))
        self.assertEqual({k: v["status"] for k, v in r.items()}, {
            "good": "usable", "relaxed": "usable", "maxed": "unusable", "killed": "unusable", "badscf": "unusable",
            "noend": "check", "rescued": "usable", "early": "check"})
        self.assertEqual(r["good"]["settings"]["cutoff_Ry"], 400.0)
        self.assertEqual(r["good"]["elements"], {"O": 1, "H": 2})

    def test_two_runs_and_name_mismatch(self):
        a = cp2k("slab_X", "ENERGY", {"Pb": 1}, [-3.0])
        self.scan(OIDTBR=a + a)
        recs = json.loads(self.led.read_text())["records"]
        self.assertEqual(len(recs), 2)
        self.assertTrue(all(any("실행 2개" in n for n in r["notes"]) and any("slab_X" in n for n in r["notes"]) for r in recs))

    def test_qe(self):
        r = self.scan(si=QE % ("8.00", "0.00000001", OK, "   JOB DONE.\n"),
                      bad=QE % ("8.00", "0.00000001", "convergence NOT achieved after 100 iterations: stopping", ""),
                      forced=QE % ("8.00", "0.00012000", OK, "   JOB DONE.\n"),
                      cation=QE % ("7.00", "0.00000001", OK, "   JOB DONE.\n"))
        self.assertEqual({k: v["status"] for k, v in r.items()},
                         {"si": "usable", "bad": "unusable", "forced": "unusable", "cation": "usable"})
        si = r["si"]
        self.assertAlmostEqual(si["energy_Ha"], -11.4)
        self.assertEqual((si["settings"]["ecutwfc_Ry"], si["elements"], si["gaps_eV"]), (50.0, {"Si": 2}, {"전체": 0.61}))
        self.assertEqual((si["settings"]["charge"], r["cation"]["settings"]["charge"]), (0.0, 1.0))
        self.assertEqual((si["settings"]["functional"], si["settings"]["xc_id"]), ("PBE", "1 4 3 4 0 0"))
        self.assertAlmostEqual(si["settings"]["cell_A"]["a"], 3.8168, 3)
        self.assertIn("scf_must_converge", " ".join(r["forced"]["reasons"]))
        self.run_("derive", self.led, "ion", f"{r['cation']['id']} - {si['id']}", "--kind", "relative")
        self.assertIn("전하", " ".join(self.derived("ion")["reasons"]))

    def _system(self, **kw):
        w, d = {"O": 1, "H": 2}, {"O": 2, "H": 4}
        r = self.scan(dimer=cp2k("dimer", "GEO_OPT", d, [-34.448287663682], DONE),
                      fa=cp2k("fa", "ENERGY", w, [-17.219988490715]), fb=cp2k("fb", "ENERGY", w, [-17.219951984389]),
                      mono=cp2k("mono", "GEO_OPT", w, [-17.220137930816], DONE, **kw))
        return {k: v["id"] for k, v in r.items()}

    def derived(self, name):
        return next(x for x in json.loads(self.led.read_text())["derived"] if x["name"] == name)

    def test_derive(self):
        i = self._system()
        self.run_("derive", self.led, "E_int", f"{i['dimer']} - {i['fa']} - {i['fb']}", "--kind", "interaction")
        self.run_("derive", self.led, "E_ads", f"{i['dimer']} - 2*{i['mono']}", "--kind", "adsorption")
        self.run_("derive", self.led, "wrong", f"{i['dimer']} - {i['fa']} - {i['fb']}", "--kind", "adsorption")
        self.run_("derive", self.led, "atoms", f"{i['dimer']} - {i['mono']}", "--kind", "relative")
        self.assertAlmostEqual(self.derived("E_int")["value_eV"], -0.2271386, 6)
        self.assertAlmostEqual(self.derived("E_ads")["value_eV"], -0.2180122, 6)
        self.assertEqual([self.derived(n)["status"] for n in ("E_int", "E_ads", "wrong", "atoms")],
                         ["usable", "usable", "check", "unusable"])

    def test_different_cutoff_is_rejected(self):
        i = self._system(cutoff=300.0)
        out = self.run_("derive", self.led, "E_ads", f"{i['dimer']} - 2*{i['mono']}", "--kind", "adsorption")
        self.assertIn("사용 불가", out)
        self.assertIn("CUTOFF", out)

    def test_rescan_keeps_ids_and_updates_derived(self):
        i = self._system()
        self.run_("derive", self.led, "E_ads", f"{i['dimer']} - 2*{i['mono']}", "--kind", "adsorption")
        r = self.scan(aaa=cp2k("aaa", "ENERGY", {"H": 2}, [-1.1]), mono=cp2k("mono", "GEO_OPT", {"O": 1, "H": 2}, [-17.22], MAXS))
        self.assertEqual({k: r[k]["id"] for k in i}, i)
        self.assertEqual(self.derived("E_ads")["status"], "unusable")

    def test_kpoint_gap(self):
        mo = {"": [[(-5.0, 2.0), (1.0, 2.0), (3.5, 0.0)], [(-4.0, 2.0), (1.4, 2.0), (2.9, 0.0)]]}
        r = self.scan(kp=cp2k("kp", "ENERGY", {"Si": 2}, [-7.9], mo=mo))
        self.assertEqual(r["kp"]["gaps_eV"], {"전체": 1.5})        # 간접 갭: 2.9 - 1.4

    def test_fragment_geometry_and_drop(self):
        w, d = {"O": 1, "H": 2}, {"O": 2, "H": 4}
        a = [("O", 3.0, 4.05, 4.425), ("H", 3.978, 4.074, 4.447), ("H", 2.735, 4.981, 4.403)]
        b = [("O", 5.9, 4.0, 4.4), ("H", 6.2, 3.1, 4.4), ("H", 6.6, 4.6, 4.4)]
        shift = lambda xs, t: [(el, x + t, y - t, z) for el, x, y, z in xs]
        moved = [b[0], ("H", 6.25, 3.1, 4.4), b[2]]
        r = self.scan(sp=cp2k("sp", "ENERGY", d, [-34.448], xyz=[a[0], b[0], *a[1:], *b[1:]]),
                      fa=cp2k("fa", "ENERGY", w, [-17.2199], xyz=shift(a, 1.5)),
                      fb=cp2k("fb", "ENERGY", w, [-17.2199], xyz=shift(b, -0.7)),
                      fbm=cp2k("fbm", "ENERGY", w, [-17.2199], xyz=moved))
        i = {k: v["id"] for k, v in r.items()}
        self.run_("derive", self.led, "good", f"{i['sp']} - {i['fa']} - {i['fb']}", "--kind", "interaction")
        self.run_("derive", self.led, "moved", f"{i['sp']} - {i['fa']} - {i['fbm']}", "--kind", "interaction")
        self.run_("derive", self.led, "rev", f"{i['fa']} + {i['fb']} - {i['sp']}", "--kind", "interaction")
        self.assertEqual([self.derived(n)["status"] for n in ("good", "moved", "rev")], ["usable", "check", "usable"])
        self.assertIn("부호 약속", " ".join(self.derived("rev")["notes"]))
        self.assertNotIn("부호 약속", " ".join(self.derived("good")["notes"]))
        self.run_("drop", self.led, i["fb"])
        self.assertEqual(self.derived("good")["status"], "unusable")
        self.assertNotIn(i["fb"], {x["id"] for x in json.loads(self.led.read_text())["records"]})
        self.run_("scan", self.d, "-o", self.led)                # 다시 읽어도 뺀 계산은 돌아오지 않는다
        self.assertNotIn(i["fb"], {x["id"] for x in json.loads(self.led.read_text())["records"]})
        self.run_("drop", self.led, i["fb"], "--restore")
        self.run_("scan", self.d, "-o", self.led)
        self.assertEqual(self.derived("good")["status"], "usable")

    def test_low_print_and_kind_names(self):
        low = lambda txt: "\n".join(x for x in txt.splitlines() if not any(
            k in x for k in ("Atomic kind", "Basis Set", "FUNCTIONAL|", "QS|"))) + "\n"
        w, d = {"O": 1, "H": 2}, {"O": 2, "H": 4}
        r = self.scan(dl=low(cp2k("dl", "ENERGY", d, [-34.42])), wl=low(cp2k("wl", "ENERGY", w, [-17.21])))
        self.assertEqual({k: v["status"] for k, v in r.items()}, {"dl": "check", "wl": "check"})
        self.run_("derive", self.led, "bad", f"{r['dl']['id']} - {r['wl']['id']}", "--kind", "interaction")
        self.assertEqual(self.derived("bad")["status"], "unusable")
        self.assertIn("전체 원자 수", " ".join(self.derived("bad")["reasons"]))
        (self.d / "dl.out").unlink(), (self.d / "wl.out").unlink()
        self.led.unlink()
        xa = [("O", 3.0, 4.0, 4.4), ("H", 3.9, 4.0, 4.4), ("H", 2.7, 4.9, 4.4)]
        xb = [("O", 5.9, 4.0, 4.4), ("H", 6.2, 3.1, 4.4), ("H", 6.6, 4.6, 4.4)]
        r = self.scan(ow=cp2k("ow", "ENERGY", {"Ow": 2, "Hw": 4}, [-34.427], basis="TZV2P-MOLOPT-GTH",
                              kind={"O": "Ow", "H": "Hw"}, xyz=xa + xb),
                      ma=cp2k("ma", "ENERGY", w, [-17.2193], xyz=xa), mb=cp2k("mb", "ENERGY", w, [-17.2193], xyz=xb))
        self.assertEqual(r["ow"]["kind_element"], {"Ow": "O", "Hw": "H"})
        self.run_("derive", self.led, "E", f"{r['ow']['id']} - {r['ma']['id']} - {r['mb']['id']}", "--kind", "interaction")
        self.assertEqual(self.derived("E")["status"], "unusable")
        self.assertIn("O 기저", " ".join(self.derived("E")["reasons"]))

    def test_uks_abort_bsse(self):
        mo = {"ALPHA ": [[(-6.0, 1.0), (4.6, 0.0)]], "BETA ": [[(-10.6, 1.0), (-3.45, 0.0)]]}
        ot = ["  Eigenvalues of the occupied subspace spin            1", " " + "-" * 45,
              "      -1.18136095     -0.22091391", " Fermi Energy [eV] :   -6.011373",
              "  Eigenvalues of the occupied subspace spin            2", " " + "-" * 45,
              "      -1.13597609     -0.39124315", " Fermi Energy [eV] :  -10.646267",
              "  Lowest Eigenvalues of the unoccupied subspace spin            1", " " + "-" * 53,
              " OT| Eigensolver reached convergence in 45 iterations", "       0.16883662      0.50473331",
              "  Lowest Eigenvalues of the unoccupied subspace spin            2", " " + "-" * 53,
              " OT| Eigensolver reached convergence in 43 iterations", "      -0.12689035     -0.12689025", "",
              " HOMO - LUMO gap [eV] :   10.605651", " HOMO - LUMO gap [eV] :    7.193406"]
        box = [" " + "*" * 79, " *   ___" + " " * 70 + "*",
               " *  /   \\   [ABORT]   1, IOSTAT = 2). Cannot open file 'x/d.cube': No such       *",
               " *  \\___/              file or directory. Current working directory:           *",
               " *                                                   common/cp_files.F:475 *", " " + "*" * 79]
        r = self.scan(diag=cp2k("diag", "ENERGY", {"O": 2}, [-31.8], mo=mo, gamma=True),
                      ot=cp2k("ot", "ENERGY", {"O": 2}, [-31.8], tail=ot),
                      ab=cp2k("ab", "ENERGY", {"O": 1, "H": 2}, [-17.2], end=False, tail=box),
                      bsse=cp2k("bsse", "BSSE", {"O": 2, "H": 4}, []))
        self.assertEqual((r["diag"]["fermi_eV"], r["diag"]["fermi_by_spin_eV"]), (None, {"알파": -6.0, "베타": -10.6}))
        self.assertEqual(r["diag"]["gaps_eV"], {"알파": 10.6, "베타": 7.15, "전체": 2.55})
        self.assertEqual((r["ot"]["gaps_eV"]["알파"], r["ot"]["gaps_eV"]["베타"]), (10.605651, 7.193406))
        self.assertAlmostEqual(r["ot"]["gaps_eV"]["전체"], -0.12689035 * 27.211386 + 6.011373, 4)
        why = " ".join(r["ab"]["reasons"])
        self.assertEqual(r["ab"]["status"], "unusable")
        self.assertIn("Cannot open file 'x/d.cube'", why)
        self.assertNotIn("SCF 미수렴", why)
        self.assertNotIn("working directory", why)
        self.assertEqual((r["bsse"]["status"], r["bsse"]["energy_Ha"]), ("check", None))
        self.assertIn("BSSE RESULTS", " ".join(r["bsse"]["reasons"]))

    def test_changed_files(self):
        i = self._system()
        self.run_("derive", self.led, "E_int", f"{i['dimer']} - {i['fa']} - {i['fb']}", "--kind", "interaction")
        fb = self.d / "fb.out"
        fb.write_text(fb.read_text() + " \n")                   # 장부를 만든 뒤 원본이 바뀌었다
        r = subprocess.run([sys.executable, str(S), "show", self.led], capture_output=True, text=True)
        self.assertIn("원본 파일이 바뀌었다", r.stderr)
        self.assertIn("확인 필요", r.stdout.split("### 차이값")[1])
        fa = self.d / "fa.out"                                    # 같은 파일에 다시 돌린 실행이 이어 붙었다
        fa.write_text(fa.read_text() + cp2k("fa", "ENERGY", {"O": 1, "H": 2}, [-17.2198]))
        out = self.run_("scan", self.d, "-o", self.led)
        self.assertIn("새 실행", out)
        self.assertIn("앞선 실행", " ".join(self.derived("E_int")["reasons"]))
        fb.write_text("\n".join(fb.read_text().splitlines()[:6]) + "\n")   # 에너지가 사라졌다
        out = self.run_("scan", self.d, "-o", self.led)
        self.assertIn("E_int:", out)
        self.assertIsNone(self.derived("E_int")["value_eV"])
        m = self.d / "p.tex"
        m.write_text("The interaction energy is $-0.227$ eV.")
        self.run_("audit", self.led, m, "-o", self.d / "o.json")
        self.assertEqual([x["verdict"] for x in json.loads((self.d / "o.json").read_text())], ["사용 불가 값"])

    def test_audit_u_and_cutoffs(self):
        self.scan(feo=cp2k("feo", "ENERGY", {"Fe": 1, "O": 1}, [-100.0], u={"Fe": 5.0}),
                  co=cp2k("co", "ENERGY", {"Co": 1, "O": 1}, [-90.0], u={"Co": 3.0}, cutoff=250.0))
        m = self.d / "u.tex"
        for text, want in {"We used U = 5 eV for Fe.": "일치", "Fe의 U는 5 eV로 두었다.": "일치",
                           "We used U = 5 eV for O and Co.": "불일치", "A cutoff of 400 Ry was used.": "확인 필요"}.items():
            m.write_text(text)
            self.run_("audit", self.led, m, "-o", self.d / "o.json")
            self.assertEqual([x["verdict"] for x in json.loads((self.d / "o.json").read_text())], [want], text)
        for text, want in {"U values of 3 and 5 eV were applied to Fe and Co, respectively.": ["불일치", "불일치"],
                           "Fe와 Co의 U는 각각 5 eV와 3 eV로 두었다.": ["일치", "일치"],
                           "We used U(Fe) = 3 eV and U(Co) = 5 eV.": ["불일치", "불일치"],
                           "We used U = 5 eV for Fe and U = 3 eV for Co.": ["일치", "일치"],
                           "A Hubbard U of 5 eV was applied to Fe and Co.": ["불일치"]}.items():
            self.assertEqual([x for x, _ in self.audit_(text)], want, text)

    def test_audit(self):
        i = self._system()
        self.run_("derive", self.led, "E_int", f"{i['dimer']} - {i['fa']} - {i['fb']}", "--kind", "interaction")
        m = self.d / "p.tex"
        cases = {r"The adsorption energy is $-0.227$~eV.": "이름 틀림", r"The interaction energy is \SI{-0.227}{\electronvolt}.": "일치",
                 "We used a cutoff of 200 Ry.": "불일치", "We used a cutoff of 400 Ry.": "일치",
                 "The interaction energy is −21.92 kJ mol$^{-1}$.": "일치", "The interaction energy is $-21.92$ eV.": "불일치",
                 r"A value of $-0.35$ eV was reported \cite{x}.": "문헌값", "The barrier is 0.83 eV.": "근거 없음",
                 "상호작용 에너지는 -227.1 meV이다.": "일치", "흡착 에너지는 -0.227 eV이다.": "이름 틀림",
                 r"The interaction energy is $-$0.227 eV.": "일치", r"The interaction energy is \(- 0.227\) eV.": "일치",
                 r"The interaction energy is --0.227 eV.": "일치", r"The interaction energy is $+$0.227 eV.": "불일치",
                 r"The interaction energy is $-0.227(5)$ eV.": "일치", r"The interaction energy is $-0.227$ eV/atom.": "확인 필요",
                 r"흡착 에너지는 $-0.227$ eV로 강한 상호작용을 보인다.": "이름 틀림",
                 r"The adsorption energy (see Fig. 2) is $-0.227$ eV.": "이름 틀림",
                 r"Using PBE \cite{p}, we obtain a barrier of 0.83 eV.": "근거 없음",
                 r"The threshold was $10^{-6}$ Ha.": "확인 필요", "A relative cutoff of 400 Ry was used.": "확인 필요",
                 "As shown in Fig. 3, -0.227 eV is the interaction energy.": "일치",
                 r"The interaction energy is $-2.27\times10^{-1}$ eV.": "일치",
                 "The interaction energy is −21.92 kJ·mol⁻¹.": "일치", "The total energy of the dimer is -34.4483 a.u.": "일치",
                 "The dimer total energy is -34.4483 $E_h$.": "일치", "The peak intensity is 0.5 a.u.": "확인 필요",
                 "The total energy of the dimer is %s kJ/mol." % f"{-34.448287663682 * 2625.4996394799:,.1f}": "일치"}
        for text, want in cases.items():
            m.write_text(text)
            self.run_("audit", self.led, m, "-o", self.d / "o.json")
            got = [x["verdict"] for x in json.loads((self.d / "o.json").read_text())]
            self.assertEqual(got, [want], text)
        for text, want in {"The interaction energies are $-0.227$; $-0.30$ eV.": ["근거 없음", "일치"],
                           r"The interaction energy ranges over \SIrange{-0.30}{-0.227}{\electronvolt}.": ["근거 없음", "일치"],
                           "The interaction energy is -0,227 eV.": ["확인 필요", "확인 필요"]}.items():
            m.write_text(text)
            self.run_("audit", self.led, m, "-o", self.d / "o.json")
            self.assertEqual([x["verdict"] for x in json.loads((self.d / "o.json").read_text())], want, text)
        m.write_text("% 0.83 eV\n<!-- 0.83 eV -->\n\\begin{comment}\n0.83 eV\n\\end{comment}\n"
                     "\\href{https://x.org/a%20b}{data}. Nothing here.\n")
        self.run_("audit", self.led, m, "--strict")
        m.write_text("The barrier is 0.83 eV.")
        self.run_("audit", self.led, m, "--strict", code=1)

    def audit_(self, text, ext="tex"):
        m = self.d / f"p.{ext}"
        m.write_text(text)
        self.run_("audit", self.led, m, "-o", self.d / "o.json")
        return [(x["verdict"], x["line"]) for x in json.loads((self.d / "o.json").read_text())]

    def test_audit_review(self):
        i = self._system()
        self.run_("derive", self.led, "E_int", f"{i['dimer']} - {i['fa']} - {i['fb']}", "--kind", "interaction")
        self.run_("derive", self.led, "E_ads", f"{i['dimer']} - 2*{i['mono']}", "--kind", "adsorption")
        v = lambda text, ext="tex": sorted(x for x, _ in self.audit_(text, ext))
        for text, want in {
                "The interaction energy is &minus;0.227 eV.": ["일치"],
                r"The interaction energy is $\approx -0.227$ eV.": ["일치"],
                "상호작용 에너지는-0.227 eV이다.": ["일치"],
                "The interaction and adsorption energies are -0.227 and -0.218 eV, respectively.": ["일치", "일치"],
                "The adsorption and interaction energies are -0.227 and -0.218 eV, respectively.": ["이름 틀림", "이름 틀림"],
                "The density cutoff was 400 Ry.": ["일치"], "The reaction energy is -0.227 eV.": ["확인 필요"],
                r"Text.\footnote{The barrier is 0.83 eV.}": ["근거 없음"],
                r"The computed value of -0.30 eV agrees with \cite{x}.": ["근거 없음"],
                "A value of -0.35 eV was reported previously [12].": ["문헌값"],
                r"\begin{tabular}{cc} System & $E_\mathrm{int}$ (eV) \\ dimer & -0.227 \\ \end{tabular}": ["일치"]}.items():
            self.assertEqual(v(text), want, text)
        self.assertEqual(v("| System | E_int (eV) |\n|---|---|\n| dimer | -0.227 |\n", "md"), ["일치"])
        got = self.audit_("The interaction energy is\n\\SI{-0.227}\n{\\electronvolt}.\n\nThe barrier is\n0.83 eV.")
        self.assertEqual(sorted(n for _, n in got), [2, 6])

    def test_parser_review(self):
        pp = lambda f: QE.replace("     atomic species   valence",
                                  f"     PseudoPot. # 1 for Si read from file:\n     /x/{f}\n     MD5 check sum: 0\n\n"
                                  "     atomic species   valence", 1)
        done = "   JOB DONE.\n"
        restart = ("     number of bfgs steps      =   3\n\n     The maximum number of steps has been reached.\n\n"
                   "     End of BFGS Geometry Optimization\n" + done)
        exx = ("     EXX: now go back to refine exchange calculation\n\n"
               "     Calculation (EXX) stopped after iteration #     2\n" + done)
        berry = QE.replace("     number of k points=", "     Using Berry phase electric field\n     Direction :   3\n"
                           "     Intensity (Ry a.u.) : 0.0010000000\n\n     number of k points=", 1)
        r = self.scan(bhs=pp("Si.bhs") % ("8.00", "0.00000001", OK, done),
                      upf=pp("Si.pz-vbc.UPF") % ("8.00", "0.00000001", OK, done),
                      rst=QE % ("8.00", "0.00000001", OK, restart), exx=QE % ("8.00", "0.00000001", OK, exx),
                      ef=berry % ("8.00", "0.00000001", OK, done),
                      low=(QE % ("8.00", "0.00000001", OK, done)).replace("Marzari-Vanderbilt", "marzari-vanderbilt"))
        self.assertEqual(r["bhs"]["settings"]["potential"], {"Si": "Si.bhs"})
        out = self.run_("derive", self.led, "pp", f"{r['bhs']['id']} - {r['upf']['id']}", "--kind", "relative")
        self.assertIn("사용 불가", out)
        self.assertIn("퍼텐셜", out)
        self.assertEqual((r["rst"]["run_type"], r["rst"]["status"]), ("relax", "unusable"))
        self.assertEqual(r["exx"]["status"], "unusable")
        self.assertIn("EXX", " ".join(r["exx"]["reasons"]))
        self.assertEqual(r["ef"]["settings"]["efield_berry"], "Berry 위상, 방향 3, 0.001 Ry a.u.")
        self.assertEqual(r["low"]["settings"]["smearing"], r["bhs"]["settings"]["smearing"])
        self.run_("derive", self.led, "zero", f"{r['bhs']['id']} - {r['upf']['id']}", "--kind", "relative",
                  "--per", "0", code=2)
        for f in self.d.iterdir():
            f.unlink()
        w, d = {"O": 1, "H": 2}, {"O": 2, "H": 4}
        for k, v in dict(dimer=cp2k("dimer", "GEO_OPT", d, [-34.448287663682], DONE),
                         mono=cp2k("mono", "GEO_OPT", w, [-17.220137930816], DONE)).items():
            (self.d / f"{k}.out").write_text(v)
        (self.d / "dimer.inp").write_text("&MOTION\n &CONSTRAINT\n  &FIXED_ATOMS\n   LIST 1 2\n  &END\n &END\n&END\n")
        self.run_("scan", self.d, "-o", self.led)
        recs = {Path(x["file"]).stem: x for x in json.loads(self.led.read_text())["records"]}
        self.assertEqual(recs["dimer"]["settings"]["fixed_atoms"], 2)          # 맨 &END 로 닫은 절
        out = self.run_("derive", self.led, "E", f"{recs['dimer']['id']} - 2*{recs['mono']['id']}", "--kind", "adsorption")
        self.assertIn("확인 필요", out)
        self.assertIn("고정 원자 수를 알 수 없다", out)                          # mono.inp 가 없다

    def test_fragments_cover_complex(self):
        w, d = {"O": 1, "H": 2}, {"O": 2, "H": 4}
        a = [("O", 3.0, 4.05, 4.425), ("H", 3.978, 4.074, 4.447), ("H", 2.735, 4.981, 4.403)]
        b = [("O", 5.9, 4.0, 4.4), ("H", 6.2, 3.1, 4.4), ("H", 6.6, 4.6, 4.4)]
        r = self.scan(sp=cp2k("sp", "ENERGY", d, [-34.448], xyz=a + b),
                      fa=cp2k("fa", "ENERGY", w, [-17.2199], xyz=a), fb=cp2k("fb", "ENERGY", w, [-17.2199], xyz=b))
        i = {k: v["id"] for k, v in r.items()}
        self.run_("derive", self.led, "twice", f"{i['sp']} - 2*{i['fa']}", "--kind", "interaction")
        self.assertEqual(self.derived("twice")["status"], "check")
        self.assertIn("겹치지 않게", " ".join(self.derived("twice")["reasons"]))


if __name__ == "__main__":
    unittest.main()
