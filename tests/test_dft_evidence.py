"""실행: python3 tests/test_dft_evidence.py"""
import json, subprocess, sys, tempfile, unittest
from pathlib import Path

S = Path(__file__).resolve().parent.parent / "scripts" / "dft_evidence.py"


def cp2k(name, run, atoms, energies, opt=None, end=True, cutoff=200.0, scf=True, outer=None):
    t = [f"  **** **** ******  **  PROGRAM STARTED AT               2026-12-16 10:00:00.000",
         " CP2K| version string:                                       CP2K version 2026.2",
         f" GLOBAL| Project name                                             {name}",
         f" GLOBAL| Run type                                                 {run}",
         " FUNCTIONAL| PBE:", f" QS| Density cutoff [a.u.]:                         {cutoff}"]
    for i, (el, n) in enumerate(atoms.items(), 1):
        t += [f"  {i}. Atomic kind: {el}                                     Number of atoms:       {n}",
              "     Orbital Basis Set                                        DZVP-MOLOPT-SR-GTH"]
    t.append(f"                             - Atoms:                    {sum(atoms.values())}")
    for i, e in enumerate(energies):
        ok = scf or i < len(energies) - 1
        t.append("  *** SCF run converged in     8 steps ***" if ok else "  Leaving inner SCF loop after reaching     4 steps.")
        if outer:
            t.append(outer)
        t.append(f" ENERGY| Total FORCE_EVAL ( QS ) energy [hartree]            {e}")
    if opt:
        t.append(opt)
    if end:
        t.append("  **** **** ******  **  PROGRAM ENDED AT                 2026-12-16 10:01:00.000")
    return "\n".join(t) + "\n"


DONE = " ***                    GEOMETRY OPTIMIZATION COMPLETED                      ***"
MAXS = " *** MAXIMUM NUMBER OF OPTIMIZATION STEPS REACHED ***"
QE = """     Program PWSCF v.7.2 starts on 16Dec2026 at 10:00:00
     number of atoms/cell      =            2
     kinetic-energy cutoff     =      50.0000  Ry
     charge density cutoff     =     400.0000  Ry
     Exchange-correlation= PBE
     number of k points=    10  Marzari-Vanderbilt smearing, width (Ry)=  0.0200
         1           Si  tau(   1) = (   0.0000000   0.0000000   0.0000000  )
         2           Si  tau(   2) = (   0.2500000   0.2500000   0.2500000  )
     highest occupied, lowest unoccupied level (ev):     6.2000    6.8100
!    total energy              =     -22.80000000 Ry
     %s
%s"""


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
        r = self.scan(si=QE % ("convergence has been achieved in  9 iterations", "   JOB DONE.\n"),
                      bad=QE % ("convergence NOT achieved after 100 iterations: stopping", "   JOB DONE.\n"))
        self.assertEqual((r["si"]["status"], r["bad"]["status"]), ("usable", "unusable"))
        self.assertAlmostEqual(r["si"]["energy_Ha"], -11.4)
        self.assertEqual((r["si"]["settings"]["ecutwfc_Ry"], r["si"]["elements"], r["si"]["gaps_eV"]), (50.0, {"Si": 2}, {"전체": 0.61}))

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
                 r"The threshold was $10^{-6}$ Ha.": "확인 필요", "A relative cutoff of 400 Ry was used.": "확인 필요"}
        for text, want in cases.items():
            m.write_text(text)
            self.run_("audit", self.led, m, "-o", self.d / "o.json")
            got = [x["verdict"] for x in json.loads((self.d / "o.json").read_text())]
            self.assertEqual(got, [want], text)
        m.write_text("% 0.83 eV\nNothing here.\n")
        self.run_("audit", self.led, m, "--strict")
        m.write_text("The barrier is 0.83 eV.")
        self.run_("audit", self.led, m, "--strict", code=1)


if __name__ == "__main__":
    unittest.main()
