"""파일을 읽는 쪽의 한계를 고친 것(2026-12-22)의 시험. 실행: python3 -m unittest tests/test_round6_io.py

1. 지우거나 옮긴 출력은 scan 전에도 show·derive·settings·audit가 알아채고 "확인 필요"로 낮춘다.
2. 폴더를 옮기거나 이름을 바꾼 뒤 scan하면, 내용(크기, 실행마다 시작 시각·에너지·시작 구조)이 같은 파일과 일대일로
   짝지어지는 옛 계산은 ID를 이어받는다. 내용이 바뀌었거나 짝을 정하지 못하면 전처럼 새 ID다.
3. 심볼릭 링크인 하위 폴더를 따라 들어간다. 조상 폴더를 가리키는 링크와 깨진 링크는 따라가지 않고 알린다.
4. 원고: BOM(UTF-8·UTF-16)을 따르고, UTF-8이 아니면 CP949로 짐작해 읽되 알리고 --strict 를 실패시킨다.
   --encoding 으로 지정하면 짐작하지 않는다. docx·PDF 같은 문서 파일과 없는 원고는 바로 멈춘다.
독립 검토 뒤: CRLF·CR 줄 끝, ASCII를 삼키는 CP949 짐작(Latin-1 원고), BOM이 --encoding 보다 먼저, 글로 된 '%PDF' 주석,
글 인코딩이 아닌 --encoding, 대소문자만 다른 링크 폴더, 열지 못한 파일·폴더, 대상 없는 폴더 링크, 돌아온 출력,
옛 폴더를 지우고 새 폴더를 그 이름으로 옮긴 경우.
두 번째 독립 검토 뒤(SecondReview): 권한 없는 폴더의 입력 때문에 출력을 빠뜨리던 3.9, 권한 문제를 '없다'로 알리던 일,
긴 링크 폴더 사슬, 명령줄의 FIFO, 옛 폴더를 비켜 둔 경우, 파일에서 사라진 뺀 실행, 없어진 동안의 drop, 옛 버전이 남긴
'없다' 표시, 장부가 아닌 경로, 틀린 --encoding 으로 읽은 UTF-16, LaTeX 글자를 바꾸는 코덱.
세 번째 검토 뒤(ThirdReview): 같은 내용 파일이 둘인 옛 폴더를 비켜 둔 경우, 지운 사본과 비켜 둔 원본, 메시지에 섞이던 ID,
옛 장부·STALE 표시가 붙은 뺀 실행, 권한 0인 출력과 명령줄 경로, 두 번 적히던 열지 못한 폴더, audit -o 쓰기 오류,
바이트 순서 없는 --encoding utf-16, 4096바이트 뒤의 NUL, CP949로 쓴 '%PDF' 주석.
"""
import json, os, re, shutil, stat, subprocess, sys, tempfile, unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
S = ROOT / "scripts" / "dft_evidence.py"
RUNS = ROOT / "examples" / "water-dimer" / "runs"          # r1 dimer_opt, r2 dimer_sp, r3 frag_a, r4 frag_b, r5 water_opt, r6 water_opt_short


def caseless():
    d = tempfile.mkdtemp()
    try:
        return os.path.exists(d.swapcase()) and os.path.samefile(d, d.swapcase())
    finally:
        os.rmdir(d)


CASELESS = caseless()
ROOTED = hasattr(os, "geteuid") and os.geteuid() == 0     # root는 권한과 상관없이 읽는다


class Base(unittest.TestCase):
    def setUp(self):
        self.t = tempfile.TemporaryDirectory()
        self.d = Path(self.t.name)
        self.led = self.d / "led.json"
        shutil.copytree(RUNS, self.d / "a")

    def tearDown(self):
        self.t.cleanup()

    def run_(self, *a, code=0):
        r = subprocess.run([sys.executable, str(S), *map(str, a)], capture_output=True, text=True)
        self.assertEqual(r.returncode, code, r.stdout + r.stderr)
        self.assertNotIn("Traceback", r.stderr)
        return r.stdout, r.stderr

    def scan(self, *paths):
        out, _ = self.run_("scan", *(paths or (self.d / "a",)), "-o", self.led)
        return out

    def records(self):
        return {Path(r["file"]).name: r for r in json.loads(self.led.read_text())["records"]}

    def derived(self, name):
        return next(x for x in json.loads(self.led.read_text())["derived"] if x["name"] == name)


class Missing(Base):
    def test_deleted_output_is_noticed_before_the_next_scan(self):
        self.scan()
        self.run_("derive", self.led, "E_int", "r2 - r3 - r4", "--kind", "interaction")
        self.assertEqual(self.derived("E_int")["status"], "usable")
        (self.d / "a" / "frag_a.out").unlink()
        out, err = self.run_("show", self.led)
        self.assertIn("주의: r3: 원본 파일이 없다(", err)
        self.assertIn("| E_int | interaction | r2 - r3 - r4 | -0.227139 | -21.916 | 확인 필요 | r3 확인 필요(원본 파일이 없다)", out)
        m = self.d / "m.md"
        m.write_text("The interaction energy is -0.227 eV.\n")
        out, err = self.run_("audit", self.led, m)
        self.assertIn("| 확인 필요 | m.md:1 | -0.227 eV |", out)
        self.run_("derive", self.led, "E_b", "r2 - 2*r5", "--kind", "binding")   # derive 가 저장하면 표시도 남는다
        r3 = next(r for r in json.loads(self.led.read_text())["records"] if r["id"] == "r3")
        self.assertEqual((r3["status"], r3["reasons"].count("원본 파일이 없다")), ("check", 1))
        out = self.scan()                                                       # scan 은 같은 표시를 두 번 달지 않는다
        r3 = next(r for r in json.loads(self.led.read_text())["records"] if r["id"] == "r3")
        self.assertEqual(r3["reasons"].count("원본 파일이 없다"), 1)

    def test_flag_is_cleared_when_the_output_comes_back(self):
        self.scan()
        self.run_("derive", self.led, "E_int", "r2 - r3 - r4", "--kind", "interaction")
        (self.d / "a").rename(self.d / "off")
        self.run_("derive", self.led, "E_b", "r2 - 2*r5", "--kind", "binding")    # 없어진 것으로 장부에 저장된다
        (self.d / "off").rename(self.d / "a")
        out, err = self.run_("show", self.led)
        self.assertIn("r3: 원본 파일이 다시 있다(", err)
        self.assertNotIn("원본 파일이 없다", out)
        self.assertIn("| E_int | interaction | r2 - r3 - r4 | -0.227139 | -21.916 | 사용 가능 |", out)
        self.assertIn("| r6 | water_opt_short.out:25 | GEO_OPT | H2 O | -17.22009000 | 사용 불가 |", out)  # 원래 상태로

    def test_flag_becomes_stale_when_the_output_came_back_changed(self):
        self.scan()
        f = self.d / "a" / "frag_a.out"
        keep = f.read_text()
        f.unlink()
        self.run_("derive", self.led, "E_int", "r2 - r3 - r4", "--kind", "interaction")
        f.write_text(keep + "\n")
        out, err = self.run_("show", self.led)
        self.assertIn("r3: 장부를 만든 뒤 원본 파일이 바뀌었다", err)
        self.assertIn("| E_int | interaction | r2 - r3 - r4 | -0.227139 | -21.916 | 확인 필요 |", out)


class Moved(Base):
    def test_moved_folder_keeps_ids_and_derived_values(self):
        self.scan()
        self.run_("derive", self.led, "E_int", "r2 - r3 - r4", "--kind", "interaction")
        ids = {k: v["id"] for k, v in self.records().items()}
        (self.d / "a").rename(self.d / "b")
        out = self.scan(self.d / "b")
        self.assertEqual({k: v["id"] for k, v in self.records().items()}, ids)
        self.assertTrue(all(Path(r["file"]).parent.name == "b" for r in self.records().values()))
        self.assertIn("r3: 출력을 옮긴 것으로 보고 ID를 그대로 둔다(", out)
        self.assertNotIn("원본 파일이 없다", out)
        self.assertEqual(self.derived("E_int")["status"], "usable")
        self.assertIn("계산 6개: 사용 가능 5, 확인 필요 0, 사용 불가 1", out)

    def test_moved_after_show_marked_it_missing(self):
        self.scan()
        self.run_("derive", self.led, "E_int", "r2 - r3 - r4", "--kind", "interaction")
        (self.d / "a").rename(self.d / "b")
        self.run_("derive", self.led, "E_b", "r2 - 2*r5", "--kind", "binding")     # 없어진 것으로 저장된 뒤에 옮긴 곳을 scan
        self.scan(self.d / "b")
        self.assertEqual(self.records()["frag_a.out"]["id"], "r3")
        self.assertNotIn("원본 파일이 없다", self.records()["frag_a.out"]["reasons"])
        self.assertEqual(self.derived("E_int")["status"], "usable")

    def test_changed_while_moved_gets_a_new_id(self):
        self.scan()
        (self.d / "a").rename(self.d / "b")
        f = self.d / "b" / "frag_a.out"
        f.write_text(f.read_text().replace("-17.219988490715", "-17.219988490999"))
        out = self.scan(self.d / "b")
        recs = json.loads(self.led.read_text())["records"]
        old = next(r for r in recs if r["id"] == "r3")
        self.assertIn("원본 파일이 없다", old["reasons"])
        new = [r for r in recs if r["file"] == str(f.resolve())]
        self.assertEqual(len(new), 1)
        self.assertNotEqual(new[0]["id"], "r3")
        self.assertIn("r4: 출력을 옮긴 것으로 보고", out)

    def test_copy_keeps_the_old_runs_and_adds_new_ids(self):
        self.scan()
        shutil.copytree(self.d / "a", self.d / "b")
        out = self.scan(self.d / "a", self.d / "b")
        self.assertEqual(len(json.loads(self.led.read_text())["records"]), 12)
        self.assertNotIn("옮긴 것으로", out)

    def test_identical_files_are_linked_only_by_their_names(self):
        (self.d / "a" / "copy_of_frag_a.out").write_bytes((self.d / "a" / "frag_a.out").read_bytes())
        self.scan()
        ids = {k: v["id"] for k, v in self.records().items()}
        (self.d / "a").rename(self.d / "b")
        self.scan(self.d / "b")
        self.assertEqual({k: v["id"] for k, v in self.records().items()}, ids)    # 이름이 같은 짝은 하나뿐

    def test_identical_files_renamed_get_new_ids(self):
        (self.d / "a" / "copy_of_frag_a.out").write_bytes((self.d / "a" / "frag_a.out").read_bytes())
        self.scan()
        (self.d / "a").rename(self.d / "b")
        (self.d / "b" / "frag_a.out").rename(self.d / "b" / "x.out")
        (self.d / "b" / "copy_of_frag_a.out").rename(self.d / "b" / "y.out")
        out = self.scan(self.d / "b")
        ids = {Path(r["file"]).name: r["id"] for r in json.loads(self.led.read_text())["records"]
               if Path(r["file"]).parent.name == "b"}
        self.assertNotIn(ids["x.out"], {"r1", "r2", "r3", "r4", "r5", "r6", "r7"})    # 같은 내용 둘: 어느 쪽인지 모른다
        self.assertNotIn(ids["y.out"], {"r1", "r2", "r3", "r4", "r5", "r6", "r7"})
        self.assertIn("r5: 출력을 옮긴 것으로 보고", out)                         # frag_b 는 짝이 하나라 잇는다

    def test_renamed_single_file_keeps_its_id(self):
        self.scan()
        (self.d / "a" / "frag_b.out").rename(self.d / "a" / "fragment_b.out")
        out = self.scan()
        self.assertEqual(self.records()["fragment_b.out"]["id"], "r4")
        self.assertIn("r4: 출력을 옮긴 것으로 보고 ID를 그대로 둔다(", out)

    def test_old_folder_replaced_by_a_scanned_one(self):
        (self.d / "a").rename(self.d / "src")
        for sub, name in (("runs", "frag_a.out"), ("runs_v2", "frag_b.out")):
            (self.d / sub).mkdir()
            shutil.copy(self.d / "src" / name, self.d / sub / "x.out")
        self.scan(self.d / "runs", self.d / "runs_v2")                          # r1 runs/x.out, r2 runs_v2/x.out
        self.run_("derive", self.led, "E1", "r1 - r2", "--kind", "other")
        shutil.rmtree(self.d / "runs")
        (self.d / "runs_v2").rename(self.d / "runs")
        out = self.scan(self.d / "runs")
        recs = json.loads(self.led.read_text())["records"]
        self.assertEqual([(r["id"], r["file"]) for r in recs], [("r2", str((self.d / "runs" / "x.out").resolve()))])
        self.assertIn("r1: x.out에 다른 계산(옛 ", out)
        self.assertIn("r2: 출력을 옮긴 것으로 보고", out)
        self.assertNotIn("r1: 사용 가능", out)                                   # 에너지가 바뀐 것처럼 알리지 않는다
        self.assertEqual(self.derived("E1")["status"], "unusable")

    def test_rerun_into_the_same_file_keeps_its_id(self):
        self.scan()
        f = self.d / "a" / "frag_a.out"
        f.write_text(f.read_text().replace("-17.219988490715", "-17.219988490999"))
        out = self.scan()
        self.assertEqual(self.records()["frag_a.out"]["id"], "r3")
        self.assertIn("r3: 사용 가능 -17.219988490715 → 사용 가능 -17.219988490999", out)

    def test_dropped_run_stays_dropped_after_a_move(self):
        self.scan()
        self.run_("drop", self.led, "r6")
        (self.d / "a").rename(self.d / "b")
        out = self.scan(self.d / "b")
        led = json.loads(self.led.read_text())
        self.assertNotIn("water_opt_short.out", {Path(r["file"]).name for r in led["records"]})
        self.assertEqual([(r["id"], Path(r["file"]).parent.name) for r in led["dropped"]], [("r6", "b")])
        self.assertIn("drop 으로 뺀 계산 1개는 다시 넣지 않음", out)


@unittest.skipIf(os.name == "nt", "심볼릭 링크")
class Links(Base):
    def test_linked_subfolder_loop_and_broken_link(self):
        ext = self.d / "ext"
        ext.mkdir()
        shutil.move(str(self.d / "a" / "frag_a.out"), ext / "frag_a.out")
        (self.d / "a" / "linked").symlink_to(ext, target_is_directory=True)
        (self.d / "a" / "loop").symlink_to(self.d, target_is_directory=True)     # 자기를 품은 폴더: 따라가면 ext를 두 번
        (self.d / "a" / "self").symlink_to(self.d / "a", target_is_directory=True)
        (self.d / "a" / "gone.out").symlink_to(self.d / "nowhere.out")
        out = self.scan()
        names = sorted(Path(r["file"]).name for r in json.loads(self.led.read_text())["records"])
        self.assertEqual(names, ["dimer_opt.out", "dimer_sp.out", "frag_a.out", "frag_b.out", "water_opt.out",
                                 "water_opt_short.out"])
        self.assertIn("가리키는 파일이 없는 링크 1개는 읽지 못함: ", out)
        self.assertIn("gone.out", out)
        self.assertIn("자기를 품은 폴더를 가리키는 링크 2개는 따라가지 않음: ", out)

    @unittest.skipUnless(CASELESS, "대소문자를 가리지 않는 파일 시스템(macOS 기본)에서만")
    def test_link_spelled_in_another_case_is_read_once(self):
        frags = self.d / "Frags"
        frags.mkdir()
        shutil.move(str(self.d / "a" / "frag_a.out"), frags / "frag_a.out")
        (self.d / "a" / "frags").symlink_to("../frags", target_is_directory=True)
        (self.d / "a" / "up").symlink_to("../A", target_is_directory=True)        # 대소문자만 다른 조상
        out = self.scan(self.d / "a", self.d / "Frags")
        self.assertIn("계산 6개:", out)
        self.assertIn("자기를 품은 폴더를 가리키는 링크 1개는 따라가지 않음: ", out)

    @unittest.skipIf(hasattr(os, "geteuid") and os.geteuid() == 0, "root는 권한과 상관없이 읽는다")
    def test_unreadable_entries_are_listed(self):
        a = self.d / "a"
        (a / "closed").mkdir()
        shutil.move(str(a / "frag_b.out"), a / "closed" / "frag_b.out")
        (a / "frag_a.out").chmod(0)
        (a / "closed").chmod(0)
        (a / "gone_disk").symlink_to("/nonexistent_volume/runs", target_is_directory=True)
        (a / "null.log").symlink_to(os.devnull)
        try:
            out = self.scan()
        finally:
            (a / "frag_a.out").chmod(0o644)
            (a / "closed").chmod(0o755)
        self.assertIn("계산 4개:", out)
        self.assertIn("**열지 못한 파일·폴더 2개(장부에 넣지 못했다):** ", out)
        self.assertIn("frag_a.out (", out)
        self.assertIn("closed (", out)
        self.assertIn("그 밖에 가리키는 곳이 없는 링크 1개(폴더 링크였다면 그 아래 출력은 읽지 못했다): ", out)
        self.assertNotIn("null.log", out)

    def test_same_folder_through_two_links_is_read_once(self):
        ext = self.d / "ext"
        shutil.move(str(self.d / "a"), ext)
        (self.d / "a").mkdir()
        (self.d / "a" / "l1").symlink_to(ext, target_is_directory=True)
        (self.d / "a" / "l2").symlink_to(ext, target_is_directory=True)
        out = self.scan()
        self.assertIn("계산 6개:", out)


class Encoding(Base):
    def setUp(self):
        super().setUp()
        self.scan()
        self.run_("derive", self.led, "E_int", "r2 - r3 - r4", "--kind", "interaction")

    def audit(self, data, *extra, name="m.md", code=0):
        m = self.d / name
        m.write_bytes(data)
        return self.run_("audit", self.led, m, *extra, code=code)

    TABLE = "| 항목 | E_int (eV) |\n|---|---|\n| 이합체 | -0.227 |\n"
    KO = "물 이합체의 결합 에너지는 -0.227 eV이다.\n"

    def test_bom_before_a_first_line_table(self):
        out, _ = self.audit(b"\xef\xbb\xbf" + self.TABLE.encode())
        self.assertIn("| 일치 | m.md:3 | -0.227 eV | E_int = r2 - r3 - r4 |", out)
        self.assertNotIn("읽지 못한 줄", out)

    def test_utf16_with_bom(self):
        for enc in ("utf-16", "utf-16-be", "utf-32"):
            data = self.TABLE.encode(enc)
            if enc == "utf-16-be":
                data = b"\xfe\xff" + data
            out, _ = self.audit(data)
            self.assertIn("| 일치 | m.md:3 | -0.227 eV |", out, enc)
            self.assertNotIn("인코딩", out)

    def test_cp949_is_guessed_reported_and_fails_strict(self):
        out, _ = self.audit(self.KO.encode("cp949"), "--strict", code=1)
        self.assertIn("| 이름 틀림 | m.md:1 | -0.227 eV |", out)                 # 고치기 전에는 한글이 깨져 일치
        self.assertIn("UTF-8이 아니어서 CP949(EUC-KR)로 짐작해 읽었다", out)
        out, _ = self.audit(self.KO.encode("cp949"), "--encoding", "cp949")
        self.assertIn("| 이름 틀림 | m.md:1 | -0.227 eV |", out)
        self.assertNotIn("인코딩", out)
        out, _ = self.audit("The interaction energy is -0.227 eV.\n".encode("cp949"), "--encoding", "cp949", "--strict")
        self.assertIn("값 1개: 일치 1", out)

    def test_undecodable_bytes_fail_strict(self):
        data = b"The interaction energy is -0.227 eV. caf\xe9 \xff\n"
        out, _ = self.audit(data)
        self.assertIn("UTF-8로 읽지 못한 글자 2개를 바꿔 읽었다", out)
        self.audit(data, "--strict", code=1)
        out, _ = self.audit(data, "--encoding", "latin-1", "--strict")
        self.assertNotIn("인코딩", out)
        self.assertIn("값 1개: 일치 1", out)

    def test_document_files_stop(self):
        for magic, name in ((b"PK\x03\x04", "paper.docx"), (b"%PDF-1.7\n%\xe2\xe3\xcf\xd3", "paper.pdf"),
                            (b"\xd0\xcf\x11\xe0\xa1\xb1\x1a\xe1", "paper.hwp"), (b"{\\rtf1\\ansi", "paper.rtf")):
            _, err = self.audit(magic + b"\x00\x01rest", name=name, code=1)
            self.assertIn(f"{name}: ", err)
            self.assertIn("읽지 않는다", err)
        _, err = self.audit(b"a\x00b\x00c\x00", name="raw.txt", code=1)
        self.assertIn("BOM 없는 UTF-16", err)

    def test_hwpx_gets_advice_for_hwp_not_pandoc(self):
        head = b"PK\x03\x04\x14\x00\x00\x00\x00\x00" + bytes(16) + b"\x08\x00\x00\x00mimetypeapplication/hwp+zip"
        _, err = self.audit(head + b"PK\x03\x04rest", name="paper.hwpx", code=1)
        self.assertIn("paper.hwpx: HWPX 문서는 읽지 않는다", err)
        self.assertIn("한글에서 텍스트(UTF-8)로 저장한다", err)
        self.assertNotIn("pandoc", err)
        _, err = self.audit(b"PK\x03\x04\x14\x00" + bytes(20) + b"\x0b\x00\x00\x00word/a.xmlrest", name="paper.docx", code=1)
        self.assertIn("pandoc paper.docx", err)

    def test_text_that_starts_like_a_document_is_read(self):
        for head in ("%PDF-1.5 figures wanted", "%PDFLaTeX build", "HWP Document File notes"):
            out, _ = self.audit(f"{head}\nThe interaction energy is -0.227 eV.\n".encode(), name="p.tex")
            self.assertIn("| 일치 | p.tex:2 | -0.227 eV |", out, head)

    def test_crlf_and_cr_line_endings(self):
        simple = ("System       E_int (eV)\n-----------  ----------\nWater dimer  -0.227\n\n"
                  "The interaction energy is -0.227 eV.\n")
        lf, _ = self.audit(simple.encode())
        crlf, _ = self.audit(simple.replace("\n", "\r\n").encode())
        self.assertEqual(crlf, lf)
        self.assertIn("값 2개: 일치 2", crlf)
        out, _ = self.audit(b"Line one.\rThe interaction energy is -0.227 eV.\r")
        self.assertIn("| 일치 | m.md:2 | -0.227 eV |", out)

    def test_latin1_text_is_not_guessed_as_cp949(self):
        data = "The interaction energy is -0.227\u00a0eV.\nThe binding energy is -0.218 eV at 25 \u00b0C.\n".encode("cp1252")
        out, _ = self.audit(data)
        self.assertIn("UTF-8로 읽지 못한 글자 2개를 바꿔 읽었다", out)                # CP949로 읽으면 'e'를 삼킨다
        self.assertIn("**에너지 단위가 있지만 일부 숫자를 읽지 못한 줄(직접 확인):** m.md:1", out)
        out, _ = self.audit(data, "--encoding", "cp1252")
        self.assertIn("| 일치 | m.md:1 | -0.227 eV |", out)

    def test_cp949_with_a_rare_syllable_is_still_guessed(self):
        out, _ = self.audit("물 이합체의 결합 에너지는 -0.227 eV이다. 똠방각하가 계산했다.\n".encode("cp949"))
        self.assertIn("| 이름 틀림 | m.md:1 | -0.227 eV |", out)
        self.assertIn("CP949(EUC-KR)로 짐작해 읽었다", out)

    def test_bom_wins_over_encoding(self):
        out, _ = self.audit(b"\xef\xbb\xbfBinding energy: -0.227 eV.\n", "--encoding", "cp949")
        self.assertIn("| 이름 틀림 | m.md:1 | -0.227 eV |", out)
        self.assertNotIn("인코딩", out)

    def test_missing_manuscript(self):
        _, err = self.run_("audit", self.led, self.d / "nope.md", code=1)
        self.assertIn("원고를 읽지 못했다", err)

    def test_unknown_encoding_name(self):
        for name, msg in (("nope", "모르는 인코딩: nope"), ("hex", "글 인코딩이 아니다: hex"), ("idna", "글 인코딩이 아니다: idna"),
                          ("base64", "글 인코딩이 아니다: base64"), ("punycode", "글 인코딩이 아니다: punycode"),
                          ("unicode_escape", "글 인코딩이 아니다: unicode_escape"),    # 줄 번호가 밀린다
                          ("shift_jis_2004", "글 인코딩이 아니다: shift_jis_2004")):   # \ 를 ¥ 로 읽는다
            r = subprocess.run([sys.executable, str(S), "audit", str(self.led), "x.md", "--encoding", name],
                               capture_output=True, text=True)
            self.assertEqual(r.returncode, 2, name)
            self.assertIn(msg, r.stderr)
        for name in ("utf-7", "raw_unicode_escape"):                                # '+-', '\\u0041' 을 바꿔 읽는다
            r = subprocess.run([sys.executable, str(S), "audit", str(self.led), "x.md", "--encoding", name],
                               capture_output=True, text=True)
            self.assertIn(f"글 인코딩이 아니다: {name}", r.stderr)
        out, _ = self.audit(b"The interaction energy is -0.227 eV.\n", "--encoding", "cp437", "--strict")  # 드문 글 인코딩은 받는다
        self.assertIn("값 1개: 일치 1", out)

    def test_utf16_read_with_a_wrong_encoding_is_reported(self):
        line = "The interaction energy is -0.227 eV.\n"
        out, _ = self.audit(line.encode("utf-16-le"), "--encoding", "cp949", "--strict", code=1)
        self.assertIn("NUL 바이트 자리로 보아 utf-16-le일 수 있다", out)
        out, _ = self.audit(line.encode("utf-16-be"), "--encoding", "utf-16-le", "--strict", code=1)
        self.assertIn("NUL 바이트 자리로 보아 utf-16-be일 수 있다", out)
        for codec in ("utf-16-le", "utf-16-be", "utf-32-le", "utf-32-be"):
            _, err = self.audit(line.encode(codec), code=1)
            self.assertIn(f"BOM 없는 {codec.upper()}로 보인다. UTF-8로 저장해 다시 넘기거나 --encoding {codec} 로 지정한다", err)
            out, _ = self.audit(line.encode(codec), "--encoding", codec, "--strict")      # 시키는 대로 하면 읽힌다
            self.assertIn("값 1개: 일치 1", out)
        _, err = self.audit(self.KO.encode("utf-16-le"), code=1)
        self.assertIn("--encoding utf-16-le 로 지정한다", err)
        _, err = self.audit(bytes(range(256)) * 8, code=1)
        self.assertIn("글 파일이 아니다(NUL 바이트가 있다)", err)


class SecondReview(Base):
    @unittest.skipIf(ROOTED, "root는 권한과 상관없이 읽는다")
    def test_input_in_a_locked_folder_does_not_drop_the_output(self):
        lock = self.d / "locked"
        lock.mkdir()
        (lock / "water_opt.inp").write_text("&GLOBAL\n  RUN_TYPE GEO_OPT\n&END GLOBAL\n")
        f = self.d / "a" / "water_opt.out"
        f.write_text(f.read_text().replace(" water_opt.inp\n", f" {lock}/water_opt.inp\n", 1))
        lock.chmod(0)
        try:
            out = self.scan()
        finally:
            lock.chmod(0o755)
        self.assertIn("계산 6개:", out)
        self.assertNotIn("열지 못한", out)

    @unittest.skipIf(ROOTED, "root는 권한과 상관없이 읽는다")
    def test_permission_is_not_reported_as_missing(self):
        priv = self.d / "priv"
        (priv / "runs").mkdir(parents=True)
        shutil.move(str(self.d / "a" / "frag_b.out"), priv / "runs" / "frag_b.out")
        (self.d / "a" / "colleague").symlink_to(priv / "runs", target_is_directory=True)
        self.scan()
        rid = self.records()["frag_b.out"]["id"]
        priv.chmod(0)
        try:
            out = self.scan()
            _, err = self.run_("scan", priv / "runs", "-o", self.led, code=1)
        finally:
            priv.chmod(0o755)
        self.assertIn("**열지 못한 파일·폴더 1개(장부에 넣지 못했다):** ", out)
        self.assertIn("colleague (", out)
        self.assertNotIn("가리키는 곳이 없는 링크", out)
        self.assertIn(f"{rid}: 원본 파일을 열지 못한다(", out)
        self.assertNotIn("원본 파일이 없다", out)
        self.assertIn(f"열지 못한 경로: {priv / 'runs'} (", err)
        out, err = self.run_("show", self.led)                                 # 권한이 돌아왔다
        self.assertIn(f"{rid}: 원본 파일이 다시 있다(", err)
        self.assertIn("| 사용 가능 |", next(x for x in out.splitlines() if x.startswith(f"| {rid} |")))

    def test_long_chain_of_linked_folders(self):
        md = self.d / "md"
        for i in range(1, 41):
            (md / f"seg{i:02d}").mkdir(parents=True)
            shutil.copy(self.d / "a" / "frag_a.out", md / f"seg{i:02d}" / "md.out")
            if i < 40:
                (md / f"seg{i:02d}" / "next").symlink_to(f"../seg{i + 1:02d}", target_is_directory=True)
        out = self.scan(md / "seg01")                                          # 링크로만 닿는 폴더 39개
        self.assertIn("계산 40개:", out)
        self.assertNotIn("가리키는 곳이 없는 링크", out)

    @unittest.skipUnless(hasattr(os, "mkfifo"), "FIFO가 없는 시스템")
    def test_special_file_on_the_command_line_stops(self):
        fifo = self.d / "pipe.out"
        os.mkfifo(fifo)
        _, err = self.run_("scan", self.d / "a" / "frag_a.out", fifo, "-o", self.led, code=1)
        self.assertIn(f"일반 파일이 아니다: {fifo}", err)
        self.assertFalse(self.led.exists())

    def test_old_folder_set_aside_keeps_its_ids(self):
        b = self.d / "b"
        shutil.copytree(self.d / "a", b)
        for f in b.glob("*.out"):                                                # 다른 계산: 시작 시각과 에너지가 다르다
            x, n = re.subn(r"(STARTED AT\s+2026-12-1)6", r"\g<1>7", f.read_text())
            x = re.sub(r"(energy \[hartree\]\s+-\d+\.\d{5})\d", r"\g<1>9", x)
            self.assertEqual(n, 1)
            f.write_text(x)
        self.scan(self.d / "a", b)                                               # r1-r6 a, r7-r12 b
        self.run_("derive", self.led, "E_int", "r2 - r3 - r4", "--kind", "interaction")
        (self.d / "a").rename(self.d / "a_old")
        b.rename(self.d / "a")
        out = self.scan(self.d / "a", self.d / "a_old")
        recs = json.loads(self.led.read_text())["records"]
        self.assertEqual({r["id"] for r in recs if "/a_old/" in r["file"]}, {f"r{i}" for i in range(1, 7)})
        self.assertEqual({r["id"] for r in recs if "/a/" in r["file"]}, {f"r{i}" for i in range(7, 13)})
        self.assertIn("r1: 출력을 옮긴 것으로 보고 ID를 그대로 둔다(", out)
        self.assertNotIn("장부에서 빠진다", out)
        self.assertEqual((self.derived("E_int")["status"], round(self.derived("E_int")["value_eV"], 6)),
                         ("usable", -0.227139))

    def test_dropped_run_gone_from_its_file(self):
        x = self.d / "x"
        x.mkdir()
        (x / "x.out").write_text((self.d / "a" / "frag_a.out").read_text() + (self.d / "a" / "frag_b.out").read_text())
        self.scan(x)                                                             # r1 1번째 실행, r2 2번째
        self.run_("drop", self.led, "r2")
        shutil.copy(self.d / "a" / "frag_a.out", x / "x.out")                    # 첫 실행만 남았다
        out = self.scan(x)
        self.assertIn("r2: 파일에서 이 실행이 사라졌다", out)
        self.assertEqual(json.loads(self.led.read_text())["dropped"], [])
        x.rename(self.d / "y")
        out = self.scan(self.d / "y")
        self.assertIn("r1: 출력을 옮긴 것으로 보고 ID를 그대로 둔다(", out)

    def test_drop_while_missing_is_not_a_change(self):
        self.scan()
        f = self.d / "a" / "frag_a.out"
        f.rename(self.d / "fa")
        _, err = self.run_("drop", self.led, "r3")
        self.assertIn("r3: 원본 파일이 없다(", err)
        (self.d / "fa").rename(f)
        out = self.scan()
        self.assertNotIn("drop 으로 뺀 뒤", out)
        self.assertIn("drop 으로 뺀 계산 1개는 다시 넣지 않음", out)

    def test_missing_flag_from_an_older_version(self):
        self.scan()
        led = json.loads(self.led.read_text())
        r3 = next(r for r in led["records"] if r["id"] == "r3")
        r3["status"], r3["reasons"] = "check", r3["reasons"] + ["원본 파일이 없다"]      # status_before_missing 이 없다
        self.led.write_text(json.dumps(led, ensure_ascii=False))
        _, err = self.run_("show", self.led)
        self.assertIn("r3: 원본 파일이 다시 있다. scan 을 다시 실행(frag_a.out)", err)
        self.assertNotIn("바뀌었다", err)
        self.scan()
        self.assertEqual((self.records()["frag_a.out"]["status"], self.records()["frag_a.out"]["reasons"]), ("usable", []))

    def test_paths_that_are_not_ledgers(self):
        self.scan()
        m = self.d / "paper.md"
        m.write_text("The interaction energy is -0.227 eV.\n")
        _, err = self.run_("audit", m, self.led, code=1)                      # 인자 순서를 바꿨다
        self.assertIn(f"장부가 아니다: {m}", err)
        _, err = self.run_("show", self.d, code=1)
        self.assertIn(f"장부를 읽지 못했다: {self.d} (", err)
        j = self.d / "list.json"
        j.write_text("[]")
        _, err = self.run_("show", j, code=1)
        self.assertIn(f"장부가 아니다: {j}", err)
        _, err = self.run_("scan", self.d / "a", "-o", self.d / "nope" / "led.json", code=1)
        self.assertIn(f"장부를 쓰지 못했다: {self.d / 'nope' / 'led.json'} (", err)


class ThirdReview(Base):
    def setUp(self):
        super().setUp()
        self.scan()
        self.run_("derive", self.led, "E_int", "r2 - r3 - r4", "--kind", "interaction")

    audit = Encoding.audit

    def scan_(self, *paths):
        return self.scan(*paths)

    def test_set_aside_folder_with_two_identical_files(self):
        a, b = self.d / "p", self.d / "q"
        a.mkdir(); b.mkdir()
        shutil.copy(self.d / "a" / "frag_a.out", a / "x.out")
        shutil.copy(self.d / "a" / "frag_a.out", a / "y.out")
        shutil.copy(self.d / "a" / "frag_b.out", b / "x.out")
        self.led.unlink()
        self.scan_(a, b)                                                         # r1 p/x, r2 p/y, r3 q/x
        self.run_("derive", self.led, "E", "r1 - r3", "--kind", "other")
        a.rename(self.d / "p_old")
        b.rename(a)
        out = self.scan_(a, self.d / "p_old")
        where = {r["id"]: os.path.relpath(r["file"], self.d.resolve()) for r in json.loads(self.led.read_text())["records"]}
        self.assertEqual(where, {"r1": "p_old/x.out", "r2": "p_old/y.out", "r3": "p/x.out"})
        self.assertNotIn("장부에서 빠진다", out)
        self.assertEqual(self.derived("E")["status"], "usable")

    def test_set_aside_original_wins_over_a_deleted_copy(self):
        for n, src in (("s", "frag_a.out"), ("t", "frag_b.out"), ("u", "frag_a.out")):
            (self.d / n).mkdir()
            shutil.copy(self.d / "a" / src, self.d / n / "x.out")
        self.led.unlink()
        self.scan_(self.d / "s", self.d / "t", self.d / "u")                    # r1 s, r2 t, r3 u(s의 사본)
        shutil.rmtree(self.d / "u")
        (self.d / "s").rename(self.d / "s_old")
        (self.d / "t").rename(self.d / "s")
        out = self.scan_(self.d / "s", self.d / "s_old")
        where = {r["id"]: os.path.relpath(r["file"], self.d.resolve()) for r in json.loads(self.led.read_text())["records"]}
        self.assertEqual((where["r1"], where["r2"], where["r3"]), ("s_old/x.out", "s/x.out", "u/x.out"))
        self.assertIn("r3: 원본 파일이 없다(", out)

    def test_moved_message_names_only_its_own_ids(self):
        for n, src in (("s", "frag_a.out"), ("t", "frag_b.out")):
            (self.d / n).mkdir()
            shutil.copy(self.d / "a" / src, self.d / n / "x.out")
        self.led.unlink()
        self.scan_(self.d / "s", self.d / "t")
        self.run_("drop", self.led, "r2")
        (self.d / "s").rename(self.d / "s_old")
        (self.d / "t").rename(self.d / "s")
        out = self.scan_(self.d / "s", self.d / "s_old")
        self.assertIn("- r2: 출력을 옮긴 것으로 보고", out)
        self.assertIn("- r1: 출력을 옮긴 것으로 보고", out)
        self.assertNotIn("r1, r2:", out)

    def test_dropped_run_with_a_stale_flag_is_not_a_change(self):
        f = self.d / "a" / "frag_a.out"
        os.utime(f, ns=(f.stat().st_atime_ns, f.stat().st_mtime_ns + 5_000_000_000))      # touch
        self.run_("drop", self.led, "r3")                                       # STALE 표시가 붙은 채 뺀다
        out = self.scan_()
        self.assertNotIn("drop 으로 뺀 뒤", out)

    def test_dropped_run_with_an_old_missing_flag_is_not_a_change(self):
        led = json.loads(self.led.read_text())
        r3 = next(r for r in led["records"] if r["id"] == "r3")
        r3["status"], r3["reasons"] = "check", ["원본 파일이 없다"]                # 옛 버전이 남긴 표시
        led["dropped"] = [r3]
        led["records"] = [r for r in led["records"] if r["id"] != "r3"]
        self.led.write_text(json.dumps(led, ensure_ascii=False))
        out = self.scan_()
        self.assertNotIn("drop 으로 뺀 뒤", out)
        self.assertIn("drop 으로 뺀 계산 1개는 다시 넣지 않음", out)

    @unittest.skipIf(ROOTED, "root는 권한과 상관없이 읽는다")
    def test_locked_output_and_locked_paths(self):
        f = self.d / "a" / "frag_a.out"
        f.chmod(0)
        try:
            out, err = self.run_("show", self.led)
            _, err2 = self.run_("scan", f, "-o", self.d / "l2.json", code=1)
            (self.d / "a").chmod(0o300)                                         # 쓰기·들어가기만, 읽기 없음
            _, err3 = self.run_("scan", self.d / "a", "-o", self.d / "l3.json", code=1)
        finally:
            (self.d / "a").chmod(0o755)
            f.chmod(0o644)
        self.assertIn("r3: 원본 파일을 열지 못한다(", err)
        self.assertIn("| E_int | interaction | r2 - r3 - r4 | -0.227139 | -21.916 | 확인 필요 |", out)
        self.assertIn(f"열지 못한 경로: {f} (", err2)
        self.assertIn(f"열지 못한 경로: {self.d / 'a'} (", err3)
        self.assertFalse((self.d / "l2.json").exists() or (self.d / "l3.json").exists())

    @unittest.skipIf(ROOTED, "root는 권한과 상관없이 읽는다")
    def test_locked_folder_reached_twice_is_listed_once(self):
        a = self.d / "a"
        (a / "closed").mkdir()
        shutil.move(str(a / "frag_b.out"), a / "closed" / "frag_b.out")
        (a / "also").symlink_to("closed", target_is_directory=True)
        (a / "same.out").symlink_to("frag_a.out")
        (a / "closed").chmod(0)
        (a / "frag_a.out").chmod(0)
        here = os.getcwd()
        try:
            os.chdir(self.d)                                                    # 상대 경로로 넘긴다
            out = self.scan_(Path("a"))
        finally:
            os.chdir(here)
            (a / "closed").chmod(0o755)
            (a / "frag_a.out").chmod(0o644)
        self.assertIn("**열지 못한 파일·폴더 2개(장부에 넣지 못했다):** ", out)

    def test_audit_output_into_a_missing_folder(self):
        m = self.d / "m.md"
        m.write_text("The interaction energy is -0.227 eV.\n")
        _, err = self.run_("audit", self.led, m, "-o", self.d / "nope" / "r.json", code=1)
        self.assertIn(f"결과를 쓰지 못했다: {self.d / 'nope' / 'r.json'} (", err)

    def test_encoding_without_byte_order_on_the_other_order(self):
        data = "The interaction energy is -0.227 eV.\n".encode("utf-16-be")
        out, _ = self.audit(data, "--encoding", "utf-16", "--strict", code=1)
        self.assertIn("NUL 바이트 자리로 보아 utf-16-be일 수 있다", out)
        le = "The interaction energy is -0.227 eV.\n".encode("utf-16-le")
        out, _ = self.audit(le, "--encoding", "utf-16", "--strict")
        self.assertIn("값 1개: 일치 1", out)

    def test_nul_after_the_first_4096_bytes(self):
        data = ("x\n" * 2100 + "The interaction energy is -0.227 eV.\n").encode() + b"\x00\n"
        out, _ = self.audit(data, "--strict", code=1)
        self.assertIn("NUL 글자 1개가 있다(글 파일이 아니거나 인코딩이 틀렸을 수 있다)", out)

    def test_pdf_without_nul_bytes_stops_even_with_a_single_byte_encoding(self):
        pdf = (b"%PDF-1.4\n%\xe2\xe3\xcf\xd3\n1 0 obj\n<< /Type /Catalog >>\nendobj\n"
               b"xref\n0 2\ntrailer\n<< /Root 1 0 R >>\nstartxref\n9\n%%EOF\n")
        for extra in ((), ("--encoding", "latin-1")):
            _, err = self.audit(pdf, *extra, "--strict", name="p.pdf", code=1)
            self.assertIn("PDF는 읽지 않는다", err)

    @unittest.skipUnless(CASELESS and not ROOTED, "대소문자를 가리지 않는 파일 시스템, root 아님")
    def test_locked_folder_spelled_in_another_case_is_listed_once(self):
        a = self.d / "a"
        (a / "c").mkdir()
        shutil.move(str(a / "frag_b.out"), a / "c" / "frag_b.out")
        (a / "lc").symlink_to("C", target_is_directory=True)                  # 같은 폴더, 다른 철자
        (a / "c").chmod(0o300)
        try:
            out = self.scan_(a)
        finally:
            (a / "c").chmod(0o755)
        self.assertIn("**열지 못한 파일·폴더 1개(장부에 넣지 못했다):** ", out)

    def test_cp949_tex_starting_with_a_pdf_comment(self):
        data = "%PDF-1.5 그림 파일\n물 이합체의 상호작용 에너지는 -0.227 eV이다.\n".encode("cp949")
        out, _ = self.audit(data, name="p.tex")
        self.assertIn("| 일치 | p.tex:2 | -0.227 eV |", out)
        out, _ = self.audit(data, "--encoding", "cp949", name="p.tex")
        self.assertIn("| 일치 | p.tex:2 | -0.227 eV |", out)



class FourthReview(Base):
    """네 번째 검토에서 나온 것: 같은 내용 파일이 여럿일 때 짝짓기, 바뀌었다 표시를 저장한 뒤의 상태 비교."""

    def ids(self):
        led = json.loads(self.led.read_text())
        rel = lambda r: Path(r["file"]).relative_to(self.d.resolve()).as_posix()
        return {rel(r): r["id"] for r in led["records"]}, {rel(r): r["id"] for r in led.get("dropped", [])}

    def test_set_aside_folder_with_a_backup_copy_keeps_ids_and_drops(self):
        a, v2 = self.d / "a", self.d / "v2"
        shutil.copytree(a, v2)
        for f in v2.glob("*.out"):                                              # 같은 이름, 다른 계산
            f.write_text(re.sub(r"(STARTED AT\s+)2026-12-16", r"\g<1>2026-12-17", f.read_text()))
        self.scan(a, v2)                                                        # r1-r6 a, r7-r12 v2
        self.run_("derive", self.led, "E_int", "r2 - r3 - r4", "--kind", "interaction")
        self.run_("drop", self.led, "r6")
        shutil.copytree(a, self.d / "backup", copy_function=shutil.copy)        # 수정 시각이 새로운 사본
        a.rename(self.d / "a_old")
        v2.rename(a)
        out = self.scan(a, self.d / "a_old", self.d / "backup")
        recs, dropped = self.ids()
        self.assertEqual((recs["a_old/frag_a.out"], recs["a/frag_a.out"]), ("r3", "r9"))
        self.assertEqual(dropped, {"a_old/water_opt_short.out": "r6"})
        self.assertNotIn(recs["backup/frag_a.out"], {f"r{i}" for i in range(1, 13)})
        self.assertNotIn("장부에서 빠진다", out)
        self.assertEqual(self.derived("E_int")["status"], "usable")

    def test_folder_move_with_a_deleted_duplicate_keeps_the_id(self):
        (self.d / "backup").mkdir()
        shutil.copy(self.d / "a" / "frag_a.out", self.d / "backup" / "frag_a.out")
        self.scan(self.d / "a", self.d / "backup")
        before = self.ids()[0]["a/frag_a.out"]
        shutil.rmtree(self.d / "backup")
        self.scan()
        (self.d / "a").rename(self.d / "laptop")
        self.scan(self.d / "laptop")
        self.assertEqual(self.ids()[0]["laptop/frag_a.out"], before)

    def test_identical_files_in_two_folders_follow_their_folders(self):
        p = self.d / "p"
        for s in ("set1", "set2"):
            (p / s).mkdir(parents=True)
            shutil.copy(self.d / "a" / "water_opt.out", p / s / "water.out")
        self.scan(p)
        before = self.ids()[0]
        p.rename(self.d / "q")
        self.scan(self.d / "q")
        after = self.ids()[0]
        self.assertEqual([after[f"q/{s}/water.out"] for s in ("set1", "set2")],
                         [before[f"p/{s}/water.out"] for s in ("set1", "set2")])

    def test_change_after_a_saved_stale_flag_is_reported(self):
        self.scan()
        f = self.d / "a" / "frag_a.out"
        f.write_text("".join(x for x in f.read_text().splitlines(True) if "PROGRAM ENDED" not in x))
        self.run_("derive", self.led, "E_b", "r2 - 2*r5", "--kind", "binding")   # 바뀌었다 표시를 장부에 저장
        out = self.scan()
        self.assertRegex(out, r"r3: 사용 가능 \S+ → 확인 필요")

    def test_touch_then_move_is_not_a_change(self):
        self.scan()
        os.utime(self.d / "a" / "frag_a.out", None)
        self.run_("derive", self.led, "E_b", "r2 - 2*r5", "--kind", "binding")   # 바뀌었다 표시 저장
        (self.d / "a").rename(self.d / "b")
        self.run_("derive", self.led, "E_c", "r2 - r5", "--kind", "other")       # 없다 표시 저장
        out = self.scan(self.d / "b")
        self.assertNotRegex(out, r"r3: (사용 가능|확인 필요) ")
        self.assertEqual(self.records()["frag_a.out"]["status"], "usable")



class FifthReview(Base):
    """다섯 번째 검토에서 나온 것: 다른 계산이 들어온 경로의 짝을 가리지 못할 때, 표시를 저장한 뒤의 차이값 알림."""

    ids = FourthReview.ids

    def twin_layout(self, extra):
        a = self.d / "a"
        (self.d / "proj" / "runs").mkdir(parents=True)
        for sub in ("proj/runs_v2", "mnt/proj/runs_v2"):
            (self.d / sub).mkdir(parents=True)
            shutil.copy(a / "frag_b.out", self.d / sub / "x.out")              # 같은 내용이 두 곳에
        shutil.copy(a / "frag_a.out", self.d / "proj" / "runs" / "x.out")
        if extra:
            shutil.copy(a / "water_opt.out", self.d / "proj" / "runs_v2" / "u.out")
        self.scan(self.d / "proj", self.d / "mnt")
        ids = self.ids()[0]
        self.run_("derive", self.led, "E", f"{ids['proj/runs/x.out']} - {ids['proj/runs_v2/x.out']}", "--kind", "other")
        value = self.derived("E")["value_eV"]
        shutil.rmtree(self.d / "mnt")                                           # 사본이 있던 디스크를 뺐다
        (self.d / "proj" / "runs").rename(self.d / "proj" / "runs_old")
        (self.d / "proj" / "runs_v2").rename(self.d / "proj" / "runs")
        out = self.scan(self.d / "proj")
        after = self.ids()[0]
        self.assertEqual(after["proj/runs_old/x.out"], ids["proj/runs/x.out"])
        self.assertEqual(after["proj/runs/x.out"], ids["proj/runs_v2/x.out"])
        self.assertEqual(after["mnt/proj/runs_v2/x.out"], ids["mnt/proj/runs_v2/x.out"])
        self.assertEqual((self.derived("E")["status"], self.derived("E")["value_eV"]), ("usable", value))
        self.assertNotRegex(out, r"- E: ")

    def test_replaced_path_with_a_vanished_twin_and_a_folder_hint(self):
        self.twin_layout(extra=True)

    def test_replaced_path_with_a_vanished_twin_and_no_hint(self):
        self.twin_layout(extra=False)

    def test_many_identical_set_aside_folders_keep_their_ids(self):
        fa = (self.d / "a" / "frag_a.out").read_text()
        fb = (self.d / "a" / "frag_b.out").read_text()
        n = 40
        for i in range(n):
            (self.d / f"d{i:02d}").mkdir()
            (self.d / f"d{i:02d}" / "x.out").write_text(fa)
            (self.d / f"e{i:02d}").mkdir()
            (self.d / f"e{i:02d}" / "x.out").write_text(re.sub(r"(STARTED AT\s+2026-12-16 \d\d:)\d\d", rf"\g<1>{i:02d}", fb))
        self.scan(*[self.d / f"d{i:02d}" for i in range(n)], *[self.d / f"e{i:02d}" for i in range(n)])
        before = self.ids()[0]
        for i in range(n):
            (self.d / f"d{i:02d}").rename(self.d / f"c{(i * 7) % n:02d}x")             # 관계없는 이름으로 비켜 둔다
            (self.d / f"e{i:02d}").rename(self.d / f"d{i:02d}")
        out = self.scan(*[self.d / f"d{i:02d}" for i in range(n)], *[self.d / f"c{i:02d}x" for i in range(n)])
        after = self.ids()[0]
        self.assertEqual(sorted(after.values(), key=lambda x: int(x[1:])), [f"r{i}" for i in range(1, 2 * n + 1)])
        self.assertEqual([after[f"d{i:02d}/x.out"] for i in range(n)], [before[f"e{i:02d}/x.out"] for i in range(n)])
        self.assertNotIn("장부에서 빠진다", out)

    def test_derived_lines_compare_with_the_status_before_saved_flags(self):
        self.scan()
        self.run_("derive", self.led, "E_int", "r2 - r3 - r4", "--kind", "interaction")
        os.utime(self.d / "a" / "frag_a.out", None)
        self.run_("derive", self.led, "E2", "r2 - r5", "--kind", "other")          # 바뀌었다 표시 저장
        self.assertNotIn("E_int:", self.scan())                                  # 바뀐 것이 없다
        f = self.d / "a" / "frag_b.out"
        f.write_text("".join(x for x in f.read_text().splitlines(True) if "PROGRAM ENDED" not in x))
        self.run_("derive", self.led, "E2", "r2 - r5", "--kind", "other")
        out = self.scan()
        self.assertIn("r4: 사용 가능 ", out)
        self.assertIn("E_int: 사용 가능 -0.227139 eV → 확인 필요 -0.227139 eV", out)



class SixthReview(Base):
    """여섯 번째 검토에서 나온 것: 아직 짝을 정하지 못한 경로의 후보, 곧 자리를 내줄 옛 내용, 맞바꾼 출력, 긴 사슬."""

    ids = FourthReview.ids

    def calc(self, rel, k):
        """계산 k: 시작 시각이 10:00 뒤 k초, 에너지 -17.0k Ha."""
        p = self.d / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        text = (self.d / "a" / "frag_a.out").read_text()
        text = text.replace("2026-12-16 10:00:00.000", f"2026-12-16 10:{k // 60:02d}:{k % 60:02d}.000", 1)
        p.write_text(text.replace("-17.219988490715", f"-17.{k * 10 ** 10:012d}"))
        shutil.copy(self.d / "a" / "frag_a.inp", p.parent / "frag_a.inp")

    def test_new_file_does_not_take_what_a_changed_path_needs(self):
        w = self.d / "w"
        for rel, k in (("old/x.out", 1), ("old/y.out", 1), ("p/x.out", 2), ("q/x.out", 3)):
            self.calc(f"w/{rel}", k)
        self.scan(w)
        ids = self.ids()[0]
        self.run_("derive", self.led, "E", f"{ids['w/q/x.out']} - {ids['w/old/x.out']}", "--kind", "other")
        value = self.derived("E")["value_eV"]
        (w / "q").rename(w / "q_old")                                          # 비켜 두고 사본을 그 이름에
        (w / "q").mkdir()
        for d in ("p", "q"):
            shutil.copy(w / "old" / "x.out", w / d / "x.out")
            shutil.copy(w / "old" / "frag_a.inp", w / d / "frag_a.inp")
        (w / "n").mkdir()
        (w / "old" / "y.out").rename(w / "n" / "y.out")
        shutil.rmtree(w / "old")
        self.scan(w)
        after = self.ids()[0]
        self.assertEqual(after["w/q_old/x.out"], ids["w/q/x.out"])
        self.assertIn(after["w/q/x.out"], {ids["w/old/x.out"], ids["w/old/y.out"]})
        self.assertEqual(self.derived("E")["value_eV"], value)

    def test_new_file_does_not_take_a_lower_candidate_of_a_changed_path(self):
        w = self.d / "w"
        for rel, k in (("c/x.out", 1), ("d/y.out", 1), ("b/x.out", 2), ("k1/c/x.out", 3), ("e/s.out", 4)):
            self.calc(f"w/{rel}", k)
        self.scan(w)
        ids = self.ids()[0]
        self.run_("derive", self.led, "EQ", f"{ids['w/b/x.out']} - {ids['w/e/s.out']}", "--kind", "other")
        value = self.derived("EQ")["value_eV"]
        (w / "g").mkdir()
        shutil.copy(w / "d" / "y.out", w / "g" / "y.out")                     # 쓰지 않는 사본
        shutil.rmtree(w / "k1" / "c")
        (w / "c").rename(w / "k1" / "c")
        (w / "bak").mkdir()
        (w / "b" / "x.out").rename(w / "bak" / "x.out")
        (w / "d" / "y.out").rename(w / "b" / "x.out")
        self.scan(w / "k1", w / "b", w / "bak", w / "g")
        after = self.ids()[0]
        self.assertEqual((after["w/b/x.out"], after["w/bak/x.out"]), (ids["w/d/y.out"], ids["w/b/x.out"]))
        self.assertEqual(self.derived("EQ")["value_eV"], value)

    def test_changed_path_waits_for_displaced_content(self):
        w = self.d / "w"
        for rel, k in (("m1/x.out", 1), ("m2/x.out", 1), ("n1/x.out", 2), ("n2/x.out", 2), ("q/x.out", 1), ("p/x.out", 4)):
            self.calc(f"w/{rel}", k)
        self.scan(w)
        ids = self.ids()[0]
        shutil.copy(w / "m1" / "x.out", w / "p" / "x.out")
        shutil.copy(w / "n1" / "x.out", w / "q" / "x.out")
        for d in ("m1", "m2", "n1", "n2"):
            shutil.rmtree(w / d)
        self.scan(w)
        after = self.ids()[0]
        self.assertEqual(after["w/p/x.out"], ids["w/q/x.out"])                 # q의 옛 내용이 p에 있다
        self.assertEqual((after["w/m1/x.out"], after["w/m2/x.out"]), (ids["w/m1/x.out"], ids["w/m2/x.out"]))

    def test_swapped_outputs_keep_their_ids(self):
        self.scan()
        before = self.records()
        a = self.d / "a"
        (a / "frag_a.out").rename(a / "t.tmp")
        (a / "frag_b.out").rename(a / "frag_a.out")
        (a / "t.tmp").rename(a / "frag_b.out")
        out = self.scan()
        after = self.records()
        self.assertEqual((after["frag_a.out"]["id"], after["frag_b.out"]["id"]), (before["frag_b.out"]["id"], before["frag_a.out"]["id"]))
        self.assertIn("출력을 옮긴 것으로 보고", out)
        self.assertNotIn("장부에서 빠진다", out)

    def test_rotated_outputs_with_a_deleted_twin(self):
        for rel, k in (("s/x.out", 1), ("s/y.out", 2), ("s/z.out", 3), ("t/x.out", 1)):  # t/x.out 은 s/x.out 의 사본
            self.calc(f"w/{rel}", k)
        self.scan(self.d / "w")
        ids = self.ids()[0]
        s = self.d / "w" / "s"
        (s / "x.out").rename(s / "tmp")
        (s / "z.out").rename(s / "x.out")
        (s / "y.out").rename(s / "z.out")
        (s / "tmp").rename(s / "y.out")
        shutil.rmtree(self.d / "w" / "t")
        self.scan(self.d / "w")
        after = self.ids()[0]
        self.assertEqual([after["w/s/y.out"], after["w/s/z.out"], after["w/s/x.out"]],
                         [ids["w/s/x.out"], ids["w/s/y.out"], ids["w/s/z.out"]])
        self.assertEqual(after["w/t/x.out"], ids["w/t/x.out"])                 # 없어진 사본은 제 ID로 남는다

    def test_renumbered_frames_with_many_identical_references(self):
        n = 40
        for i in range(1, n + 1):
            self.calc(f"w/traj/step_{i:03d}.out", 100 + i)
            self.calc(f"w/refs/a{i:03d}/ref.out", 1)
        self.scan(self.d / "w")
        ids = self.ids()[0]
        traj = self.d / "w" / "traj"
        (traj / "step_001.out").unlink()
        for i in range(2, n + 1):
            (traj / f"step_{i:03d}.out").rename(traj / f"step_{i - 1:03d}.out")
        for i in range(1, n + 1):
            (self.d / "w" / "refs" / f"a{i:03d}").rename(self.d / "w" / "refs" / f"b{i:03d}")
        self.scan(self.d / "w")
        recs, _ = self.ids()
        self.assertEqual([recs[f"w/traj/step_{i - 1:03d}.out"] for i in range(2, n + 1)],
                         [ids[f"w/traj/step_{i:03d}.out"] for i in range(2, n + 1)])
        self.assertEqual(len(set(recs.values())), len(recs))


    def test_displaced_content_goes_to_an_undecided_file_with_another_name(self):
        w = self.d / "w"
        for rel, k in (("old3/a.out", 1), ("proj/a.out", 1), ("laptop/f48.out", 1), ("proj/f87.out", 10)):
            self.calc(f"w/{rel}", k)
        self.scan(w)
        ids = self.ids()[0]
        (w / "proj").rename(w / "runs_old")
        shutil.copy(w / "runs_old" / "f87.out", w / "laptop" / "f48.out")          # 덮어써 자리를 내준다
        shutil.rmtree(w / "old3")
        out = self.scan(w)
        after = self.ids()[0]
        self.assertEqual(after["w/runs_old/a.out"], ids["w/laptop/f48.out"])      # 같은 이름의 없어진 두 파일 사이에서 못 정했다
        self.assertEqual((after["w/old3/a.out"], after["w/proj/a.out"]), (ids["w/old3/a.out"], ids["w/proj/a.out"]))
        self.assertNotIn("장부에서 빠진다", out)



class SeventhReview(Base):
    """일곱 번째 검토에서 나온 것: 바뀐 경로의 옛 내용은 처음부터 내주고, 다른 옛 기록과 꼭 같게 바뀐 경로는 다시 돌린 계산으로 보지 않는다."""

    ids = FourthReview.ids
    calc = SixthReview.calc

    def test_moved_original_wins_over_a_refreshed_backup(self):
        for bk in ("backup", "zbackup"):                                       # 폴더 이름 차례와 상관없이
            with self.subTest(bk=bk):
                self.led = self.d / f"{bk}.json"
                w = self.d / bk / "w"
                for rel, k in (("calc/a.out", 1), ("calc/b.out", 2), (f"{bk}/a.out", 3), (f"{bk}/b.out", 4)):
                    self.calc(f"{bk}/w/{rel}", k)
                self.scan(w)
                ids = {p.replace(f"{bk}/w/", "", 1): i for p, i in self.ids()[0].items()}
                self.run_("derive", self.led, "E", f"{ids['calc/b.out']} - {ids['calc/a.out']}", "--kind", "other")
                value = self.derived("E")["value_eV"]
                (w / "calc" / "b.out").rename(w / "calc" / "c.out")
                (w / "calc" / "a.out").rename(w / "calc" / "b.out")
                shutil.rmtree(w / bk)
                shutil.copytree(w / "calc", w / bk, copy_function=shutil.copy)   # 새 수정 시각의 사본
                self.scan(w)
                after = {p.replace(f"{bk}/w/", "", 1): i for p, i in self.ids()[0].items()}
                self.assertEqual((after["calc/b.out"], after["calc/c.out"]), (ids["calc/a.out"], ids["calc/b.out"]))
                self.assertEqual(self.derived("E")["value_eV"], value)

    def test_swap_then_restart_gives_the_restarted_file_new_ids(self):
        w = self.d / "w"
        for rel, k in (("s/a.out", 1), ("s/b.out", 2), ("t/extra.out", 4)):
            self.calc(f"w/{rel}", k)
        self.scan(w / "s")
        ids = self.ids()[0]
        self.run_("derive", self.led, "E", f"{ids['w/s/b.out']} - {ids['w/s/a.out']}", "--kind", "other")
        s = w / "s"
        (s / "a.out").rename(s / "t.tmp")
        (s / "b.out").rename(s / "a.out")
        (s / "t.tmp").rename(s / "b.out")
        with open(s / "b.out", "a") as fh:                                       # 맞바꾼 뒤 이어서 돌았다
            fh.write((w / "t" / "extra.out").read_text())
        out = self.scan(w / "s")
        recs = json.loads(self.led.read_text())["records"]
        at = lambda name: [r["id"] for r in sorted(recs, key=lambda r: r["run_index"]) if r["file"].endswith(name)]
        self.assertEqual(at("/a.out"), [ids["w/s/b.out"]])
        self.assertEqual(len(at("/b.out")), 2)
        self.assertFalse(set(at("/b.out")) & set(ids.values()))
        self.assertIn("출력 뒤에 실행이 더 붙은 것이 들어와 새 ID를 붙인다", out)
        self.assertEqual(self.derived("E")["status"], "unusable")             # 부호가 뒤집힌 값이 남지 않는다

    def test_set_aside_copy_follows_a_path_that_lost_its_tie(self):
        w = self.d / "w"
        for rel, k in (("final/x.out", 1), ("runs/x.out", 2), ("runs_v2/x.out", 3)):
            self.calc(f"w/{rel}", k)
        self.scan(w)
        ids = self.ids()[0]
        self.run_("derive", self.led, "E", f"{ids['w/runs/x.out']} - {ids['w/runs_v2/x.out']}", "--kind", "other")
        value = self.derived("E")["value_eV"]
        (w / "runs").rename(w / "runs_old")
        shutil.copytree(w / "runs_v2", w / "runs", copy_function=shutil.copy)
        shutil.rmtree(w / "final")
        (w / "runs_v2").rename(w / "final")
        self.scan(w)
        after = self.ids()[0]
        self.assertEqual(after["w/runs_old/x.out"], ids["w/runs/x.out"])
        self.assertIn(ids["w/runs_v2/x.out"], {after["w/final/x.out"], after["w/runs/x.out"]})
        self.assertEqual((self.derived("E")["value_eV"], self.derived("E")["status"]), (value, "usable"))

    def test_empty_or_error_file_left_behind_counts_as_gone(self):
        r = self.d / "a"
        self.scan()
        before = self.records()
        (r / "frag_a.out").rename(r / "frag_a_ok.out")
        (r / "frag_a.out").write_text("")
        (r / "frag_b.out").rename(r / "frag_c.out")
        (r / "dimer_sp.out").rename(r / "frag_b.out")
        (r / "dimer_sp.out").write_text("srun: error: cp2k.psmp: not found\n")
        self.scan()
        after = self.records()
        self.assertEqual([after[n]["id"] for n in ("frag_a_ok.out", "frag_c.out", "frag_b.out")],
                         [before[n]["id"] for n in ("frag_a.out", "frag_b.out", "dimer_sp.out")])

    def test_ties_do_not_depend_on_the_hash_seed(self):
        got = []
        for seed in ("1", "2", "3"):
            w = self.d / f"h{seed}"
            for rel, k in (("runs/x.out", 1), ("runs/y.out", 2), ("runs/z.out", 3), ("runs_v2/x.out", 4), ("runs_v2/y.out", 5)):
                self.calc(f"h{seed}/{rel}", k)
            led = self.d / f"h{seed}.json"
            env = dict(os.environ, PYTHONHASHSEED=seed)
            run = lambda *a: subprocess.run([sys.executable, str(S), *map(str, a)], capture_output=True, text=True, env=env)
            run("scan", w, "-o", led)
            shutil.copytree(w / "runs", w / "runs_bak")                       # 수정 시각까지 같은 사본
            (w / "runs").rename(w / "runs_old")
            (w / "runs_v2").rename(w / "runs")
            self.assertEqual(run("scan", w, "-o", led).returncode, 0)
            recs = json.loads(led.read_text())["records"]
            got.append(sorted((r["id"], Path(r["file"]).relative_to(w.resolve()).as_posix()) for r in recs))
        self.assertEqual(got[0], got[1])
        self.assertEqual(got[0], got[2])
        self.assertIn(("r1", "runs_bak/x.out"), got[0])                         # 수정 시각이 같으면 경로 이름 차례
        self.assertIn(("r3", "runs_bak/z.out"), got[0])                         # 같은 폴더 짝

    def test_copy_over_a_ledger_output_is_not_a_rerun(self):
        a = self.d / "a"
        self.scan()
        before = self.records()
        shutil.copy(a / "frag_a.out", a / "water_opt.out")
        out = self.scan()
        after = self.records()
        self.assertNotIn(after["water_opt.out"]["id"], {r["id"] for r in before.values()})
        self.assertNotIn(before["water_opt.out"]["id"], {r["id"] for r in after.values()})
        self.assertIn("water_opt.out에 장부의", out)
        self.assertIn("이 실행은 장부에서 빠진다", out)

    def test_output_renamed_before_a_copy_over_keeps_its_id(self):
        a = self.d / "a"
        self.scan()
        before = self.records()
        (a / "water_opt.out").rename(a / "water_opt_old.out")
        shutil.copy(a / "frag_a.out", a / "water_opt.out")
        out = self.scan()
        after = self.records()
        self.assertEqual(after["water_opt_old.out"]["id"], before["water_opt.out"]["id"])
        self.assertNotIn("장부에서 빠진다", out)

    def test_many_swapped_identical_pairs_follow_their_own_files(self):
        n = 60
        for i in range(n):
            self.calc(f"w/site{i:03d}/slab.out", 1)
            self.calc(f"w/site{i:03d}/mol.out", 2)
        self.scan(self.d / "w")
        ids = self.ids()[0]
        for i in range(n):
            s = self.d / "w" / f"site{i:03d}"
            (s / "slab.out").rename(s / "t.tmp")
            (s / "mol.out").rename(s / "slab.out")
            (s / "t.tmp").rename(s / "mol.out")
        self.scan(self.d / "w")
        after = self.ids()[0]
        self.assertEqual({p: after[p] for p in after}, {p.replace("slab", "T").replace("mol", "slab").replace("T", "mol"): i for p, i in ids.items()})


    def append_run(self, rel, k):
        self.calc(f"tmp/k{k}.out", k)
        with open(self.d / rel, "a") as fh:
            fh.write((self.d / "tmp" / f"k{k}.out").read_text())

    def test_restart_in_place_keeps_ids_even_after_its_copy_overwrote_another_output(self):
        for rel, k in (("w/p0/x.out", 1), ("w/q/f.out", 8)):
            self.calc(rel, k)
        self.scan(self.d / "w")
        ids = self.ids()[0]
        self.append_run("w/p0/x.out", 15)
        shutil.copy(self.d / "w" / "p0" / "x.out", self.d / "w" / "q" / "f.out")
        self.scan(self.d / "w")
        recs = json.loads(self.led.read_text())["records"]
        first = [r["id"] for r in recs if r["file"].endswith("/p0/x.out") and r["run_index"] == 0]
        self.assertEqual(first, [ids["w/p0/x.out"]])

    def test_set_aside_then_restart_in_the_new_folder(self):
        for rel, k in (("w/set1/y.out", 7), ("w/runs_v2/y.out", 9)):
            self.calc(rel, k)
        self.scan(self.d / "w")
        ids = self.ids()[0]
        w = self.d / "w"
        (w / "set1").rename(w / "set1_old")
        (w / "runs_v2").rename(w / "set1")
        self.append_run("w/set1/y.out", 10)
        out = self.scan(w)
        recs = json.loads(self.led.read_text())["records"]
        at = lambda name: [r["id"] for r in sorted(recs, key=lambda r: r["run_index"]) if r["file"].endswith(name)]
        self.assertEqual(at("/set1_old/y.out"), [ids["w/set1/y.out"]])          # 옛 계산은 비켜 둔 사본을 따라간다
        self.assertEqual(len(at("/set1/y.out")), 2)
        self.assertFalse(set(at("/set1/y.out")) & set(ids.values()))             # 옮기면서 바뀐 출력은 새 ID
        self.assertIn("실행이 더 붙은 것이 들어와 새 ID를 붙인다", out)


    def test_set_aside_where_the_new_folder_holds_a_restarted_copy(self):
        self.calc("w/runs/x.out", 1)
        self.calc("w/laptop/x.out", 1)
        self.append_run("w/laptop/x.out", 2)                                     # runs/x.out 사본을 이어 돌렸다
        self.scan(self.d / "w")
        recs = json.loads(self.led.read_text())["records"]
        ids = {(Path(r["file"]).parent.name, r["run_index"]): r["id"] for r in recs}
        w = self.d / "w"
        (w / "runs").rename(w / "runs_old")
        (w / "laptop").rename(w / "runs")
        self.scan(w)
        recs = json.loads(self.led.read_text())["records"]
        after = {(Path(r["file"]).parent.name, r["run_index"]): r["id"] for r in recs}
        self.assertEqual((after["runs", 0], after["runs", 1], after["runs_old", 0]),
                         (ids["laptop", 0], ids["laptop", 1], ids["runs", 0]))

    def test_set_aside_copy_waits_for_a_path_that_looked_restarted(self):
        for rel, k in (("w/q/x.out", 3), ("w/t/a.out", 3), ("w/s/x.out", 3)):
            self.calc(rel, k)
        self.append_run("w/s/x.out", 5)
        self.scan(self.d / "w")
        ids = self.ids()[0]
        w = self.d / "w"
        shutil.rmtree(w / "t")
        (w / "q").rename(w / "q_old")
        (w / "s").rename(w / "q")
        self.scan(w)
        after = self.ids()[0]
        self.assertEqual(after["w/q_old/x.out"], ids["w/q/x.out"])               # 없어진 같은 내용(t/a.out)이 아니라
        self.assertEqual(after["w/t/a.out"], ids["w/t/a.out"])



class EighthReview(Base):
    """여덟 번째 검토에서 나온 것: 복사한 뒤 이어 돌린 출력, 제자리에서 뒷 실행만 다시 돌린 출력, 돌던 중에 읽은 재시작,
    한 폴더씩 읽은 맞바꿈, 제자리에서 이어 돈 경로가 내준 옛 내용, 이어 돈 출력의 사슬, 같은 사본이 많을 때의 메모."""

    ids = FourthReview.ids
    calc = SixthReview.calc
    append_run = SeventhReview.append_run

    def at(self):
        """{(폴더, 실행 차례): ID}. 없어진 파일의 기록도 넣는다."""
        recs = json.loads(self.led.read_text())["records"]
        return {(Path(r["file"]).parent.name, r["run_index"]): r["id"] for r in recs}

    def energies(self):
        return {r["id"]: r["energy_Ha"] for r in json.loads(self.led.read_text())["records"]}

    def test_swap_scanned_one_folder_at_a_time_keeps_ids_on_their_calculations(self):
        for rel, k in (("w/A/a.out", 1), ("w/B/b.out", 2), ("w/Z/z.out", 9)):
            self.calc(rel, k)
        w = self.d / "w"
        self.scan(w)
        ids, before = self.ids()[0], self.energies()
        (w / "A" / "a.out").rename(w / "t.tmp")
        (w / "B" / "b.out").rename(w / "A" / "a.out")
        (w / "t.tmp").rename(w / "B" / "b.out")
        self.scan(w / "A")
        self.scan(w / "B")
        for i, e in self.energies().items():                                   # 남은 ID는 모두 제 계산을 가리킨다
            if i in before:
                self.assertEqual(e, before[i], i)
        self.assertEqual(self.ids()[0]["w/A/a.out"], ids["w/B/b.out"])

    def test_copy_over_an_output_then_continued_is_not_a_rerun(self):
        for rel, k in (("w/a.out", 1), ("w/b.out", 2), ("w/z.out", 9)):
            self.calc(rel, k)
        self.scan(self.d / "w")
        ids, before = self.ids()[0], self.energies()
        shutil.copy(self.d / "w" / "b.out", self.d / "w" / "a.out")
        self.append_run("w/a.out", 3)
        out = self.scan(self.d / "w")
        after = self.energies()
        self.assertNotIn(ids["w/a.out"], after)                                # 옛 a.out의 계산은 어디에도 없다
        for i, e in after.items():
            if i in before:
                self.assertEqual(e, before[i], i)
        self.assertIn("a.out에 옛 ", out)
        self.assertIn("실행이 더 붙은 것이 들어와 새 ID를 붙인다", out)

    def test_redoing_a_later_run_in_place_keeps_the_ids(self):
        self.calc("w/Q/q.out", 9)
        self.calc("w/X/a.out", 1)
        shutil.copytree(self.d / "w" / "X", self.d / "w" / "Y")                # 같은 출력을 가진 변형 폴더
        self.scan(self.d / "w")
        self.append_run("w/X/a.out", 2)
        self.scan(self.d / "w")
        before = self.at()
        (self.d / "w" / "Y").rename(self.d / "w" / "Z")
        self.calc("w/X/a.out", 1)                                              # 첫 실행은 그대로, 둘째 실행만 다시
        self.append_run("w/X/a.out", 4)
        self.scan(self.d / "w")
        after = self.at()
        self.assertEqual((after["X", 0], after["X", 1]), (before["X", 0], before["X", 1]))
        self.assertEqual(after["Z", 0], before["Y", 0])

    def test_restart_leg_scanned_while_running_keeps_its_ids_when_it_finishes(self):
        for rel, k in (("w/c.out", 9), ("w/a_leg1.out", 1), ("w/a.out", 1), ("tmp/leg2.out", 2)):
            self.calc(rel, k)
        leg2 = (self.d / "tmp" / "leg2.out").read_text().splitlines(True)
        with open(self.d / "w" / "a.out", "a") as fh:                         # 둘째 실행은 시작만 했다
            fh.write("".join(leg2[:20]))
        self.scan(self.d / "w")
        on_a = lambda: [(r["id"], r["energy_Ha"]) for r in sorted(json.loads(self.led.read_text())["records"],
                                                                     key=lambda r: r["run_index"]) if r["file"].endswith("/a.out")]
        before = on_a()
        self.assertEqual(len(before), 2)
        self.assertIsNone(before[1][1])
        with open(self.d / "w" / "a.out", "a") as fh:                         # 같은 자리에서 끝났다
            fh.write("".join(leg2[20:]))
        (self.d / "w" / "a_leg1.out").unlink()
        self.scan(self.d / "w")
        after = on_a()
        self.assertEqual([i for i, _ in after], [i for i, _ in before])
        self.assertIsNotNone(after[1][1])

    def test_output_moved_after_a_restart_in_place_gets_new_ids_and_its_old_content_follows(self):
        self.calc("w/A/x.out", 1)
        self.calc("w/B/x.out", 1)
        self.append_run("w/B/x.out", 2)
        self.calc("w/C/x.out", 5)
        self.append_run("w/C/x.out", 6)
        w = self.d / "w"
        self.scan(w)
        before = self.at()
        self.append_run("w/A/x.out", 8)                                        # A를 제자리에서 이어 돌렸다
        (w / "N").mkdir()
        (w / "C" / "x.out").rename(w / "N" / "x.out")
        (w / "A" / "x.out").rename(w / "C" / "x.out")
        (w / "B" / "x.out").rename(w / "A" / "x.out")
        self.scan(w)
        after = self.at()
        self.assertEqual((after["N", 0], after["N", 1]), (before["C", 0], before["C", 1]))
        self.assertEqual((after["A", 0], after["A", 1]), (before["B", 0], before["B", 1]))
        self.assertFalse({after["C", 0], after["C", 1]} & set(before.values()))

    def test_restart_chain_moved_down_one_folder_keeps_every_id(self):
        self.calc("w/N/x.out", 1)                                              # P의 백업
        self.calc("w/P/x.out", 1)
        for rel, n in (("w/Q/x.out", 2), ("w/M/x.out", 3)):                    # P를 이어 돌린 것, 그것을 또 이어 돌린 것
            self.calc(rel, 1)
            for k in range(2, n + 1):
                self.append_run(rel, k)
        w = self.d / "w"
        self.scan(w)
        before = self.at()
        (w / "F").mkdir()
        (w / "P" / "x.out").rename(w / "F" / "x.out")
        (w / "Q" / "x.out").rename(w / "P" / "x.out")
        (w / "M" / "x.out").rename(w / "Q" / "x.out")
        (w / "N" / "x.out").unlink()
        self.scan(w)
        after = self.at()
        self.assertEqual(after["F", 0], before["P", 0])
        self.assertEqual([after["P", i] for i in range(2)], [before["Q", i] for i in range(2)])
        self.assertEqual([after["Q", i] for i in range(3)], [before["M", i] for i in range(3)])
        self.assertEqual(after["N", 0], before["N", 0])                         # 없어진 백업은 표시만 붙는다

    def test_long_lists_of_identical_starts_are_shortened(self):
        for i in range(8):
            self.calc(f"w/d{i}/x.out", 1)
        out = self.scan(self.d / "w")
        self.assertIn("외 2개와(과) 시작 구조·설정이 같음", out)

    def test_copy_of_a_touched_folder_scanned_alone_leaves_the_original_id(self):
        self.calc("w/runs/y.out", 1)
        self.scan(self.d / "w")
        ids = self.ids()[0]
        y = self.d / "w" / "runs" / "y.out"
        st = y.stat()
        os.utime(y, ns=(st.st_atime_ns, st.st_mtime_ns + 10 ** 9))              # touch: 시각만 바뀌었다
        shutil.copytree(self.d / "w" / "runs", self.d / "w" / "runs_copy", copy_function=shutil.copy)
        self.scan(self.d / "w" / "runs_copy")                                   # 사본만 읽는다
        after = self.ids()[0]
        self.assertEqual(after["w/runs/y.out"], ids["w/runs/y.out"])
        self.assertNotEqual(after["w/runs_copy/y.out"], ids["w/runs/y.out"])


class NinthReview(Base):
    """아홉·열 번째 검토에서 나온 것: 중간 에너지가 있던 실행이 끝난 경우, 뒤 실행을 잘라 낸 출력, 한 폴더씩 읽은 돌려 바꾸기,
    따로 읽은 사본과 제자리에서 이어 돈 원본, 이어 돈 경로의 기다림."""

    ids = FourthReview.ids
    calc = SixthReview.calc
    append_run = SeventhReview.append_run
    at = EighthReview.at
    energies = EighthReview.energies

    def opt(self, rel, k, done, cutoff="200.0"):
        """구조 최적화 k. done 이 아니면 첫 단계 에너지만 찍고 아직 돌고 있다."""
        p = self.d / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        text = (self.d / "a" / "frag_a.out").read_text().replace("200.0", cutoff, 1)
        text = text.replace("2026-12-16 10:00:00.000", f"2026-12-16 10:{k // 60:02d}:{k % 60:02d}.000", 1)
        head = text.replace("ENERGY\n", "GEO_OPT\n", 1).split("  *** SCF run converged", 1)[0]
        e = lambda v: f" ENERGY| Total FORCE_EVAL ( QS ) energy [hartree]            {v:.12f}\n"
        scf = "  *** SCF run converged in     8 steps ***\n"
        body = head + scf + e(-17.0 - k * 0.01 - 0.0005)
        if done:
            body += " *** GEOMETRY OPTIMIZATION COMPLETED ***\n" + scf + e(-17.0 - k * 0.01)
            body += "  **** **** ******  **  PROGRAM ENDED AT                 2026-12-16 10:59:00.000\n"
        p.write_text(body)

    def test_running_optimisation_with_an_interim_energy_keeps_its_id_when_it_finishes(self):
        self.calc("w/Q/q.out", 9)
        self.opt("w/X/a.out", 1, done=False)
        self.scan(self.d / "w")
        before = self.at()
        self.opt("w/X/a.out", 1, done=True)                                   # 같은 자리에서 끝났다
        (self.d / "w" / "F").mkdir()
        shutil.copy(self.d / "w" / "X" / "a.out", self.d / "w" / "F" / "a.out")
        self.scan(self.d / "w" / "F")                                          # 사본만 먼저 읽었다
        self.scan(self.d / "w")
        self.assertEqual(self.at()["X", 0], before["X", 0])

    def test_run_recorded_before_every_kind_was_printed_keeps_its_id_when_it_finishes(self):
        self.calc("w/Q/q.out", 9)
        self.calc("w/F/a.out", 1)                                              # 같은 계산의 끝난 출력
        self.calc("w/X/a.out", 1)
        full = (self.d / "w" / "X" / "a.out").read_text()
        (self.d / "w" / "X" / "a.out").write_text("".join(full.splitlines(True)[:10]))   # 첫 원소의 기저까지만 찍혔다
        self.scan(self.d / "w")
        before = self.at()
        (self.d / "w" / "X" / "a.out").write_text(full)                         # 같은 자리에서 끝났다
        self.scan(self.d / "w")
        self.assertEqual(self.at()["X", 0], before["X", 0])

    def test_copy_of_another_same_second_output_over_a_running_one_is_a_copy(self):
        self.opt("w/conv/c.out", 1, done=True, cutoff="250.0")                # 같은 초에 시작한 다른 컷오프 계산
        self.opt("w/final/f.out", 1, done=False)                               # 아직 돌던 계산
        self.scan(self.d / "w")
        before = self.at()
        shutil.copy(self.d / "w" / "conv" / "c.out", self.d / "w" / "final" / "f.out")
        out = self.scan(self.d / "w")
        self.assertNotEqual(self.at()["final", 0], before["final", 0])         # 사본: 새 ID
        self.assertIn("다른 계산(장부의", out)

    def test_waiting_ends_for_a_path_whose_candidates_cannot_be_freed(self):
        for rel, n in (("w/M/x.out", 1), ("w/P/x.out", 1), ("w/M2/x.out", 2), ("w/Q/x.out", 2), ("w/S/x.out", 3)):
            self.calc(rel, 1)
            for k in range(2, n + 1):
                self.append_run(rel, k)
        w = self.d / "w"
        self.scan(w)
        before = self.at()
        (w / "F").mkdir()
        (w / "P" / "x.out").rename(w / "F" / "x.out")                          # P의 옛 내용을 비켜 두고
        (w / "M2" / "x.out").rename(w / "P" / "x.out")                         # 그 자리에 M2를 옮겼다
        self.append_run("w/Q/x.out", 3)                                        # Q는 이어 돌았다(S는 그 사본)
        (w / "M" / "x.out").unlink()
        self.scan(w)
        self.assertEqual(self.at()["F", 0], before["P", 0])                    # 비켜 둔 옛 내용이 없어진 파일보다 먼저

    def test_cutting_off_the_last_run_keeps_the_ids_of_the_rest(self):
        for rel, n in (("w/F/a.out", 3), ("w/G/a.out", 2)):                   # G는 둘째 실행까지의 백업
            self.calc(rel, 1)
            for k in range(2, n + 1):
                self.append_run(rel, k)
        self.scan(self.d / "w")
        before = self.at()
        self.calc("w/F/a.out", 1)                                              # 셋째 실행을 잘라 냈다
        self.append_run("w/F/a.out", 2)
        self.scan(self.d / "w")
        after = self.at()
        self.assertEqual((after["F", 0], after["F", 1]), (before["F", 0], before["F", 1]))
        self.assertEqual((after["G", 0], after["G", 1]), (before["G", 0], before["G", 1]))

    def test_rotation_scanned_one_folder_at_a_time_matches_a_joint_scan(self):
        for rel, k in (("w/A/a.out", 1), ("w/B/b.out", 2), ("w/C/c.out", 3), ("w/Z/z.out", 9)):
            self.calc(rel, k)
        w = self.d / "w"
        self.scan(w)
        before = self.energies()
        (w / "A" / "a.out").rename(w / "t.tmp")                                # A → B → C → A
        (w / "C" / "c.out").rename(w / "A" / "a.out")
        (w / "B" / "b.out").rename(w / "C" / "c.out")
        (w / "t.tmp").rename(w / "B" / "b.out")
        out = self.scan(w / "A")
        self.assertIn("지정한 경로 밖에서 장부를 만든 뒤 바뀐 출력 2개도 다시 읽었다", out)
        self.scan(w / "B")
        self.scan(w / "C")
        self.assertEqual(self.energies(), before)                              # 모든 ID가 제 계산을 따라갔다

    def test_swap_then_rerun_scanned_one_folder_at_a_time_matches_a_joint_scan(self):
        for rel, k in (("w/A/a.out", 1), ("w/B/b.out", 2), ("w/Z/z.out", 9)):
            self.calc(rel, k)
        w = self.d / "w"
        self.scan(w)
        joint = self.d / "joint"
        (w / "A" / "a.out").rename(w / "t.tmp")                                # 맞바꾼 뒤 A를 다시 돌렸다
        (w / "B" / "b.out").rename(w / "A" / "a.out")
        (w / "t.tmp").rename(w / "B" / "b.out")
        self.calc("w/A/a.out", 3)
        shutil.copytree(self.d, joint, ignore=shutil.ignore_patterns("joint"), copy_function=shutil.copy2)
        out = self.scan(w / "A")                                               # A의 옛 내용이 간 B도 읽는다
        self.assertIn("지정한 경로 밖에서 장부를 만든 뒤 바뀐 출력 1개도 다시 읽었다", out)
        self.scan(w / "B")
        root, jroot = self.d.resolve(), joint.resolve()                       # 장부는 풀어 쓴 경로를 적는다
        apart = sorted((r["id"], Path(r["file"]).relative_to(root).as_posix(), r["energy_Ha"])
                       for r in json.loads(self.led.read_text(encoding="utf-8"))["records"])
        jled = joint / self.led.relative_to(self.d)
        led = json.loads(jled.read_text(encoding="utf-8"))                     # 장부의 경로를 사본 쪽으로 고친다
        for r in led["records"]:
            r["file"] = r["file"].replace(str(root), str(jroot), 1)
        jled.write_text(json.dumps(led), encoding="utf-8")
        self.run_("scan", joint / "w", "-o", jled)                             # 함께 scan
        together = sorted((r["id"], Path(r["file"]).relative_to(jroot).as_posix(), r["energy_Ha"])
                          for r in json.loads(jled.read_text(encoding="utf-8"))["records"])
        self.assertEqual(apart, together)

    def test_copy_scanned_alone_leaves_the_id_of_an_original_restarted_in_place(self):
        self.calc("w/A/u.out", 1)
        self.scan(self.d / "w")
        ids = self.ids()[0]
        shutil.copytree(self.d / "w" / "A", self.d / "w" / "B", copy_function=shutil.copy)
        self.append_run("w/A/u.out", 2)                                        # 원본을 제자리에서 이어 돌렸다
        self.scan(self.d / "w" / "B")
        after = self.at()
        self.assertEqual(after["A", 0], ids["w/A/u.out"])
        self.assertNotEqual(after["B", 0], ids["w/A/u.out"])

    def test_first_leg_backup_moved_over_the_output_keeps_the_backup_ids(self):
        self.calc("w/run/a.out", 1)
        self.append_run("w/run/a.out", 2)
        self.calc("w/bak/a.out", 1)                                            # 첫 실행만 담은 백업
        w = self.d / "w"
        self.scan(w)
        before = self.at()
        shutil.rmtree(w / "run")                                               # 백업 폴더를 그 자리로 옮겼다
        (w / "bak").rename(w / "run")
        self.scan(w)
        self.assertEqual(self.at()["run", 0], before["bak", 0])

    def test_output_moved_away_and_replaced_by_its_first_leg_backup_gives_its_ids_to_the_moved_file(self):
        self.calc("w/run/a.out", 1)
        self.append_run("w/run/a.out", 2)
        self.calc("w/bak/a.out", 1)                                            # 첫 실행만 담은 백업
        w = self.d / "w"
        self.scan(w)
        before = self.at()
        (w / "arch").mkdir()
        (w / "run" / "a.out").rename(w / "arch" / "a.out")                     # 출력을 옮기고
        shutil.copy(w / "bak" / "a.out", w / "run" / "a.out")                  # 그 자리에 백업을 복사했다(잘라 낸 것이 아니다)
        self.scan(w)
        now = self.at()
        self.assertEqual((now["arch", 0], now["arch", 1]), (before["run", 0], before["run", 1]))
        self.assertNotIn(now["run", 0], before.values())

    def test_cut_back_twins_competing_for_a_vanished_output_scan_alike_one_folder_at_a_time(self):
        for rel in ("w/A/x.out", "w/B/x.out"):
            self.calc(rel, 1)
            self.append_run(rel, 2)
        self.calc("w/C/x.out", 1)
        w = self.d / "w"
        self.scan(w)
        before = self.at()
        os.replace(w / "C" / "x.out", w / "A" / "x.out")                       # C를 A 위로 옮겼고
        self.calc("w/B/x.out", 1)                                              # B는 제자리에서 첫 실행만 남겼다
        out = self.scan(w / "B")                                               # B만 먼저 읽었다
        self.scan(w / "A")
        now = self.at()
        self.assertEqual((now["A", 0], now["B", 0]), (before["C", 0], before["B", 0]))
        self.assertIn("1개도 다시 읽었다", out)

    def test_swapping_a_first_leg_with_its_continuation_keeps_every_id(self):
        self.calc("w/A/y.out", 1)                                              # 첫 실행만 담은 출력과
        self.calc("w/B/y.out", 1)                                              # 그 뒤를 이어 돈 출력
        self.append_run("w/B/y.out", 2)
        self.calc("w/C/y.out", 1)                                              # A와 꼭 같은 사본
        w = self.d / "w"
        self.scan(w)
        before = self.at()
        (w / "C").rename(w / "D")
        (w / "A" / "y.out").rename(w / "t.tmp")                                # A와 B를 맞바꿨다
        (w / "B" / "y.out").rename(w / "A" / "y.out")
        (w / "t.tmp").rename(w / "B" / "y.out")
        self.scan(w)
        after = self.at()
        self.assertEqual((after["A", 0], after["A", 1]), (before["B", 0], before["B", 1]))
        self.assertEqual(after["B", 0], before["A", 0])
        self.assertEqual(after["D", 0], before["C", 0])

    def test_path_continued_in_place_waits_for_displaced_content(self):
        for rel, n in (("w/bak/x.out", 2), ("w/leg1/x.out", 1), ("w/restart/x.out", 3), ("w/run/x.out", 2)):
            self.calc(rel, 1)
            for k in range(2, n + 1):
                self.append_run(rel, k)
        w = self.d / "w"
        self.scan(w)
        before = self.at()
        (w / "run" / "x.out").rename(w / "leg1" / "x.out")                     # leg1은 이어 돈 것처럼 보인다
        (w / "restart" / "x.out").rename(w / "run" / "x.out")
        (w / "bak" / "x.out").unlink()
        self.scan(w)
        after = self.at()
        self.assertEqual((after["leg1", 0], after["leg1", 1]), (before["run", 0], before["run", 1]))
        self.assertEqual((after["bak", 0], after["bak", 1]), (before["bak", 0], before["bak", 1]))

class EleventhReview(Base):
    """열한 번째 검토에서 나온 것: 도는 동안 바뀌는 설정(셀)과 덜 찍힌 좌표 블록, 원자 수가 다른 사본, 빈 파일을 남기고 옮긴 출력,
    사본을 먼저 읽은 뒤 제자리에서 고친 출력, 옮긴 쌍둥이 옆에서 잘라 낸 출력, 돌던 출력을 옮기거나 맞바꾼 뒤 끝난 경우."""

    calc = SixthReview.calc
    append_run = SeventhReview.append_run
    opt = NinthReview.opt

    def where(self):
        """{("폴더/파일", 실행 차례): ID}."""
        recs = json.loads(self.led.read_text())["records"]
        return {(f"{Path(r['file']).parent.name}/{Path(r['file']).name}", r["run_index"]): r["id"] for r in recs}

    def running(self, rel, k):
        """계산 k 를 좌표까지만 찍은(에너지가 아직 없는) 실행으로 rel 뒤에 붙이고, 끝나면 붙일 나머지를 돌려준다."""
        self.calc(f"tmp/k{k}.out", k)
        text = (self.d / "tmp" / f"k{k}.out").read_text()
        head = "".join(text.splitlines(True)[:21])
        (self.d / rel).parent.mkdir(parents=True, exist_ok=True)
        with open(self.d / rel, "a") as fh:
            fh.write(head)
        return text[len(head):]

    def cellopt(self, rel, done):
        """셀 최적화. 끝나면 마지막 셀이 처음과 다르다."""
        self.opt(rel, 1, done)
        cell = lambda c: "".join(f" CELL| Vector {v} [angstrom]:  " + "".join(f"{c if i == j else 0.0:10.3f}" for j in range(3))
                                 + f"   |{v}| = {c:12.6f}\n" for i, v in enumerate("abc"))
        p = self.d / rel
        text = p.read_text().replace("GEO_OPT\n", "CELL_OPT\n", 1).replace(" FUNCTIONAL|", cell(10.0) + " FUNCTIONAL|", 1)
        done_line = " *** GEOMETRY OPTIMIZATION COMPLETED ***\n"
        p.write_text(text.replace(done_line, cell(10.05) + done_line, 1))

    def qe(self, rel, nat, e, upto=None):
        """pw.x 출력: Si 원자 nat 개. upto 가 있으면 그 문구가 있는 줄까지만 찍혔다."""
        lines = ["", "     Program PWSCF v.7.2 starts on 22Dec2026 at 10: 0: 0", "",
                 "     lattice parameter (alat)  =      10.2000  a.u.", f"     number of atoms/cell      =            {nat}",
                 f"     number of electrons       =        {4.0 * nat:5.2f}", "     kinetic-energy cutoff     =      30.0000  Ry",
                 "     charge density cutoff     =     120.0000  Ry", "     Exchange-correlation= PBE", "",
                 "     site n.     atom                  positions (alat units)"]
        lines += [f"         {i + 1}           Si  tau(   {i + 1}) = (   {0.25 * i:.7f}   {0.25 * i:.7f}   {0.25 * i:.7f}  )"
                  for i in range(nat)]
        lines += ["", "     number of k points=     3", "", f"!    total energy              =     {e:.8f} Ry",
                  "     convergence has been achieved in   6 iterations", "", "   JOB DONE."]
        if upto:
            lines = lines[:next(i for i, x in enumerate(lines) if upto in x) + 1]
        p = self.d / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text("\n".join(lines) + "\n")

    def test_pw_output_with_ten_thousand_atoms_reads_every_atom(self):
        """pw.x 는 원자 번호를 네 칸에 찍어 1만 번째부터 ****가 된다. 그래도 모든 원자를 읽고 시작 구조를 정한다."""
        self.qe("w/big.out", 10000, -1000.0)
        p = self.d / "w" / "big.out"
        p.write_text(re.sub(r"^ +10000( +Si  tau\()   10000\)", r"      ****\g<1>****)", p.read_text(), flags=re.M))
        self.assertIn("tau(****)", p.read_text())
        self.scan(self.d / "w")
        r = self.records()["big.out"]
        self.assertEqual((r["status"], r["natoms"], r["elements"]), ("usable", 10000, {"Si": 10000}))
        self.assertIsNotNone(r["start_key"])

    def test_cell_optimisation_that_finished_in_place_keeps_its_id_after_its_backup_was_read(self):
        w = self.d / "w"
        self.calc("w/Q/q.out", 9)
        self.cellopt("w/X/a.out", done=False)
        self.scan(w)
        before = self.where()
        self.cellopt("w/X/a.out", done=True)                                  # 셀이 바뀌며 같은 자리에서 끝났다
        (w / "F").mkdir()
        shutil.copy(w / "X" / "a.out", w / "F" / "a.out")
        self.scan(w / "F")                                                     # 백업만 먼저 읽었다
        self.scan(w)
        self.assertEqual(self.where()["X/a.out", 0], before["X/a.out", 0])

    def test_run_read_while_its_coordinates_were_half_written_keeps_its_id_when_it_finishes(self):
        w = self.d / "w"
        self.calc("w/Q/q.out", 9)
        self.opt("w/Y/a.out", 1, done=True)                                    # 끝난 뒤 맞춘 사본
        self.opt("w/X/a.out", 1, done=True)
        full = (w / "X" / "a.out").read_text()
        (w / "X" / "a.out").write_text("".join(full.splitlines(True)[:19]))   # 좌표 두 줄까지만 찍혔을 때 읽었다
        self.scan(w)
        before = self.where()
        (w / "X" / "a.out").write_text(full)
        self.scan(w)
        self.assertEqual(self.where()["X/a.out", 0], before["X/a.out", 0])

    def test_output_with_other_atoms_copied_over_a_running_one_is_a_copy(self):
        w = self.d / "w"
        self.qe("w/x/a.out", 2, -15.8, upto="Exchange-correlation")           # 돌던 Si2 계산
        self.qe("w/x/b.out", 3, -23.7)                                        # 같은 초에 시작한 Si3 계산
        self.scan(w)
        before = self.where()
        shutil.copy(w / "x" / "b.out", w / "x" / "a.out")
        out = self.scan(w)
        self.assertNotEqual(self.where()["x/a.out", 0], before["x/a.out", 0])   # 사본: 새 ID
        self.assertIn("다른 계산(장부의", out)

    def test_output_moved_away_with_an_empty_file_left_behind_is_followed_one_folder_at_a_time(self):
        w = self.d / "w"
        self.calc("w/Q/q.out", 9)
        self.calc("w/A/x.out", 1)
        self.scan(w)
        before = self.where()
        (w / "B").mkdir()
        (w / "A" / "x.out").rename(w / "B" / "x.out")
        (w / "A" / "x.out").write_text("")                                     # 옛 자리에는 빈 파일
        self.scan(w / "B")
        self.scan(w / "A")
        self.assertEqual(self.where()["B/x.out", 0], before["A/x.out", 0])

    def test_output_moved_over_another_with_an_empty_file_left_behind_is_followed_one_folder_at_a_time(self):
        w = self.d / "w"
        for rel, k in (("w/F1/a.out", 1), ("w/F2/b.out", 2), ("w/F3/c.out", 3)):
            self.calc(rel, k)
        self.scan(w)
        before = self.where()
        (w / "F1" / "a.out").replace(w / "F2" / "b.out")
        (w / "F1" / "a.out").write_text("")
        self.scan(w / "F2")
        self.scan(w / "F1")
        self.assertEqual(self.where()["F2/b.out", 0], before["F1/a.out", 0])

    def test_run_redone_in_place_keeps_its_ids_when_its_backup_was_read_first(self):
        w = self.d / "w"
        self.calc("w/Q/q.out", 9)
        self.calc("w/X/a.out", 1)
        self.append_run("w/X/a.out", 2)
        self.scan(w)
        before = self.where()
        self.calc("w/X/a.out", 1)
        self.append_run("w/X/a.out", 3)                                        # 뒤 실행만 다시 돌렸다
        (w / "F").mkdir()
        shutil.copy2(w / "X" / "a.out", w / "F" / "a.out")                     # 새 출력의 백업
        self.scan(w / "F")
        self.scan(w / "X")
        after = self.where()
        self.assertEqual((after["X/a.out", 0], after["X/a.out", 1]), (before["X/a.out", 0], before["X/a.out", 1]))

    def test_truncated_output_keeps_its_id_when_its_first_leg_backup_was_moved(self):
        w = self.d / "w"
        self.calc("w/Q/q.out", 9)
        self.calc("w/F/a.out", 1)
        self.append_run("w/F/a.out", 2)
        self.calc("w/F/a_leg1.out", 1)
        self.scan(w)
        before = self.where()
        (w / "B").mkdir()
        (w / "F" / "a_leg1.out").rename(w / "B" / "a_leg1.out")
        self.calc("w/F/a.out", 1)                                              # 뒤 실행을 잘라 냈다
        self.scan(w)
        after = self.where()
        self.assertEqual(after["F/a.out", 0], before["F/a.out", 0])
        self.assertEqual(after["B/a_leg1.out", 0], before["F/a_leg1.out", 0])

    def test_truncated_output_keeps_its_id_when_its_twin_was_moved_to_another_folder(self):
        w = self.d / "w"
        self.calc("w/Q/q.out", 9)
        for rel in ("w/F1/a.out", "w/F2/a.out"):
            self.calc(rel, 1)
            self.append_run(rel, 2)
        self.calc("w/F1/a_leg1.out", 1)
        self.scan(w)
        before = self.where()
        (w / "B").mkdir()
        (w / "F2" / "a.out").rename(w / "B" / "a.out")                         # 쌍둥이는 옮기기만 했고
        self.calc("w/F1/a.out", 1)                                             # 이쪽은 뒤 실행을 잘라 냈다
        self.scan(w)
        after = self.where()
        self.assertEqual(after["F1/a.out", 0], before["F1/a.out", 0])
        self.assertEqual((after["B/a.out", 0], after["B/a.out", 1]), (before["F2/a.out", 0], before["F2/a.out", 1]))

    def test_output_moved_over_a_longer_one_then_copied_keeps_the_moved_id(self):
        w = self.d / "w"
        self.calc("w/Q/q.out", 9)
        self.calc("w/F/a.out", 1)
        self.append_run("w/F/a.out", 2)
        self.calc("w/G/b.out", 1)
        self.scan(w)
        before = self.where()
        (w / "G" / "b.out").replace(w / "F" / "a.out")                        # 첫 실행만 있는 출력을 옮겨 덮었고
        os.utime(w / "F" / "a.out")                                            # 시각이 바뀐 뒤
        shutil.copytree(w / "F", w / "F_bak")                                  # 폴더째 복사했다(복사본은 옮겨 간 것이 아니다)
        self.scan(w)
        after = self.where()
        self.assertEqual(after["F/a.out", 0], before["G/b.out", 0])
        self.assertNotIn(after["F_bak/a.out", 0], before.values())

    def test_moved_output_takes_its_own_ids_not_a_vanished_twins_when_its_old_path_got_a_copy_of_its_first_run(self):
        w = self.d / "w"
        self.calc("w/Q/q.out", 9)
        for rel in ("w/F/a.out", "w/T/t.out"):                                 # 내용이 같은 두 출력
            self.calc(rel, 1)
            self.append_run(rel, 2)
        self.calc("w/G/g.out", 1)
        os.utime(w / "T" / "t.out", ns=(1, 10 ** 18))                         # 기록 시각이 서로 다르다
        self.scan(w)
        before = self.where()
        (w / "T" / "t.out").unlink()                                           # 쌍둥이는 지웠고
        (w / "H").mkdir()
        (w / "F" / "a.out").rename(w / "H" / "a.out")                          # 이쪽은 옮긴 뒤
        shutil.copy(w / "G" / "g.out", w / "F" / "a.out")                      # 옛 자리에 다른 출력의 사본을 두었다
        self.scan(w)
        after = self.where()
        self.assertEqual((after["H/a.out", 0], after["H/a.out", 1]), (before["F/a.out", 0], before["F/a.out", 1]))

    def test_running_output_moved_over_another_and_finished_there_keeps_its_id(self):
        w = self.d / "w"
        self.calc("w/Q/q.out", 9)
        rest = self.running("w/X/a.out", 1)
        self.calc("w/Y/a.out", 7)
        self.scan(w)
        before = self.where()
        (w / "X" / "a.out").replace(w / "Y" / "a.out")
        with open(w / "Y" / "a.out", "a") as fh:
            fh.write(rest)                                                     # 옮긴 뒤에 끝났다
        self.scan(w)
        after = self.where()
        self.assertEqual(after["Y/a.out", 0], before["X/a.out", 0])
        self.assertNotIn(before["Y/a.out", 0], after.values())

    def test_swapped_running_output_that_finished_under_the_other_name_keeps_both_ids(self):
        w = self.d / "w"
        self.calc("w/F1/a.out", 4)
        self.append_run("w/F1/a.out", 5)
        rest = self.running("w/F1/a.out", 6)
        self.calc("w/F2/a.out", 2)
        self.calc("w/F3/c.out", 7)
        self.scan(w / "F1", w / "F2", w / "F3")
        before = self.where()
        (w / "F1" / "a.out").rename(w / "t.out")                               # 맞바꾸고
        (w / "F2" / "a.out").rename(w / "F1" / "a.out")
        (w / "t.out").rename(w / "F2" / "a.out")
        with open(w / "F2" / "a.out", "a") as fh:
            fh.write(rest)                                                     # 돌던 실행이 다른 이름 아래에서 끝났다
        self.scan(w / "F1", w / "F2", w / "F3")
        after = self.where()
        self.assertEqual(after["F1/a.out", 0], before["F2/a.out", 0])
        self.assertEqual([after["F2/a.out", i] for i in range(3)], [before["F1/a.out", i] for i in range(3)])

    def test_swap_beside_a_continued_copy_scans_alike_one_folder_at_a_time(self):
        seen = []
        for i, order in enumerate((None, ("F1", "F2", "F3"), ("F2", "F1", "F3"), ("F3", "F2", "F1"))):
            w, self.led = self.d / f"w{i}", self.d / f"led{i}.json"
            self.calc(f"w{i}/F1/a.out", 4)
            self.calc(f"w{i}/F2/a.out", 4)
            self.append_run(f"w{i}/F2/a.out", 5)
            self.calc(f"w{i}/F3/c.out", 4)
            self.calc(f"w{i}/F3/a.out", 6)
            self.scan(w / "F1", w / "F2", w / "F3")
            (w / "F2" / "a.out").rename(w / "t.out")                           # F2/a.out 와 F3/c.out 을 맞바꾸고
            (w / "F3" / "c.out").rename(w / "F2" / "a.out")
            (w / "t.out").rename(w / "F3" / "c.out")
            shutil.copy(w / "F3" / "a.out", w / "F1" / "a.out")                # F1/a.out 은 다른 출력의 사본으로 덮고 이어 돌렸다
            self.append_run(f"w{i}/F1/a.out", 9)
            for d in [None] if order is None else order:
                self.scan(*([w / "F1", w / "F2", w / "F3"] if d is None else [w / d]))
            seen.append(sorted(self.where().items()))
        self.assertEqual(seen[1:], seen[:1] * 3)


if __name__ == "__main__":
    unittest.main()
