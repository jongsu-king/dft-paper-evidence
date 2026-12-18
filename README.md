# dft-paper-evidence

[English](README.en.md)

DFT 계산 출력(CP2K, Quantum ESPRESSO)을 논문 근거로 바꾸는 에이전트 스킬이다. 에이전트가 `SKILL.md`를 읽고 `scripts/dft_evidence.py`를 실행한다.

- 출력 파일에서 에너지, SCF와 구조 최적화의 수렴 여부, 계산 설정을 읽어 근거 장부(JSON)를 만든다.
- 상호작용·흡착·결합·변형·상대 에너지를 계산할 때 원자 수, 전하, 범함수, 컷오프, 기저, 퍼텐셜, U, 용매, 전기장이 맞는지 검사한다.
- 원고(`.tex`, `.md`, `.txt`)의 에너지 값을 장부와 대조한다. 미수렴 계산의 값, 부호·반올림·단위 오류, 이름이 틀린 에너지(상호작용 에너지를 흡착 에너지라고 부른 경우), 근거 없는 값을 찾는다.
- Computational Methods에 쓸 공통 설정과, 출력만으로는 알 수 없어 따로 확인할 항목을 정리한다.

## 상태

| 항목 | 상태 |
|---|---|
| CP2K 출력 | CP2K 2025.2, 2026.2 실제 출력으로 시험(PRINT_LEVEL LOW, UKS, BSSE, 중단된 실행 포함). 출력 72개의 수렴 판정이 다른 방법으로 센 결과와 모두 같음 |
| Quantum ESPRESSO 출력 | 공식 test-suite의 pw.x 기준 출력 108개(6.1~7.5)로 시험. U·전하·셀·고정 원자를 입력 파일과 대조했고, 실패하게 고친 출력 8개를 모두 "사용 불가"로 판정. DFT+U+V 값은 읽지 않음 |
| 원고 대조 | 읽지 못하는 표기가 있음. [`references/known-issues.md`](references/known-issues.md) |
| 자동 시험 | `python3 -m unittest discover -s tests` 172개 통과 |

VASP, Gaussian, ORCA 출력은 읽지 못한다.

## 설치

Claude Code에서는 스킬 폴더에 내려받는다.

```bash
git clone https://github.com/jongsu-king/dft-paper-evidence ~/.claude/skills/dft-paper-evidence
```

Python 3 표준 라이브러리만 쓴다(Python 3.14에서 시험).

## 사용

에이전트에게 이렇게 말하면 된다.

- "이 폴더 계산 수렴했는지 보고 논문에 써도 되는지 알려줘"
- "흡착 에너지 정리해줘"
- "draft.tex 숫자가 계산이랑 맞는지 봐줘"
- "이 계산들로 Computational Methods 문단 써줘"

스크립트를 직접 실행할 수도 있다.

```bash
python3 scripts/dft_evidence.py scan runs/ -o dft_evidence.json
python3 scripts/dft_evidence.py derive dft_evidence.json E_int "r3 - r1 - r2" --kind interaction
python3 scripts/dft_evidence.py settings dft_evidence.json --ids r1,r2,r3
python3 scripts/dft_evidence.py audit dft_evidence.json paper.tex --strict
python3 scripts/dft_evidence.py drop dft_evidence.json r5        # 장부에서 빼기(--restore로 되살림)
```

| 상태 | 뜻 |
|---|---|
| 사용 가능 | SCF 수렴, 정상 종료, 구조 최적화는 완료 문구까지 확인 |
| 확인 필요 | 자동으로 단정할 수 없음 |
| 사용 불가 | 미수렴, 최적화 미완료, 에너지 없음, 설정이 다른 계산끼리 뺌 |

## 주의

- "사용 가능"은 계산이 제대로 끝났다는 뜻이지 물리적으로 옳다는 뜻이 아니다. 컷오프·k점·슬랩 두께 수렴, 자성 상태, 초기 구조는 판단하지 않는다.
- 원고 대조의 "일치"는 숫자가 같다는 뜻이다. 중요한 값은 원본 출력과 한 번 더 대조한다.
- 출력 파일과 원고는 읽기만 한다. 쓰는 파일은 `-o`로 지정한 장부뿐이다.

## 폴더

| 경로 | 내용 |
|---|---|
| `SKILL.md` | 에이전트가 따르는 절차 |
| `scripts/dft_evidence.py` | 장부 만들기·빼기, 차이값, 설정 정리, 원고 대조 |
| `references/energy-definitions.md` | E_int, E_def, E_ads, BSSE, 준위 비교의 정의와 흔한 실수 |
| `references/known-issues.md` | 아직 고치지 못한 문제 |
| `tests/` | 자동 시험 |

## 라이선스

MIT
