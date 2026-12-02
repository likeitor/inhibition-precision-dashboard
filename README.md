# 억제 통제 개인 측정 대시보드 (EPIC 데이터셋)

데이터: Lee, Smith, Hauenstein, Dworetsky, Kraus, Dorn, Nee & Gratton (2025).
Precise individual measures of inhibitory control. *Nature Human Behaviour*. DOI 10.1038/s41562-025-02198-2
OSF: https://osf.io/jk9nb  (원자료는 재배포하지 않고 요약 결과만 사용)

## 데이터 개요
- 참가자 9명, 1인당 총 36세션(EPIC10은 38), 세션마다 4개 과제 중 2개 수행 → 과제별 약 18회, 과제 4종 + 단순 반응시간
- Flanker / Go-No-Go / Prime-Probe / Stroop: 1인당 약 6,900~7,800시행
- 설문 데이터는 비공개(저자 문의)

## 실행 순서
```bash
cd ~/Downloads/inhibition-dashboard
python -c "import scipy, pandas, numpy"      # 오류 나면: pip install -r requirements.txt

python scripts/01_build_trials.py            # .mat → data/processed/trials.csv.gz (+ simple_rt.csv.gz)
python scripts/02_summarize_sessions.py      # → conditions.csv.gz, effects.csv.gz
python scripts/03_precision.py               # → precision.csv, splithalf.csv, icc.csv (난수 시드 42, 300회 반복)

streamlit run app.py                         # 대시보드 실행
```

## 산출물 (data/processed)
| 파일 | 내용 |
|---|---|
| trials.csv.gz | 모든 시행 (participant, task, session, trial, condition, stim, response, correct, rt, extra, timestamp) |
| simple_rt.csv.gz | 단순 반응시간 시행 |
| conditions.csv.gz | 참가자×과제×세션×조건: n, 정확도, 평균/중앙값/SD RT |
| effects.csv.gz | 참가자×과제×세션: 간섭 효과 등 |
| precision.csv | 참가자×과제×k: 시행 수별 간섭 효과 추정치와 반복 범위 |
| splithalf.csv | 과제×k: split-half 상관(r_half)과 Spearman-Brown 보정값(r_sb)과 2.5% 하한/97.5% 상한. k는 절반당 시행 수 |
| icc.csv | 과제×효과: 세션 수준 ICC(1)와 부트스트랩 95% 구간, 연습 추세 제거 후 값 |

## 분석 규칙 (대시보드에 그대로 표기)
- RT는 정답 시행만 사용, 0.15초 미만·3.0초 초과는 RT 계산에서 제외 (`02_summarize_sessions.py` 상단 상수)
- run 번호 = 세션 번호(시간 순서)
- 9명의 사례 연구이므로 모집단 일반화는 하지 않음. 시행은 서로 독립이 아니므로 시행 수로 p값을 내지 않음

## 한계
- split-half는 세션을 섞어 시행 단위로 나누므로 날짜 간 일관성은 ICC에서만 반영됨. 큰 k에서는 같은 시행 풀을 다시 뽑아 범위가 좁게 보임
- `simple_rt.csv.gz`의 `aux` 열 의미는 README에 없어 해석하지 않음
