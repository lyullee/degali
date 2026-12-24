# TI021 방호벽 전면 정체 후보 — 2026-10-26

## 변경과 범위

`ti021-current-code-repro-s005-2026-10-19.json`의 600 s 전체 이벤트를
기준으로, 등록된 원형 방호벽 공동 안에서만 적용되는 전면 정체 항
`cavity_stagnation_strength=0.5`를 켰다. 이 항은 전면부의 국소 풍속을
감소시키며, 센서별 농도·dose 계수나 관측값은 계산에 입력하지 않는다.

## 결과

| 항목 | 기준 | 전면 정체 후보 |
| --- | ---: | ---: |
| 전체 dose MAPE | 26.22907% | 28.90724% |
| 0.4 m 그룹 | 25.12296% | 27.25614% |
| 2.4 m 그룹 | 22.63857% | 24.45507% |
| 4.4 m 그룹 | 25.48973% | 30.23846% |
| 6.4 m 그룹 | 35.88204% | 37.84745% |
| <150 m 그룹 | 27.06718% | 31.19707% |
| 150--300 m 그룹 | 22.06863% | 22.15508% |
| >=300 m 그룹 | 27.70557% | 28.01880% |
| solver runtime | 52.18 s | 69.13 s |

종 상대 잔차는 `2.19e-15`, mixture 잔차는 `-5.03e-08 kg`, 운동량 게이트는
통과했다. 따라서 후보는 보존성 실패가 아니라 정확도·그룹 비악화·실행시간
게이트를 모두 만족하지 못해 **거절**한다.

## 해석

현재 core가 예측 dose의 대부분을 차지하는 상태에서 공동 전체 전면부의
carrier 속도만 낮추면 저고도뿐 아니라 상부와 원거리 pulse도 함께 지연·감쇠한다.
따라서 다음 후보는 이 균일 감속을 재조정하는 방식이 아니라, 실제로 차단된
wall face의 질량·운동량을 기준으로 전면 저장, 상단 월류, 좌우 측면 우회로를
서로 다른 보존 상태로 분기해야 한다. 이 기록은 그러한 face-resolved split의
필요성을 지지하지만, 그 자체로 3-D CFD 검증은 아니다.

## 재현

```powershell
& .\.venv\Scripts\python.exe tools\run_ti021_residence_candidate.py `
  --output outputs\ti021-front-stagnation-s050-600s-2026-10-26.json `
  --baseline outputs\ti021-current-code-repro-s005-2026-10-19.json `
  --comparison-baseline outputs\ti021-current-code-repro-s005-2026-10-19.json `
  --capture-rate-s-inv 0.05 --return-rate-s-inv 0.01 `
  --cavity-stagnation-strength 0.5
```
