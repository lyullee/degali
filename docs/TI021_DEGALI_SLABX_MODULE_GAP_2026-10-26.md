# TI021: DEGALI와 SLABx-LH2 모듈 차이 및 잔차 원인 감사

## 결론

TI021의 **곡선 방호벽**은 SLABx-LH2에서 계산 대상이 아니다. 따라서 이
시나리오에 한해서는 SLABx-LH2를 DEGALI의 정량 기준선으로 쓰면 안 된다.
SLABx-LH2 원본 검증 인벤토리는 TI021을 `curved wall` / `obstacle not
represented`로 명시한다. 반면 DEGALI는 방호벽을 수치 격자에서 막고, 벽면
우회·월류·후류 저장소를 계산할 수 있다. 이것은 기능적 차이이지, 현 시점의
DEGALI가 TI021 농도장을 정량 예측한다는 증거는 아니다.

동일한 공개 입력과 600 s 전체 dose로 현재 가장 낮았던 DEGALI 후보의 MAPE는
**25.796%**다. 이 결과는 `experimental_single_layer_hybrid_not_field_qualified`
상태이며 채택하지 않는다. 직전의 재현성 있는 직접 3-D/격자 경로는 약
86.5--87.3% MAPE로 더 나쁘다. 즉, 현재 10% 목표를 만족하는 물리 검증 결과는
없다.

## 대조한 구현과 검증 근거

| 항목 | SLABx-LH2 | 현재 DEGALI | TI021 잔차에 주는 의미 |
|---|---|---|---|
| 방출원 | 원본 SLAB 계열의 등가 순간/연속 source, plume-to-puff 전환 | 이성분 EOS를 갖는 finite Gaussian puff 또는 14 m x 13 m finite-prism 초기장 | TI021 초기 질량/밀도비는 두 모델 모두 표현 가능. 현재 잔차의 주원인은 아니다. |
| 질량·운동량 | 1-D 중심선 적분 보존식과 puff 전체 inventory | 2-D 얕은층 보존식 및 국소 3-D 격자 handoff | DEGALI는 벽에서의 질량 및 수평 운동량 잔차를 검사할 수 있다. |
| 유입/희석 | 지면마찰, 상단 drag, 열대류, 안정도 억제, 중력전선 유입 | 속도 비례 유입 또는 bulk-Richardson 억제; 수평 확산/drag | DEGALI의 기본 유입은 SLABx보다 단순하다. 특히 지면 마찰·상단 drag·열 교환과 안정도 결합이 분리돼 있지 않다. |
| 수직 구조 | 하나의 cloud height 및 분석적 Gaussian 수직 profile; 센서 후처리 | 단일 얕은층 높이에서 보존적으로 복원하는 column profile, 선택적 upper branches; 다층은 실험 단계 | 현재 최선 후보의 관측 dose 95.1%가 단일 `core`에서 나온다. 그래서 upper/wake branch 조정만으로 6.4 m 과소예측을 해결할 수 없다. |
| 방호벽/건물 | 없음. TI021은 원본 프로젝트에서도 제외됨 | 벽 불투과, 접선·끝단 bypass, 월류, cavity/후류 저장소, 재부착을 구현 | 기능은 DEGALI의 고유 강점이지만, 압력 정체/분리 전단/후류 난류를 한 개의 결합 방정식으로 아직 풀지 않는다. |
| 시간 응답 | puff 통과시간은 분석적 Bx/U와 시간평균 연산자 | 실제 시간 적분 trace 및 600 s dose | DEGALI는 동적 센서 trace를 낼 수 있으나, 현재 직접 격자 경로는 도달량을 심하게 과소예측한다. |
| TI021 정량 검증 | 벽이 없으므로 유효 비교 불가 | 84개 양의 dose 센서, 600 s 전체 적분 | 방호벽이 있는 실측 검증은 DEGALI만 시도 가능하되 아직 field-qualified가 아니다. |

### SLABx-LH2에서 실제로 더 성숙한 부분

SLABx-LH2의 `submodels/entrainment.py`에는 다음이 독립 항으로 존재한다.

1. 지면 마찰과 cloud-top drag,
2. 지면-구름 열 교환으로 인한 대류,
3. 구름 자체 안정도와 대기 안정도를 결합한 억제,
4. 중력전선 유입 및 plume/puff 별 수평·수직 혼합,
5. puff 길이와 관측 평균시간을 결합한 농도 관측 연산자.

이는 장애물이 없는 평탄 지형에서 SLABx-LH2가 강한 이유다. 다만 이 모델은
건물, 탱크, dike, fence, urban array를 수치적으로 표현하지 않는다고 한계문서에
명시한다. 큰 `z0`로 건물을 대체하는 것도 금지한다.

### DEGALI에 이미 있는 부분

`dense_layer_patch.py`에는 질량/종 보존 얕은층 flux, 벽 불투과 조건, 벽 끝단 및
접선 우회, 월류, cavity 저장소, 후류 회수, 수평 확산 차단, 선택적 수직 관측
분기가 있다. 새 HDF handoff는 면별 `rho`, 종 질량분율, 온도, 법선/횡/수직속도와
유체 면적을 보존해 기록한다. 따라서 다음 단계에서 필요한 입·출력 상태는 더 이상
사라지지 않는다.

그러나 이 모듈들은 현재 단일 얕은층 core에 덧붙는 구조다. 벽 앞의 압력 증가가
그 압력 손실에 상응하는 상단 월류/측면 유출/후류 난류 생산으로 동시에 분배되는
결합 연산자는 없다.

## 현 최선 후보의 성분 감사

아래 값은 `outputs/ti021-best-component-attribution-2026-10-26.json`에서, 센서
값을 사용해 보정하지 않고 저장된 물리 성분 trace를 직접 적분해 얻었다.

| 분류 | 관측 dose 합 [vol%-s] | 예측 dose 합 [vol%-s] | MAPE | 해석 |
|---|---:|---:|---:|---|
| 전체 84개 양의 센서 | 17,317.13 | 16,201.89 | 25.796% | 총량 bias만 작지만 위치별 오차가 큼 |
| 0.4 m | 10,135.55 | 10,368.44 | 25.719% | 지면층 총량은 우연히 맞지만 센서별 분포가 넓음 |
| 2.4 m | 4,286.94 | 3,618.52 | 22.208% | 과소예측 |
| 4.4 m | 2,131.47 | 1,778.63 | 23.450% | 과소예측 |
| 6.4 m | 763.18 | 436.30 | 35.823% | 가장 큰 체계적 부족 |

전체 예측 dose 가운데 `core`가 95.13%이고, 모든 overflow/wake/reattachment/upper
branch 합계는 4.87%다. 따라서 단일 후류 계수나 상단 분기 계수를 더 키우는 것은
수직 잔차를 근본적으로 해결하지 못하며, 반대편 지면 센서를 과대예측할 위험이
크다.

특히 큰 과소예측은 69--300 m의 4.4/6.4 m 센서에서 나타난다. 예를 들어 S033
(69 m, 6.4 m)는 157.904 vol%-s에 대해 58.027 vol%-s, S039는 153.011에 대해
53.743, S073(300 m, 6.4 m)는 68.765에 대해 18.312다. 반대로 동일 거리대 일부
저층 센서는 과대예측한다. 이는 총 방출질량을 늘리는 보정으로 해결할 수 없다는
직접 증거다.

## 우선순위: 추가할 물리와 추가하지 않을 것

### 1. 채택 후보: 벽 충돌에서의 압력손실-분기 결합

새 연산자는 벽 전면에 입사하는 **실제 보존 flux**와 장애물 기하에서만 다음을
계산해야 한다.

1. 입사 법선 운동량 flux로 정체 압력 손실을 구한다.
2. 그 손실을 벽 높이 대비 cloud height와 끝단 거리로 월류/측면 우회에 분배한다.
3. 분리된 상단 flux에는 전단 유입과 상단 난류확산을, 후류 flux에는 재순환
   체류시간과 하강/재부착을 적용한다.
4. 각 분기는 질량, 종 질량, 수평·수직 운동량 ledger로 동시에 닫아야 한다.

이것은 DISPLAY-2 계열의 obstacle pressure-drop/후류 난류 처리와 같은 종류의
결손을 겨냥한다. 계수는 TI021 센서 dose를 맞춰 정하지 않고, 문헌의 drag/pressure
loss 범위와 독립 장애물 case로 먼저 정해야 한다.

### 2. 그 다음: 다층 core 수송

현재 다층은 관측 복원 옵션이 아니라, 각 z층에 종 질량과 수평 운동량을 실제로
수송하는 기본 경로가 되어야 한다. 최소한 아래가 필요하다.

* 벽 위/아래를 가르는 유체 면적,
* 상단 전단 유입과 z-방향 난류 확산,
* 지면 마찰 및 density-dependent drag,
* 후류 재순환의 상승·하강 교환,
* 센서 높이에서의 체적점유율 기반 관측.

이 단계가 끝나기 전에는 현재의 `upper` 관측 branch를 3-D 결과라고 주장할 수 없다.

### 압력손실 유입 단독항의 첫 판정: 기각

DISPLAY-2의 문헌 정의에 맞춰, DEGALI에는 막힌 면의 donor 동압
`Delta-p = 0.5 rho_d u_n^2 f_blocked`에서
`v_pd = sqrt(Delta-p/rho_a)`를 계산하는 opt-in 항을 추가했다. 이 속도에 계수를
곱해 주변 공기만 유입시키며 종 질량을 추가하지 않는다. 기본값은 0이다.

동일한 600 s 후보에 계수 0.1을 한 번 적용한 결과는 다음과 같다.

| 항목 | 기준 | 압력손실 유입 0.1 |
|---|---:|---:|
| dose MAPE | 25.7959% | 25.8371% |
| 추가 유입 공기 | 0 kg | 17,176.08 kg |
| 최대 `v_pd` | 0 m/s | 0.8866 m/s |
| 최대 상대 종 질량 residual | 4.02e-15 | 2.01e-15 |
| 운동량 ledger | 통과 | 통과 |

따라서 이 항 단독은 **기각**한다. MAPE가 0.0412 percentage point 악화됐고,
고층 부족을 해결하지 못했다. 더 작은/큰 계수를 센서 MAPE가 좋아질 때까지 탐색하지
않는다. 이 결과는 필요한 물리가 없다는 결론이 아니라, 압력손실에서 발생한 난류를
단일층 core의 공기 유입으로만 표현하면 수직 질량 분배를 고칠 수 없다는 판정이다.
다음 구현은 이 특성속도를 다층 상단 전단·후류 교환의 구동량으로 사용해야 한다.

### 하지 않을 것

* 센서별 dose 계수, 거리별 scale, 혹은 관측 농도를 다시 주입하는 fitting.
* 전체 source mass를 키워 6.4 m 부족을 덮는 방법.
* 단일 wake/reservoir 계수만 스윕해 MAPE가 우연히 낮은 후보를 채택하는 방법.
* TI021 벽 데이터를 이용해 SLABx-LH2가 벽을 풀었다고 주장하는 비교.

## 다음 판정 게이트

새 압력손실-분기 모델은 아래를 동시에 만족해야만 다음 단계로 간다.

1. 600 s 전체 재계산에서 종 질량 residual <= 1e-8 상대값,
2. 벽 관통 flux = 0, 벽 전면 충돌량과 월류/측면/후류 분기 ledger 폐쇄,
3. 6.4 m과 0.4 m 그룹이 동시에 악화하지 않을 것,
4. 새로운 미관측 장애물 case 또는 CFD/풍동 결과에서 방향성 검증,
5. 그 뒤 TI021 MAPE를 보고한다. 10% 달성 전에는 field-qualified 또는
   digital-twin quantitative라는 상태로 승격하지 않는다.

## 재현 자료

* 성분 분석: `outputs/ti021-best-component-attribution-2026-10-26.json`
* 최선 후보의 저장 결과: `outputs/ti021-best-component-diagnostic-2026-10-26.json`
* 직접 HDF material-state handoff 감사:
  `docs/TI021_SPECIES_FLUX_INTERFACE_AUDIT_2026-10-26.md`
* 압력손실 단독항 재계산:
  `outputs/ti021-pressure-drop-entrainment-c010-2026-10-26.json`
* SLABx-LH2 TI021 제외 근거:
  `C:/Users/lyul/Desktop/DocuData/SLABx_LH2/_audit_slabx_106_20260824/slabx/src/slabx/validation/data/smedis_inventory.csv`
  및 `tests/test_thorney_dose.py`.

## 2026-10-26: 4층 벽-물리 구조 시험 — 보류

단일층의 elevated-marker/wake 저장소를 사용하지 않고, `z=0--6.4 m`를 네 개의
보존층으로 나누어 실제 벽 높이에서 열린 면만 통과시키는 구조 시험을 수행했다.
수평 플럭스 후 각 층의 수평 운동량을 다시 열 평균으로 덮어쓰던 결함도 제거했다.
따라서 상단 월류와 후류 층의 수평 운동량은 이제 같은 수직층에 남아 다음 수송 단계로
전달된다.

| 항목 | 구조 시험 결과 |
|---|---:|
| 600 s dose MAPE | 57.3034% |
| 정규화 평균 편향 | -35.85% |
| 예측 계산시간 | 73.17 s |
| 상대 종 질량 residual | 2.38e-15 |
| 수평/수직 운동량 ledger | 통과 (2.79e-9 / 1.86e-9 kg m s-1) |
| 층별 물질 재분배 | 0 kg |
| 층별 종 경계 재분배 | 275.98 kg, 1회 최대 2.023 kg, 1,262회 |

결과 파일은
`outputs/ti021-multilayer-wall-physics-structural-2026-10-26.json`이다.
이 결과는 **기각/보류**다. 기존 25.7959% 단일층 후보와 공정한 성능비교도 아니다.
그 후보가 다층과 상호배타적인 elevated-marker 및 wake 저장소를 쓰기 때문이다.
더 중요한 것은 1,262회의 종 경계 재분배다. 총 종 질량은 닫히지만, 현재의 독립
mixture/species Rusanov 면 플럭스가 층별 조성 경계를 보장하지 못한다는 신호다.
따라서 이 경로를 field-qualified라고 올리거나 MAPE 개선이라고 해석하지 않는다.
다음 구현은 센서 보정이 아니라, 각 z층에서 `0 <= species <= mixture`를 면 플럭스
단계에서 만족시키는 coupled species--carrier limiter/FCT여야 한다.

### coupled carrier--species 면 플럭스의 첫 판정: 계속 보류

독립 종 Rusanov 플럭스 대신, 각 층의 carrier 면 플럭스에 **그 면의 donor 조성**을
곱하는 보존적 upwind 경로를 추가했다. 이는 관측값을 사용하지 않으며, 초기
벽-분해 단위 시험에서는 종 재분배 없이 종 질량·운동량 ledger를 닫는다.

동일 600 s 조건 결과는 다음과 같다.

| 항목 | 독립 종 Rusanov | coupled carrier--species |
|---|---:|---:|
| dose MAPE | 57.3034% | 54.6201% (초기) → 58.8708% (수정) |
| 계산시간 | 73.17 s | 63.20 s (초기) → 70.62 s (수정) |
| 층 종 경계 재분배 | 275.98 kg | 88.32 kg (초기) → 0 kg (수정) |
| 재분배 수평/수직 기여 | 미분리 | 초기 0 / 88.32 kg → 수정 0 / 0 kg |
| 상대 종 질량 residual | 2.38e-15 | 2.93e-15 (초기) → 2.01e-15 (수정) |
| 운동량 ledger | 통과 | 통과 |

후보 파일은
`outputs/ti021-multilayer-coupled-species-carrier-2026-10-26.json`이다.
이는 수평 종-질량 플럭스 불일치가 실제 문제의 일부였음을 보여 주지만, MAPE 10%
목표와는 거리가 멀어 **미채택**이다. 초기 coupled 경로의 잔여 재분배는 전부 수직
단계에서 발생했으며, 원인은 수직확산이 아니라 aggregate q를 층에 독립 비율로
되돌리던 동기화였다. 이를 기존 층 조성을 보존하는 bounded remap으로 교체해 재분배를
0으로 만들었지만 MAPE는 58.8708%로 더 악화됐다. 수정 경로의 높이별 MAPE는
0.4 m/2.4 m/4.4 m/6.4 m에서 66.36/51.53/69.85/37.43%다. 따라서 다음 조사 대상은
수직 난류교환·관측 체적점유율·상단 월류 경로의 결합이며, 전역 source scale이나
센서별 보정은 사용하지 않는다.

### 최저-dose 후보의 독립 시간형상 감사

현 시점의 최저 600 s dose 후보 `trans02.json` (25.7959%)를 그 후보 생성에 사용하지
않은, 보고서 raster에서 독립적으로 digitize한 8개 농도 이력과 비교했다. 결과 파일은
`outputs/ti021-trans02-temporal-residual-2026-10-26.json`이다.

| 지표 | 결과 |
|---|---:|
| 82개 workbook 도달시각 평균오차 | -19.70 s |
| 67개 departure 평균오차 | -34.93 s |
| 8개 digitized trace 피크시각 평균오차 | -26.00 s |
| 8개 geometric-mean peak ratio | 1.420 |
| 8개 median equivalent-duration ratio | 0.462 |

즉 해당 후보는 dose만 놓고도 목표에 못 미치며, 시간형상은 **너무 이르고 너무 짧다**.
일반적인 source scale, 전체 확산계수, 혹은 센서별 보정으로는 이 이른 고피크/짧은
지속시간을 동시에 고칠 수 없다. 다음에 허용되는 새 물리는 벽 충돌 질량을
ground/core, over-wall, separated-wake age 상태로 보존적으로 나누고, 후류 상태의
수평운반·침강·재유입을 각기 진전시키는 경로다. 단일 wake capture/return 상수의
추가 스윕은 이미 기각된 방법이므로 반복하지 않는다.

### 기존 obstacle branch 기여의 완전 재계산 대조

`trans02`의 낮은 dose 오차가 실제 후류·월류 동역학에서 오는지 확인하기 위해,
나머지 입력·격자·600 s 달력은 고정하고 각 branch만 제거했다. 이는 관측값을 보거나
재보정하지 않은 full rerun이다.

| 대조 | dose MAPE | 핵심 시간형상 판정 |
|---|---:|---|
| 기준 `trans02` | 25.7959% | 피크 평균 -26.00 s, equivalent duration 비 0.462 |
| wall-wake reservoir 제거 | 25.9379% | 피크 평균 -26.13 s, duration 비 0.462 |
| over-wall marker/conserved branch 제거 | 29.7041% | 피크 평균 -26.38 s, duration 비 0.460 |
| 실제 blocked-face flux overflow (기존 최선) | 26.7916% | 피크 평균 -26.75 s, duration 비 0.449 |

새 대조 결과는
`outputs/ti021-trans02-ablation-no-wall-wake-2026-10-26.json`,
`outputs/ti021-trans02-ablation-no-overwall-marker-2026-10-26.json`, 그리고 각각의
`*-temporal-2026-10-26.json` 감사 파일에 있다. wall-wake는 약 353.46 kg을 포획·반환해도
dose에는 0.142 percentage-point만 기여했고 시간 잔차를 바꾸지 못했다. 반면 기존
over-wall branch는 dose 공간분포에는 기여하지만, marker/20% conserved hybrid라서
체류시간 구조를 재현하지 않는다. 실제 차단 면 flux로만 저장·복귀시키는 path도 이미
완전 보존으로 실행됐으나 26.7916%였다.

따라서 다음 구현은 기존 branch의 계수 스윕이나 marker를 더하는 방식이 아니라,
차단면에서 생긴 **material flux 자체**를 core/over-wall/separated-wake 상태에 분배하고
각 상태의 3-D volume과 age를 진전시키는 상태방정식이어야 한다. 이 모델이 없이는
현재 25.8% 수치를 obstacle-resolved digital twin 오차로 주장할 수 없다.

### 차단면 material-flux 2-branch 시도: 보존 통과, 성능 기각

위 요구를 구현해, 기존의 ``adjacent_inventory`` 선택과 별개인
``blocked_face_flux`` capture mode를 추가했다. 이 경로는 wall-free와 finite-wall
면 플럭스의 차단비를 구한 뒤, **Rusanov 압력파 성분은 제외하고** donor의
`mixture mass × normal velocity`인 advective material flux만 포획한다. 포획 뒤
cloud depth와 wall height의 기하 비율로 over-wall과 separated-wake conserved
상태를 나누며, 새 질량의 초기 age는 0이다. 센서 위치·농도·시간값은 어떤 항에도
쓰지 않았다.

`tools/run_ti021_blocked_face_branch_candidate.py`의 동일 600 s 재계산 결과는
`outputs/ti021-blocked-face-overwall-wake-2026-10-26.json`에 저장됐다.

| 항목 | 결과 |
|---|---:|
| dose MAPE | 35.1956% |
| 실행시간 | 46.50 s |
| 상대 종 질량 residual | 3.66e-15 |
| 혼합물 mass residual | 2.05e-08 kg |
| 운동량 ledger | 통과 |
| actual blocked-face 포획 | 355,473.17 kg mixture / 1,911.93 kg species |
| digitized peak time 평균오차 | -17.00 s |
| digitized equivalent-duration 비 | 0.553 |

이는 기준의 peak-time -26.00 s, duration 비 0.462보다 시간형상은 일부 개선했지만,
전 공간의 농도 dose를 과도하게 재분배해 MAPE가 악화됐다. 따라서 **기각**한다.
가장 처음의 총 Rusanov flux 차를 곧바로 물질로 포획한 변형은 508 t mixture를
가상 상태로 옮기며 56.36%가 되어, 압력파를 material packet으로 해석하면 안 된다는
회귀 방지 근거도 남겼다. 현 단계에서 필요한 것은 capture fraction을 관측값으로
맞추는 것이 아니라, front-face 정체층과 roof shear-layer의 체적·교환률을 계산하는
별도의 local 3-D control volume이다.
