# DEGALI와 SLABx-LH2 모듈별 차이와 농도 오차 원인

DEGALI의 FFI 농도 오차는 단순히 격자가 거칠거나 DEGADIS 계열 방정식이 열등해서 생긴 것으로 설명되지 않는다. 현재 FFI 기준 경로는 극저온 등가 누출원에서 바람에 정렬된 단일 제트로 바로 넘어가는 반면, SLABx 연구 경로는 누출 방향을 보존하는 제트, 지면 접촉, 상변화, 부착과 이탈, 풍향 분포, 유한 시간 점유율, 높이별 재분배를 조합한다. **같은 프로젝트에 모듈이 있다는 것과 성적을 만든 실행 경로에서 작동한다는 것은 다르다.**

공통 센서 60개를 같은 관측 평균농도로 재채점해도 SLABx의 저장된 결과가 우수하다. 다만 두 결과의 입력과 시간 연산자까지 통일한 신규 솔버 대결은 아니다. SLABx의 좋은 평균농도 성적을 장애물 동적 해석이나 센서 피크 정확도로 확장할 근거도 아니다.

## 비교 범위

2026년 10월 19일 로컬 소스와 보존된 결과를 기준으로 한다. DEGALI 225개, SLABx 코어 32개, LH2 확장 38개, 연구용 추가 모듈 32개 등 총 327개 Python 파일의 경로, SHA-256, 정의, 의존성을 목록화했다. 그중 FFI 성적을 만든 주요 계산 경로와 관련 물리 구현을 직접 추적했다. 전체 327개 파일의 모든 수식을 독립 검증했다는 의미는 아니다.

정량 분석은 다음 세 가지로 구분한다.

- **저장 결과 재채점:** FFI Test 4와 6의 공통 센서 60개에서 기존 DEGALI 예측과 SLABx 예측을 같은 평균농도로 평가한다. 원시 자료의 센서 ID와 평균값 및 피크값이 일치함을 확인했다.
- **DEGALI 신규 진단 계산:** 동일 기준에서 기상과 지면 옵션을 하나씩 변경하는 18회 계산, 풍향 연산자와 좌표축을 바꾸는 4개 진단을 수행했다. 센서별 이득이나 최적화 보정은 적용하지 않았다.
- **SLABx 처리 제거 실험:** 보존된 장에서 최종 센서 결과를 정확히 재현한 뒤 추가 처리만 선택적으로 제거했다. 전체 SLABx 누출원부터 다시 계산한 실험과는 구분한다.

기존의 84.9%, 29.544%, 26.683% 등은 대상, 모델 경로, 관측량, 집계가 같다는 확인 없이 이 표와 연결하면 안 된다. 아래 수치는 이번에 명시한 FFI 관측 평균농도에 대한 것이다.

## 같은 평균농도에 대한 결과

MAE는 절대 농도 차이의 평균인 vol%p이다. 예를 들어 관측 4 vol%, 예측 3 vol%는 1 vol%p 차이이며 상대오차는 25%다. MAPE는 센서별 상대오차의 평균이다.

| 대상 | 센서 수 | DEGALI MAE vol%p | SLABx MAE vol%p | DEGALI MAPE 관측 0.5 vol% 이상 | SLABx MAPE 관측 0.5 vol% 이상 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Test 4 | 30 | 0.6863 | 0.1061 | 56.82% | 6.19% |
| Test 6 | 30 | 1.7235 | 0.1024 | 74.91% | 12.53% |
| 합계 | 60 | 1.2049 | 0.1042 | 65.05% | 9.07% |

0.5 vol% 이상인 센서 수는 Test 4에서 12개, Test 6에서 10개로 총 22개다. 임계값을 적용하지 않고 관측이 양수인 센서 39개 전체를 사용하면 MAPE는 DEGALI 116.19%, SLABx 29.79%다. 저농도 포함 여부에 따라 숫자가 크게 달라지므로 분모 조건을 생략하면 안 된다. 관측이 0인 센서는 MAPE에서만 제외하고 MAE에는 포함했다.

SLABx 전체 210개 평균농도 기록에서는 MAE 0.08646 vol%p, RMSE 0.13224 vol%p를 재현했다. MAPE는 양수 관측 139개에서 30.73%, 0.5 vol% 이상 63개에서 12.44%, 1 vol% 이상 44개에서 6.75%다. 따라서 **0.08646은 상대오차 0.08646%가 아니다.**

### 평균값과 피크값을 혼용했던 문제

DEGALI의 기존 FFI 비교 코드는 관측 피크를 채점 대상으로 사용하고, SLABx 논문용 경로는 관측 평균값을 사용했다. 이를 통일하지 않은 숫자는 직접 비교할 수 없다.

SLABx의 동일한 평균 예측장을 관측 피크에 억지로 채점하면, 양수 관측 MAPE가 Test 4에서 80.34%, Test 6에서 68.83%가 된다. 이것은 SLABx의 피크 성능을 측정한 것이 아니라, **관측량을 바꾸는 것만으로 큰 오차가 발생한다는 진단**이다. 반대로 평균값으로 재채점해도 위 표처럼 DEGALI의 농도장 문제는 남는다.

근거: [DEGALI FFI 실행과 좌표 변환](C:/Users/lyul/Desktop/DocuData/DEGALI_TRANSFER_2026-09-21/repository/tools/audit_lh2_paper_baseline.py:227), [공통 센서와 전체 점수](C:/Users/lyul/Desktop/DocuData/DEGALI_TRANSFER_2026-09-21/repository/outputs/degali-slabx-module-audit-2026-10-19-v2/audit.json).

## 모듈별 차이

표의 DEGALI 기준 경로는 `audit_lh2_paper_baseline._ffi_trajectory`와 `nearfield.hydrogen_jet`이다. SLABx 연구 경로는 현재 논문 자료의 210개 결과를 만드는 casewise 조합이다. 두 프로젝트의 모든 옵션을 동시에 켰다는 의미가 아니다.

| 구간 | DEGALI 구현과 이번 기준 경로 | SLABx 구현과 연구 경로 | 오차에 대한 의미 |
| --- | --- | --- | --- |
| 저장 상태와 누출 입력 | `flashing`은 압력에서 포화 상태를 가정한다. 독립 온도와 상류 압력 입력은 있으나 FFI 호출에서 전달하지 않는다 | `lh2_jet_source`, `lh2_critical_flow`, `integrated_lh2_source` 및 실험 기반 상태 입력 경로가 있다 | 같은 질량유량이어도 엔탈피, 초기 속도, 기상률이 달라진다 |
| 등가 누출원 | 완전 증발 끝점의 공기 혼입량과 온도를 에너지와 수소 포화 조건으로 닫는다 | `rescigno_baseline`, `droplet_population`, 제트에서 구름으로의 전이 계산을 분리한다 | 초기 가상 지름, 운동량, 혼입 공기가 서로 다르다 |
| 극저온 공기 상변화 | `cryogenic_air`, phase-safe 및 응축물 수송 옵션이 있지만 기본 FFI 경로에서는 비활성이다 | `cryogenic_air_phase`, `air_condensation`, `two_fluid_cryogenic_transition` 및 전이 경로의 상변화 옵션이 존재한다 | 상변화 유무만이 아니라 잠열, 질량, 밀도와 속도를 어디에서 교환하는지가 중요하다 |
| 열역학 | 코어 혼합물 표와 소스 구성의 CoolProp 연결을 사용한다 | SLAB 코어의 엔탈피와 밀도 재구성, LH2 확장 물성을 사용한다 | 냉각과 가열에 따른 밀도 및 부력 전환 위치가 달라질 수 있다 |
| 습도와 물 및 얼음 | FFI 기본 RH 90%와 단일 제트의 열역학 경로를 사용한다 | 사례별 입력과 전이 옵션이 다르다. `water_ice`는 구버전 호환 보정이다 | 물성 보정은 버전에 따라 이미 포함돼 있다. 중복 추가하면 안 된다 |
| 초기 운동량과 방향 | `jetplume` 기준 경로는 바람에 정렬한 축과 수직 경사를 사용한다 | `lh2_jet_cloud_transition`, `vector_wall_jet_field`는 동서와 남북 운동량을 유지한다 | 누출 방향과 바람이 다를 때 농도 중심축이 센서 줄을 빗나갈 수 있다 |
| 비스듬한 횡풍 | `yawed_crosswind`가 별도로 있지만 이번 FFI 기준 경로에서는 호출하지 않는다 | 벡터 전이, 횡풍 항력과 독립 횡방향 혼입을 연구 경로에서 처리한다 | 센서 좌표 회전만으로 유한 거리의 제트 방향 전환을 대신할 수 없다 |
| 제트 혼입 | 단일 플룸에서 전단, 횡풍 및 주변 난류 혼입을 계산한다 | 제트, 충돌, 지면 흐름, 전이와 원거리에서 서로 다른 혼입 및 폭 관계를 사용한다 | 하나의 혼입계수로 모든 구간을 대체하기 어렵다 |
| 지면 충돌과 부착 | `ground_effect=False`가 기준이다. 켜면 접지 부분의 혼입 둘레를 절단한다. `post_impact_walljet`, `wall_jet_transition`은 별도 경로다 | 충돌 후 방사형 또는 분기 흐름, 지면 반력, 벽 제트 폭, 부착과 이탈 경로를 조합한다 | 지면 옵션을 켜는 것과 지면 제트 상태 방정식을 연결하는 것은 다르다 |
| 부력 상승과 이탈 | 단일 제트의 수직 운동량과 열역학 상태로 상승한다 | `ground_reaction_liftoff`, `buoyant_liftoff_transition` 등으로 접지와 이탈을 구분한다 | 지표 부근 체류 시간과 0.1부터 1.8 m 센서 농도가 달라진다 |
| 원거리 연결 | 같은 제트를 계속 적분하는 경로다 | `vector_transition_handoff`, `trajectory_state_handoff`, `jet_to_degadis`, `jet_to_elevated_slab` 등이 있다 | 넘기는 총질량, 수소 질량, 운동량, 폭과 높이가 일치해야 한다 |
| 원거리 기본 방정식 | DEGADIS 계열 지면 모델과 `jetplume` 제트 모델이 공존한다 | SLAB 적분 모델 외에 하향 사례의 DEGADIS 계열 pool 분기가 있다 | 좋은 SLABx 연구 성적 전체를 순수 SLAB 코어만의 성적으로 볼 수 없다 |
| 공간 농도 분포 | 기본 제트의 가우시안 분포와 질량농도에서 몰농도로의 변환을 사용한다 | SLAB 유사해, 가우시안 또는 유사형 벽 제트, 충돌 후 다중 방향 분포를 사용한다 | 중심축, 폭, 높이와 분포 모양 중 하나만 달라도 센서별 오차가 커진다 |
| 풍향과 시간 평균 | 기준 호출은 대표 풍속과 풍향의 정적 궤적이며 평균시간 기본값은 60 s다 | `wind_direction_ensemble`, `directional_time_series_mean`, `temporal_vector_walljet_ensemble` 등으로 풍향 이력과 분포를 처리한다 | 정적인 대표장과 센서의 실제 평균창은 같은 관측 연산자가 아니다 |
| 유한 누출과 점유율 | 이번 기준 경로에는 SLABx Test 4의 추가 점유율 처리가 없다 | `finite_packet_occupancy`, 유한 창 방향 packet, train recovery를 조합한다 | 센서가 진한 구름 내부에 머무는 시간 비율이 평균농도를 바꾼다 |
| 높이별 재분배 | 기준 제트의 연속 수직 분포를 사용한다 | `vertical_buoyancy_transfer`, 연속 수직 프로파일과 높이별 상태를 조합한다 | 같은 질량이라도 높이별 관측 농도는 달라진다 |
| 복수 상태의 결합 | 기준 비교는 단일 궤적이다 | Test 6에는 서로 다른 상태의 pointwise maximum과 이후 높이별 재분배가 포함된다 | 최대 포락장은 보수적 위험 범위로 사용할 수 있지만 단일 시간평균 물리해와는 다르다 |
| 액체 풀과 지면 열전달 | 코어 지면 모델 및 LH2 field 계열 확장에 별도 구현이 있다 | `pool`, `pool_coupling`, `lh2pool`과 독립 pool 소스 연결이 있다 | pool 생성과 열전달 검증을 수평 제트 성적에서 자동으로 인정할 수 없다 |
| 장애물과 3D 유동 | `resolved_obstacle_flow_3d`, variable-density momentum, 국소 또는 3D 수송 경로가 별도로 존재한다 | 이번 우수한 FFI 성적은 건물 압력장이나 재순환을 검증한 결과가 아니다 | 이 비교로 3D 장애물 경로가 더 낫거나 나쁘다고 수치 판정할 수 없다 |
| 시각화와 내삽 | 보존적 수송과 표시용 내삽 및 렌더링은 구분해야 한다 | 보존된 세 높이 농도장과 2D 컨투어는 완전한 3D 비정상 CFD와 다르다 | 부드러운 영상이 센서 정확도나 질량보존의 증거는 아니다 |
| 진단 및 검증 도구 | 보존법칙, 소스와 센서 관측 연결, 별도 실험 검증 경로들이 있다 | `diagnostics`, `paper_source_validation`, E35, ELVHYS, Nakamichi, rainout 등 자료별 검증 경로가 있다 | 다른 자료에서 통과한 모듈도 이번 FFI 성적에 기여했다고 자동 판단할 수 없다 |

SLABx의 `depth_cap`은 채택 모듈이 아니라 기각된 가설이며 `vertical_drag`는 탐색용이다. `plume_width`도 옵션 적용 여부를 확인해야 한다. DEGALI의 고급 상변화나 지면 모듈과 마찬가지로, 파일 존재만으로 최종 결과에 기여했다고 세면 안 된다.

핵심 소스: [DEGALI 누출원 조립](C:/Users/lyul/Desktop/DocuData/DEGALI_TRANSFER_2026-09-21/repository/src/degali/validation/nearfield.py:350), [등가 누출원](C:/Users/lyul/Desktop/DocuData/DEGALI_TRANSFER_2026-09-21/repository/src/degali/validation/flashing.py:263), [제트 코어](C:/Users/lyul/Desktop/DocuData/DEGALI_TRANSFER_2026-09-21/repository/src/degali/core/jetplume.py:402), [SLABx 제트 구름 전이](C:/Users/lyul/Desktop/DocuData/SLABx_LH2/slabx-lh2/source/slabx-lh2/slabx_lh2/lh2_jet_cloud_transition.py), [지면 반력과 이탈](C:/Users/lyul/Desktop/DocuData/SLABx_LH2/slabx-lh2/source/slabx-lh2/slabx_lh2/ground_reaction_liftoff.py), [SLABx 연구용 최종 조합](C:/Users/lyul/Desktop/DocuData/SLABx_LH2/model-comparison/scripts/build_ffi_casewise_contour_overlays.py:4708).

## 오차를 설명하는 구체적인 차이

### 누출 방향과 농도 중심축

Test 6의 누출 방향은 약 90도이고, 바람이 향하는 방향은 65.4도로 약 24.6도 차이가 난다. DEGALI 기준 경로는 이 독립적인 수평 운동량 방향을 계산하지 않는다. 바람 방향에 맞춘 센서 좌표계에서 단일 제트를 평가한다.

| Test 6 센서 | 높이 m | 관측 평균 vol% | DEGALI vol% | SLABx vol% |
| --- | ---: | ---: | ---: | ---: |
| OC_07 | 0.1 | 13.5 | 0.00289 | 13.45998 |
| OC_08 | 1.0 | 15.4 | 0.00297 | 15.38449 |
| OC_09 | 1.8 | 13.3 | 0.00312 | 13.20229 |

이 세 센서는 거리 30 m, 방위 90도에 있다. 반면 방위 67.5도, 높이 1.8 m인 OC_06은 관측 4.2 vol%에 DEGALI 5.7458 vol%로 계산된다. 전체 농도를 일정 비율로 올려야 하는 문제라기보다, **구름이 놓인 방향과 높이 및 폭이 다르게 계산된 문제**가 드러난다.

DEGALI Test 6 기준 궤적은 바람 방향 거리 30 m에서 중심 높이 약 4.41 m, 횡방향 폭 변수 약 3.42 m를 가진다. 50 m에서는 중심 높이가 약 9.08 m다. Test 4는 30 m에서 중심 높이 약 1.72 m로 차이가 크다. 이 차이는 상승과 방향 전환 및 지면 부착을 함께 점검해야 할 근거다. 다만 좌표축만 90도로 회전한 진단은 Test 6 MAE를 1.7235에서 1.4477 vol%p로 낮추는 데 그쳤고 상대오차는 악화했다. **방향만 고치면 해결된다는 결론은 성립하지 않는다.**

### 극저온 등가 누출원과 지면 상태의 연결

DEGALI Test 6 기본 등가 누출원은 온도 약 20.04 K, 질량분율 약 0.4000, 속도 약 74.85 m/s다. 완전 증발 끝점에 공기가 혼입된 상태인데 N2와 O2가 모두 기체라고 놓는 근사의 문제가 코드 설명에도 명시돼 있다. 이를 피하는 phase-safe 또는 응축물 수송 옵션은 존재하지만 이번 기준 FFI 호출에서는 꺼져 있다.

SLABx Test 4의 별도 전이 계산은 5.7 m에서 약 157.84 K, 속도 10.69 m/s, 수소 질량분율 0.04636인 상태를 만들고, 18.4 m의 후속 연결 상태에서는 약 247.72 K, 5.21 m/s, 질량분율 0.007669를 사용한다. 이 숫자는 DEGALI 노즐 위치의 등가 상태와 같은 단면의 비교가 아니다. 차이는 **혼입과 상변화가 진행되는 구간을 얼마나 명시적으로 적분하고, 어느 위치에서 다음 모델로 넘기는지**다.

이 구간에서는 상변화 잠열, 혼입 공기, 지면 반력, 속도 감소와 부력의 연결이 동시에 달라진다. 따라서 누락된 잠열 하나 또는 지면 옵션 하나만 추가하면 오차가 해결된다고 단정할 수 없다. 현재 자료로는 각 물리 항의 전체 오차 기여율을 분해하지 못한다.

### SLABx 추가 처리가 만든 실제 차이

Test 4 최종 계산은 저장된 센서 결과와 최대 절대 차이 **0.0 vol%p**로 재현됐다. 같은 보존장을 사용하고 특정 처리만 제거한 결과는 다음과 같다.

| 처리 | 평균농도 MAE vol%p |
| --- | ---: |
| 전체 적용 | 0.10609 |
| 수직 재분배 전체 제외 | 0.15011 |
| 단계적 수직 재분배만 제외 | 0.12915 |
| 유한 구름 점유율 제외 | 0.16247 |
| 후속 packet 회복 처리 제외 | 0.12452 |
| 수직 재분배와 점유율 모두 제외 | 0.21132 |

이것은 기본 SLAB 방정식 외의 처리가 실제 최종 농도 오차를 줄였다는 직접적인 근거다. 항목들이 상호작용하므로 개선량을 더해서 총 기여율로 해석하면 안 된다. 또한 이 결과만으로 초기 제트 물리나 SLABx 코어의 독립 기여율을 알 수는 없다.

근거: [처리 제거 계산과 센서별 예측](C:/Users/lyul/Desktop/DocuData/DEGALI_TRANSFER_2026-09-21/repository/outputs/degali-slabx-module-audit-2026-10-19-v2/slabx-postprocessor-ablation.json).

### 기상과 지면 옵션만으로는 해결되지 않음

다음은 DEGALI 기준에서 하나씩 변경한 신규 계산이다. 모두 같은 센서 평균농도로 채점했다.

| 변경 | Test 4 MAE vol%p | Test 6 MAE vol%p |
| --- | ---: | ---: |
| 기준 | 0.6863 | 1.7235 |
| 상부 풍속계 값만 사용 | 0.7415 | 1.9057 |
| 거칠기 0.001에서 0.03 m로 변경 | 0.6639 | 1.6845 |
| RH 90%에서 0%로 변경 | 1.1646 | 3.9343 |
| 지면 접촉 옵션만 활성화 | 1.0931 | 3.9879 |
| 지면 접촉과 접지층 혼입 활성화 | 1.1308 | 4.0123 |
| 상부 풍속과 거칠기 및 온도와 RH 조합 변경 | 1.1427 | 4.0341 |
| 위 조합에 지면 접촉 추가 | 1.2233 | 5.9470 |

마지막 두 조합도 SLABx 전체 입력과 계산 구조를 동일하게 만든 것은 아니다. 단순한 기상 입력 차이만으로 성능 격차를 설명할 수 있는지 확인하기 위한 진단이다. 결과는 그렇지 않다. 특히 `ground_effect`의 접지 둘레 처리를 켜는 것이 별도의 지면 제트와 부착 및 이탈 방정식을 구현한 것과 같지 않음을 보여준다. 이 결과를 지면 물리 자체가 불필요하다는 뜻으로 해석하면 안 된다.

근거: [입력과 상태 및 센서별 진단 결과](C:/Users/lyul/Desktop/DocuData/DEGALI_TRANSFER_2026-09-21/repository/outputs/degali-slabx-module-sensitivity-2026-10-19/sensitivity.json).

## SLABx 성적을 해석할 때 구분할 점

SLABx 연구 경로의 좋은 평균농도 성적은 실제로 재현된다. 동시에 다음 구분이 필요하다.

- 최종 210개 기록은 여러 사례별 계산 경로를 묶은 것이다. 코어 하나와 고정 설정 하나로 모든 사례를 계산한 결과가 아니다.
- Test 6의 중간 과정에는 여러 상태를 점별 최대값으로 합친 포락장이 포함된다. `max(C1, C2)`는 평균장과 다르고, 각 원래 장이 보존적이어도 그 최대장은 자동으로 같은 총량을 갖지 않는다. 보수적 위험 범위와 단일 동적 물리해를 구분해야 한다.
- 최종 보존장의 0.1, 1.0, 1.8 m 높이 자료가 센서 평균값과 잘 맞는다는 사실은, 그 사이 전체 공간과 시간의 3D 유동 검증을 의미하지 않는다.
- 코드에는 센서 잔차 보정과 sensor-hull assimilation 기능도 있지만 이번 성적 경로에서는 비활성이다. 관측 농도 보간 옵션은 관측 컨투어를 그리는 용도이며 모델장에 센서값을 주입한 근거가 아니다.
- `no_fit`은 센서별 잔차 보정이 꺼졌다는 기록과 함께 해석해야 한다. 기존 FFI 사례에서 개발하고 선택한 조합이 새로운 외부 사례의 블라인드 검증을 대체하지는 않는다.
- 하향 사례에는 DEGADIS 계열 pool 분기도 있다. 이 경로는 환경에 따라 `degadisx` 또는 DEGALI 호환 API를 사용한다. SLABx 성적 전체가 DEGADIS 계열과 독립적인 순수 SLAB 방정식의 우수성을 입증하는 것은 아니다.

4 vol% 분류 일치는 210개 중 210개지만 실제 4 vol% 이상 양성 센서는 9개다. 2 vol% 이상은 양성 24개 중 1개를 놓쳤다. 전체 일치율을 다수의 고농도 센서를 검증한 결과처럼 제시하면 안 된다.

## 장애물과 동적 모델에 대한 의미

DEGALI의 3D 장애물 경로는 별도 압력 및 운동량 계산과 수송을 가진다. 그러나 FFI 기준 누출원과 지면 제트 경로가 그 3D 경로에 동일하게 연결돼서 검증된 것은 아니다. 예를 들어 연속 방호벽 데모 구성은 소스 온도 293.15 K를 지정한다. 이를 극저온 LH2 제트와 지면 전이가 검증된 사례로 취급할 수 없다.

반대로 SLABx의 충돌과 지면 부착 모듈은 건물 전면의 압력 정체, 상단 박리, 3D 재순환을 해결하는 장애물 CFD 모듈이 아니다. SLABx 모듈을 DEGALI에 붙인다고 장애물 문제가 동시에 해결되지는 않는다.

따라서 현 단계에서 근거가 가장 강한 원인 진술은 다음과 같다. **DEGALI에는 고급 모듈이 없기만 한 것이 아니라, 누출원에서 지면 전이와 벡터 운동량을 거쳐 센서 평균농도를 만드는 연결 경로가 SLABx 연구 경로보다 단순하고 서로 다르다.** 최근 장애물 개발 성과가 이 기존 FFI 호출의 농도 성적에 반영되지 않는 구조도 있다.

## 보완 여부를 결정할 때의 우선순위

1. 비교 관측량을 실험의 실제 평균창으로 고정하고, 누출원 온도와 압력, 풍속 높이, 방향 및 질량유량을 하나의 입력으로 묶는다. 평균값과 피크값을 교차 사용하지 않는다.
2. 격자나 영상보다 먼저 누출원에서 지면 전이까지 같은 상태를 넘기는지 점검한다. 수소와 공기 질량유량, 세 방향 운동량, 엔탈피, 상분율, 위치, 폭과 높이를 기록한다.
3. Test 6처럼 방향에 민감한 사례에서 벡터 제트와 지면 부착 및 이탈 경로를 연결해 기준 경로와 비교한다. 단순한 좌표 회전이나 전역 농도 배율을 보정으로 채택하지 않는다.
4. 그다음 풍향 평균, packet 점유율 및 높이별 분포의 영향을 분리한다. 먼저 맞춘 센서를 다시 보며 사례별 계수를 계속 선택하는 방식은 외부 검증과 구분한다.
5. 공통 소스와 관측 연산자를 사용한 자유장 결과가 확보된 뒤 장애물 모듈의 추가 오차를 측정한다. 기존 자유장 오차와 장애물 유동 오차를 섞지 않는다.

이번 분석에서는 생산 모델의 물리, 계수, 입력 기본값을 변경하지 않았다. 위 순서는 추가 개발을 자동으로 재개하는 목표가 아니라, 남아 있는 원인 가설을 가장 적게 섞어 검증하기 위한 순서다. 현재 근거로 MAPE 10%나 특정 실행시간 달성을 보장할 수는 없다.

## 재현 자료

- [327개 소스 목록과 SHA-256 및 공통 센서 점수](C:/Users/lyul/Desktop/DocuData/DEGALI_TRANSFER_2026-09-21/repository/outputs/degali-slabx-module-audit-2026-10-19-v2/audit.json)
- [SLABx 추가 처리 제거 실험](C:/Users/lyul/Desktop/DocuData/DEGALI_TRANSFER_2026-09-21/repository/outputs/degali-slabx-module-audit-2026-10-19-v2/slabx-postprocessor-ablation.json)
- [DEGALI 민감도와 소스 및 궤적 상태](C:/Users/lyul/Desktop/DocuData/DEGALI_TRANSFER_2026-09-21/repository/outputs/degali-slabx-module-sensitivity-2026-10-19/sensitivity.json)
- [SLABx 보존 상태 연결 기록](C:/Users/lyul/Desktop/DocuData/DEGALI_TRANSFER_2026-09-21/repository/outputs/degali-slabx-module-audit-2026-10-19-v2/slabx-field-chain.json)
- [센서 재채점과 소스 목록 도구](C:/Users/lyul/Desktop/DocuData/DEGALI_TRANSFER_2026-09-21/repository/tools/audit_degali_slabx_module_differences.py)
- [DEGALI 민감도 계산 도구](C:/Users/lyul/Desktop/DocuData/DEGALI_TRANSFER_2026-09-21/repository/tools/diagnose_degali_slabx_sensitivity.py)
- [SLABx 처리 제거 계산 도구](C:/Users/lyul/Desktop/DocuData/DEGALI_TRANSFER_2026-09-21/repository/tools/audit_slabx_postprocessor_ablation.py)

센서 재채점과 목록화는 저장된 입력 파일을 그대로 보존한 상태에서 저장소 루트의 `.venv/Scripts/python.exe tools/audit_degali_slabx_module_differences.py --output outputs/degali-slabx-module-audit-rerun`으로 재실행할 수 있다. 기존 결과를 덮어쓰지 않으므로 새 출력 디렉터리 이름을 사용한다. 다른 프로젝트 절대 경로에 의존하는 현재 로컬 감사 도구이며 배포용 solver API는 아니다.
