# DEGALI와 SLABx LH2 세부 모듈 비교와 농도 오차 원인

현재 FFI 농도 격차는 격자 해상도보다 **누출원에서 센서까지 연결된 계산 경로의 차이**로 설명하는 것이 타당하다. DEGALI의 기존 FFI 비교는 바람에 정렬한 단일 제트를 사용한다. SLABx 연구 결과는 벡터 제트 전이, 지면 상태 전환, 사례별 장의 결합, 풍향과 시간 평균, 높이별 재분배까지 포함한다. 두 프로젝트에 비슷한 이름의 모듈이 있는 것과 그 모듈이 성적을 만든 호출에서 작동하는 것은 다르다.

2026년 10월 23일 현재 소스로 FFI Test 4와 6의 센서 재채점, DEGALI 민감도 18회, 방향 연산자 진단 4개를 다시 확인했다. 추가로 적분 간격 변경 4회를 수행했다. SLABx 누출원부터 최종 센서까지 전체를 신규 계산한 비교는 아니며, 장애물 정확도를 판정한 결과도 아니다.

## 비교 범위와 재현 상태

DEGALI 226개, SLABx 코어 32개, LH2 확장 38개, 연구용 추가 모듈 32개로 총 328개 Python 파일을 목록화하고 SHA-256, 정의와 의존성을 기록했다. 주요 농도 산출 경로는 직접 검토했다. 328개 파일의 모든 방정식과 모든 옵션 조합을 독립 검증했다는 뜻은 아니다.

10월 19일 목록과 비교하면 DEGALI의 `run.py`, `core/transient.py`가 변경됐고 `addons/native_tail_support.py`가 추가됐다. 이들은 비정상 프로파일 시간 범위와 유한 구름 지원을 다루며, 이번 기존 FFI 단일 제트 호출의 물리를 바꾸는 경로는 아니다. LH2 제트와 SLABx 목록의 기존 파일에는 해시 변화가 없었다.

공통 센서 점수는 이전 결과와 정확히 같았다. 신규 민감도 22개 기록도 이전 점수를 정확히 재현했다. 기존 SLABx 처리 제거 실험의 코드·설정 해시와 보존된 연결 장 14개의 해시가 일치했다. 처리 제거 수치는 그 보존 실험에서 가져왔으며 이번에 전체 SLABx 소스를 다시 적분한 수치로 제시하지 않는다.

## 같은 관측 평균농도로 비교한 성적

MAE는 절대 농도 차이인 vol%p, MAPE는 상대오차의 평균이다. 관측 4 vol%, 예측 3 vol%이면 1 vol%p 차이이면서 상대오차 25%다.

| 대상 | 센서 수 | DEGALI MAE vol%p | SLABx MAE vol%p | DEGALI MAPE | SLABx MAPE |
| --- | ---: | ---: | ---: | ---: | ---: |
| Test 4 | 30 | 0.68625 | 0.10609 | 56.82% | 6.19% |
| Test 6 | 30 | 1.72350 | 0.10238 | 74.91% | 12.53% |
| 합계 | 60 | 1.20488 | 0.10424 | 65.05% | 9.07% |

이 표의 MAPE는 관측 0.5 vol% 이상인 22개 센서에 대한 값이다. 양수 관측 39개를 모두 포함하면 DEGALI 116.19%, SLABx 29.79%다. MAE에는 관측 0인 센서도 포함했다. 입력과 시간 연산자는 서로 다르므로 표는 같은 관측에 대한 저장 예측의 비교이지, 같은 입력을 주입한 순수 코어 우열 시험은 아니다.

기존 DEGALI FFI 평가에는 피크 관측을 대상으로 한 경로가 있고 SLABx 논문용 결과는 평균 관측을 대상으로 한다. SLABx의 같은 평균 예측을 피크에 채점하면 Test 4 MAPE 80.34%, Test 6 68.83%가 된다. 평균과 피크의 혼용만으로도 큰 오차가 생긴다. 그러나 평균으로 통일한 위 표에서도 DEGALI의 오차는 남는다. 과거의 84.9%, 29.544%, 26.683%와는 대상·경로·관측량을 확인하기 전까지 연결하지 않는다.

## 세부 모듈과 연결 차이

아래의 DEGALI 기준은 `audit_lh2_paper_baseline._ffi_trajectory` → `nearfield.hydrogen_jet` → `JetPlume` → `Trajectory.concentration_at`이다. SLABx는 논문용 저장 결과를 만든 코어·LH2 확장·연구 스크립트의 조합이다. 옵션은 사례별로 다르다.

| 기능 | DEGALI 구현과 FFI 연결 | SLABx 구현과 연구 연결 | 농도 오차에 대한 의미 |
| --- | --- | --- | --- |
| 저장 액체 상태 | `flashing.equivalent_source`; 독립 온도·상류 압력 입력을 지원하지만 기준 호출에서는 생략 | `lh2_jet_source`, `lh2_critical_flow`, `integrated_lh2_source`, `rescigno_baseline` | 질량유량이 같아도 엔탈피·기상률·출구 운동량이 달라질 수 있다 |
| 등가 누출원 | 완전 증발 끝점의 혼입 상태로 제트를 시작 | `droplet_population`, `lh2_jet_cloud_transition`으로 전이 구간을 분리 | 가상 지름·속도와 다음 모델에 넘기는 위치가 다르다 |
| 공기 응축·고화 | `cryogenic_air`, phase-safe·응축물 수송 옵션 존재; 기준 FFI에서는 비활성 | `air_condensation`, `cryogenic_air_phase`, `cryogenic_exchange`, `two_fluid_cryogenic_transition` | 잠열·혼입 공기·밀도·운동량의 연결이 달라진다 |
| 수소 물성·상태 복원 | `thermo`, `hydrogen_eos`, `lh2_property_table`, 혼합물 표 | `thermo/equilibrium`, `mixture`, CoolProp와 LH2 확장 | 밀도 역전과 부력 상승 위치가 바뀔 수 있다 |
| 습기·얼음 | 기준 RH 90%, 해당 열역학 경로 | 사례별 입력과 `water_ice` 등 호환 모듈 | 습도 변경과 중복 잠열 보정을 구분해야 한다 |
| 수평 운동량 | `jetplume`의 바람 정렬 축; `yawed_crosswind`는 별도 | 벡터 전이, `horizontal_crosswind_extension`, `vector_wall_jet_field` | 누출 방향이 바람과 다르면 구름 중심이 센서 열을 빗나간다 |
| 독립 에너지 | `energy_crosswind`, 보존형 상태 매칭이 별도 존재 | 제트 전이에서 질량·운동량·열 상태를 전달 | 최신 실험 경로가 기존 FFI 결과에 자동 반영되지 않는다 |
| 혼입·폭 성장 | `JetCoefficients` 전단·횡풍·대기 혼입과 옵션 | 제트·지면 흐름·전이·원거리에서 서로 다른 관계 사용 | 하나의 계수 조정으로 모든 구간을 대신하기 어렵다 |
| 지면 접촉 | 기준 `ground_effect=False`; 켜면 매몰 둘레 처리, 접지층 혼입 옵션 | `post_impact_wall_attachment`, 지면 제트 경로 | 접촉 둘레 보정과 지면 운동량 방정식은 다른 기능이다 |
| 충돌 후 분기 | `post_impact_walljet`, `wall_jet_transition` 존재; 기본 FFI에는 미연결 | `impact_radial_walljet`, `bifurcated_walljet`, `trilobed_walljet`, 정렬·혼합 | 하향 누출에서 충돌 후 분포가 단일 자유 제트와 달라진다 |
| 지면 반력·이탈 | 제트 수직 운동량과 별도 `liftoff` 등 경로 | `ground_reaction_liftoff`, `buoyant_liftoff_transition` 상태 전환 | 지면 부근 체류와 상승 시작점이 달라진다 |
| 원거리 연결 | 기준에서는 같은 제트를 계속 적분; 보존형 handoff는 별도 | `vector_transition_handoff`, `trajectory_state_handoff`, `jet_to_elevated_slab`, `jet_to_degadis` | 질량뿐 아니라 운동량·폭·높이·엔탈피 전달이 중요하다 |
| 지면 중력류 | DEGADIS 지면 코어는 있으나 FFI 기준 제트와 다름 | SLAB `core/plume`, `core/puff`; 일부 하향 사례는 DEGADIS 계열 pool 분기 | 현재 성적을 순수 DEGADIS 대 순수 SLAB의 비교로 부를 수 없다 |
| 농도 공간 분포 | `Trajectory` 가우시안 횡·수직 분포와 지면 영상, 질량농도→몰농도 변환 | SLAB 유사형 분포, 벽 제트·분기 분포, `continuous_vertical_profile` | 중심축·폭·높이가 틀리면 동일 총량으로도 센서값이 크게 어긋난다 |
| 풍향 변동 | 기준은 대표 풍향 하나; 별도 기상·이력 모듈 존재 | `wind_direction_ensemble`, 방향 시계열·유한 창 packet·meander | 대표장과 시간평균장은 같지 않다 |
| 유한 누출·평균창 | 비정상 observer·시간 정렬·`finite_release` 등 별도; 기준 FFI는 정적 궤적 | SLAB 시간평균, `finite_packet_occupancy`, packet train recovery | 구름 체류 비율과 센서 평균창을 일치시켜야 한다 |
| 높이별 재분배 | 기준 제트의 연속 수직 분포 | `vertical_buoyancy_transfer`, 단계적 재분배·상승 packet | 0.1·1.0·1.8 m 농도를 바꾸는 직접적인 연산이다 |
| 복수 상태 결합 | 기준 FFI는 단일 궤적 | Test 6의 점별 최대 포락장과 후속 상태 재분배 | 보수적 포락장은 단일 시간평균 보존해와 다르다 |
| 액적·rainout·pool | `lh2_droplets`, `droplet_rainout`, `dynamic_pool`, `pool_evaporation`, phase routing | `pool`, `pool_coupling`, `lh2pool`, rainout·source 검증 | 별도 소스 경로이며 수평 제트 성적으로 자동 검증되지 않는다 |
| 장애물·압력·3D | `resolved_obstacle_flow_3d`, variable-density momentum/projection, 국소 격자·AMR·열벽 경로 | 이번 FFI 연구 경로에는 이에 대응하는 건물 압력·재순환 검증 없음 | FFI 점수는 장애물 유동의 정확도 판정 근거가 아니다 |
| 센서·증거·평가 | source ledger, evidence manifest, 관측·실행·결정·검증 계약 | source ledger, diagnostics, LFL, 자료별 검증 | 증거 관리와 보존 검사 통과는 센서 농도 정확도와 별도다 |
| 표시용 내삽 | 렌더링·내삽은 수송 계산과 구분 | 보존된 높이별 장과 컨투어 구성 | 매끄러운 영상은 물리 정확도를 추가하지 않는다 |

`depth_cap`은 기각된 가설이고 `vertical_drag`는 탐색 경로다. `plume_width` 역시 실제 적용 여부를 확인해야 한다. SLABx의 센서 잔차 보정과 sensor-hull assimilation 기능은 이번 성적의 기록에서 비활성이다. 다만 센서별 피팅이 없다는 것과 외부 자료를 사용한 블라인드 검증은 서로 다른 조건이다.

## Test 6에서 확인한 큰 오차의 발생 지점

| 센서 | 관측 평균 vol% | DEGALI vol% | SLABx vol% |
| --- | ---: | ---: | ---: |
| OC_07 | 13.5 | 0.002892 | 13.45998 |
| OC_08 | 15.4 | 0.002974 | 15.38449 |
| OC_09 | 13.3 | 0.003121 | 13.20229 |

세 센서는 모두 거리 30 m, 방위 90도에 있으며 높이만 다르다. 이 세 점이 Test 6 절대오차 합의 **81.60%**를 차지한다. MAPE의 기여율이나 전체 물리 원인별 기여율이라는 뜻은 아니다.

이 센서들은 DEGALI의 바람 정렬 좌표에서 x=27.277 m, y=12.488 m다. 0.1 m 적분 진단에서 해당 단면의 횡방향 표준편차는 3.147 m여서 횡방향 가우시안 배율은 `exp[-0.5(y/sy)^2] = 0.0003804`다. 즉, 횡방향 분포 평가 단계에서 중심축 농도의 약 1/2629로 줄어든다. 이는 최종 vol%의 같은 비율을 뜻하지는 않는다. 이후 수직 분포와 비선형 물성 변환이 적용된다.

반면 방위 67.5도의 OC_06은 y=1.099 m, 횡배율 0.9497이며 관측 4.2 vol%에 약 5.7455 vol%로 과대예측된다. 전역 농도 배율로 앞의 세 센서를 맞추면 다른 센서가 악화할 구조다. 방향·횡폭·높이와 지면 전이의 결합이 우선 진단 대상이다.

DEGALI Test 6 중심 높이는 바람 방향 거리 30 m에서 4.412 m, 50 m에서 9.077 m다. Test 4는 각각 1.718 m, 3.202 m다. 실험 센서 높이 범위는 0.1~1.8 m다. 이것만으로 실제 구름 높이를 역산할 수는 없지만, 센서 과소예측과 연결되는 상승·체류 진단 지점은 명확하다.

## 수치 간격과 단일 옵션 변경의 영향

이번 FFI 경로는 3D 격자 수송이 아니라 적분 제트다. 기본 적분 간격 0.2 m를 0.1 m로 줄였을 때 최대 센서 변화는 Test 4에서 0.0002873 vol%p, Test 6에서 0.0002968 vol%p다. Test 6 MAE는 1.72350에서 1.72347 vol%p로 변했다. 이 범위에서는 수치 간격이 큰 오차를 설명하지 못한다. 이는 별도 3D 장애물 격자의 수렴성 판정은 아니다.

| DEGALI 변경 | Test 4 MAE vol%p | Test 6 MAE vol%p |
| --- | ---: | ---: |
| 기준 | 0.68625 | 1.72350 |
| 상부 풍속계 값 | 0.74151 | 1.90568 |
| 거칠기 0.03 m | 0.66387 | 1.68445 |
| RH 0% | 1.16461 | 3.93429 |
| 지면 접촉 옵션 | 1.09308 | 3.98793 |
| 지면 접촉과 접지층 혼입 | 1.13082 | 4.01234 |

따라서 기상 기본값이나 지면 스위치 하나가 격차의 전부라는 설명은 성립하지 않는다. 지면 옵션 활성화의 악화가 지면 물리 자체가 불필요하다는 뜻도 아니다. 단순한 접촉 처리와 독립적인 지면 제트·반력·이탈 연결은 서로 다르다. 누출 축만 회전한 이전 진단 역시 Test 6 MAE를 1.4477 vol%p로 낮추는 데 그쳤고 MAPE는 악화했다.

누출원에도 물리적으로 취약한 근사가 있다. 기준 Test 6 등가 소스는 20.038 K, 수소 질량분율 0.4000, 속도 74.855 m/s다. 혼입 공기를 기체로 취급하는 이 극저온 상태를 피하는 옵션은 존재하지만 기준 호출에서 꺼져 있다. 코드 자체도 phase-safe 경로가 해당 기체 공기 근사를 제거한다고 명시한다. 그러나 그 옵션 하나의 전체 농도 개선 효과를 이번 진단이 분리하지는 않았으며, 기존 검토에서 다른 검증 지표가 악화한 기록도 있다. 따라서 즉시 기본값으로 채택할 근거와는 구분한다.

## SLABx 추가 처리가 실제로 바꾼 농도

보존된 Test 4 장에서 최종 센서 결과를 최대 차이 0.0 vol%p로 재현한 기존 처리 제거 실험이다. 코드·설정 해시는 현재와 같다.

| 처리 | Test 4 MAE vol%p |
| --- | ---: |
| 전체 적용 | 0.10609 |
| 수직 재분배 제외 | 0.15011 |
| 단계적 수직 재분배만 제외 | 0.12915 |
| 유한 구름 점유율 제외 | 0.16247 |
| packet 회복 처리 제외 | 0.12452 |
| 수직 재분배와 점유율 모두 제외 | 0.21132 |

이 연산들은 최종 평균농도 성적에 실제 기여한다. 다만 항들이 상호작용하므로 차이를 더해 전체 개선 기여율로 해석할 수 없다. 이 실험은 초기 제트·열역학·SLAB 코어의 기여율을 분해하지도 않는다.

`finite_packet_occupancy`는 거리에 따른 점유율과 회복 법칙을 적용하는 관측 연산자다. 실측 센서 시계열을 복원한 완전한 동적 해와 동일하지 않다. `vertical_buoyancy_transfer`는 주어진 세 높이와 층 두께에 대해 가중 스칼라 합을 보존한다. 입력이 체적분율 장일 때 이것만으로 가변 온도·밀도를 반영한 실제 수소 kg 보존이 증명되지는 않는다. 실제 질량 판정에는 해당 위치의 몰밀도 또는 종 질량밀도가 필요하다. DEGALI의 체적분율 장 재분배도 같은 구분을 적용해야 한다.

Test 6의 연결 기록에는 서로 다른 상태의 점별 최대값을 취한 장이 포함된다. 해당 기록도 이를 외곽 스크리닝 포락장으로 명시한다. 따라서 좋은 센서 평균 점수가 그대로 단일 보존적 비정상 물리해의 정확도나 3D 장애물 정확도를 의미하지 않는다.

## 원인 판단과 보완 우선순위

**확인된 사항:** 평균·피크 혼용은 비교를 왜곡한다. 이를 고쳐도 DEGALI 오차는 남는다. Test 6 오차는 특정 방향의 고농도 센서에 집중되며, 현재 횡방향 분포는 그 센서들을 매우 희박한 가장자리로 평가한다. 적분 간격 감소는 이 문제를 해결하지 못한다. SLABx 최종 성적에는 코어 밖의 평균화·재분배 처리가 기여한다.

**강한 원인 가설:** 기본 FFI 경로에서 누출 수평 운동량과 지면 체류·이탈, 극저온 소스 전이가 충분히 연결되지 않아 중심축·폭·상승 위치가 어긋난다. 이 항들의 독립적인 오차 기여율은 아직 분리되지 않았다. DEGADIS 방정식 자체가 열등하다고 결론 내릴 근거는 아니다.

남은 보완을 한다면 순서는 다음과 같다.

1. 같은 누출원 상태와 관측 평균창을 고정한다. 소스의 수소·공기 질량유량, 세 방향 운동량, 엔탈피, 상분율, 위치와 단면 모멘트를 함께 기록한다.
2. Test 6의 방향 민감 사례에서 기존 단일 제트와 벡터 제트·지면 상태 전이 경로를 비교한다. 센서별 농도 배율이나 단순 좌표 회전으로 대체하지 않는다.
3. 같은 소스와 수송장을 놓고 풍향 평균·점유율·수직 분포를 차례로 분리한다. 개선 계수는 같은 센서에서 반복 선택하기보다 독립 사례에 고정 적용한다.
4. 자유장 오차를 확보한 뒤 장애물 추가 오차를 평가한다. 초기 자유장 오차와 장애물 후류 오차를 합쳐 하나의 MAPE로 부르지 않는다.

이번 작업은 원인 분석과 진단 계산이며 생산 물리·계수 변경이나 개발 목표 재개는 하지 않았다. MAPE 10% 달성, 장애물 정량 사용, 30초 실행 성능을 새로 입증한 결과가 아니다.

## 상세 근거와 재현 파일

- [현재 328개 소스 목록과 공통 센서 점수](C:/Users/lyul/Desktop/DocuData/DEGALI_TRANSFER_2026-09-21/repository/outputs/degali-slabx-module-audit-2026-10-23/audit.json)
- [현재 코드로 재실행한 민감도와 센서 예측](C:/Users/lyul/Desktop/DocuData/DEGALI_TRANSFER_2026-09-21/repository/outputs/degali-slabx-module-audit-2026-10-23/sensitivity.json)
- [해시 검증과 적분 간격 및 센서 기하 진단](C:/Users/lyul/Desktop/DocuData/DEGALI_TRANSFER_2026-09-21/repository/outputs/degali-slabx-module-audit-2026-10-23/verification.json)
- [검증 및 적분 간격 진단 도구](C:/Users/lyul/Desktop/DocuData/DEGALI_TRANSFER_2026-09-21/repository/tools/verify_degali_slabx_module_audit_20261023.py)
- [기존 세부 검토와 코드 위치](C:/Users/lyul/Desktop/DocuData/DEGALI_TRANSFER_2026-09-21/repository/docs/DEGALI_SLABX_MODULE_COMPARISON_2026-10-19.md)
- [보존된 SLABx 처리 제거 실험](C:/Users/lyul/Desktop/DocuData/DEGALI_TRANSFER_2026-09-21/repository/outputs/degali-slabx-module-audit-2026-10-19-v2/slabx-postprocessor-ablation.json)
- [보존된 SLABx 중간 장 연결 기록](C:/Users/lyul/Desktop/DocuData/DEGALI_TRANSFER_2026-09-21/repository/outputs/degali-slabx-module-audit-2026-10-19-v2/slabx-field-chain.json)
