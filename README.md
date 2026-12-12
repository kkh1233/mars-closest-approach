# 화성 궤도를 LSM으로 되찾고 수치적분으로 예측하기

소프트웨어랩(EE370) Term Project · 2021104208 김경훈
GitHub: https://github.com/kkh1233/mars-closest-approach

NASA JPL의 실제 화성 위치 데이터에 **4강 최소제곱법(LSM)** 으로 궤도를 맞추고, **3강 수치적분**으로 태양계를 시뮬레이션한다. 이 엔진으로 두 가지 프로그램을 만들었다.

- **화성 최근접일 예측기** (`mars_planner`): 다음에 화성이 지구에 가장 가까워지는 날과 거리, 탐사선 발사 적기를 계산한다. 2016~2032년 최근접 8번을 JPL 값과 ±1시간 이내로 맞혔다.
- **인터랙티브 궤도 시뮬레이터** (`scripts/simulator.py`): 적분 방법, dt, 포함할 행성을 화면에서 바꾸고 Run을 누르면 C++ 엔진이 다시 계산하고, 화성이 움직이면서 궤도와 오차·에너지 그래프가 시간에 따라 그려진다(약 4초).

그리고 Q1~Q4 실험으로 이 엔진이 왜, 얼마나 정확한지를 이론값과 실제 위치에 정량 비교한다.

![](results/simulator_example.png)

## 왜 이 주제인가

3강 실습의 포물선 운동은 가속도가 상수(g)였다. 행성은 태양과의 거리에 따라 가속도가 계속 바뀐다. 강의에서 배운 "적분을 합으로 바꾸는" 방법이 이런 문제에서도 통하는지, dt와 방법을 바꾸면 오차가 강의에서 본 것처럼 줄어드는지 확인하고 싶었다.

4강에서는 직선과 2차식을 데이터에 맞췄다. 같은 정규방정식으로 NASA가 관측한 화성 위치에 타원을 맞출 수 있는지, 그렇게 얻은 궤도가 얼마나 정확한지도 궁금했다.

마지막으로, 검증에서 끝나지 않고 "다음에 화성이 가장 가까워지는 날은 언제인가", "탐사선은 언제 떠나야 하나"처럼 실제로 쓸 수 있는 답을 내는 프로그램으로 만들었다.

## 0. 프로그램 사용법

```powershell
cd "<프로젝트 폴더>"                              # data, results 폴더가 있는 곳 (build\Release 안에서 실행해도 됨)
# 화성 최근접일 · 발사 적기 (기본: 2016-01-01 ~ 2033-01-01)
.\build\Release\mars_planner.exe
.\build\Release\mars_planner.exe --from 2025-12-05 --to 2032-12-31

# 인터랙티브 시뮬레이터 (창이 열림: 방법·dt·행성 선택 후 Run, 이전 실행은 흐리게 남음)
python .\scripts\simulator.py
```

예측기 출력 예 (`--from 2025-12-05`):

```
2027-02-20 00:26      101.41 Mkm | 2027-02-20 00:14      101.42 Mkm |     0.20      -4278
Hohmann transfer Earth -> Mars: 259 days, Mars must lead Earth by 44.3 deg at launch
2026-12-04 01:05  2027-08-19 21:48     44.3
```

## 1. 강의 연계 지도

| 강의 | 강의에서 한 것 | 이 프로젝트에서 쓰는 곳 | 강의를 넘어선 부분 |
|---|---|---|---|
| 3강 적분·미분 | 직사각형 합, 중점 합(`t + dt/2`), dt 오차, float dt 오차 누적, Performance = SNR / 시간, 중앙 차분 | `src/integrators.h`: Euler(직사각형) · RK2(중점), `src/minima.h`: 중앙 차분으로 최근접 시점 찾기 | 2차원·3차원 역제곱 중력(가속도가 위치에 따라 변함), RK4 · Velocity Verlet, 오차 차수(1·2·4차) 이론 검증, 에너지·각운동량 보존, 다체 문제 |
| 4강 행렬·LSM | Eigen, 정규방정식 XᵀXa = Xᵀy, 다항식 피팅, Drill 2 로그 변환 LSM | `src/lsm.cpp`: 정규방정식(강의 그대로 `inverse()`) | 원뿔곡선(타원) LSM, SVD로 궤도면 찾기, QR·SVD와 조건수 비교, 로그 LSM으로 케플러 제3법칙, LSM으로 오차 차수 측정 |
| 5강 랜덤 | 가우시안 잡음 | `q1_orbit_fit.cpp` 잡음 실험 | 측정 잡음이 궤도 추정에 주는 영향 |
| (데이터) | 강의는 만든 숫자 데이터 | `data/` | NASA JPL Horizons 실제 관측 기반 데이터 |

## 2. 무엇을 증명하나

| 질문 | 방법 | 비교 대상 |
|---|---|---|
| Q1. LSM만으로 화성 궤도를 되찾을 수 있나? | SVD 궤도면 + 원뿔곡선 정규방정식 | NASA Fact Sheet, JPL 접촉 궤도요소 |
| Q2. 케플러 제3법칙이 데이터에서 나오나? | log T = k log a + c 직선 LSM | 이론 k = 1.5, DE440 태양 GM |
| Q3. 적분 방법과 dt가 정확도를 어떻게 바꾸나? | Euler · RK2 · RK4 · Verlet, float · double | 케플러 해석해, 이론 오차 차수 |
| Q4. 과거 상태로 미래 위치를 얼마나 맞히나? | 2체 vs 다체(행성 추가) vs LSM만 | JPL 실제 위치 (10년) |

## 3. 결과 요약

자세한 표와 해석은 [`results/summary.md`](results/summary.md).

- **Q1** 한 바퀴 데이터로 a = 1.52366150 AU (NASA 1.52366231, 상대오차 5×10⁻⁷), e = 0.093278 (NASA 0.093412)
- **Q2** 기울기 1.4978 (이론 1.5, −0.15%), 절편에서 구한 태양 GM 오차 0.034%
- **Q3** 측정 차수 Euler 0.998 / RK2 2.006 / RK4 4.228 / Verlet 2.000. SNR 100 dB를 가장 싸게 얻는 방법은 RK4 (Verlet보다 4.7배 빠름). float에서는 dt를 줄일수록 오차가 다시 커지는 반올림 한계가 보임.
- **Q4** 10년 예측 오차: 2체 73.9만 km → 행성 8개 다체 218 km (약 3,400배 개선). RK4는 dt를 줄여도 220 km에서 멈춤 → 남은 오차는 모델에 없는 힘 때문.
- **예측기** 2016~2032년 화성 최근접 8번을 JPL과 시간 ±1시간, 거리 ±4,400 km 이내로 맞힘. 실제 탐사선 5대는 계산한 호만 적기보다 20~55일 늦게 출발했지만 1~24일 일찍 도착(더 빠른 궤도 사용).

| 대표 그래프 | |
|---|---|
| ![](results/q3_error_vs_dt.png) | ![](results/q4_error_vs_time.png) |

## 4. 개발 환경

| 항목 | 버전 |
|---|---|
| OS | Windows 11 |
| C++ 컴파일러 | MSVC 19.50 (Visual Studio 2026), C++17 |
| 빌드 | CMake 4.3 (3.16 이상이면 됨) |
| 행렬 라이브러리 | Eigen 3.4.0 (수업 배포본, 또는 https://eigen.tuxfamily.org 에서 3.4.0을 받아 압축 해제. 헤더만 있어서 설치·빌드가 필요 없음) |
| Python | 3.13, 패키지는 `requirements.txt` (numpy, matplotlib, requests, pillow) |

## 5. 빌드와 실행 (명령어 그대로)

**Developer PowerShell for VS**(시작 메뉴에서 실행, `cmake`와 MSVC가 PATH에 잡혀 있음)에서 프로젝트 폴더로 이동한 뒤:

```powershell
pip install -r requirements.txt
.\run_all.ps1 -EigenDir "C:\path\to\eigen"      # Eigen\Dense 가 들어 있는 폴더
```

`run_all.ps1`이 하는 일: CMake 빌드(Release) → 테스트 23개 → Q1~Q4와 예측기 실행 → 그래프 10장, 데모 GIF 2개, 시뮬레이터 화면 캡처 생성. 인터넷은 필요 없다(`data/`에 데이터 포함). 빈 `build` 폴더에서 시작해 약 3분 걸린다(측정: 181초).
계산 시간(Q3 `time_s`)은 PC와 실행마다 조금씩 달라지지만, 오차와 SNR 숫자는 매번 같다.

데이터를 처음부터 다시 받고 싶으면 `.\run_all.ps1 -EigenDir "..." -Fetch` (JPL Horizons 접속 필요).

개별 실행: `.\build\Release\q3_integrators.exe` 처럼 실행한다. 프로그램이 현재 폴더와 그 위 3단계 안에서 `data/`가 있는 프로젝트 폴더를 찾으므로 `build\Release` 안에서 실행해도 된다. 폴더를 못 찾거나 옵션이 잘못되면 이유를 출력하고 종료 코드 1로 끝난다.

## 6. 폴더 구조

```
src/            constants.h (물리 상수와 출처), integrators.h (적분기 4종),
                kepler.* (해석해), lsm.* (최소제곱), data_io.* (CSV),
                solar_system.* (다체 태양계), minima.h (중앙 차분 최솟값), julian_date.h (날짜),
                transfer.h (호만 전이)
src/apps/       mars_planner (예측기), orbit_sim (시뮬레이터 엔진),
                q1_orbit_fit, q2_kepler3, q3_integrators, q4_predict
tests/          test_core.cpp (정답이 알려진 문제로 검증)
scripts/        simulator.py (인터랙티브 시뮬레이터), fetch_horizons.py (데이터 받기),
                plot_results.py (그래프), make_demo.py · make_planner_demo.py (GIF)
data/           JPL Horizons CSV, raw/ 원본 응답, planets_factsheet.csv, mars_launches.csv
results/        실행 화면 캡처 run_planner·run_simulator·run_tests.png, 그래프 png, demo_orbits.gif, demo_planner.gif, simulator_example.png, summary.md, csv/ 원자료
slides/         발표자료.pdf (15장), 발표자료.pptx (편집용)
video/          발표영상.mp4 (5분 16초), script.txt (발표 대본)
etc/            design_notes (코드 설명), ai_log (AI 활용 기록), TP계획서 docx (편집용)
```

## 7. AI 활용 내역

- **도구:** Claude (Anthropic, Claude Code)
- **용도:** 계획 비교, 데이터 다운로드 스크립트, 적분기·LSM·실험 코드 초안, 그래프 코드, 문서 초안
- **검증 방법:**
  - 정답이 알려진 문제 23개 테스트(`tests/test_core.cpp`)
  - 시뮬레이터 자체 검사: `run_all.ps1`이 시뮬레이터를 실행해 Q4와 같은 설정의 결과(10년 뒤 약 220 km)가 나오는지 확인
  - 모든 결과를 이론값·NASA 값과 비교 (`results/summary.md`)
  - AI 코드에서 찾은 버그 2건(데이터 열 순서, 원뿔곡선 부호 반전)을 기록하고 수정
- 자세한 기록: [`etc/ai_log.md`](etc/ai_log.md)

## 8. 참고 자료와 데이터 출처

- NASA JPL Horizons System, https://ssd.jpl.nasa.gov/horizons/ (API: https://ssd-api.jpl.nasa.gov/doc/horizons.html)
- NASA Planetary Fact Sheet / Mars Fact Sheet, https://nssdc.gsfc.nasa.gov/planetary/factsheet/
- 탐사선 발사·도착일 (`data/mars_launches.csv`): NASA (InSight, Perseverance), ESA (ExoMars TGO), UAE Space Agency (Hope), CNSA (Tianwen-1) 공식 미션 발표
- J. Meeus, *Astronomical Algorithms*, 2nd ed., Willmann-Bell – 율리우스일 변환
- H. D. Curtis, *Orbital Mechanics for Engineering Students* – 호만 전이
- R. S. Park et al., "The JPL Planetary and Lunar Ephemerides DE440 and DE441", *Astronomical Journal* 161:105 (2021) – GM 값
- IAU 2012 Resolution B2 – 천문단위 정의
- 소프트웨어랩 강의자료 3강(Integration and Differentiation), 4강(Matrix, Least Square Method), 5강(Random)
- E. Hairer, C. Lubich, G. Wanner, *Geometric Numerical Integration*, Springer – 심플렉틱 적분(Verlet)의 에너지 성질
