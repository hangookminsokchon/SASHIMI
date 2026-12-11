# SASHIMI Web App V2 — Web Developer Handoff Guide (웹 개발자 전달 가이드)

이 패키지는 JIIM Major Revision (`JDIM-D-26-05168`) 원고·코드 감사 결과를 모두 반영하고, **27개 전체 descriptor 통일 + 멀티 리전 Batch Input + 코호트 단위 통계 분석**까지 구현·검증한 완결판 웹 애플리케이션입니다.

---

## 1. 기존 웹(`lce.biohpc.swmed.edu/sashimi/`) 대비 바뀐 핵심 사항

### A. 버그 수정 및 27개 Descriptor 완전 통일
1. **비정사각 좌표 종횡비 보존 (`normalize_coords`)**: `x`, `y`를 각각 `[0,1]`로 찌그러뜨리던 문제를 고쳐 두 축 모두 긴 변 $L = \max(w, h)$로 나누고 `owin` 창을 유지합니다.
2. **Bhattacharyya 계수 (`bhattacharyya`)**: `dispRity::bhatt.coeff` 대신 $20\times 20$ 타일 위치가 정렬된 $\sum_i \sqrt{p_i q_i}$를 계산합니다(`dispRity` 의존성 제거).
3. **Join Count (`join_count_stats`)**: 모든 12개 출력(`JC.pp/pq/qq/total` × `T/S/I`)을 계산해 `areal_results.csv`(지표 45열, `dataset` 열 포함 총 46열)에 포함합니다.
4. **방향성 $K$ (`K_sector`)**: `spatstat::Ksector(..., begin, end, units="degrees")`를 정확히 호출합니다(기본 `-30`~`30`도).
5. **Mark Connection Function (`MarkConnect_cross`)**: `seed = 20261128` 고정 및 RNG 상태 복원으로 재현성을 보장합니다.
6. **누락 Feature 추가**:
   - `F_single`, `F_cross` (표적 유형별 empty-space $F$)
   - `K_mark` (4번째 수치형 열 `mark`가 있을 때 `Kmark` 계산; 3열만 올리면 45개 areal 결과는 정상 산출하고 안내 메시지 표시)
   - `G_cross`, `J_cross`, `PairCorrelation_cross`: **6개 방향 쌍 전부**(`T->S`, `S->T`, `T->I`, `I->T`, `S->I`, `I->S`) 지원
7. **Witness-Complex Topology (`topological_features.py` + `topo_runner.py`)**:
   - `seed=2026`, `n_draws=10` (단일 웹/CLI 기본값; 배치 웹 UI 기본값 `3`, 사용자 조정 가능), `open_bars='cap'`($\alpha^2=0.1$에서 열린 $H_1$ 보존), 소규모 영역($\max(N_p, N_q) \le 2000$)일 때 $\lfloor \max/10 \rfloor$ 서브샘플 규칙 적용.
   - 웹 UI에서는 원고에 정의된 Witness Complex 3쌍만 빠르게 계산합니다(미문서화 cubical complex 생략).
8. **미구현/오류 프로토타입 제거 & 원본 레이아웃 계승**:
   - 잘못된 값을 내거나 원고에 없던 `I_cross`, `K_scaled`, `K_local`, `K_cross_local`을 UI 드롭다운에서 제거했습니다.
   - `templates/index.html`과 `static/style.css`는 기존 운영 사이트(`Start Bootstrap Grayscale v6.0.3` / `Bootstrap 4.5.3`, `#64a19d` 테마, `Varela Round`/`Nunito` 폰트, Hero/About/How It Works/Online Analysis/Contact Us/Footer 구조)를 그대로 유지하면서, 27개 descriptor·Batch Cohort Analysis·Descriptors 가이드 섹션을 통합했습니다.
   - 헤더 부제는 최신 원고 제목(`Spatial Analysis for Segmented Histopathology Images: Methods and Implementation`)으로 유지했고, 단일 분석 폼 안에는 운영 서버용 `captcha.php` 연동 위치(HTML 주석)를 남겨두었습니다.
   - 로컬 `areal_features.R` 끝에 있던 하드코딩 `save.image()`를 제거했습니다.

### B. 신규 기능: Batch Input & Downstream Cohort Analyses
- **Batch 입력**: 여러 영역 CSV가 담긴 `.zip` 또는 다중 `.csv` 선택 + 선택적 코호트 `manifest.csv` (`region_file, patient_id, slide_id, group, time, event, age, stage`).
- **원클릭 Batch 예시**: `examples/example_batch_regions.zip` (합성 24개 영역) + `examples/example_batch_manifest.csv` (12명 환자) 내장 및 다운로드 링크 제공.
- **자동 수행되는 논문 동일 다운스트림 분석 (`backend/r/downstream_stats.R`)**:
  1. **2단계 환자 단위 집계 & 반복 측정 신뢰도(ICC)**: `region → slide → patient` 평균 + 반복 영역 신뢰도 표.
  2. **3×3 조직 이웃 초과 행렬 (Figure 3 스타일)**: 반경 `r_nb = 0.015`에서 고정 개수 relabeling 기댓값 대비 초과(%p) + 95% 환자 부트스트랩 신뢰구간 + 히트맵 PNG.
  3. **환자 단위 그룹 비교** (`group` 열 있을 때): Wilcoxon/Kruskal + 효과크기(Cohen's $d$ / $\eta^2$) + family 내 Holm $p$ + 전체 BH $q$.
  4. **탐색적 환자 단위 생존 분석** (`time`, `event` 있을 때): 표준화 Cox PH (HR, 95% CI, LRT $p$, Holm $p$, BH $q$) + 5-fold 교차검증 C-index + forest plot PNG.
- 모든 CSV와 PNG 그래프를 `sashimi_batch_results.zip`으로 한 번에 다운로드할 수 있습니다.

---

## 2. 디렉토리 구조

```
17_sashimi_web_v2/
├── app.py                        # Flask 서버 (Single / Batch / Example 라우트)
├── requirements.txt              # Python 패키지 (Flask, gudhi, pandas 등)
├── R_dependencies.R              # CRAN 패키지 설치 스크립트
├── backend/
│   ├── r/
│   │   ├── helpers.R             # 3/4열 CSV 파싱, 종횡비 보존 정규화, 45열 areal 집계
│   │   ├── areal_features.R      # 45열 grid/areal 지표
│   │   ├── functional_features.R # 15종 functional wrapper (6방향 cross, K_mark 포함)
│   │   ├── single_runner.R       # Single/Pairwise 워커
│   │   ├── batch_runner.R        # Multi-region band-mean & 3x3 neighborhood 워커
│   │   └── downstream_stats.R    # 2단계 집계, 신뢰도, Fig.3 히트맵, 그룹/Cox/CV 분석
│   └── python/
│       ├── topological_features.py # 패치된 Witness complex 모듈
│       └── topo_runner.py          # Single & Batch Witness CLI
├── examples/                     # 합성 Single(A, B, 4열 Mark) & Batch(ZIP + manifest) 예시
├── templates/index.html          # 3-Tab 웹 UI
├── static/{style.css,app.js}     # 프론트엔드 스타일·스크립트
└── tests/test_all.py             # 전체 기능·API 자동 검증 테스트
```

---

## 3. 서버 실행 및 배포 방법 (UTSW BioHPC 서버)

```bash
# 1) Python & R 의존성 확인
pip install -r requirements.txt
Rscript R_dependencies.R

# 2) GUDHI가 설치된 Python 경로 지정 (Flask 실행 환경과 같다면 생략 가능)
export SASHIMI_TOPO_PYTHON=/path/to/python_with_gudhi
export SASHIMI_RSCRIPT=$(which Rscript)

# 3) 테스트 실행
python3 tests/test_all.py

# 4) 개발 서버 실행
PORT=5055 python3 app.py

# 5) 운영(WSGI) 실행 예시 (단일 작업/배치가 수십 초 걸리므로 timeout 300s 권장)
gunicorn -w 4 -t 300 -b 0.0.0.0:8000 app:app
```

> **참고 (보안/운영 팁):**
> - 현재 UTSW BioHPC 운영 서버에 붙은 4자리 문자 Verification Code(CAPTCHA)나 리버스 프록시(`/sashimi/` prefix)가 필요하면 Flask Blueprint 또는 `APPLICATION_ROOT` 설정을 기존 게이트웨이 설정에 맞춰 연결해 주세요.
> - `jobs/` 폴더에는 요청별 임시 파일이 쌓이므로 cron 등으로 오래된 작업 폴더(예: 24시간 경과)를 주기적으로 정리하는 것을 권장합니다.
