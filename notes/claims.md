# 주장 상태표

상태 정의:
- **증명됨**: `notes/proofs/`에 사람이 읽을 수 있는 증명이 있고, 가능한 부분은 테스트로 고정됨.
- **정확 계산 검증**: 독립 검증기(`verifier/verify.py`)가 Fraction 정확 계산으로 PASS한 증서가 있음.
- **탐색**: 부동소수점, 격자, 일회성 계산 등으로만 관찰됨. 주장으로 쓰지 않음.
- **추측**: 근거가 부분적임.
- **반례**: 반박됨.
- **실패 접근**: 시도했으나 막힌 접근(원인 기록).

| ID | 주장 | 상태 | 근거 |
|---|---|---|---|
| C1 | M(2/5,3/5) = 61/75 | **정확 계산 검증** | 독립 검증기 PASS: `tests/test_verifier.py::test_seed_certificate_*` (32상태 원·쌍대 일치). 검증기 SPEC은 사람 검토 완료(2026-10-29) |
| C2 | 32상태 LP와 12상태 LP의 최적값이 같고, 최적해가 복원 사상으로 대응한다(정리 R). 쌍대도 대응한다(명제 D) | **증명됨** (기법은 R–N Thm 4.1 증명의 응용) | `notes/proofs/reduction.md`; 계산 보조: `tests/test_model.py`, `tests/test_crosscheck.py::test_highs_full_and_reduced_match_exact` |
| C3 | **정리 A**: [0,1]² 전체에서 M(p,q) = min_{y∈V} Q_y(p,q), V는 21개의 쌍대 꼭짓점 | **증명됨(컴퓨터 보조)** | `notes/proofs/theorem_AB.md`. 검증기 `RG_RANK`, `RG_FEASIBLE`, `RG_VERTICES`가 영역 증서에서 PASS. 보조: 세 정확 경로 일치(`tests/test_exact.py`) |
| C4 | M은 p↔q에 대해 대칭이 아니다: M(2/5,3/5)=61/75, M(3/5,2/5)=19/25 | **정확 계산 검증** | 두 점의 증서가 검증기 PASS (`tests/test_exact.py`), `tests/test_crosscheck.py::test_not_symmetric_in_p_and_q` |
| C5 | p=q 단면에서 12상태 값 = 단변수 S 이항모멘트 LP 값 | 정확 계산 검증(p=k/97, 98점) | `tests/test_crosscheck.py::test_diagonal_matches_fully_symmetric_model`. p=q이면 S₅ 대칭화로 두 모형이 같은 LP의 축소이므로 정리로도 성립(R–N Thm 4.1 증명과 같은 논법) |
| C6 | M(0,q)=q² (q≤1/2), 1−3q+3q² (q≥1/2); M(p,1)=1 | 정확 계산 검증(61점) + 문헌 정리로 증명 | p=0이면 X1=X2=0이라 R–N Thm 4.1(n=k=3)로 귀결. q=1이면 X3=X4=X5=1. `tests/test_crosscheck.py::test_edge_*` |
| C7 | 두 모멘트(S1,S2)만 쓰는 상한(=R–N 비순서 BP)은 대표점에서 107/125로 tight하지 않다 | 정확 계산 검증 | `tests/test_crosscheck.py::test_two_moment_relaxation_is_strictly_looser_at_representative_point` |

| C8 | **정리 B**: 0<p<q<1에서 내부 활성 조각은 정확히 11개(V02, V10, V11, V12, V14, V15, V16, V18, V19, V20, V21). 각 조각의 영역은 원뿔 facet 이차 부등식으로 주어지고, 달성분포는 (p,q)의 다항식이다 | **증명됨(컴퓨터 보조)** | `notes/proofs/theorem_AB.md`, `results/regions/region_certificate.json`(검증기 54/54 PASS), `results/regions/REGIONS.md`, `tests/test_regions.py` |
| C9 | **따름정리 C (2026-10-29 정정)**: D에서 각 상한이 M과 같아지는 집합은 (i) BP형(비순서 BP, 순서 기반 BP, §3.2 강화판): R_V02 ∪ R_V16 ∪ R_V18 ∪ Z, (ii) SSS형(비순서·순서 기반·강화판): R_V02 ∪ R_V18 ∪ Z′, (iii) Chebyshev형(비순서·순서 기반·강화판): R_V18 ∪ Z″ (Z, Z′, Z″는 내부 없음). **정정 전 판은 SSS·Chebyshev도 (i)과 같은 집합에서 tight하다고 썼으나 틀렸다**: (1/7,4/7)에서 M=BP=24/49, SSS=73/147, Chebyshev=48/97 | **증명됨(컴퓨터 보조)**. (i)은 기존 논증, (ii)(iii)은 정정 때 추가한 논증 | `notes/proofs/theorem_AB.md` 따름정리 C, `tests/test_rn_bounds.py::test_v16_witness_separates_the_three_bounds`, `::test_sss_and_chebyshev_tightness_at_witnesses`, `::test_sss_and_chebyshev_never_coincide_with_v02_v16_formulas` |
| C10 | 쌍대가 s=a+b만의 함수인 활성 조각은 V02(=C(s,2)/3, 비순서 SSS), V16(=(s−1)(s−2)/2, 1−S₁+S₂), V18(=1)뿐이다 | 정확 계산 검증 | `tests/test_rn_bounds.py::test_only_sum_only_vertices_carry_full_rank` |
| C11 | 조각 지도의 교점은 D 꼭짓점 3개와 교점 11개다. 네 조각이 만나는 점이 6개 있다. 예: (2/5,4/5)에서 V10/V11/V14/V15, (7/8−√33/8, 3/8+√33/24)에서 V02/V12/V16/V19 | 좌표와 "표의 조각들이 그 점에서 M을 정확히 달성"은 **정확 계산 검증**(sympy, `tests/test_junctions.py`). 교점 목록이 빠짐없는지와 인접 판정은 **탐색**(반지름 1e-4 원 표본) | `results/regions/JUNCTIONS.md`, `scripts/junctions.py` |
| C12 | D에서 M(p,q)=1 ⇔ q=1, 또는 (q ≥ 3/2 − p 이고 q ≥ 1 − p/3) | **증명됨** (2026-10-29: 정리 C1·C2(k = n−2)의 따름, `notes/proofs/exactness.md` §2). 이전 근거: 컴퓨터 보조(V18 facet) + 격자 | `results/regions/REGIONS.md` V18, `tests/test_regions.py::test_certainty_region` |
| C13 | q=3/5 단면은 조각 V16, V02, V12, V11을 지난다. 경계는 p=(√21−3)/10, 1/5, 1−√7/5다. 기존 상한은 p ∈ [0,1/5] ∪ {3/5}에서 정확하고, 1/5<p<3/5에서는 엄밀히 크다 | 정확 계산(sympy: 경계 좌표, 그리고 열린 구간에서 상한을 이루는 8개 이차식 어느 것도 M과 만나지 않음). 격자 p=(3/5)·k/60에서도 확인 | `tests/test_rn_bounds.py::test_slice_q_three_fifths_facts`, `results/regions/slice_q3_5.png` |
| C14 | (탐색) D의 60분할 격자에서 기존 상한과 M의 차이가 가장 큰 점은 (1/10, 5/6)이다. 상한 389/450, M 41/60, 차이 163/900 | 탐색 | journal J16 |

## 새 연구 질문: 두 모멘트 상한(BP)은 언제 정확한가 (일반 n, k; 2026-10-29~)

배경과 선택 이유는 `notes/research_reassessment.md`, 증명은 `notes/proofs/exactness.md`(§ 번호)에 있다. P̄(n,k,p) = max P(S≥k), LOO_j = Σ_{l≠j} p_l이다.

| ID | 주장 | 상태 | 근거 |
|---|---|---|---|
| C15 | (보조정리 1) 쌍별 독립이면 E[S∣X_j=1] = 1+LOO_j, E[S∣X_j=0] = LOO_j. (보조정리 M) P̄는 각 p_j에 대해 비감소 | **증명됨** | exactness §1, `tests/test_exactness.py::test_conditional_mean_identity_on_an_exact_law`, `::test_monotonicity_float`(부동소수점 교차확인) |
| C16 | (정리 C1·C2·C4) P̄=1이면 p_j<1인 모든 j에서 LOO_j ≥ k. 역은 k ∈ {1, 2, n−2, n−1, n}과 동일 주변확률에서 성립. k=n−2는 새 명시적 구성(2026-10-29), **k=2는 벗겨내기 구성 L=(1−s)D+sR로 새로 증명(2026-10-30)**. 따라서 n ≤ 5 전부 | **증명됨** (k=1·동일은 R–N 재현) | exactness §2, §2.1(정리 C4, 보조정리 R·P1–P3), `::test_top2_complement_law_is_exact_and_certain`, `::test_theorem_c4_exact_two_valued`(정확), `::test_theorem_c4_float_random`, `::test_peeling_curve_lemma`, `::test_peeling_phi_at_b_squared` |
| C17 | (추측 C) 모든 n, k에서 P̄=1 ⇔ p_j<1인 모든 j에서 LOO_j ≥ k | **추측** (k ∈ {1,2,n−2,n−1,n}은 C16, 두 값 주변확률은 C29, 최소점 |A| ≤ 3은 C32, **n ≤ 6 전부는 C35**로 증명됨. 남은 첫 경우: n=7(|A|=4의 경로 면, |A|=5)) | 부동소수점 증거 4,000점 이상(수치 허용오차 사례 155점 제외 불일치 0), `results/runs/explore-exactness/`, `::test_certainty_criterion_float`. 두 값 주변확률에서는 (명제 C3, **증명됨**) 두 1차원 모멘트 문제의 ω-구간 겹침과 동치(겹침은 5,182개 최소점에서 확인, 탐색). 2026-10-30: 3 ≤ k ≤ n−3은 C26(추측 D)으로 환원(명제 C5, **증명됨**). 실패한 증명 경로: research_reassessment §6, 아래 실패 접근 표 |
| C18 | (E2·E3·E4·E2′·E5) BP-최적 지지가 유일한 K일 때 정확성의 필요조건: 조건부 평균 구간, {0,k,n}의 두 근 경직성, 층 위 법칙, 2-그룹 집계, 순서 기반 상한의 부분문제 환원 | **증명됨** | exactness §3, §6 |
| C19 | E2와 E2′(모든 2-분할)는 충분하지 않다: n=4, k=3, p=(13/20,19/50,3/4,17/50); n=5, k=4, p=(29/100,2/5,13/25,23/25,33/50) | **정확 계산 검증** (정확 Farkas 이차식) | exactness §3, `::test_interval_condition_is_not_sufficient`, `::test_two_group_split_conditions_are_not_sufficient` |
| C20 | (정리 S) P̄ = S₂/C(k,2) ⇔ (I) LOO_j ≤ k−1 (p_j>0), (II) (p_ip_j)의 분수 K_k-분해, (III) 1 − S₁ + 2S₂/k ≥ 0. 따름: P̄(n,2,p) = S₂ ⇔ max_{p_j>0} LOO_j ≤ 1 | **증명됨** (동일 주변확률이면 R–N Prop. 4.3(b) 재현) | exactness §4, `::test_second_moment_term_exactness_float`, `::test_petersen_formula_for_second_moment_term` |
| C21 | (보조정리 L1) n ≥ 4에서 세 층 합집합의 모멘트 아핀 껍질이 전체가 아님 ⇔ K = {0,s,n}(2≤s≤n−2) 또는 K ⊆ {0,1,n−1,n}. (정리 L) 동일 주변확률 근방에서 BP의 정확성은 비예외 지지에서 열린 집합으로 안정적이고, 예외 지지(특히 R–N 경우 (b) {0,k,n})에서는 진부분 대수집합으로 제한된다 | **증명됨** (L1은 Gottlieb–Kantor–Wilson 포함행렬 rank 정리 인용, n ≤ 8 정확 계산과 일치) | exactness §5, `::test_layer_kernel_classification` |
| C22 | R–N Example 3.2(n=12)의 비순서·순서 기반 BP 24칸의 정확/비정확이 E1–E5로 모두 설명된다 | **정확 계산 검증** (정확한 법칙 또는 정확한 조건 위반. 생성 코드 안의 정확 검사이며 독립 검증기는 아님) | exactness §7.1, `results/exactness/rn_example_3_2.md`, `::test_rn_example_3_2_verdicts` |
| C23 | 2+3 문제의 따름정리 C(i): V02(정리 S), V16(E2+법칙), V18(C2)에서 정확. V10·V11·V12·V14·V21은 E3(p+2q≠2), V15는 E4, V19·V20은 E2로 비정확 | **정확 계산 검증** | exactness §7.2, `::test_two_three_pieces_explained_by_criteria`, `::test_rigidity_line_in_the_two_three_family` |
| C25 | (명제 G) {0,k,n}이 BP 최적 기저이면 BP − P̄ ≥ max_j |Δ_j|/κ(n,k), Δ_j = p_j(S₁−p_j−k+1) − (2S₂−(k−1)S₁)/n. 동일 주변확률 근방에서 경우 (b)의 오차는 섭동 크기에 대해 1차로 커진다((n−2)p̄ ≠ k−1일 때) | **증명됨** (하한의 정밀도 비교는 탐색) | exactness §3, `::test_proposition_g_gap_lower_bound` |
| C24 | (탐색) Example 3.2에서 모든 2-분할 집계 상한의 최솟값은 k=5에서 0.99623, k=6에서 0.90178로 R–N 순서 기반 상한(1, 0.92538)보다 작다 | 탐색 | research_reassessment §7, journal J19 |
| C26 | (명제 C5) 최소점 p에서 s ∈ (0,b²]를 Φ(s)=0으로, z_A를 (1−z)(b−sz)=(1−a)(b−a)로 정하면, 1·2차 포함확률 π=(p−sz)/(1−s), Π=(ppᵀ−szzᵀ)/(1−s)인 k-설계가 있고 (k>β일 때) (|A|, k−β)에서 추측 C가 성립하면 P̄(n,k,p)=1. 이 D의 2×2 표는 모두 음이 아니고(보조정리 P3), 공분산은 κ(diag ω−ωωᵀ), κ=b²/s ≥ 1 | **증명됨** | exactness §2.1, `::test_peeling_design_moments_consistency_float` |
| C27 | (추측 D) 3 ≤ k ≤ n−3인 모든 최소점에서 C26의 k-설계가 존재한다(가중 그래프 Π의 분수 K_k-분해; C30에 의해 A 위의 크기 범위 법칙 μ_A의 존재와 동치). 참이면 추측 C가 따른다. |A| ≤ 3이면 C32로 증명됨 | **추측** (|A| ≥ 4, 세 값 이상. |A| = 4: 범위 [1,3](n=6)과 [0,4]는 C34로 증명됨(C35). 범위 [0,3]·[1,4]는 경로 면 x₂(1−x₀)+x₃(1−x₁)−x₂x₃ ≥ 0과 그 여집합의 궤도만 남음(exactness §2.2, J27). |A| ≥ 5는 면 구조 미조사) | 부동소수점 LP 553점(n=6–10, 다섯 표집 방식) 모두 실현 가능, `python -m scripts.explore_exactness peeling`. q-세계 구현 720점 모두 실현 가능(J21) |
| C28 | (명제 C7) 두 값 최소점에서 추측 D ⇔ K_B의 1차원 두 모멘트 조건 (I)·(II), 즉 Φ의 근 s가 명시적 창 안에 있음. 그러면 두 값 주변확률의 추측 C가 따른다(R은 R–N Thm 4.1) | **증명됨** (창 부등식은 C29) | exactness §2.1, `::test_two_valued_design_window_float`, `python -m scripts.explore_exactness peeling-twovalued` |
| C29 | (정리 C8) 주변확률이 많아야 두 값이면 모든 n, k에서 P̄=1 ⇔ p_j<1인 모든 j에서 LOO_j ≥ k. 증명: s* = b/u₊ (u₊는 이차식 G의 큰 근)가 창 [W_lo, s_{j*}] 안에 있음을 다항식 인수분해(T4, T5)와 양의 다항식 표현(기울기 Q₁ > 0)으로 보임. 정수 α ≥ k − j*가 필수(실수 완화는 거짓) | **증명됨** (사례 확장: C4 구성의 재적용. 선행연구 미확인. 동일 주변확률 부분만 R–N Thm 4.1 재현. R–N Prop. 4.5("n−1개 동일 + 1", 원문 `prop:tightnonid`)는 p ≤ 1/(n−1)의 비자명 상한만 다루고 확실성 경우는 포함하지 않음을 원문에서 확인) | exactness §2.1(정리 C8, 보조정리 T1–T5), `::test_two_valued_sign_transfer_identity`, `::test_two_valued_window_identities`(sympy 항등식), `::test_two_valued_theorem_float` |
| C30 | (명제 C9) 벗겨내기 설계 D ⇔ A의 부분집합 위의 법칙 μ_A(크기 ∈ [max(0,k−β), min(k,|A|)], 모멘트 (φ(a) − sφ(y))/(1−s)) | **증명됨** | exactness §2.2 |
| C31 | (명제 C10) k ≥ 2인 모든 최소점에서 Φ(b/u)는 u에 대해 오목이라 근 s*가 유일하고, y_s(a)는 a에 대해 오목이며, s*는 균등 분할·극단 꼭짓점 두 값 점의 근 사이에 있어 W_lo ≤ s* ≤ min_j s_j(D의 B-개수 조건) | **증명됨** | exactness §2.2, `::test_peeling_root_concavity_lemmas`, `::test_bcount_window_at_general_minimal_points_float` |
| C32 | (정리 C11) 최소점에서 |A| ≤ 3이면(1인 좌표를 뺀 뒤 두 번째로 큰 값보다 작은 좌표가 많아야 셋이면) 모든 n, k에서 확실성 판정 C1의 역이 성립. |A|=3은 COR(3) 조건이 P3, 항별 부등식, B-개수 조건 j=k−2로 나뉨 | **증명됨** (사례 확장, 선행연구 미확인) | exactness §2.2, `::test_three_coordinate_tail_design_float` |
| C33 | (보조정리 C12) T′ ⊆ A, |T′| ≤ 2이면 블록 B ∪ T′의 개수에 대한 모든 정수 현 조건이 D에서 성립(비교점 + C11 + s·P_{y_s}의 단조성). 따름: |A| = 4의 부분 세 좌표 면. n = 6, k = 3에서 남은 면은 2+2 분할 하나 | **증명됨** | exactness §2.2, `::test_block_chords_with_one_extra_coordinate_float` |
| C34 | (보조정리 C12′) T′ ⊆ A, |T′| ≤ 2, g(K_B, X_{T′})가 이차이고 (i) 모든 k-집합에서 g ≥ 0, (ii) g(β, x) ≥ 0 (x ∈ {0,1}^{T′})이면 E_D[g] ≥ 0. 따름: C9의 면 중 A∖T′에 대해 대칭이고 f(k−β, x_{T′}) ≥ 0인 "블록 면"은 모두 성립. 2+2 분할 면은 T′ = 한 쌍, g = (U−1)(U+K_B−2), g(2,U) = U(U−1) | **증명됨** (C12의 일반화: 원자별 단조성 s·P_{y_s}(X_{T′}=x), 비교점 + C11) | exactness §2.2, `::test_split_facet_identities`(sympy), `::test_split_facet_n6_float` |
| C35 | (정리 C13) n ≤ 6인 모든 k, p에서 P̄=1 ⇔ p_j<1인 모든 j에서 LOO_j ≥ k. 남은 n=6, k=3, β=2, |A|=4 경우의 크기 [1,3] 다면체 면 41개(정확 열거)가 모두 C34의 블록 면(d = k−β = 1) | **증명됨** (사례 확장: C12 논법 재적용 + 컴퓨터 면 열거. 면 목록의 완전성은 유리수 정확 열거: 꼭짓점 14개의 10-부분집합 1,001개 전수) | exactness §2.2, `general.range_cor_facets`, `::test_a4_facets_exact_and_block_form` |
| C36 | (가설 H(k=2, 4개 묶음)의 반증) 정렬된 주변확률을 연속 4개 이하 묶음으로 나눈 집계 LP의 최솟값은 P̄(n,2,p)와 같지 않을 수 있다: n=8, p=(0.0055, 0.0108, 0.0318, 0.034, 0.0647, 0.3735, 0.3831, 0.5845)에서 P̄ ≤ 0.68418893 < 0.684191845 ≤ 모든 4-묶음 집계 값 | **정확 계산 검증** (반정수 쌍대 증서 + 분할별 정확 실행 가능 법칙). 이 점은 5개 묶음이면 일치(부동소수점). 묶음 수가 유계인지는 미해결(탐색: n ≤ 7은 4개, n = 8은 5개로 무작위·적대적 표본 전부 일치) | `tests/test_aggregation.py::test_k2_four_groups_fail_at_n8_exact`, reassessment_2026-11-14 §4.1, J28 |
| C37 | (가설 H′(k=2, 4류 이하)의 반증) 연속이 아닌 분할까지 포함해도 4류 이하 집계로는 P̄(n,2,p)를 얻지 못할 수 있다: n=9, p=(0.0081, 0.024, 0.0348, 0.0384, 0.0433, 0.0446, 0.3587, 0.3903, 0.5778)에서 P̄ ≤ 212021029/300000000 < 0.706778808 ≤ 모든 4류 이하 집계 값(11,051개 분할). 5류 {1,4},{2,3},{5,6},{7},{8,9}이면 일치(부동소수점). 필요한 류 수는 n과 함께 자란다(n≤8: 4, n=9: 5) | **정확 계산 검증** | `scripts/verify_k2_aggregation_counterexamples.py`, `tests/test_aggregation.py::test_k2_four_arbitrary_classes_fail_at_n9_exact`, k2_structure §12 |
| C38 | (구간 수 제한 LP의 반증) 정렬 순서에서 1-좌표가 3구간 이하인 원자만 쓰는 LP는 P̄(n,2,p) < 1이어도 P̄보다 작을 수 있다: n=13, p=(0.0219×6, 0.0259, 0.0278, 0.0288, 0.0398, 0.3486, 0.3688, 0.4033)에서 P̄ = 1949345491/3000000000이고 3구간 법칙의 최댓값은 그보다 정확히 7.78·10⁻⁴ 작다. 같은 점에서 "구간 ≤3개 균등 추출" 열의 혼합(구간 설계 LP)은 P̄를 정확히 달성한다. 구간 수 4도 n=17에서 부족(부동소수점) | **정확 계산 검증** (정확한 최적 쌍대: 받침 위 등식을 유리수로 풀고 2¹³개 상태 전부에서 유효성 확인; 정확한 원문제 법칙 두 개) | `scripts/verify_k2_aggregation_counterexamples.py`(`exact_optimal_dual`, `exact_segment_value`, `exact_three_run_value`), `tests/test_aggregation.py::test_three_runs_fail_but_segment_designs_reach_pbar_exact`, k2_structure §15–16 |
| C39 | (가설 S3a의 반증, 2026-11-27) "구간 ≤ 3개, 그중 균등 추출 설계는 ≤ 1개"인 열의 LP(S3a)는 P̄(n,2,p) < 1이어도 P̄보다 작을 수 있다: n = 14, p = (0.012×6, 0.036×5, 0.37×3)에서 P̄ ≥ 32163/50000(= 2¹⁴ 전체 LP 값)인데 S3a LP ≤ 108907403712957/169306490125000 ≈ 0.6432559297. 차이 4.07·10⁻⁶. 원인: 최적 법칙이 두 묶음에 동시에 설계를 둔 열("묶음 A에서 c_A개 × 묶음 B에서 c_B개 × 위 묶음 전부")을 쓴다. 그런 열을 더하면 차이가 0이 된다(n = 24 점에서 확인). n = 24, p = (0.002347, 0.00873×11, 0.0177×9, 0.3695×3)에서도 차이 6.3·10⁻⁵(부동소수점, S3a 열 1,740,711개 전수 확인) | **정확 계산 검증** (하한: 묶음 개수 LP의 정확한 해를 대칭화한 쌍별 독립 법칙. 상한: 유리수 S3a 쌍대가 S3a 열 32,242개 전부에서 유효) | `scripts/refute_s3a.py`, `tests/test_colgen.py::test_s3a_refuted_exactly_n14`, k2_structure §17 |
| C40 | (S3a가 맞는 범위의 근거, 2026-11-27) 열 생성(`pwbound.colgen`)으로 n = 12–25의 구조적 사례 약 130개를 시험했다. C39 유형(이웃한 두 근접 동률 묶음 + 위 묶음)을 빼면 모두 S3a = P̄였다(S3a 쌍대가 2ⁿ개 상태 전부에서 유효). n = 23 근접 동률 점 하나는 유리수로 정확히 확인했다(P̄ = 1187077754217/2000000000000). k = 3, 4, 5에서도 n ≤ 11의 38점에서 같은 열 족이 전체 LP와 일치했다 | 탐색(부동소수점) + 정확 계산 1점 | `scripts/certify_s3a.py`, k2_structure §17 |
| C41 | (설계 2개 족의 반증, 2026-11-27) F(3,2) = "서로소 구간 ≤ 3개, 균등 추출 설계 ≤ 2개" 열의 LP도 P̄보다 작을 수 있다: n = 14, p = (0.003×3, 0.0075×5, 0.01875×3, 0.35×3)에서 P̄ ≥ 63448191/136000000인데 F(3,2) LP ≤ 4154992952901/8906153600000(차이 2.42·10⁻⁷). 최적 개수 법칙이 (1,2,2,3), (2,2,2,3)처럼 근접 동률 세 묶음에 동시에 설계를 두고 위 묶음을 전부 켠다(설계 셋 + 구간 하나). 묶음별 곱 설계 열을 더하면 차이가 사라진다. 같은 탐색에서 n ≤ 15의 세 묶음 사례 20개 중 2개가 깨졌다. 반면 F(3,2)는 C39 점(두 묶음)을 정확히 메운다 | **정확 계산 검증** (F(3,2) 열 138,933개 전부에서 유리수 쌍대 유효) | `python -m scripts.refute_s3a 0.003,0.0075,0.01875,0.35 3,5,3,3 3 2`, `tests/test_colgen.py::test_two_design_family_refuted_exactly_n14`, k2_structure §17 |
| C42 | (두 다항식 근사가 동시에 틀리는 점, 2026-11-27) 아래쪽 S3a LP(O(n⁷)열)와 위쪽 AGG4(연속 ≤ 4묶음 집계 LP의 최솟값)는 둘 다 다항식 크기이고 늘 S3a ≤ P̄ ≤ AGG4다. 그러나 n = 20, p = (0.006×6, 0.018×5, 0.00405, 0.012, 0.0174, 0.0192, 0.02165, 0.0223, 0.3587, 0.3903, 0.5778)에서 S3a < P̄ < AGG4가 엄격히 성립한다: P̄ = 0.72651071062848(정확한 법칙 = 2²⁰ 상태에서 유효한 유리수 증서), P̄ − S3a ≥ 3.23·10⁻⁹, AGG4 − P̄ ≥ 6.20·10⁻⁷ | **정확 계산 검증** (S3a 열 451,328개, 연속 분할 1,160개 전수) | `python -m scripts.joint_sandwich`, k2_structure §19 |
| C43 | (샌드위치의 경험적 폭, 2026-11-27) 구조 사례 64개(n = 18–24)에서 AGG4 = P̄가 64개 전부, S3a = P̄가 63개, 둘이 닫힌 것이 63개였다. 한쪽 오차를 키우는 적대적 탐색 24회에서는 늘 다른 쪽이 정확했다(S3a 오차 최대 2.1·10⁻⁵, AGG4 오차 최대 5.0·10⁻⁵). S3a 오차를 키우는 탐색(n ≤ 18)의 최대 상대 오차는 4.4·10⁻⁵였다. 두 구조를 합친 24점 중 1점(C42)만 양쪽이 모두 틀렸다 | 탐색(부동소수점) | k2_structure §19 |

## 실패 접근

| 접근 | 목적 | 실패 원인 | 기록 |
|---|---|---|---|
| 최대(또는 최소) 좌표로 조건화하는 귀납 | 추측 C 증명 | 조건부 법칙의 쌍 확률이 곱 꼴이 아니게 되어 귀납 가정이 닫히지 않음 | research_reassessment §6, J19 |
| 고차 모멘트를 곱 꼴(λ_{|T|} Π q)로 두는 구성 | 추측 C의 명시적 구성 | 경계점 236개 모두 실패 | `scripts/explore_exactness.py productform` |
| 2n개 조건부 평균 부등식에 의한 Positivstellensatz | 추측 C를 일반 모멘트 점으로 강화 | 곱 꼴이 아닌 점에서는 거짓(반례 다수) | `... positivstellensatz` |
| 두 값 주변확률의 "P(B=β) 최대화" 구성 | 두 값 경우 증명 | 11%에서 1차원 모멘트 조건 실패(구성 선택의 실패) | `... twovalued` |
| k=2 일반 닫힌꼴의 단순 후보식 | Q2 | n ≥ 4에서 틀림 | `... k2` |
| 벗겨내기에서 D가 B 전체를 포함하는 k-집합에 질량을 두지 않게 하기 | 추측 D를 단순한 설계로 | β=2이면 그 질량이 Π_BB=(b²−s)/(1−s)>0으로 강제(k ≥ 2에서 s<b²). β=3 무작위 사례에서도 LP 최솟값이 양수. 무작위 240점 모두 불가 | J21 |
| q-세계에서 B-링크를 Sampford 설계로 고정 | 추측 D를 귀납으로 | 7개 (n,m,β) 족 중 4개에서 나머지 N-부분이 실현 불가 | J21 |
| "κ배 범주형 공분산" 설계의 한 좌표 조건화 귀납 | 추측 D | 두 자식이 같은 꼴이면 대각 조건이 깨짐(대수적으로 불가) | J21, exactness §2.1 |
| 두 값 창 부등식을 실수 α(a=b)로 완화 | 정리 C8의 단순화 | 걸리는 첨자에서 약 1% 거짓(e47). 정수 α ≥ k−j*가 필요 | J22 |
