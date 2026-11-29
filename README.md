# Open Quantum Problem 35 · AME(8,4)

8개의 4준위 입자를 네 개씩 나누는 35가지 방법 중 **34가지에서 최대 얽힘을 정확히 만족하는 상태**를 공개한다. 이 상태의 정규화 평균 순도 손실은 **3/35 ≈ 0.08571429**다. 같은 손실 함수로 확인한 이 프로젝트의 종전 최저값은 **8/35 ≈ 0.22857143**이었으므로 상대 감소율은 **62.5%**다. 아래 수치는 공개한 진폭에서 정수 연산으로 재현할 수 있다.

**Partial result.** Our AME(8,4) search improved its own exact loss from 8/35 to 3/35. The candidate supplies an upper bound on the minimum loss. Whether the minimum over all pure states is zero remains undetermined by this work. [LeftToSolve problem](https://lefttosolve.com/p/OpenQuantumProblem35.oqp_35) · [English and Korean research note](PROGRESS.md)

## 그림으로 보는 문제의 의미

![물음표가 붙은 8입자 목표와, 존재가 알려진 4입자·6입자 AME를 나란히 놓은 개념도](figures/ame-concept.png)

구슬 하나가 입자 하나다. $\mathrm{AME}(n,d)$에서 $n$은 입자 수, $d$는 각 입자가 가질 수 있는 서로 직교하는 기저 상태의 수다. 흰 선은 입자를 반으로 나누는 방법 **한 가지**를 보여 준다. 연구에서 검사하는 분할에는 원에서 서로 떨어진 구슬을 한쪽으로 고르는 경우도 포함된다. 리본은 전체 상태를 표현하기 위한 그림이다.

**오른쪽 원의 질문은 이렇다.** 4준위 입자 8개가 하나의 순수 상태에 있을 때, 어느 4개를 골라도 그 네 입자에서 가능한 256개의 직교 결과가 어떤 측정 기저에서든 똑같은 확률로 나올 수 있을까? 그렇다면 선택한 네 입자의 축약 상태는 $I_{256}/256$이다. 전체는 순수한데 절반만 보면 완전히 혼합돼 있다는 점이 최대 얽힘의 의미다. 작은 사례에서 같은 조건은 AME(4,3)의 3개 균형 분할, AME(6,2)의 10개 균형 분할에서 성립한다. [원 문제와 정의](https://oqp.iqoqi.oeaw.ac.at/existence-of-absolutely-maximally-entangled-pure-states)

### 2차원·3차원·4차원 좌표로 본 행의 겹침

![절반의 좌표 격자와 실제 내적 행렬](research/ame84/finite_geometry/coordinate-geometry.png)

왼쪽은 두 좌표로 구분하는 9개 행, 가운데는 세 좌표로 구분하는 8개 행이다. 두 예에서 반대편의 상태벡터는 서로 직교한다. 오른쪽 후보의 1247 | 3568 분할에서는 (0,0,0,0), (1,1,0,1), (2,2,0,2), (3,3,0,3) 네 행이 부호를 제외하고 같은 벡터를 준다. 이런 묶음이 64개라서 하나의 네 좌표를 세 좌표로 줄이는 것처럼 슈미트 랭크가 256에서 64로 줄어든다.

이 후보에서 성공한 34개 분할의 **행렬** 조건을 함께 미분했다. 사영공간에서 야코비안의 랭크는 130,950이며 영공간의 120개 방향은 모두 국소 기저 회전이다. 34개를 유지하는 연결 성분 전체에서 마지막 분할의 스펙트럼은 일정하다. 자연스러운 사원 좌표를 사용하는 옥타코드에서도 여덟 코셋 미만은 네 입자의 대각 조건만으로 배제된다. [재현 코드와 기하학적 논증](research/ame84/finite_geometry/REPORT.md)

GF(4) 선형 OA1024와 이진 이차 부호족의 세 지지집합 유형을 전수 검사했다. 이 범위에서 최소 손실은 정확히 3/35다. 별도의 Lean 파일은 각 유형에 해당하는 정수 표를 받아 35개 분할의 손실 분자가 3 이상임을 검사한다. 큰 표 검사는 Lean의 네이티브 컴파일러에 의존하고, 물리적 상태에서 표로 옮기는 단계는 Python으로 검증했다. [계산의 범위](research/ame84/four_copy_and_phases/REPORT.md) · [Lean 보조정리](lean/R2_LinearOA_LowerBound.lean)

## 왜 마지막 분할이 어려운가

입자 (1,5), (2,6), (3,7), (4,8)을 각각 최대 얽힘 쌍으로 준비해 보자. **{1,2,3,4}**를 고르면 각 쌍의 반쪽만 모이므로 그 네 입자는 완전히 혼합된다. 그런데 **{1,2,5,6}**을 고르면 얽힘 쌍 두 개를 통째로 가져온다. 이 네 입자의 상태는 순수하고 바깥의 네 입자와 얽혀 있지 않다. 실제 AME에서는 이 두 선택을 포함한 **35개 선택 모두**에서 최대 혼합을 달성해야 한다. 모든 분할이 같은 65,536개의 복소 진폭을 서로 다르게 배열해 사용하기 때문에, 한 분할에 맞춰 바꾼 위상은 다른 분할에도 영향을 준다.

![두 작은 AME 상태와 8입자 후보의 균형 분할별 통과 수와 축약 고유값](figures/ame-spectra.png)

위쪽 띠에서 초록 한 칸은 완벽한 분할 하나다. 아래쪽은 축약 상태의 고유값을 큰 것부터 늘어놓고 이상적인 값이 높이 1이 되도록 그린 것이다. 왼쪽과 가운데는 어느 분할에서도 수평이다. 오른쪽 주황색은 현재 후보에서 실패한 한 분할이다. **256개가 모두 1/256이어야 하는데 64개에만 1/64씩 있고, 나머지 192개는 0**이다. 이 한 곳에서 전체 손실 $3/35$가 나온다.

이 구조는 정답과의 거리에도 한계를 준다. AME(8,4)가 존재한다면 현재 후보와의 충실도(두 상태 내적 절댓값의 제곱)는 **최대 25%**다. 결함 분할의 스펙트럼을 완전히 고치고 이 25%를 달성하는 부호 배열 24가지를 실제로 구성했다. 그중 전체 손실이 가장 낮은 배열에서도 완벽한 분할은 31개, 손실은 $12/35$였다. [거리 한계의 짧은 증명과 24개 수리 결과](figures/README.md)

## 무엇을 측정했나

각 분할에서 한쪽 네 입자의 축약 밀도행렬을 $\rho_A$라 하자. $\mathcal C$는 1번 입자가 포함된 크기 4의 부분집합 35개다. 순수 상태에서 양쪽의 슈미트 고유값이 같으므로 각 분할을 한 번씩 센다.

$$
L(\psi)=\frac1{35}\sum_{A\in\mathcal C}\left(256\,\mathrm{Tr}(\rho_A^2)-1\right).
$$

각 항은 0 이상이며 $\rho_A=I_{256}/256$일 때만 0이다. 모든 분할이 이 조건을 만족하면 $L=0$이고 AME(8,4)다.

| 이 프로젝트에서 계산한 후보 | 최대 얽힘 분할 | 나머지 분할의 슈미트 랭크 | 정확한 손실 |
|---|---:|---|---:|
| GF(4) 가중 그래프 | 34/35 | 1개에서 16 | 15/35 |
| 입자마다 두 큐비트를 묶은 그래프 | 27/35 | 8개에서 각각 128 | 8/35 |
| OA1024 이차 부호 후보 | 34/35 | 1개에서 64 | **3/35** |

새 후보의 유일한 결함은 **{1,2,4,7} ∣ {3,5,6,8}** 분할에 있다. 그 축약 상태의 고유값은 $1/64$가 64개, 0이 192개다. 이 분할만 $256/64-1=3$을 기여한다. 초기 GF(4) 후보와 새 후보는 모두 34개 분할을 통과하지만, 이처럼 남은 분할의 스펙트럼에 따라 손실이 달라진다. [분할별 정수 검산](research/ame84/oa1024/phase_recombination/direct-marginals.json)

## 후보 벡터와 재현

저장소 루트에서 다음 명령을 실행한다. 독립 검산에는 Python 3과 NumPy만 필요하다. 공개 시 Python 3.14.4와 NumPy 2.3.5에서 검사했다.

```sh
python3 verify_candidate.py
```

검산기는 이전 그래프의 인접행렬에서 진폭을 다시 만들고, 새 후보의 두 표현을 각각 읽는다. 각 분할에서 정수 계수행렬 $M$의 그람 행렬 $G=MM^T$를 계산한다. 최대 혼합 여부와 $G^2=kG$를 검사해 랭크와 순도를 정확히 구한다. 예상 출력은 다음과 같다.

```text
Earlier graph: 27/35 ideal cuts, loss = 8/35
New candidate (sparse and graph): 34/35 ideal cuts, loss = 3/35
Cut 1247 | 3568: 64 eigenvalues of 1/64 and 192 zeros
Relative decrease in loss = 5/8
```

| 표현 | 정규화와 기저 순서 |
|---|---|
| [graph-signs.npy](research/ame84/oa1024/phase_recombination/graph-signs.npy) | 전체 65,536개의 부호를 256으로 나눈다. NumPy의 기본 C 순서로 축 크기를 각각 4로 두면 여덟 입자의 진폭이 된다. |
| [support.npy](research/ame84/oa1024/support.npy)와 [quadratic-signs.npy](research/ame84/oa1024/phase_recombination/quadratic-signs.npy) | 지지집합을 앞 5개 좌표의 사전순으로 정렬하고 이에 대응하는 부호를 32로 나눈다. 나머지 진폭은 0이다. 이 표현은 위 그래프 표현과 국소 기저 변환으로 연결된다. |

## 중간 과정과 확인한 범위

| 단계 | 결과와 재현 자료 |
|---|---|
| 초기 그래프와 결함 수리 | GF(4) 후보의 단일·이중 간선 변경을 조사했다. 한 수리 후보와 원래 상태의 복소 선형결합에 대해 손실의 정확한 식을 얻었다. [초기 탐색](research/ame84/README.md) · [수리 과정과 식](research/ame84/repair34/REPORT.md) |
| 편광·스핀·연속 최적화 | 국소 기저 회전은 각 분할의 순도를 보존한다. 스핀 교환, 세 입자 위상, 전체 진폭 최적화와 극분해 투영을 비교했다. [이전 그래프](research/ame84/polarization/REPORT.md) · [전체 진폭](research/ame84/expanded/REPORT.md) · [Douglas–Rachford](research/ame84/douglas_rachford/REPORT.md) · [순차 투영](research/ame84/cyclic_projection/REPORT.md) |
| 필요조건과 Lean | 가정된 AME 주변 순도로부터 중량 열거자와 그림자 부등식을 정확히 검사했다. 이 조건들은 (8,4)에서 모순을 주지 않는다. $3/128$은 이진 유리수다. Lean 자료에는 국소 순도와 조건부 SOS 보조정리가 있다. AME용 SOS 인증서는 아직 없다. [계산 결과](research/ame84/bounds/REPORT.md) · [LocalPurity.lean](research/ame84/expanded/LocalPurity.lean) · [SOSCertificate.lean](research/ame84/bounds/SOSCertificate.lean) |
| OA1024와 이차 부호 | GF(4) 선형 부호의 1,024개 단어를 사용했다. 이 특정 지지집합에서 이진 이차 부호를 대수적으로 분류한 결과, 이 부호족의 최저 손실은 3/35다. [지지집합](research/ame84/oa1024/REPORT.md) · [이차 부호 탐색 코드](research/ame84/oa1024/phase_recombination/quadratic.py) |
| 간섭과 곡률 | 희소 후보의 결함 분할은 4×4 랭크 1 블록 64개로 구성된다. 입자를 1부터 세어 $i^{x_2x_3}$을 곱하면 같은 지지집합 위에서 이 분할이 최대 혼합으로 복구된다. 이때 통과하는 분할은 총 22개, 전체 손실은 19/70이다. 그래프 기저에서 계산한 헤시안은 130,950개의 양의 방향과 국소 유니터리 회전에 해당하는 120개의 영방향을 갖는다. 따라서 3/35는 이 궤도를 제외한 엄밀한 국소 최솟값이다. [유도와 간섭 실험](research/ame84/oa1024/phase_recombination/REPORT.md) · [곡률 결과](research/ame84/oa1024/phase_recombination/curvature.json) |
| 위상과 지지집합의 배제 조건 | 원래 OA에서 모든 4입자 대각 조건은 단어마다 같은 확률을 강제한다. 세제곱근 위상만 쓰면 서로 다른 두 행의 내적에 들어가는 네 단위근의 합을 0으로 만들 수 없다. 또한 표본 시프트 500회 중 원래 OA와 서로소인 382건을 검사했다. 그중 319건에서는 두 행 또는 두 열이 한 자리에서만 겹쳐, 합집합의 2,048개 진폭을 모두 비영으로 유지하는 AME를 만들 수 없다. [표본과 증명](research/ame84/oa1024/shift_audit/REPORT.md) · [좌표로 확인하는 예](research/ame84/oa1024/shift_audit/witness.json) |

전체 유한 계산과 수치 실험의 원본 코드·배열·결과는 각 보고서와 같은 폴더에 있다. 일부 탐색 스크립트는 출력 파일을 다시 쓴다. 새 폴더에서 주요 결과를 재생성하려면 다음과 같이 실행한다. 이 명령은 Python과 NumPy로 이차 부호 탐색, 국소 기저 변환, 두 갈래 간섭의 정수 비용, 곡률 계산을 순서대로 수행한다. 추가 연속 최적화에는 SciPy, 광학 위상의 다항식 검사에는 SymPy, 시프트 이산 탐색에는 Numba가 쓰인다.

```sh
oa=research/ame84/oa1024
out=$(mktemp -d)
python3 "$oa/phase_recombination/quadratic.py" "$oa" "$out"
python3 "$oa/phase_recombination/interferometer.py" "$oa" "$out"
python3 "$oa/phase_recombination/curvature.py" "$oa" "$out"
```

## 양자정보에서의 의미

정확한 AME 텐서는 양자 비밀분산과 홀로그래픽 오류정정 모형의 구성 요소로 쓰인다. 여기서 확인한 것은 한 후보의 정확한 스펙트럼과 제한된 후보족의 배제 결과다. AME(8,4)의 존재성, 최적 손실의 전역 하한, 실제 장치의 오류정정 성능은 이 계산으로 결정되지 않는다. [Helwig & Cui, AME states](https://arxiv.org/abs/1306.2536) · [Pastawski 외, holographic quantum error-correcting codes](https://arxiv.org/abs/1503.06237)

연구 기록과 검산 코드는 AI의 도움을 받아 작성했다. 단계별 보고서는 각 실험을 마친 당시의 기록이다.

## 이축 질서 변수와 두 입자 회로

이축 액정에서 착안해 34개 정상 분할의 오차와 결함 분할의 오차를 따로 추적했다. 원래 후보에서 정상 분할의 **축약행렬 34개를 동시에 보존하는 접방향은 120개**이며 모두 국소 기저 회전이다. 두 개의 비가환 Pauli 결합을 유한한 각도로 적용하는 경우도 검사했다. 결함 분할을 가로지르고 한 입자에서 겹치는 두 결합의 순서 있는 **2,592,000쌍**에서, 임의의 두 연속 각도를 허용한 최저 손실은 **3/35**였다. [계산과 증명](research/ame84/BIAXIAL.md) · [정수 열거 결과](research/ame84/biaxial-pairs.json)

더 넓은 탐색은 5개 층의 일반 2입자 유니터리 게이트 20개를 사용한다. 유한 깊이의 이 회로는 전체 상태 공간의 일부를 매개화한다. PyTorch가 설치된 환경에서 아래 명령으로 실행할 수 있다. 기본값은 기존 그래프에서 시작하는 8회, 곱상태에서 시작하는 4회다. 매회 Adam 800단계와 L-BFGS 최대 250회 반복을 사용한다. 낮아진 후보의 점수는 전체 35개 분할의 특이값으로 재검산한다. 실행 결과는 새 출력 폴더에 저장한다. [회로 코드](research/ame84/search_ame84_unitary_circuit.py)

```sh
python3 research/ame84/search_ame84_unitary_circuit.py --output-dir /path/to/new-run
```

RTX 5060 Laptop GPU에서 기본 설정의 12회를 모두 마쳤다. 유한 회전을 가한 그래프 초기값 8회의 최저 측정 손실은 0.85700230, 곱상태 초기값 4회에서는 0.87268181였다. 출발 전의 정확한 후보를 포함한 이 프로젝트의 최저 손실은 **3/35**다. [12회 실행 기록](research/ame84/unitary-circuit-run.json) · [실행 당시 코드](https://github.com/waterfirst/Open-Quantum-Problem-35/blob/f55b0a4798e86c88c1132643043ed0c2da878000/research/ame84/search_ame84_unitary_circuit.py)

작은 대조 실험에서는 알려진 AME(4,3)와 AME(6,2)에 두 입자 회전을 가해 일부러 얽힘을 흐트러뜨린 뒤 한 게이트를 다시 최적화했다. 두 경우 모두 복구 손실이 $10^{-13}$ 아래였다. 이 대조 실험은 알려진 상태의 근방에서 최적화와 손실 계산을 검사한다. [대조 실험 코드](research/ame84/unitary_controls.py) · [실측값](research/ame84/unitary-controls.json)

소수점 아래의 작은 손실은 수치 근사를 뜻한다. AME(8,4)에서 존재를 보이려면 35개 분할의 행렬 등식을 정확히 증명하거나, 손실 0의 상태가 존재함을 다른 엄밀한 방법으로 보여야 한다. 두 게이트족의 연속 각도 하한에 사용한 일반 보간 보조정리는 Lean 4.33.1에서 별도로 검사했다. [Lean 보조정리와 검산 범위](research/ame84/BIAXIAL.md#lean-scope)

## 구형 클라드니 도형과 마지막 분할

![구형 공동의 내부 마디면과 네 준위의 정사면체 배치](research/ame84/spherical_nodes/spherical-nodes.png)

여덟 입자의 네 준위를 각각 구 위의 정사면체 꼭짓점에 놓았다. 두 방향의 내적만으로 진폭을 정하면 모든 입자에서 두 준위를 함께 맞바꾸는 대칭이 생긴다. 이 대칭과 AME 조건을 동시에 가정하면 측정 확률 한 개가 −13/2048이 되어 이 후보족을 배제할 수 있다.

세 방향의 부호 있는 부피를 위상에 넣었을 때는 입자 1·4·8에서 1247 분할을 정확히 고쳤다. 다른 두 분할이 깨져 전체 손실은 6/35였고, 이 상태는 기존 평면 정상파 후보와 국소 기저 부호만 달랐다. 이 프로젝트의 최저 손실은 3/35다. [구형 증명·코드·회전 모형](research/ame84/spherical_nodes/REPORT.md) · [평면 정상파 실험](research/ame84/standing_modes/REPORT.md) · [35개 분할의 정확 계산](research/ame84/spherical_nodes/results.json)
