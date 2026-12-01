# Open Quantum Problem 35 · AME(8,4)

**[▶ 시뮬레이터 실행](https://waterfirst.github.io/Open-Quantum-Problem-35/simulator/?lang=ko&play=1) · [Launch simulator](https://waterfirst.github.io/Open-Quantum-Problem-35/simulator/?lang=en&play=1)**

[한국어](#한국어) · [English](#english)

## 한국어

8개의 4준위 입자를 네 개씩 나누는 35가지 방법 중 **34가지에서 최대 얽힘을 정확히 만족하는 상태**를 공개한다. 이 상태의 정규화 평균 순도 손실은 **3/35 ≈ 0.08571429**다. 같은 손실 함수로 확인한 이 프로젝트의 종전 최저값은 **8/35 ≈ 0.22857143**이었으므로 상대 감소율은 **62.5%**다. 아래 수치는 공개한 진폭에서 정수 연산으로 재현할 수 있다.

이 후보로 전체 순수 상태에서의 최저 손실에 상한이 생겼다. 현재 확인한 범위는 $0 \le L_{\min} \le 3/35$다. 최솟값이 0인지는 열려 있다. [LeftToSolve 문제](https://lefttosolve.com/p/OpenQuantumProblem35.oqp_35) · [한국어·영어 연구 노트](PROGRESS.md)

### 8입자에서 출발해 19·21·23입자로

[얽힘 시뮬레이터 열기](https://waterfirst.github.io/Open-Quantum-Problem-35/simulator/?lang=ko). 8입자를 고르고 **1247**을 누르면 그래프 후보는 256차원 중 64차원을 차지한다. 같은 분할에서 **디랙 구성**으로 바꾸면 256차원을 모두 채운다. **1456**을 누르면 그 수리의 비용이 보인다. 입자를 선택하면 원 중앙에 해당 부분계의 손실률이 즉시 표시된다. 손실률은 최대혼합 순도 대비 초과 백분율 $100(d^{|A|}\mathrm{Tr}(\rho_A^2)-1)$이며, 1247의 그래프 후보는 300%다. **재생**을 누르면 0°부터 180°까지 분할 손실이 어떻게 변하는지 볼 수 있다. 90°에서는 11개 분할만 최대혼합이며 평균 손실은 정확히 18/35다. [각도별 스펙트럼 증명](research/ame84/dirac/PHASE_PATH.md). 19·21·23입자 탭에서는 QASM 게이트를 한 단계씩 재생하거나 보는 입자를 바꾸며 큐비트 혼합상태의 랭크·순도·엔트로피를 계산하고, 결합 정리가 보장하는 전체 AME의 스펙트럼과 비교할 수 있다.

**최낙초(Nakcho Choi)가 연구 질문과 탐색 방향을 정했다.** 기하학적 접근, 구면 위의 정사면체, 오비탈과 스핀, 이축 네마틱 액정의 정렬, 디랙 행렬의 반교환 관계를 이 문제에 적용해 보자고 제안하고 각 실험을 지시했다. AI가 그 지시를 부호·행렬·목적함수로 옮기고 탐색 코드, 검산과 시각화를 작성했다. 예를 들어 액정에서 착안한 질문은 한 분할의 수리량과 다른 34개 분할의 손실을 따로 재는 계산이 됐다. 기하학적 분석에서는 34개를 동시에 보존하는 국소 변형을 조사했다. 최낙초는 19입자에서 얻은 방법이 다른 입자 수에도 통하는지 후속 검토를 요청하고, 어떤 결과를 연구 기록에 남기고 저자에게 공유할지 결정했다. [기하학적 분석](research/ame84/finite_geometry/REPORT.md) · [액정에서 착안한 실험](research/ame84/BIAXIAL.md) · [디랙 행렬 검산](research/ame84/dirac/tie.py)

8입자에서 익힌 안정화자 검산을 다른 입자 수에도 쓸 수 있었다. 19입자에는 18자리 부호를, 21·23입자에는 별도의 30자리 이차잉여 부호를 사용한다. Pandya의 정리 II.6과 결합하면 각각 **AME(19,262), AME(21,514), AME(23,262)**에서 시작하는 세 무한 계열을 얻는다. 8입자 4준위 상태의 존재 여부, 세 홀수 입자 수에서 가능한 모든 차원의 분류, 결과의 문헌상 최초성은 열려 있다. [증명·생성자·회로](research/ame_odd_coupling/FAMILIES.md)

### 그림으로 보는 문제의 의미

![물음표가 붙은 8입자 목표와, 존재가 알려진 4입자·6입자 AME를 나란히 놓은 개념도](figures/ame-concept.png)

구슬 하나가 입자 하나다. $\mathrm{AME}(n,d)$에서 $n$은 입자 수, $d$는 각 입자가 가질 수 있는 서로 직교하는 기저 상태의 수다. 흰 선은 입자를 반으로 나누는 방법 **한 가지**를 보여 준다. 연구에서 검사하는 분할에는 원에서 서로 떨어진 구슬을 한쪽으로 고르는 경우도 포함된다. 리본은 전체 상태를 표현하기 위한 그림이다.

**오른쪽 원의 질문은 이렇다.** 4준위 입자 8개가 하나의 순수 상태에 있을 때, 어느 4개를 골라도 그 네 입자에서 가능한 256개의 직교 결과가 어떤 측정 기저에서든 똑같은 확률로 나올 수 있을까? 그렇다면 선택한 네 입자의 축약 상태는 $I_{256}/256$이다. 전체는 순수한데 절반만 보면 완전히 혼합돼 있다는 점이 최대 얽힘의 의미다. 작은 사례에서 같은 조건은 AME(4,3)의 3개 균형 분할, AME(6,2)의 10개 균형 분할에서 성립한다. [원 문제와 정의](https://oqp.iqoqi.oeaw.ac.at/existence-of-absolutely-maximally-entangled-pure-states)

#### 2차원·3차원·4차원 좌표로 본 행의 겹침

![절반의 좌표 격자와 실제 내적 행렬](research/ame84/finite_geometry/coordinate-geometry.png)

왼쪽은 두 좌표로 구분하는 9개 행, 가운데는 세 좌표로 구분하는 8개 행이다. 두 예에서 반대편의 상태벡터는 서로 직교한다. 오른쪽 후보의 1247 | 3568 분할에서는 (0,0,0,0), (1,1,0,1), (2,2,0,2), (3,3,0,3) 네 행이 부호를 제외하고 같은 벡터를 준다. 이런 묶음이 64개라서 하나의 네 좌표를 세 좌표로 줄이는 것처럼 슈미트 랭크가 256에서 64로 줄어든다.

이 후보에서 성공한 34개 분할의 **행렬** 조건을 함께 미분했다. 사영공간에서 야코비안의 랭크는 130,950이며 영공간의 120개 방향은 모두 국소 기저 회전이다. 34개를 유지하는 연결 성분 전체에서 마지막 분할의 스펙트럼은 일정하다. 자연스러운 사원 좌표를 사용하는 옥타코드에서도 여덟 코셋 미만은 네 입자의 대각 조건만으로 배제된다. [재현 코드와 기하학적 논증](research/ame84/finite_geometry/REPORT.md)

GF(4) 선형 OA1024와 이진 이차 부호족의 세 지지집합 유형을 전수 검사했다. 이 범위에서 최소 손실은 정확히 3/35다. 별도의 Lean 파일은 각 유형에 해당하는 정수 표를 받아 35개 분할의 손실 분자가 3 이상임을 검사한다. 큰 표 검사는 Lean의 네이티브 컴파일러에 의존하고, 물리적 상태에서 표로 옮기는 단계는 Python으로 검증했다. [계산의 범위](research/ame84/four_copy_and_phases/REPORT.md) · [Lean 보조정리](lean/R2_LinearOA_LowerBound.lean)

### 구형 클라드니 도형과 마지막 분할

한 분할을 고치면 다른 34개에도 같은 진폭 변화가 적용된다. 아래 그림은 그 영향을 실제 분할 점수로 보여 준다. 표의 **1247**은 입자 {1,2,4,7}과 나머지 {3,5,6,8} 사이의 분할을 뜻한다. 각 분할의 점수는 완벽한 최대 얽힘에서 0이고, 전체 손실은 35개 점수의 평균이다.

![정사면체 위상의 원리와 연속 손실 곡선. 위상각 π에서 1247은 3에서 0으로, 1256과 1345는 각각 0에서 3으로 변하고 나머지 32개는 두 끝점에서 0이다.](research/ame84/spherical_nodes/spherical-cut-repair.png)

구형 공동에서 서로 직교하는 세 쌍극자 정상파를 같은 반지름에서 읽으면, 각 점의 방향을 세 성분으로 얻는다. 한 입자의 네 준위를 구 위의 정사면체 꼭짓점 네 곳에 놓았다. 두 방향의 내적만 쓰면 서로 다른 꼭짓점은 모두 −1/3로 보여서 준위 이름을 함께 바꾸어도 진폭이 같다. 이 대칭과 AME 조건을 함께 가정하면 한 측정 확률이 −13/2048이 된다. 따라서 내적만으로 진폭을 정하는 후보족에서는 정확한 AME가 불가능하다. [구형 마디면 그림](research/ame84/spherical_nodes/spherical-nodes.png) · [배제 증명과 회전 모형](research/ame84/spherical_nodes/REPORT.md)

기존 후보의 진폭에 세 방향의 부호 있는 부피 D로 정한 위상 $e^{i\theta D}$를 곱했다. 세 입자 조합 56개를 하나씩 선택해 모든 연속 각도를 검사했다. 21개 조합에서 1247을 복구했고 가장 낮은 복구 손실은 **6/35**였다. 그림의 입자 1·4·8 조합에서는 1256과 1345가 새로 깨졌다. 이 복구 상태는 평면 정상파 실험의 후보와 국소 기저 부호만 달랐다. [35개 점수와 다항식](research/ame84/spherical_nodes/results.json) · [그림 생성 코드](research/ame84/spherical_nodes/plot_cut_repair.py) · [평면 실험](research/ame84/standing_modes/REPORT.md)

<details>
<summary>구형 공동 내부의 마디면 그림</summary>

![구형 공동의 내부 마디 구면과 평면·이중 원뿔, 그리고 정사면체 표본](research/ame84/spherical_nodes/spherical-nodes.png)

</details>

### 디랙의 반교환 행렬로 네 상태 섞기

디랙이 사용한 반교환 관계를 적용하면 네 행렬을 더한 뒤 제곱할 때 교차항이 상쇄된다. 이 원리로 기존 후보와 같은 노름을 유지하면서 네 갈래 진폭을 섞었다. 각 분할에서는 진폭을 256×256 행렬 M으로 재배열했다. M과 그 켤레전치를 대각선 밖에 배치하고 16을 곱한 디랙형 행렬의 제곱이 항등행렬인지 검사했다. [디랙의 원 논문](https://doi.org/10.1098/rspa.1928.0023)

![디랙 반교환 행렬 네 개를 섞어 1247 분할의 랭크를 64에서 256으로 복구했다. 결함은 1456 하나로 옮겨갔고 35개 분할의 평균 손실은 정확히 3/35다.](research/ame84/dirac/dirac-cut-scores.png)

**디랙 방식의 정확한 최저 기록은 3/35다.** 처음에는 네 갈래의 간섭항이 서로 다른 위치에 나타나게 했다. 1247의 슈미트 랭크는 64에서 256으로 올라갔지만 18개 분할에 손실이 생겨 전체는 23/70이었다. 다음에는 두 쌍의 간섭항이 같은 위치에서 만나 상쇄되도록 네 행렬을 새로 골랐다. 그 결과 **1247을 고치면서 34개 분할의 최대 얽힘을 유지**했다. 결함은 **1456 | 2378** 한 곳으로 옮겨갔다. 이진 이차 부호 평면 715,795,115개 중 664개가 3/35를 달성했고, 그중 14개가 1247을 완전히 고쳤다. [네 행렬과 부호](research/ame84/dirac/tie.json) · [35개 분할 검산 코드](research/ame84/dirac/tie.py) · [14개 평면 목록](research/ame84/dirac/planes.json)

**3/35 미만**을 찾기 위해 이 14개 복구 구성에서 쓰인 43개 진폭 계수를 모두 독립 복소수로 풀고, 1247을 고정하지 않은 채 35개 평균을 최적화했다. 512회 탐색에서 최선 후보를 정수화해 다시 계산한 손실은 정확히 3/35였다. 별도로 최대 64개 갈래의 간섭, 결함 위치가 다른 후보들의 중첩, 65,536개 복소 진폭 전체를 움직이는 탐색도 실시했다. 지금까지 엄격한 개선은 확인하지 못했다. 일반 상태에서 3/35보다 낮은 값이 가능한지는 열려 있다. [탐색 범위와 증명](research/ame84/dirac/REPORT.md) · [43개 계수와 정확한 결과](research/ame84/dirac/mix-repairs.json) · [전체 진폭 실행 기록](research/ame84/dirac/unrestricted.json)

### 이축 네마틱 액정에서 가져온 실험

![세 직교축을 갖는 판 모양 액정, 1247 분할을 가로지르는 두 결합, 원래 후보와 수리 후보의 분할 점수](figures/biaxial-nematic-ame.png)

판 모양 입자가 만드는 이축 네마틱 상에서는 길이·폭·두께 방향이 함께 정렬된다. 그림의 양쪽 화살촉은 한 축의 두 끝이 동등함을 뜻한다. 여기서 얻은 아이디어는 한 분할의 수리 효과와 나머지 분할에 드는 비용을 따로 측정하는 것이다. 물리적 액정 시료의 측정값은 이 계산에 들어가지 않는다. [판 모양 입자의 이축 액정 실험](https://doi.org/10.1103/PhysRevLett.103.258301)

이축 액정에서 착안해 34개 정상 분할의 오차와 결함 분할의 오차를 따로 추적했다. 원래 후보에서 정상 분할의 **축약행렬 34개를 동시에 보존하는 접방향은 120개**이며 모두 국소 기저 회전이다. 두 개의 비가환 Pauli 결합을 유한한 각도로 적용하는 경우도 검사했다. 결함 분할을 가로지르고 한 입자에서 겹치는 두 결합의 순서 있는 **2,592,000쌍**에서, 임의의 두 연속 각도를 허용한 최저 손실은 **3/35**였다. [계산과 증명](research/ame84/BIAXIAL.md) · [정수 열거 결과](research/ame84/biaxial-pairs.json)

그림에서 가로축 $x$는 1247의 점수, 세로축 $y$는 다른 34개 점수의 합이다. 원래 후보는 $(3,0)$이다. 1·5번과 2·5번을 잇는 두 결합의 한 설정에서는 $(1,10)$이 되어 손실이 $11/35$로 올랐다. 디랙 구성은 $(0,3)$에 도달했다. 엄격한 개선은 초록색 삼각형 $x+y<3$에 들어갈 때 일어난다. 회색 점은 두 결합의 각도와 순서를 바꾼 50개 설정을 나타낸다. [그림을 만든 코드](figures/plot_biaxial.py) · [50개 설정의 점수](research/ame84/biaxial-gates.json)

### 오비탈·전자 스핀·파울리 배타 원리

![왼쪽에는 s, p, d 오비탈의 각도별 진폭을, 오른쪽에는 전체 스핀별 손실 하한과 3/35 기준선을 그렸다.](figures/orbital-spin.png)

여덟 자리에 전자를 하나씩 두고 각 자리에서 두 오비탈과 두 스핀 방향을 사용하면 네 준위가 된다. 두 오비탈은 $s,p_z$ 또는 $s,d_{z^2}$로 골랐다. 그림의 반지름은 각도에 따른 진폭의 절댓값이고 색은 부호다. 파울리 배타 원리는 같은 스핀 오비탈의 이중 점유를 금지한다. 이 모형은 자리마다 전자 하나를 두므로 임의의 여덟 자리 상태를 페르미온 생성 연산자로 표현할 수 있다. 네 자리의 최대 얽힘은 별도로 충족해야 한다. [오비탈의 구면조화함수](https://dlmf.nist.gov/14.30)

**전체 전자 스핀 $S$를 한 값으로 고정하면 이 모형에서 손실 0은 불가능하다.** AME라면 임의의 네 자리에서 스핀만 남겨도 완전 혼합이다. 따라서 $C=\mathbf S_{\rm tot}^2$의 평균과 제곱 평균은 각각 6과 57이어야 한다($\hbar=1$). $C$의 분산은 $57-6^2=21$인데, 전체 스핀이 확정된 상태의 분산은 0이다. 스핀 합성과 정수 투영행렬의 부분 대각합으로 다음 하한도 독립 검산했다. [유도와 적용 범위](research/ame84/orbital_spin/REPORT.md) · [정수 검산](research/ame84/orbital_spin/spin_bounds.py) · [검산값](research/ame84/orbital_spin/spin-bounds.json)

| 고정한 전체 스핀 $S$ | 0 | 1 | 2 | 3 | 4 |
|---|---:|---:|---:|---:|---:|
| $L$의 이론 하한 | 99/245 | 41/245 | **1/125** | 13/35 | 11/5 |

고정 스핀 후보 중 $3/35$ 미만의 가능성을 이 하한이 열어 두는 경우는 $S=2$뿐이다. **$1/125$를 달성한 상태는 이번에 찾지 못했다.** 별도로 여덟 자리를 정육면체 꼭짓점에 두고 두 자리의 오비탈 방향과 스핀에 따라 위상을 바꿨다. 두 오비탈 조합과 세 축에서 384개 이산 설정을 정수 검산한 최저값은 $3/35$였다. 연속 각도 최적화 24회에서도 35개 분할을 다시 계산해 보니 엄격한 개선은 확인되지 않았다. 이 위상 실험에서는 전체 스핀을 고정하지 않았다. [위상 탐색 코드](research/ame84/orbital_spin/orbital_phases.py) · [24회 실행 결과](research/ame84/orbital_spin/orbital-phases.json)

### 네 개의 7입자 상태를 합칠 때 생기는 간섭

1번 입자의 값을 계산 기저에서 고정하면 공개 후보는 네 개의 AME(7,4)로 나뉜다. 각 상태의 35개 세 입자 축약행렬은 모두 $I_{64}/64$다. 그런데 2·4·7번 입자에서는 서로 다른 두 상태 사이의 비대각 블록 12개가 남고, 각 블록의 제곱 노름은 $1/64$다. 이 12개가 전체 손실 $3/35$를 설명한다. 보내온 검산 ZIP을 실행해 결과 JSON 전체가 일치함을 확인했고, 공개 진폭에서 행렬곱으로 독립 검산했다. [검산 코드](research/ame84/erasure_subspaces/frames.py) · [35개 분할 결과](research/ame84/erasure_subspaces/frames.json)

이 8입자 후보로 논리적 4준위 상태 하나를 일곱 물리적 4준위 입자에 부호화할 수 있다. 잃은 자리를 아는 소거 모형에서는 어느 두 자리를 잃어도 복구하고, 세 자리 소거 35가지 중 34가지에서도 임의의 입력을 정확히 복구한다. 1번을 기준 입자로 잡으면 예외는 {2,4,7}이다. 이 세 자리와 기준 입자 사이의 양자 상호정보량은 정확히 2비트다. 나머지 34가지에서는 0이다. 여덟 가지 기준 입자 선택 모두에서 정수 연산으로 확인했다. [소거 조합별 검산](research/ame84/erasure_subspaces/erasure-code.json) · [검산 코드](research/ame84/erasure_subspaces/erasure_code.py)

비교할 수 있는 선행 정리가 있다. 8큐비트 순수 상태에서는 네 자리 축약 70개 중 최대 56개, 즉 35개 분할 중 최대 28개가 완벽할 수 있다. 독립적인 8큐비트 상태 두 개를 자리별로 묶으면, 두 층이 모두 완벽한 분할만 완벽하게 남는다. 따라서 그런 곱 구성은 각 자리에서 임의의 기저 변환까지 허용해도 최대 28개다. 공개 후보의 34개는 이 상한을 넘는다. [8큐비트 극값 정리](https://doi.org/10.1103/PhysRevA.111.052410)

**네 상태 중 하나만 바꿔서는 기록을 깰 수 없다.** 공개 후보에서 7입자 상태 하나를 고정하고, 상대 상태는 16,384차원의 임의의 복소 벡터로 허용했다. 35개 세 입자 부분계에서 두 상태 사이에 남는 간섭의 합에는 양의 하한이 있다. 원래 상태 셋을 유지하면 여섯 쌍 모두에 이 하한이 적용되어, 네 번째 상태와 네 상태의 가중치를 자유롭게 바꿔도 $L\ge3/35$다. 같은 하한을 7입자 AME를 유지하는 2,226개 연속 중첩족에서도 검산했다. [하한의 유도와 적용 범위](research/ame84/erasure_subspaces/REPORT.md) · [연속 각도 검산](research/ame84/erasure_subspaces/sheet-arcs.json)

네 상태가 이루는 부분공간 자체를 바꾼 4,193,280개 설정도 정확히 검사했다. 최저 손실은 $3/35$였다. 1247의 비대각 항을 12개에서 4개로 줄인 최선의 설정은 이 분할의 점수를 3에서 1로 낮췄지만, 다른 네 분할에 1씩 생겨 전체는 $5/35$였다. 두 그래프에서 부분공간을 연속적으로 바꾼 72회와 1247에 더 높은 가중치를 준 27회에서도 엄격한 개선은 없었다. [이산 설정과 정수 검산](research/ame84/erasure_subspaces/paired-labels.json) · [연속 최적화 기록](research/ame84/erasure_subspaces/search.json)

오비탈·스핀 표현에서 정확한 AME는 전체 스핀을 최소 세 값에 걸쳐 가져야 하고 $1/8\le p(S=2)\le3/4$여야 한다. 공개 후보는 이미 $p(S=2)=25/64$이고 두 스핀 모멘트도 정확히 6과 57이다. 따라서 스핀만으로는 이 후보를 정답과 구별할 수 없다. 수치 후보에는 모멘트 편차로 정한 손실 하한을 쓰고, 마지막 판정은 35개 분할의 대각·비대각 오차를 함께 계산해 내렸다. [정확한 스핀 분포](research/ame84/erasure_subspaces/spin-moments.json)

### 여러 7입자 상태를 동시에 바꾼 경우

네 원래 그래프 레이블 각각에 짝을 독립적으로 골랐다. 원래 네 레이블 밖의 짝을 섞을 때 두 성분의 크기를 같게 두고, 상대 위상과 네 상태의 가중치를 자유롭게 허용했다. 가능한 짝 선택 $2^{56}$개를 모두 포함하는 이 계열의 최저 손실은 정확히 $3/35$다. 이전 1247 복구를 포함하는 16개 레이블 공간 2,047개에서는 **모든 복소 진폭**을 허용해도 최솟값이 같다. 그중 1,003개는 유리수 인증서를 정수 연산으로 검산했다. [증명과 탐색 범위](research/ame84/affine_eight/REPORT.md) · [인증서](research/ame84/affine_eight/rank-four-lp.json)

다른 순환 그래프에서 네 상태 사이의 여섯 쌍 모두에 대해 35개 세 입자 부분계의 간섭을 정확히 없앴다. 이번 후보에서는 1247이 복구되고 1236, 1468, 1567의 랭크가 각각 128이라 손실은 다시 $3/35$다. 같은 부등식을 지지집합 제한 없이 적용하면 손실 0인 유리수 모멘트 해가 있다. 실제 순수 상태가 이 모멘트를 실현하는지는 열려 있다. [상태 벡터](research/ame84/affine_eight/circulant-optimum.npz) · [분할별 결과](research/ame84/affine_eight/results.json) · [유리수 검산](research/ame84/affine_eight/unrestricted_relaxation.py)

### 다른 입자 수에서 얻은 존재 규칙

19개 입자에서는 **홀수 소수 거듭제곱 $q\ge128$마다 AME$(19,2q)$**를 구성할 수 있다. 첫 예는 $q=131$인 AME(19,262)다. 공개된 18자리 부호에 한 큐비트를 붙여 얻은 128개 기저 상태를 유한체 다항식과 짝지었다. 19개 중 어느 9개를 골라도 나머지 10개의 값이 다항식을 결정해 서로 다른 항의 간섭이 사라진다. $q=131$에서 9개 선택과 그 10개 여집합의 행렬식을 각각 92,378번 검사했다. Lean으로 유한체 쪽 부분 추적의 비정규화 행 내적이 같은 행에서 1, 다른 행에서 0임을 증명했다. Pandya의 따름정리 II.2에 19를 대입한 충분조건은 $q\ge131{,}072$다. 같은 논문의 정리 II.6과 부록 B.2의 부호에서 $q\ge128$을 도출했다. 문헌상 최초성과 최적 경계는 미확정이다. 8입자에서는 두 큐비트 층 중 한 층이 모든 4입자 간섭을 없앤다는 가정이 256차원에 277개의 직교 벡터를 요구한다. 이 방식의 실패는 AME(8,4)의 일반 비존재를 뜻하지 않는다. [구성과 증명](research/ame_odd_coupling/REPORT.md) · [Lean 보조정리](research/ame_odd_coupling/PolynomialCut.lean) · [Pandya의 결합 정리와 9입자 분류](https://arxiv.org/html/2611.17216v2)

Pandya는 혼합 위상 구성으로 AME(13,26)의 존재를 보였다. 여섯 자리 축약이 모두 최대혼합인 13큐비트 상태의 순위가 9~13이면 같은 AME(13,26)을 별도의 경로로 구성할 수 있다. 그런 상태의 지지공간을 포함하는 안정화자 공간은 최소 64차원이어야 함을 보였다. 64차원 공간 네 곳에서 순위 13을 탐색한 여덟 번의 최저 평균 순도 손실은 0.00145994였다. 1,716개 축약행렬을 직접 검산했다. 19큐비트에서는 Pandya의 순위 부등식으로 아홉 자리 최대혼합 상태의 최소 순위에 대해 **19 이상, 128 이하**를 얻었다. 순위 18의 모순과 순위 19의 LP 가능점은 유리수로 검산했다. [13큐비트 증명과 검색](research/ame_odd_coupling/THIRTEEN.md) · [19큐비트 인증서](research/ame_odd_coupling/rank19-lp.json)

### 왜 3/35 미만이 어려운가

입자 (1,5), (2,6), (3,7), (4,8)을 각각 최대 얽힘 쌍으로 준비해 보자. **{1,2,3,4}**를 고르면 각 쌍의 반쪽만 모이므로 그 네 입자는 완전히 혼합된다. 그런데 **{1,2,5,6}**을 고르면 얽힘 쌍 두 개를 통째로 가져온다. 이 네 입자의 상태는 순수하고 바깥의 네 입자와 얽혀 있지 않다. 실제 AME에서는 이 두 선택을 포함한 **35개 선택 모두**에서 최대 혼합을 달성해야 한다. 모든 분할이 같은 65,536개의 복소 진폭을 서로 다르게 배열해 사용하기 때문에, 한 분할에 맞춰 바꾼 위상은 다른 분할에도 영향을 준다.

![두 작은 AME 상태와 8입자 후보의 균형 분할별 통과 수와 축약 고유값](figures/ame-spectra.png)

위쪽 띠에서 초록 한 칸은 완벽한 분할 하나다. 아래쪽은 축약 상태의 고유값을 큰 것부터 늘어놓고 이상적인 값이 높이 1이 되도록 그린 것이다. 왼쪽과 가운데는 어느 분할에서도 수평이다. 오른쪽 주황색은 현재 후보에서 실패한 한 분할이다. **256개가 모두 1/256이어야 하는데 64개에만 1/64씩 있고, 나머지 192개는 0**이다. 이 한 곳에서 전체 손실 $3/35$가 나온다.

이 구조는 정답과의 거리에도 한계를 준다. AME(8,4)가 존재한다면 현재 후보와의 충실도(두 상태 내적 절댓값의 제곱)는 **최대 25%**다. 결함 분할의 스펙트럼을 완전히 고치고 이 25%를 달성하는 부호 배열 24가지를 실제로 구성했다. 그중 전체 손실이 가장 낮은 배열에서도 완벽한 분할은 31개, 손실은 $12/35$였다. [거리 한계의 짧은 증명과 24개 수리 결과](figures/README.md)

수치 기록을 깨려면 35개가 모두 완벽할 필요는 없다. 각 분할의 점수 $e_A$가 음수가 될 수 없으므로 **합이 3 미만**이면 된다. 다만 랭크가 $r$인 축약 상태는 $\mathrm{Tr}(\rho_A^2)\ge 1/r$이므로, 개선 후보에서는 **모든 분할의 랭크가 적어도 65**여야 한다. 랭크가 128 이하인 분할도 많아야 두 개다. 그런 분할 세 개만 있어도 점수 합이 이미 3 이상이다.

현재 후보 근처에서는 국소 기저 회전을 제외한 모든 방향으로 손실의 이차 변화가 양수다. 멀리서 한 분할을 완전히 복구해도 다른 분할의 점수가 그만큼 오를 수 있다. 이 두 관찰은 탐색이 멈춘 이유를 설명한다. 전역 하한을 얻으려면 검사한 부호·게이트족 밖의 모든 순수 상태에도 적용되는 부등식이 필요하다.

### 무엇을 측정했나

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

### 후보 벡터와 재현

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

### 중간 과정과 확인한 범위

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

### 양자정보에서의 의미

정확한 AME 텐서는 양자 비밀분산과 홀로그래픽 오류정정 모형의 구성 요소로 쓰인다. 여기서 확인한 것은 한 후보의 정확한 스펙트럼과 제한된 후보족의 배제 결과다. AME(8,4)의 존재성, 최적 손실의 전역 하한, 실제 장치의 오류정정 성능은 이 계산으로 결정되지 않는다. [Helwig & Cui, AME states](https://arxiv.org/abs/1306.2536) · [Pastawski 외, holographic quantum error-correcting codes](https://arxiv.org/abs/1503.06237)

연구 기록과 검산 코드는 AI의 도움을 받아 작성했다. 단계별 보고서는 각 실험을 마친 당시의 기록이다.

### 두 입자 회로의 수치 탐색

더 넓은 탐색은 5개 층의 일반 2입자 유니터리 게이트 20개를 사용한다. 유한 깊이의 이 회로는 전체 상태 공간의 일부를 매개화한다. PyTorch가 설치된 환경에서 아래 명령으로 실행할 수 있다. 기본값은 기존 그래프에서 시작하는 8회, 곱상태에서 시작하는 4회다. 매회 Adam 800단계와 L-BFGS 최대 250회 반복을 사용한다. 낮아진 후보의 점수는 전체 35개 분할의 특이값으로 재검산한다. 실행 결과는 새 출력 폴더에 저장한다. [회로 코드](research/ame84/search_ame84_unitary_circuit.py)

```sh
python3 research/ame84/search_ame84_unitary_circuit.py --output-dir /path/to/new-run
```

RTX 5060 Laptop GPU에서 기본 설정의 12회를 모두 마쳤다. 유한 회전을 가한 그래프 초기값 8회의 최저 측정 손실은 0.85700230, 곱상태 초기값 4회에서는 0.87268181였다. 출발 전의 정확한 후보를 포함한 이 프로젝트의 최저 손실은 **3/35**다. [12회 실행 기록](research/ame84/unitary-circuit-run.json) · [실행 당시 코드](https://github.com/waterfirst/Open-Quantum-Problem-35/blob/f55b0a4798e86c88c1132643043ed0c2da878000/research/ame84/search_ame84_unitary_circuit.py)

작은 대조 실험에서는 알려진 AME(4,3)와 AME(6,2)에 두 입자 회전을 가해 일부러 얽힘을 흐트러뜨린 뒤 한 게이트를 다시 최적화했다. 두 경우 모두 복구 손실이 $10^{-13}$ 아래였다. 이 대조 실험은 알려진 상태의 근방에서 최적화와 손실 계산을 검사한다. [대조 실험 코드](research/ame84/unitary_controls.py) · [실측값](research/ame84/unitary-controls.json)

소수점 아래의 작은 손실은 수치 근사를 뜻한다. AME(8,4)에서 존재를 보이려면 35개 분할의 행렬 등식을 정확히 증명하거나, 손실 0의 상태가 존재함을 다른 엄밀한 방법으로 보여야 한다. 두 게이트족의 연속 각도 하한에 사용한 일반 보간 보조정리는 Lean 4.33.1에서 별도로 검사했다. [Lean 보조정리와 검산 범위](research/ame84/BIAXIAL.md#lean-scope)

## English

### From the eight-party search to three odd-party families

[Open the interactive simulator](https://waterfirst.github.io/Open-Quantum-Problem-35/simulator/?lang=en). On eight parties, compare the graph and Dirac constructions on cuts 1247 and 1456 to see the defect move. The ring shows the selected subset’s excess purity relative to its maximally mixed baseline as a percentage. Cut 1247 starts at 300% on the graph. Press **Play** to follow the continuous phase path. At 90° only 11 cuts remain maximally mixed and the mean loss is exactly 18/35. [All-angle calculation](research/ame84/dirac/PHASE_PATH.md). On 19, 21 and 23 parties, step through the QASM circuit or select a subset to compute its seed spectrum and compare it with the spectrum guaranteed by the AME construction.

**Nakcho Choi directed the investigation.** He proposed testing geometric constructions, including a tetrahedral representation, as well as orbitals, spin, biaxial nematic order and Dirac anticommutation. He directed the experiments and asked whether the 19-party method would extend to other party counts. AI assistance translated these questions into mathematical constraints, implemented searches and checks, and built the visualization. Choi selected the results to document and communicate. For example, the nematic analogy prompted a separate accounting of the repair on one cut and the cost on the other 34. The geometric approach identified which local deformations preserve all 34 good cuts. [Geometry](research/ame84/finite_geometry/REPORT.md) · [Nematic experiment](research/ame84/BIAXIAL.md) · [Dirac construction](research/ame84/dirac/tie.py)

The stabilizer checks developed in the eight-party investigation transfer to other seeds. A length-18 code at 19 parties and a separate length-30 quadratic-residue code at 21 and 23 parties satisfy Pandya’s Theorem II.6. The resulting infinite families start at **AME(19,262), AME(21,514) and AME(23,262)**. AME(8,4), the complete dimension lists for the three odd party counts, and historical priority remain open here. [Derivation, certificates and circuits](research/ame_odd_coupling/FAMILIES.md)


We publish a pure state of eight four-level particles that is **exactly maximally entangled across 34 of the 35 balanced bipartitions**. Its normalized mean purity loss is **3/35 ≈ 0.08571429**. The previous best in this project under the same loss function was **8/35 ≈ 0.22857143**, a relative reduction of **62.5%**. The published amplitudes reproduce these values using integer arithmetic.

The candidate gives an upper bound on the minimum over all pure states. Our results establish $0 \le L_{\min} \le 3/35$. Whether the minimum equals zero remains open in this work. [LeftToSolve problem](https://lefttosolve.com/p/OpenQuantumProblem35.oqp_35) · [Korean and English research note](PROGRESS.md)

### What the diagram asks

![Known four- and six-particle AME states next to the eight-particle target marked with a question mark](figures/ame-concept.png)

Each bead represents one particle. In $\mathrm{AME}(n,d)$, $n$ counts the particles and $d$ counts the mutually orthogonal basis states available to each particle. The white line shows **one** way of dividing the particles in half. The cuts we test also include selections of nonadjacent beads. The ribbons depict the full state schematically.

**The right-hand circle asks a question.** Can eight four-level particles share a pure state in which any four give equal probabilities for all 256 outcomes in every orthonormal measurement basis? If so, their reduced state is $I_{256}/256$. Seeing a completely mixed state on either half of a pure state is what maximal entanglement means here. The smaller examples satisfy the same condition on all three balanced cuts of AME(4,3) and all ten of AME(6,2). [Original problem and definition](https://oqp.iqoqi.oeaw.ac.at/existence-of-absolutely-maximally-entangled-pure-states)

#### Row overlaps in two, three and four coordinates

![Coordinate grids on one half of the system and the corresponding row inner products](research/ame84/finite_geometry/coordinate-geometry.png)

On the left, two coordinates label nine rows. In the middle, three coordinates label eight rows. In both examples the corresponding state vectors on the opposite side are orthogonal. On cut 1247 ∣ 3568 of the candidate on the right, rows (0,0,0,0), (1,1,0,1), (2,2,0,2) and (3,3,0,3) give the same vector up to sign. There are 64 such groups. The Schmidt rank falls from 256 to 64, as if one could label the four-coordinate rows with just three coordinates.

At this candidate we differentiated the **matrix** constraints of all 34 perfect cuts together. In projective space their joint Jacobian has rank 130,950. All 120 directions in its kernel are local basis rotations. The spectrum of the remaining cut is constant on the connected component through this candidate that preserves the 34 perfect cuts. In a separate construction using the octacode with its natural quaternary coordinates, the four-site diagonal conditions alone exclude unions of fewer than eight cosets. [Code and geometric argument](research/ame84/finite_geometry/REPORT.md)

We exhaustively checked the three support types for GF(4)-linear OA1024 and binary quadratic signs. The minimum in that family is exactly 3/35. A separate Lean file checks the integer tables for the three types and verifies that the sum of the 35 cut penalties is at least 3. The large table check uses Lean’s native compiler. Python verifies the step from physical states to tables. [Scope of the computation](research/ame84/four_copy_and_phases/REPORT.md) · [Lean lemma](lean/R2_LinearOA_LowerBound.lean)

### Spherical Chladni patterns and the last cut

Changing an amplitude to repair one cut changes the same amplitude on the other 34 cuts. The figure tracks this effect using the measured cut penalties. **1247** denotes the cut between particles {1,2,4,7} and {3,5,6,8}. Each cut has zero penalty at maximal entanglement. The overall loss is the mean of the 35 penalties.

![Tetrahedral phase and continuous loss curves. At angle π, the penalty on 1247 goes from 3 to 0, and those on 1256 and 1345 each go from 0 to 3. The remaining 32 vanish at both endpoints.](research/ame84/spherical_nodes/spherical-cut-repair.png)

Three orthogonal dipole standing waves sampled at a common radius in a spherical cavity give three directional components at each point. We placed the four levels of a particle at the four vertices of an inscribed regular tetrahedron. Using only pairwise inner products assigns −1/3 to every distinct pair. The amplitudes then remain invariant under simultaneous relabeling of the levels. Combining this symmetry with the AME conditions forces one measurement probability to be −13/2048. This excludes exact AME states in the family whose amplitudes depend only on these inner products. [Spherical nodal surfaces](research/ame84/spherical_nodes/spherical-nodes.png) · [Exclusion proof and rotation model](research/ame84/spherical_nodes/REPORT.md)

We multiplied the candidate amplitudes by $e^{i\theta D}$, where $D$ is the signed volume formed by three directions. We tested all continuous angles for each of the 56 choices of three particles. Of these, 21 repaired cut 1247. The lowest loss at a repair was **6/35**. In the illustrated choice of particles 1, 4 and 8, cuts 1256 and 1345 developed defects. The repaired state differs from the planar standing-wave candidate only by local basis signs. [All 35 scores and polynomials](research/ame84/spherical_nodes/results.json) · [Figure code](research/ame84/spherical_nodes/plot_cut_repair.py) · [Planar experiment](research/ame84/standing_modes/REPORT.md)

<details>
<summary>Nodal surfaces inside the spherical cavity</summary>

![A nodal sphere, planes and a double cone inside the cavity with tetrahedral sample points](research/ame84/spherical_nodes/spherical-nodes.png)

</details>

### Mixing four states with Dirac anticommutation

Anticommutation makes cross terms cancel when the sum of four suitable matrices is squared. We used this idea to mix four amplitude branches while preserving the norm of the original state. At each cut we reshaped the amplitudes into a 256×256 matrix $M$. We put $M$ and its conjugate transpose in the off-diagonal blocks of a Dirac-type matrix, multiplied by 16 and checked whether the square was the identity. [Dirac’s original paper](https://doi.org/10.1098/rspa.1928.0023)

![Four anticommuting generators restore the rank of cut 1247 from 64 to 256. The single defect moves to cut 1456 and the mean loss remains exactly 3/35.](research/ame84/dirac/dirac-cut-scores.png)

**The best exact Dirac result here is 3/35.** Initially the interference terms of the four branches occurred at distinct positions. The Schmidt rank of 1247 rose from 64 to 256, but 18 cuts incurred penalties and the mean loss was 23/70. We then chose four matrices so that two pairs of terms met and canceled. This **repaired 1247 while keeping 34 cuts maximally entangled**. The single defect moved to **1456 ∣ 2378**. Among 715,795,115 binary quadratic-sign planes, 664 attained 3/35 and 14 of those fully repaired 1247. [Four matrices and signs](research/ame84/dirac/tie.json) · [All-cut verifier](research/ame84/dirac/tie.py) · [The 14 planes](research/ame84/dirac/planes.json)

To seek a loss **strictly below 3/35**, we let all 43 amplitude coefficients from the 14 repair constructions vary independently over the complex numbers. We optimized the average of all 35 cuts with 1247 free to vary. After 512 runs, converting the best candidate back to integers gave exactly 3/35. We also tried interference among up to 64 branches, superpositions of candidates with defects at different cuts, and searches over all 65,536 complex amplitudes. We have yet to verify a strict improvement. Values below 3/35 in the unrestricted state space remain possible. [Search scope and proofs](research/ame84/dirac/REPORT.md) · [43 coefficients and exact result](research/ame84/dirac/mix-repairs.json) · [Full-amplitude runs](research/ame84/dirac/unrestricted.json)

### An experiment inspired by biaxial nematic liquid crystals

![Three headless directors of a boardlike particle, two gates crossing cut 1247, and the cut penalties for the original and repaired candidates](figures/biaxial-nematic-ame-en.png)

In a biaxial nematic phase of boardlike particles, the length, width and thickness directions align collectively. The two arrowheads indicate that each director has equivalent ends. This suggested measuring the gain on one cut separately from the cost on the other cuts. The calculation uses no measurements from a physical liquid-crystal sample. [Biaxial liquid-crystal experiment with boardlike particles](https://doi.org/10.1103/PhysRevLett.103.258301)

We tracked the error on the 34 ideal cuts separately from the error on the exceptional cut. At the original candidate, **120 tangent directions preserve the 34 reduced matrices simultaneously**, all of them local basis rotations. We also applied two noncommuting Pauli interactions at finite angles. For all **2,592,000 ordered pairs** of generators crossing the defective cut and sharing one site, the minimum over both continuous angles was exactly **3/35**. [Calculation and proof](research/ame84/BIAXIAL.md) · [Integer enumeration](research/ame84/biaxial-pairs.json)

In the plot, $x$ is the penalty on 1247 and $y$ is the sum on the other 34 cuts. The original candidate is at $(3,0)$. One setting of two interactions on sites 1 and 5 and on sites 2 and 5 reaches $(1,10)$, raising the loss to $11/35$. The Dirac construction reaches $(0,3)$. A strict improvement requires entering the green triangle $x+y<3$. The grey points show 50 settings of gate angles and order. [Figure code](figures/plot_biaxial.py) · [Scores for all 50 settings](research/ame84/biaxial-gates.json)

### Orbitals, electron spin and the Pauli exclusion principle

![Angular amplitudes of s, p and d orbitals on the left, and lower bounds on loss at fixed total spin against the 3/35 benchmark on the right](figures/orbital-spin.png)

Put one electron at each of eight sites and choose two orbitals and two spin projections per site. This gives four levels. We chose either $s,p_z$ or $s,d_{z^2}$. In the figure, radius gives the absolute angular amplitude and color gives its sign. The Pauli exclusion principle forbids double occupation of the same spin orbital. At one electron per site, fermionic creation operators can represent any eight-site state. Maximal entanglement on every four-site subsystem remains a separate condition. [Spherical harmonics of the orbitals](https://dlmf.nist.gov/14.30)

**Fixing the total electron spin $S$ at any single value excludes zero loss in this encoding.** An AME would leave the spins on any four sites completely mixed after their orbitals are traced out. Consequently $C=\mathbf S_{\rm tot}^2$ must have mean 6 and second moment 57 in units with $\hbar=1$. Its variance would be $57-6^2=21$. A fixed-total-spin state has variance zero. Spin addition and an independent partial trace of exact integer projector numerators give the lower bounds below. [Derivation and scope](research/ame84/orbital_spin/REPORT.md) · [Integer check](research/ame84/orbital_spin/spin_bounds.py) · [Exact output](research/ame84/orbital_spin/spin-bounds.json)

| Fixed total spin $S$ | 0 | 1 | 2 | 3 | 4 |
|---|---:|---:|---:|---:|---:|
| Theoretical lower bound on $L$ | 99/245 | 41/245 | **1/125** | 13/35 | 11/5 |

Among the fixed-spin sectors, only $S=2$ has a lower bound that leaves room for $L<3/35$. **We found no state attaining 1/125.** In a separate test, we placed the eight sites at the vertices of a cube and varied joint phases according to orbital direction and spin on each bond. Across two orbital pairs and three Cartesian axes, the lowest of 384 discrete settings checked by integer arithmetic was $3/35$. Recomputing all 35 cuts after 24 continuous-angle optimization runs yielded no verified strict improvement. Total spin was free in this phase experiment. [Phase search](research/ame84/orbital_spin/orbital_phases.py) · [Results for all 24 runs](research/ame84/orbital_spin/orbital-phases.json)

### Interference between four seven-site states

Conditioning the published candidate on site 1 in the computational basis gives four AME(7,4) states. Each has 35 three-site marginals equal to $I_{64}/64$. On sites 2, 4 and 7, however, 12 off-diagonal blocks between distinct states survive, each of squared norm $1/64$. They account for the entire loss of $3/35$. We ran the supplied audit archive, matched its full result JSON and independently checked the matrices from the published amplitudes. [Checker](research/ame84/erasure_subspaces/frames.py) · [All 35 cut results](research/ame84/erasure_subspaces/frames.json)

This eight-party candidate encodes one logical four-level system into seven physical four-level systems. For erasures at known locations it recovers any input exactly after any two losses and for 34 of the 35 three-site loss patterns. With site 1 as the reference, the exception is {2,4,7}. Its quantum mutual information with the reference is exactly two bits, compared with zero for the other 34 triples. Integer arithmetic checked all eight reference choices. [Erasure patterns](research/ame84/erasure_subspaces/erasure-code.json) · [Verification code](research/ame84/erasure_subspaces/erasure_code.py)

For a pure eight-qubit state the maximum is 56 maximally mixed four-site marginals out of 70, or 28 balanced cuts out of 35. Pairing two independent eight-qubit layers site by site makes a cut perfect only where both layers are perfect. This gives at most 28 perfect cuts, even after arbitrary changes of basis within each four-level site. The explicit candidate has 34. [Eight-qubit extremal theorem](https://doi.org/10.1103/PhysRevA.111.052410)

**Replacing just one of the four states cannot beat the record.** We held one seven-site state of the published candidate fixed and allowed its partner to be any normalized vector in the full 16,384-dimensional complex space. The sum of transition-block errors over the 35 three-site subsystems has a positive lower bound. Keeping three of the original states puts this bound on all six pairs, giving $L\ge3/35$ even if the fourth state and all four weights vary freely. We also verified the same bound on 2,226 continuous superposition families that preserve seven-site AME. [Derivation and scope](research/ame84/erasure_subspaces/REPORT.md) · [All-angle check](research/ame84/erasure_subspaces/sheet-arcs.json)

We also tested 4,193,280 settings that change the four-dimensional subspace itself. Their exact minimum was $3/35$. The best setting that cut the number of exceptional cross blocks from 12 to four reduced the penalty on 1247 from 3 to 1. Four other cuts gained a penalty of 1 each, giving an overall loss of $5/35$. Across two graphs, 72 continuous subspace searches and 27 additional runs prioritizing 1247 likewise gave no verified strict improvement. [Discrete settings and integer checks](research/ame84/erasure_subspaces/paired-labels.json) · [Continuous optimization logs](research/ame84/erasure_subspaces/search.json)

In the orbital–spin encoding an exact AME needs weight in at least three total-spin sectors, with $1/8\le p(S=2)\le3/4$. The published candidate already has $p(S=2)=25/64$ and spin moments exactly 6 and 57. These moments cannot distinguish it from a solution. For numerical candidates we used a loss lower bound based on moment deviations and evaluated both diagonal and off-diagonal errors on all 35 cuts for the final test. [Exact spin distribution](research/ame84/erasure_subspaces/spin-moments.json)

### Changing several seven-site states together

We allowed each original graph label an independently chosen partner. The two components of each external pair have equal magnitudes, while the relative phases and four sheet probabilities are arbitrary. The minimum over this family, covering all $2^{56}$ ordered partner choices, is exactly $3/35$. The same minimum holds for **all complex amplitudes** on each of the 2,047 sixteen-label spaces extending the earlier 1247 repair. For 1,003 spaces we verified rational certificates using integer arithmetic. [Proofs and domains](research/ame84/affine_eight/REPORT.md) · [Certificates](research/ame84/affine_eight/rank-four-lp.json)

A different circulant graph cancels the interference for all six sheet pairs on all 35 three-site subsets. It repairs 1247, while 1236, 1468 and 1567 each have rank 128, again giving loss $3/35$. Applying the same inequalities without a support restriction admits an exact rational moment assignment with zero loss. Whether a pure state realizes those moments remains open. [State vector](research/ame84/affine_eight/circulant-optimum.npz) · [Cut scores](research/ame84/affine_eight/results.json) · [Rational check](research/ame84/affine_eight/unrestricted_relaxation.py)

### An existence rule at another party count

At nineteen parties we obtain **AME$(19,2q)$ for every odd prime power $q\ge128$**. The first example is AME(19,262) at $q=131$. Appending a qubit to a published length-18 code gives 128 basis states, which we pair with finite-field polynomials. For any nine parties, the ten complementary evaluations determine the polynomial, eliminating the cross terms. At $q=131$ we checked 92,378 nine-site determinants and 92,378 complementary ten-site determinants. A Lean lemma proves that the unnormalized row inner product for the field factor is one on equal rows and zero otherwise. Pandya’s Corollary II.2 specializes to the sufficient condition $q\ge131{,}072$ at 19 parties. The sharper sufficient condition $q\ge128$ follows from the same paper’s Theorem II.6 and the seed in Appendix B.2. Historical priority and optimality are undetermined. At eight parties, making one qubit layer cancel every four-site transition would require 277 orthogonal vectors in dimension 256. This excludes that construction and leaves the unrestricted AME(8,4) question open. [Construction and proof](research/ame_odd_coupling/REPORT.md) · [Lean lemma](research/ame_odd_coupling/PolynomialCut.lean) · [Pandya’s coupling theorem and nine-party classification](https://arxiv.org/html/2611.17216v2)

Pandya gives a closed-form AME(13,26) state by collective phase cancellation. A six-uniform 13-qubit state of rank 9 through 13 would supply another construction. We show that any stabilizer space containing its support must have dimension at least 64. Eight rank-13 searches in four 64-dimensional spaces reached a best mean purity loss of 0.00145994, checked directly on all 1,716 marginals. On 19 qubits, Pandya’s rank inequalities and the explicit mixture give **19 through 128** as bounds on the minimum rank of a nine-uniform state. Both the contradiction at rank 18 and a feasible LP point at rank 19 have exact rational checks. [Thirteen-qubit proof and search](research/ame_odd_coupling/THIRTEEN.md) · [Nineteen-qubit certificates](research/ame_odd_coupling/rank19-lp.json)

### Why it is hard to go below 3/35

Consider four maximally entangled pairs on sites (1,5), (2,6), (3,7) and (4,8). Selecting **{1,2,3,4}** takes one member of each pair, so its reduced state is completely mixed. Selecting **{1,2,5,6}** takes two entire pairs. The selected four then form a pure state with no entanglement across that cut. An AME must achieve maximal mixing for **all 35 cuts**, including both selections. Each cut uses the same 65,536 amplitudes in a different arrangement. A phase chosen for one cut therefore affects others.

![Perfect balanced cuts and reduced-state spectra for the two known AMEs and the eight-site candidate](figures/ame-spectra.png)

Each green cell at the top marks one perfect cut. The lower plots show reduced-state eigenvalues in descending order, rescaled so that the ideal value is 1. The left and middle cases are flat for every cut. The orange spectrum belongs to the candidate’s defective cut. **All 256 eigenvalues should be 1/256. Instead, 64 equal 1/64 and the other 192 vanish.** This one cut accounts for the entire loss of $3/35$.

The defect also limits the candidate’s overlap with an exact solution. If an AME(8,4) exists, its fidelity with this candidate, the squared absolute inner product, is **at most 25%**. We constructed 24 sign patterns that fully repair the defective spectrum and attain this fidelity. The best of these repairs had 31 perfect cuts and loss $12/35$. [Short proof of the fidelity bound and all 24 repairs](figures/README.md)

Beating the record does not require 35 perfect cuts. Each penalty $e_A$ is nonnegative, so it suffices that their **sum fall below 3**. A rank-$r$ reduced state satisfies $\mathrm{Tr}(\rho_A^2)\ge 1/r$. Consequently, **every cut in an improved candidate must have rank at least 65**. At most two cuts may have rank 128 or less. Three such cuts alone already contribute at least 3.

Near the present candidate the loss has positive second variation in every direction transverse to local basis rotations. Farther away, fully repairing one cut can raise penalties on the others by just as much. These observations explain the stagnation in the searches described here. A global lower bound would require an inequality that also covers pure states outside the sign and gate families tested.

### What the loss measures

Let $\rho_A$ be the reduced density matrix on four particles. The set $\mathcal C$ consists of the 35 four-site subsets that contain particle 1. The two sides of a pure-state bipartition have the same Schmidt spectrum, so we count each cut once.

$$
L(\psi)=\frac1{35}\sum_{A\in\mathcal C}\left(256\,\mathrm{Tr}(\rho_A^2)-1\right).
$$

Each term is nonnegative and vanishes exactly when $\rho_A=I_{256}/256$. Satisfying all 35 conditions gives $L=0$ and an AME(8,4).

| Candidate evaluated in this project | Maximally entangled cuts | Schmidt ranks of remaining cuts | Exact loss |
|---|---:|---|---:|
| GF(4) weighted graph | 34/35 | 16 on one cut | 15/35 |
| Graph with two qubits grouped per site | 27/35 | 128 on each of eight cuts | 8/35 |
| OA1024 quadratic-sign candidate | 34/35 | 64 on one cut | **3/35** |

The OA1024 candidate’s only defect is **{1,2,4,7} ∣ {3,5,6,8}**. Its spectrum has 64 eigenvalues of $1/64$ and 192 zeros. Only this cut contributes $256/64-1=3$. Both the initial GF(4) candidate and the OA1024 candidate pass 34 cuts. The spectrum of the remaining cut accounts for their different losses. [Integer check by cut](research/ame84/oa1024/phase_recombination/direct-marginals.json)

### Candidate vectors and reproduction

Run the command below from the repository root. The independent checker requires Python 3 and NumPy. At publication we tested it with Python 3.14.4 and NumPy 2.3.5.

```sh
python3 verify_candidate.py
```

The verifier rebuilds the earlier graph amplitudes from its adjacency matrix and reads both encodings of the new candidate. On each cut it forms the Gram matrix $G=MM^T$ from the integer coefficient matrix $M$. It tests maximal mixing and the relation $G^2=kG$ to recover exact ranks and purities. Expected output follows.

```text
Earlier graph: 27/35 ideal cuts, loss = 8/35
New candidate (sparse and graph): 34/35 ideal cuts, loss = 3/35
Cut 1247 | 3568: 64 eigenvalues of 1/64 and 192 zeros
Relative decrease in loss = 5/8
```

| Encoding | Normalization and basis order |
|---|---|
| [graph-signs.npy](research/ame84/oa1024/phase_recombination/graph-signs.npy) | Divide all 65,536 signs by 256. Reshape in NumPy C order with eight axes of length four to obtain the eight-site amplitudes. |
| [support.npy](research/ame84/oa1024/support.npy) and [quadratic-signs.npy](research/ame84/oa1024/phase_recombination/quadratic-signs.npy) | Sort the support lexicographically by its first five coordinates. Divide the corresponding signs by 32. All other amplitudes vanish. A local change of basis connects this encoding to the graph encoding above. |

### Intermediate results and scope

| Stage | Result and reproduction materials |
|---|---|
| Initial graphs and cut repair | We checked single- and double-edge changes to the GF(4) candidate. We obtained an exact loss formula for complex linear combinations of one repair candidate and the original state. [Initial search](research/ame84/README.md) · [Repair procedure and formula](research/ame84/repair34/REPORT.md) |
| Polarization, spin and continuous optimization | Local basis rotations preserve every cut purity. We compared spin exchange, three-particle phases, full-amplitude optimization and polar-decomposition projections. [Earlier graph](research/ame84/polarization/REPORT.md) · [Full amplitudes](research/ame84/expanded/REPORT.md) · [Douglas–Rachford](research/ame84/douglas_rachford/REPORT.md) · [Cyclic projections](research/ame84/cyclic_projection/REPORT.md) |
| Necessary conditions and Lean | From the assumed AME marginal purities we checked the weight enumerator and shadow inequalities exactly. These conditions are consistent at (8,4). The value $3/128$ is a dyadic rational. The Lean files include local-purity and conditional SOS lemmas. An AME-specific SOS certificate is still missing. [Calculations](research/ame84/bounds/REPORT.md) · [LocalPurity.lean](research/ame84/expanded/LocalPurity.lean) · [SOSCertificate.lean](research/ame84/bounds/SOSCertificate.lean) |
| OA1024 and quadratic signs | We used the 1,024 words of a GF(4)-linear code. Algebraic classification of the binary quadratic signs on this support gives a minimum loss of 3/35 in that family. [Support](research/ame84/oa1024/REPORT.md) · [Quadratic-sign search](research/ame84/oa1024/phase_recombination/quadratic.py) |
| Interference and curvature | The sparse candidate’s defective cut consists of 64 rank-one 4×4 blocks. With sites numbered from 1, multiplication by $i^{x_2x_3}$ makes this cut maximally mixed on the same support. In total, 22 cuts pass and the loss is 19/70. In the graph basis the Hessian has 130,950 positive directions and 120 null directions generated by local unitaries. The candidate is therefore a strict local minimum modulo this orbit. [Derivation and interference tests](research/ame84/oa1024/phase_recombination/REPORT.md) · [Curvature results](research/ame84/oa1024/phase_recombination/curvature.json) |
| Phase and support exclusions | The four-site diagonal constraints on the original OA force equal probabilities on all words. Using only cube-root phases leaves four roots in an inner product of distinct rows, whose sum cannot vanish. Of 500 sampled shifts, 382 were disjoint from the original OA. In 319 cases a pair of rows or columns overlap at exactly one position, ruling out an AME with all 2,048 amplitudes of the union nonzero. [Samples and proof](research/ame84/oa1024/shift_audit/REPORT.md) · [Coordinate witness](research/ame84/oa1024/shift_audit/witness.json) |

The original code, arrays and results are in the same directories as the reports. Some searches rewrite their output files. The following commands regenerate key results in a fresh directory. Python and NumPy perform the quadratic-sign search, local basis change, two-branch integer interference cost and curvature calculation. Additional continuous optimization uses SciPy, the optical-phase polynomial check uses SymPy, and the discrete shift search uses Numba.

```sh
oa=research/ame84/oa1024
out=$(mktemp -d)
python3 "$oa/phase_recombination/quadratic.py" "$oa" "$out"
python3 "$oa/phase_recombination/interferometer.py" "$oa" "$out"
python3 "$oa/phase_recombination/curvature.py" "$oa" "$out"
```

### Significance for quantum information

Exact AME tensors are building blocks for quantum secret sharing and holographic error-correcting models. Here we verified one candidate’s exact spectrum and exclusions for specified families. The existence of AME(8,4), a global lower bound stronger than zero, and error-correction performance on hardware remain undetermined by these calculations. [Helwig & Cui, AME states](https://arxiv.org/abs/1306.2536) · [Pastawski et al., holographic quantum error-correcting codes](https://arxiv.org/abs/1503.06237)

The research notes and verifiers were written with AI assistance. Each stage report describes the results available when that experiment ended.

### Numerical search with two-site circuits

The broader search uses 20 general two-site unitary gates in five layers. This finite-depth circuit parameterizes a subset of the full state space. The command below runs it with PyTorch. The defaults are eight starts from the existing graph and four from a product state. Each uses 800 Adam steps and up to 250 L-BFGS iterations. For an improved candidate, singular values on all 35 cuts independently verify its score. Results go to a new output directory. [Circuit code](research/ame84/search_ame84_unitary_circuit.py)

```sh
python3 research/ame84/search_ame84_unitary_circuit.py --output-dir /path/to/new-run
```

We completed all 12 default runs on an RTX 5060 Laptop GPU. The lowest measured loss was 0.85700230 across eight graph starts after a finite rotation and 0.87268181 across four product-state starts. Including the exact candidate before those rotations, the project’s best loss is **3/35**. [Log of all 12 runs](research/ame84/unitary-circuit-run.json) · [Code used for the runs](https://github.com/waterfirst/Open-Quantum-Problem-35/blob/f55b0a4798e86c88c1132643043ed0c2da878000/research/ame84/search_ame84_unitary_circuit.py)

In smaller controls we perturbed known AME(4,3) and AME(6,2) states by two-site rotations and reoptimized a single gate. Both recovery losses fell below $10^{-13}$. These controls test the optimizer and the loss evaluation near known solutions. [Control code](research/ame84/unitary_controls.py) · [Measurements](research/ame84/unitary-controls.json)

A small floating-point loss is a numerical approximation. Proving existence for AME(8,4) requires exact verification of all 35 matrix equalities or some other rigorous proof of a zero-loss state. A general interpolation lemma used in the continuous-angle bound for the two-gate family was checked separately with Lean 4.33.1. [Lean lemma and scope](research/ame84/BIAXIAL.md#lean-scope)
