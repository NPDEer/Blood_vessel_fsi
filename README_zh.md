# 血流-血管壁流固耦合有限元求解器

一个从零开始用 MATLAB 实现的 3D 流固耦合（FSI）数值求解器，用于模拟血液在弹性血管中的流动。

## 目录

- [问题背景](#问题背景)
- [数学模型](#数学模型)
  - [血流方程（流体域）](#血流方程流体域)
  - [血管壁方程（固体域）](#血管壁方程固体域)
  - [耦合条件（界面）](#耦合条件界面)
- [数值方法](#数值方法)
  - [有限元离散](#有限元离散)
  - [六面体单元与形函数](#六面体单元与形函数)
  - [高斯数值积分](#高斯数值积分)
  - [N-S方程的有限元组装](#ns方程的有限元组装)
  - [弹性力学的有限元组装](#弹性力学的有限元组装)
  - [时间离散](#时间离散)
  - [ALE方法处理移动网格](#ale方法处理移动网格)
  - [流固耦合迭代算法](#流固耦合迭代算法)
- [代码结构](#代码结构)
- [快速开始](#快速开始)
- [参数说明](#参数说明)

---

## 问题背景

血液在血管中流动时，血流的压力和剪切力会使血管壁发生变形，而血管壁的变形又会改变血流的流动区域。这是一个典型的**流固耦合（Fluid-Structure Interaction, FSI）**问题——流体和固体互相影响，必须同时求解。

我们的几何模型是一段圆柱形血管：

```
            z=0 (入口)                    z=L (出口)
             │                              │
             ▼                              ▼
    ┌────────────────────────────────────────────┐  ← 外壁 r=R_outer
    │           血 管 壁 （固体域 Ω_s）            │
    ├────────────────────────────────────────────┤  ← 界面 r=R_inner
    │                                            │
    │           血 流 （流体域 Ω_f）               │
    │              ──→ 流动方向                   │
    │                                            │
    ├────────────────────────────────────────────┤  ← 界面 r=R_inner
    │          血 管 壁 （固体域 Ω_s）             │
    └────────────────────────────────────────────┘  ← 外壁 r=R_outer
```

- **流体域 Ω_f**：半径 1mm 的圆柱体（血液流动区域）
- **固体域 Ω_s**：内径 1mm、外径 1.2mm 的空心圆柱壳（血管壁）
- **长度**：20mm

---

## 数学模型

### 血流方程（流体域）

血液近似为不可压缩牛顿流体，由 **Navier-Stokes 方程**描述：

$$\rho_f \left( \frac{\partial \mathbf{u}}{\partial t} + \mathbf{u} \cdot \nabla \mathbf{u} \right) = -\nabla p + \mu \nabla^2 \mathbf{u} \quad \text{（动量方程）}$$

$$\nabla \cdot \mathbf{u} = 0 \quad \text{（连续性方程 / 不可压缩条件）}$$

**直觉解释**：

| 项 | 物理含义 | 比喻 |
|---|---|---|
| $\rho_f \frac{\partial \mathbf{u}}{\partial t}$ | 惯性力 — 流体加速需要力 | 推一辆车使它加速 |
| $\rho_f (\mathbf{u} \cdot \nabla) \mathbf{u}$ | 对流项 — 流体自身运动导致速度变化 | 河流拐弯时水流方向改变 |
| $-\nabla p$ | 压力梯度力 — 高压区推向低压区 | 挤牙膏 |
| $\mu \nabla^2 \mathbf{u}$ | 粘性力 — 流体层之间的摩擦 | 蜂蜜比水更难搅动 |
| $\nabla \cdot \mathbf{u} = 0$ | 不可压缩 — 体积不变 | 液体不能被压缩 |

其中：
- **u(x,t)**：速度场（3个分量：u_x, u_y, u_z）
- **p(x,t)**：压力场
- **ρ_f = 1060 kg/m³**：血液密度
- **μ = 0.0035 Pa·s**：血液动力粘度

### 血管壁方程（固体域）

血管壁用**线弹性力学方程**描述：

$$\rho_s \frac{\partial^2 \mathbf{d}}{\partial t^2} = \nabla \cdot \boldsymbol{\sigma}_s \quad \text{（动量方程）}$$

$$\boldsymbol{\sigma}_s = \mathbf{C} : \boldsymbol{\varepsilon}(\mathbf{d}) \quad \text{（本构关系 / 胡克定律）}$$

$$\boldsymbol{\varepsilon}(\mathbf{d}) = \frac{1}{2}(\nabla \mathbf{d} + \nabla \mathbf{d}^T) \quad \text{（小应变张量）}$$

**直觉解释**：

| 项 | 物理含义 |
|---|---|
| $\rho_s \frac{\partial^2 \mathbf{d}}{\partial t^2}$ | 惯性力 — 加速度 × 质量 |
| $\nabla \cdot \boldsymbol{\sigma}_s$ | 内力的合力 — 应力不均匀产生的净力 |
| $\boldsymbol{\sigma}_s = \mathbf{C} : \boldsymbol{\varepsilon}$ | 应力 = 弹性模量 × 应变（弹簧的 F = kx 的推广） |
| $\boldsymbol{\varepsilon} = \frac{1}{2}(\nabla \mathbf{d} + \nabla \mathbf{d}^T)$ | 应变 — 物体变形的量度 |

其中：
- **d(x,t)**：位移场（管壁的变形量）
- **σ_s**：应力张量（内力）
- **ε**：应变张量（变形程度）
- **C**：弹性张量（材料刚度，由杨氏模量 E 和泊松比 ν 决定）
- **ρ_s = 1100 kg/m³**，**E = 0.3 MPa**，**ν = 0.45**

弹性张量 $\mathbf{C}$ 的 Voigt 矩阵形式（6×6）：

$$\mathbf{C} = \begin{bmatrix} \lambda+2\mu & \lambda & \lambda & 0 & 0 & 0 \\ \lambda & \lambda+2\mu & \lambda & 0 & 0 & 0 \\ \lambda & \lambda & \lambda+2\mu & 0 & 0 & 0 \\ 0 & 0 & 0 & \mu & 0 & 0 \\ 0 & 0 & 0 & 0 & \mu & 0 \\ 0 & 0 & 0 & 0 & 0 & \mu \end{bmatrix}$$

其中 Lamé 常数为：

$$\lambda = \frac{E\nu}{(1+\nu)(1-2\nu)}, \quad \mu = \frac{E}{2(1+\nu)}$$

### 耦合条件（界面）

流体域和固体域在内壁面 $r = R_{\text{inner}}$ 处耦合，需要满足两个条件：

$$\mathbf{u} = \frac{\partial \mathbf{d}}{\partial t} \quad \text{（速度连续 — 流体和管壁的速度必须一致）}$$

$$\boldsymbol{\sigma}_f \cdot \mathbf{n} = \boldsymbol{\sigma}_s \cdot \mathbf{n} \quad \text{（应力平衡 — 流体施加的力 = 管壁受到的力）}$$

**直觉**：想象你的手按在水面上。手和水在接触面上移动速度必须一样（否则它们会穿过彼此），而且手感受到的力就是水施加的力（牛顿第三定律）。

---

## 数值方法

### 有限元离散

**核心思想**：我们无法在连续空间中精确求解偏微分方程，所以用**有限元方法（FEM）**将连续问题转化为有限维线性代数问题。

步骤：

1. **划分网格**：将连续的区域分成许多小块（"单元"），每个单元有若干"节点"
2. **选择基函数**：在每个单元上，用多项式近似未知场（速度、压力、位移）
3. **弱形式**：将微分方程乘以测试函数并积分，将微分运算"转移"给测试函数
4. **组装**：每个单元贡献一个小矩阵，把它们拼成全局大矩阵
5. **求解**：解线性系统 **Kx = f** 得到节点值

```
    连续问题                     离散问题
    ──────                     ──────
    PDE:  Lu = f      ──→      矩阵方程: Kx = f

    无穷维函数空间     ──→      有限维向量空间（节点值）
```

$$\text{精确解 } u(\mathbf{x}) \quad \longrightarrow \quad \text{近似解 } u_h(\mathbf{x}) = \sum_{i=1}^{n} N_i(\mathbf{x}) \cdot u_i$$

### 六面体单元与形函数

我们使用**六面体（hexahedral）单元** — 3D 的"砖块"形状。每个实际的六面体单元通过坐标变换映射到标准参考单元 [-1,1]³。

#### Q1 单元（8 节点，三线性）

Q1 单元有 8 个节点（立方体的 8 个角），形函数是三线性的：

$$N_i(\xi, \eta, \zeta) = \frac{1}{8}(1 + \xi_i \cdot \xi)(1 + \eta_i \cdot \eta)(1 + \zeta_i \cdot \zeta)$$

其中 $(\xi_i, \eta_i, \zeta_i)$ 是第 i 个节点的参考坐标（±1 的组合）。

对应代码 `fem/shape_Q1_hex.m`：

```matlab
% 8个角节点的参考坐标
xi_n   = [-1  1  1 -1 -1  1  1 -1]';
eta_n  = [-1 -1  1  1 -1 -1  1  1]';
zeta_n = [-1 -1 -1 -1  1  1  1  1]';

% 形函数值（向量化计算，一次算出全部8个）
N = ((1/8) * (1 + xi_n*xi) .* (1 + eta_n*eta) .* (1 + zeta_n*zeta))';
```

**形函数的关键性质**：
- **单位分解**：在任意点 $\sum_i N_i = 1$（保证常数场能被精确表示）
- **节点插值**：$N_i(\text{节点 } j) = \delta_{ij}$（在节点 i 处只有 $N_i$ 等于1，其余为0）

#### Q2 单元（27 节点，三二次）

Q2 单元有 27 个节点（8 个角 + 12 个边中点 + 6 个面中心 + 1 个体心），是三个方向上二次 Lagrange 多项式的张量积：

一维二次 Lagrange 基函数（节点在 -1, 0, +1）:

$$L_1(t) = \frac{t(t-1)}{2} \quad \text{（节点 } t=-1\text{）}$$

$$L_2(t) = 1-t^2 \quad \text{（节点 } t=0\text{）}$$

$$L_3(t) = \frac{t(t+1)}{2} \quad \text{（节点 } t=+1\text{）}$$

三维形函数（张量积）:

$$N_{ijk}(\xi,\eta,\zeta) = L_i(\xi) \cdot L_j(\eta) \cdot L_k(\zeta)$$

对应代码 `fem/shape_Q2_hex.m`：

```matlab
% 一维基函数和导数
L  = @(t) [t.*(t-1)/2;  1-t.^2;  t.*(t+1)/2];
dL = @(t) [(2*t-1)/2;   -2*t;    (2*t+1)/2];

% 三个方向的值
Lxi  = L(xi);    dLxi  = dL(xi);
Leta = L(eta);   dLeta = dL(eta);
Lze  = L(zeta);  dLze  = dL(zeta);

% 张量积: 3×3×3 = 27 个形函数
for k = 1:3
    for j = 1:3
        for i = 1:3
            idx = (k-1)*9 + (j-1)*3 + i;
            N_tp(idx) = Lxi(i) * Leta(j) * Lze(k);
        end
    end
end
```

**为什么速度用 Q2、压力用 Q1？**

这叫做 **Taylor-Hood 单元（Q2-Q1）**，是不可压缩流体最经典的单元组合。如果速度和压力用相同阶数的单元，会违反 **inf-sup 稳定性条件**，导致压力场出现棋盘格振荡。速度比压力高一阶就能自然满足这个条件。

```
    Q2 单元 (速度)           Q1 单元 (压力)
    27 个节点                 8 个节点

    ●───●───●               ●───────●
    │       │               │       │
    ●   ●   ●               │       │
    │       │               │       │
    ●───●───●               ●───────●
    (一个面的示意)

    ● = 节点位置
```

### 高斯数值积分

有限元组装需要计算单元上的积分。对于一般形状的单元，解析积分通常不可行，所以使用**高斯-Legendre 求积公式**：

$$\int_{-1}^{1} f(x)\,dx \approx \sum_{i=1}^{n} w_i \cdot f(x_i)$$

n 个高斯点能精确积分 $2n-1$ 次以下的多项式。3D 积分是三个方向的张量积：

$$\iiint f(\xi,\eta,\zeta)\, d\xi\,d\eta\,d\zeta \approx \sum_{i}\sum_{j}\sum_{k} w_i w_j w_k \cdot f(\xi_i, \eta_j, \zeta_k)$$

对应代码 `fem/gauss_hex.m`（以 3 点为例）：

```matlab
% 一维 3 点 Gauss-Legendre (精确到 5 次多项式)
g = [-sqrt(3/5); 0; sqrt(3/5)];   % 积分点
w = [5/9; 8/9; 5/9];              % 权重

% 三维张量积: 3³ = 27 个积分点
for k = 1:ngp
    for j = 1:ngp
        for i = 1:ngp
            pts(idx, :) = [g(i), g(j), g(k)];
            wts(idx)    = w(i) * w(j) * w(k);
        end
    end
end
```

### N-S方程的有限元组装

**弱形式**：将 N-S 方程乘以测试函数 $\mathbf{v}$ 并在域上积分（使用分部积分降低导数阶数）：

$$\int_\Omega \rho\frac{\partial \mathbf{u}}{\partial t}\cdot\mathbf{v}\, d\Omega + \int_\Omega \rho(\mathbf{u}\cdot\nabla\mathbf{u})\cdot\mathbf{v}\, d\Omega + \int_\Omega \mu\nabla\mathbf{u}:\nabla\mathbf{v}\, d\Omega - \int_\Omega p(\nabla\cdot\mathbf{v})\, d\Omega = 0$$

$$\int_\Omega q(\nabla\cdot\mathbf{u})\, d\Omega = 0$$

离散后得到**分块矩阵系统**：

$$\begin{bmatrix} \frac{M}{\Delta t} + C(\mathbf{u}) + K_{\text{visc}} & -G \\ D & 0 \end{bmatrix} \begin{bmatrix} \mathbf{u} \\ p \end{bmatrix} = \begin{bmatrix} \frac{M}{\Delta t}\cdot\mathbf{u}^n \\ 0 \end{bmatrix}$$

每个矩阵块的含义：

| 矩阵 | 公式 | 物理含义 |
|---|---|---|
| **M** (质量) | $M_{ab} = \int_\Omega \rho N_a N_b\, d\Omega$ | 惯性 |
| **C** (对流) | $C_{ab} = \int_\Omega \rho N_a (\mathbf{c}\cdot\nabla N_b)\, d\Omega$ | 流体自身运输 |
| **K** (粘性) | $K_{ab} = \int_\Omega \mu \nabla N_a : \nabla N_b\, d\Omega$ | 粘性扩散 |
| **G** (梯度) | $G_{ab} = \int_\Omega \frac{\partial N^2_a}{\partial x_d} N^1_b\, d\Omega$ | 压力对速度的作用 |
| **D** (散度) | $D = -G^T$ | 不可压缩约束 |

对应代码 `fluid/assemble_ns.m` 中的核心循环：

```matlab
for a = 1:27       % 遍历所有节点对
    for b = 1:27
        % 质量矩阵: ρ·N_a·N_b/dt
        mass_ab = rho * N2(a) * N2(b) / dt * jw;

        % 粘性刚度: μ·∇N_a·∇N_b
        visc_ab = mu * (dN2dx(a,:) * dN2dx(b,:)') * jw;

        % 对流项: ρ·N_a·(c·∇N_b), 其中 c = u-w 是ALE对流速度
        conv_ab = rho * N2(a) * (c_gp' * dN2dx(b,:)') * jw;

        % 加入单元矩阵（三个分量共享相同系数）
        for d = 1:3
            Ke(3*(a-1)+d, 3*(b-1)+d) += mass_ab + visc_ab + conv_ab;
        end
    end
end

% 压力梯度块: G(速度自由度, 压力自由度) = ∫ ∂N²/∂x · N¹ dΩ
for a = 1:27
    for b = 1:8
        for d = 1:3
            Ge(3*(a-1)+d, b) += dN2dx(a,d) * N1(b) * jw;
        end
    end
end
```

**非线性处理 — Picard 迭代**：

N-S 方程中的对流项 $\mathbf{u}\cdot\nabla\mathbf{u}$ 是非线性的（$\mathbf{u}$ 既是未知量又是系数）。我们用 **Picard 迭代**（也叫不动点迭代）线性化：每次用上一步的速度 $\mathbf{u}_{\text{prev}}$ 作为对流速度，然后求解线性系统得到新的速度，如此反复直到收敛。

```
    Picard 迭代:
    u⁰ = uⁿ (用上一时间步的速度作初始猜测)
    循环:
        用 u^k 组装系统 → 求解得到 u^{k+1}
        如果 |u^{k+1} - u^k| < 容限 → 退出
```

### 弹性力学的有限元组装

弱形式：

$$\int_\Omega \rho_s \frac{\partial^2 \mathbf{d}}{\partial t^2}\cdot\mathbf{v}\, d\Omega + \int_\Omega \boldsymbol{\sigma}(\mathbf{d}):\boldsymbol{\varepsilon}(\mathbf{v})\, d\Omega = \int_{\Gamma} \mathbf{t}\cdot\mathbf{v}\, d\Gamma$$

离散后得到：

$$M\ddot{\mathbf{d}} + K\mathbf{d} = \mathbf{F}$$

其中：
- **M**：质量矩阵 $M_{ab} = \int_\Omega \rho_s N_a N_b\, d\Omega$（3×3 块对角）
- **K**：刚度矩阵 $K = \int_\Omega B^T C B\, d\Omega$
- **B**：应变-位移矩阵（6×81，将节点位移映射到应变）
- **F**：外力向量（来自流体的界面应力）

**B 矩阵**（关键！它将 27 个节点的 81 个位移自由度映射到 6 个应变分量）：

$$B_a = \begin{bmatrix} \frac{\partial N_a}{\partial x} & 0 & 0 \\ 0 & \frac{\partial N_a}{\partial y} & 0 \\ 0 & 0 & \frac{\partial N_a}{\partial z} \\ \frac{\partial N_a}{\partial y} & \frac{\partial N_a}{\partial x} & 0 \\ 0 & \frac{\partial N_a}{\partial z} & \frac{\partial N_a}{\partial y} \\ \frac{\partial N_a}{\partial z} & 0 & \frac{\partial N_a}{\partial x} \end{bmatrix} \quad \begin{matrix} \leftarrow \varepsilon_{xx}, \varepsilon_{yy}, \varepsilon_{zz} \\ \\ \leftarrow \gamma_{xy} \\ \leftarrow \gamma_{yz} \\ \leftarrow \gamma_{xz} \end{matrix}$$

对应代码 `solid/assemble_elasticity.m`：

```matlab
B = zeros(6, 81);
for a = 1:27
    col = 3*(a-1);
    B(1, col+1) = dNdx(a, 1);                    % ε_xx = ∂u/∂x
    B(2, col+2) = dNdx(a, 2);                    % ε_yy = ∂v/∂y
    B(3, col+3) = dNdx(a, 3);                    % ε_zz = ∂w/∂z
    B(4, col+1) = dNdx(a, 2);  B(4, col+2) = dNdx(a, 1);  % γ_xy
    B(5, col+2) = dNdx(a, 3);  B(5, col+3) = dNdx(a, 2);  % γ_yz
    B(6, col+1) = dNdx(a, 3);  B(6, col+3) = dNdx(a, 1);  % γ_xz
end

Ke = Ke + w * detJ * (B' * C * B);    % 刚度矩阵贡献
```

### 时间离散

两个方程都用**向后欧拉法（Backward Euler）**进行时间离散。

**流体（一阶ODE）**：

$$\frac{\partial \mathbf{u}}{\partial t} \approx \frac{\mathbf{u}^{n+1} - \mathbf{u}^n}{\Delta t}$$

代入 N-S:

$$\rho\frac{\mathbf{u}^{n+1} - \mathbf{u}^n}{\Delta t} + \rho(\mathbf{u}^{n+1}\cdot\nabla)\mathbf{u}^{n+1} = -\nabla p^{n+1} + \mu\nabla^2\mathbf{u}^{n+1}$$

整理:

$$\left[\frac{M}{\Delta t} + C + K\right]\cdot\mathbf{u}^{n+1} = \frac{M}{\Delta t}\cdot\mathbf{u}^n \quad \text{（线性系统!）}$$

**固体（二阶ODE → 转化为一阶系统）**：

$$\frac{\partial^2 \mathbf{d}}{\partial t^2} \approx \frac{\mathbf{d}^{n+1} - 2\mathbf{d}^n + \mathbf{d}^{n-1}}{\Delta t^2}$$

代入后整理:

$$\left(\frac{\rho_s}{\Delta t^2}\right)\cdot M\cdot\mathbf{d}^{n+1} + K\cdot\mathbf{d}^{n+1} = \mathbf{F} + \left(\frac{\rho_s}{\Delta t^2}\right)\cdot M\cdot(2\mathbf{d}^n - \mathbf{d}^{n-1})$$

对应代码 `solid/solve_solid.m`：

```matlab
% 左端矩阵: A = (ρ_s/Δt²)·M + K
coeff = rho_s / dt^2;
A = coeff * M + K;

% 右端向量: rhs = (ρ_s/Δt²)·M·(2·dⁿ - dⁿ⁻¹) + F_interface
rhs = coeff * M * (2*d_prev - d_prev2);
% ... 加上界面载荷 ...

% 施加边界条件后求解
d_new = A \ rhs;
```

**为什么选向后欧拉？** 因为它是**无条件稳定**的——无论时间步长 Δt 多大，解都不会发散。代价是只有一阶精度，但对于我们验证算法正确性的目的已经足够。

### ALE方法处理移动网格

**问题**：流体域的形状随血管壁变形而改变，但有限元网格定义在固定的空间区域上。怎么办？

**ALE（Arbitrary Lagrangian-Eulerian）方法**：让网格跟着界面一起移动，但移动方式可以自由选择。

```
    ┌─────────────────┐        ┌──────────────────┐
    │  原始网格        │   →    │  变形后的网格      │
    │  ┌──┬──┬──┐     │        │  ┌──┬──┬───┐     │
    │  ├──┼──┼──┤     │        │  ├──┼──┼───┤     │
    │  └──┴──┴──┘     │        │  └──┴──┴───┘     │
    │  界面在这里  ──→ │        │  界面往外移了  ──→│
    └─────────────────┘        └──────────────────┘
```

**网格移动策略 — Laplacian 光滑**：

界面上的位移由固体求解器决定，但内部节点的位移需要从界面"扩散"进去。我们解一个 Laplace 方程：

$$\nabla^2 \mathbf{d}_{\text{mesh}} = 0 \quad \text{（域内部）}$$

$$\mathbf{d}_{\text{mesh}} = \mathbf{d}_{\text{interface}} \quad \text{（界面上，等于管壁位移）}$$

$$\mathbf{d}_{\text{mesh}} = 0 \quad \text{（入口/出口，不动）}$$

这确保网格变形是"光滑"的，不会出现扭曲或交叉。

对应代码 `mesh/update_ale_mesh.m`：

```matlab
% 组装标量 Laplacian 刚度矩阵 (只需组装一次)
for e = 1:nelem
    % ... 和弹性刚度矩阵类似，但更简单 ...
    Ke = Ke + gw(q) * detJ * (dNdx * dNdx');  % 标量 Laplacian
end

% 对 x, y, z 三个方向分别求解
for comp = 1:3
    % 设置边界条件: 界面→管壁位移, 入口/出口→零
    [K_comp, f_comp] = apply_bc(K_lap, zeros, bc_dofs, bc_vals);
    d_mesh(:, comp) = K_comp \ f_comp;
end
```

**ALE 框架下的 N-S 方程**有一个额外的项——**网格速度 $\mathbf{w}$**：

$$\rho\left(\frac{\partial \mathbf{u}}{\partial t} + (\mathbf{u} - \mathbf{w})\cdot\nabla\mathbf{u}\right) = -\nabla p + \mu\nabla^2\mathbf{u}$$

$(\mathbf{u} - \mathbf{w})$ 代替了 $\mathbf{u}$ 作为对流速度。直觉：如果你站在一个移动的平台上看水流，水流相对于你的速度是 $\mathbf{u} - \mathbf{w}$（水的绝对速度减去你的速度）。

### 流固耦合迭代算法

**核心难点**：流体需要知道管壁位移来更新网格，但管壁位移取决于流体施加的力。这是一个"鸡和蛋"的问题。

**解决方案 — Dirichlet-Neumann 分区迭代**：

在每个时间步内，交替求解流体和结构，通过界面传递信息，迭代直至收敛：

```
    ┌─────────────────────────────────────────────────────────┐
    │                    一个时间步内                          │
    │                                                         │
    │   猜测界面位移 d_Γ                                       │
    │        │                                                │
    │        ▼                                                │
    │   ┌──────────────┐    界面速度    ┌──────────────┐      │
    │   │ 更新流体网格  │ ──────────→  │  求解 N-S    │      │
    │   │ (ALE)        │    (Dirichlet) │  得到 u, p   │      │
    │   └──────────────┘               └──────┬───────┘      │
    │                                          │              │
    │                                    计算界面应力           │
    │                                          │              │
    │                                          ▼              │
    │                                  ┌──────────────┐      │
    │                                  │  求解弹性方程  │      │
    │                                  │   (Neumann)   │      │
    │                                  │  得到位移 d   │      │
    │                                  └──────┬───────┘      │
    │                                          │              │
    │                                   提取新的 d_Γ          │
    │                                          │              │
    │                              ┌───────────┘              │
    │                              │                          │
    │                        收敛了吗？                        │
    │                        │         │                      │
    │                       否         是                     │
    │                        │         │                      │
    │               Aitken 松弛       进入下一个              │
    │               更新 d_Γ          时间步                  │
    │                        │                                │
    │                        └──→ 回到顶部                    │
    └─────────────────────────────────────────────────────────┘
```

**Aitken 动态松弛**（加速收敛的关键技术）：

简单的迭代可能收敛很慢甚至发散（特别是当流体和固体密度接近时，即 "added-mass effect"）。Aitken 松弛自动调节每步的更新幅度：

残差:

$$\mathbf{r}^{(k)} = \tilde{\mathbf{d}}_\Gamma^{(k)} - \mathbf{d}_\Gamma^{(k-1)} \quad \text{（结构给出的位移 - 当前猜测）}$$

松弛因子更新:

$$\omega^{(k)} = -\omega^{(k-1)} \cdot \frac{(\mathbf{r}^{(k-1)})^T(\mathbf{r}^{(k)} - \mathbf{r}^{(k-1)})}{|\mathbf{r}^{(k)} - \mathbf{r}^{(k-1)}|^2}$$

界面位移更新:

$$\mathbf{d}_\Gamma^{(k)} = \mathbf{d}_\Gamma^{(k-1)} + \omega^{(k)} \cdot \mathbf{r}^{(k)}$$

**直觉**：如果残差在"震荡"（来回反弹），$\omega$ 会自动减小，让步子迈小一点；如果残差在稳步减小，$\omega$ 可以增大以加速收敛。

对应代码 `coupling/fsi_coupling.m`：

```matlab
for k = 1:max_fsi
    % 1. 更新流体网格 (ALE)
    [new_coords, d_mesh_k] = update_ale_mesh(fmesh, params, d_iface_k);

    % 2. 设置界面速度 (Dirichlet BC for fluid)
    iface_vel = displacement_to_velocity(d_iface_k, d_iface_n, dt);
    fmesh_k.interface_vel = iface_vel;

    % 3. 求解流体
    [u_new, p_new] = solve_fluid(fmesh_k, params, u_n, w_mesh);

    % 4. 计算界面应力
    stress = compute_interface_stress(fmesh_k, params, u_new, p_new);

    % 5. 求解结构 (Neumann BC: 施加流体应力)
    d_new = solve_solid(smesh, params, iface_stress, d_n, d_n_prev);

    % 6. 提取新的界面位移
    d_iface_new = ... % 从 d_new 中提取界面节点位移

    % 7. 计算残差, 检查收敛
    r_k = d_iface_new - d_iface_k;
    if norm(r_k) / norm(d_iface_k) < tol → 收敛!

    % 8. Aitken 松弛更新
    omega = -omega * (r_prev' * (r_k - r_prev)) / norm(r_k - r_prev)^2;
    d_iface_k = d_iface_k + omega * r_k;
end
```

---

## 代码结构

```
superpowers/
│
├── main_fsi.m                          # 主程序入口
│
├── fem/                                # 有限元基础模块
│   ├── shape_Q1_hex.m                  # Q1 (8节点) 六面体形函数
│   ├── shape_Q2_hex.m                  # Q2 (27节点) 六面体形函数
│   └── gauss_hex.m                     # Gauss-Legendre 求积
│
├── mesh/                               # 网格生成与更新
│   ├── generate_fluid_mesh.m           # 流体域结构化六面体网格
│   ├── generate_solid_mesh.m           # 固体域结构化六面体网格
│   └── update_ale_mesh.m              # ALE 网格平滑 (Laplacian)
│
├── fluid/                              # 流体求解器
│   ├── assemble_ns.m                   # 组装 N-S 矩阵系统
│   ├── solve_fluid.m                   # Picard 迭代求解流体
│   └── compute_interface_stress.m      # 界面应力提取
│
├── solid/                              # 结构求解器
│   ├── assemble_elasticity.m           # 组装弹性刚度/质量矩阵
│   └── solve_solid.m                   # 求解结构位移
│
├── coupling/                           # 流固耦合
│   ├── fsi_coupling.m                  # D-N 分区迭代 + Aitken 加速
│   └── displacement_to_velocity.m      # 位移→速度工具函数
│
├── utils/                              # 通用工具
│   ├── physical_params.m               # 物理参数配置
│   └── apply_bc.m                      # Dirichlet 边界条件施加
│
├── postprocess/                        # 可视化
│   ├── plot_velocity.m                 # 速度场截面图
│   ├── plot_pressure.m                 # 压力场图
│   ├── plot_displacement.m             # 管壁位移图
│   └── plot_mesh.m                     # 网格变形图
│
└── tests/                              # 测试 (41个用例)
    ├── test_fem_basics.m               # 形函数和求积测试
    ├── test_utils.m                    # 工具函数测试
    ├── test_mesh.m                     # 网格生成测试
    ├── test_solid.m                    # 结构求解器测试
    ├── test_fluid.m                    # 流体求解器测试
    ├── test_ale.m                      # ALE 网格更新测试
    ├── test_coupling.m                 # 耦合算法测试
    └── test_integration.m             # 全流程集成测试
```

**数据流向**：

```
    physical_params()
         │
         ▼
    generate_fluid_mesh()  ──→  流体网格
    generate_solid_mesh()  ──→  固体网格
         │
         ▼
    ┌── 时间循环 ──────────────────────────────────────────┐
    │   fsi_coupling()                                     │
    │     ├── update_ale_mesh()     ← 界面位移             │
    │     ├── solve_fluid()        ← 界面速度 (Dirichlet)  │
    │     │    └── assemble_ns()   ← 用 shape_Q2/Q1_hex   │
    │     ├── compute_interface_stress()  → 界面应力        │
    │     └── solve_solid()        ← 界面应力 (Neumann)    │
    │          └── assemble_elasticity()                    │
    └──────────────────────────────────────────────────────┘
         │
         ▼
    plot_velocity(), plot_pressure(), plot_displacement()
```

---

## 快速开始

### 运行测试

```matlab
cd /path/to/superpowers
addpath(genpath('.'));
results = runtests('tests');
disp(results)
% 预期: 41 Passed, 0 Failed
```

### 快速仿真（粗网格，几秒完成）

```matlab
addpath(genpath('.'));
params = physical_params();

% 使用粗网格和短时间
params.Nr_f = 2;  params.Nr_s = 1;
params.Ntheta = 4; params.Nz = 3;
params.dt = 0.01;  params.T = 0.05;

fmesh = generate_fluid_mesh(params);
smesh = generate_solid_mesh(params);

u = zeros(fmesh.ndof_vel, 1);
p = zeros(fmesh.ndof_pres, 1);
d = zeros(smesh.ndof, 1);
d_prev = d;

for n = 1:round(params.T/params.dt)
    [u, p, d_new, info] = fsi_coupling(fmesh, smesh, params, u, p, d, d_prev);
    d_prev = d;  d = d_new;
    fprintf('t=%.3f: %d iters, res=%.2e\n', n*params.dt, info.iter, info.residual);
end

plot_velocity(fmesh, u, params.T, params);
plot_displacement(smesh, d, params.T, params);
```

### 完整仿真

```matlab
% 直接运行主程序（使用默认参数，500个时间步，较慢）
main_fsi
```

---

## 参数说明

在 `utils/physical_params.m` 中可以调整所有参数：

| 参数 | 默认值 | 说明 |
|------|--------|------|
| `rho_f` | 1060 kg/m³ | 血液密度 |
| `mu` | 0.0035 Pa·s | 血液动力粘度 |
| `rho_s` | 1100 kg/m³ | 血管壁密度 |
| `E` | 3×10⁵ Pa | 杨氏模量（管壁刚度） |
| `nu` | 0.45 | 泊松比（近不可压缩） |
| `R_inner` | 1 mm | 血管内径 |
| `R_outer` | 1.2 mm | 血管外径 |
| `L` | 20 mm | 血管长度 |
| `U_max` | 0.3 m/s | 入口最大速度 |
| `dt` | 0.001 s | 时间步长 |
| `T` | 0.5 s | 总仿真时间 |
| `Nr_f` | 4 | 流体径向单元数 |
| `Nr_s` | 2 | 管壁径向单元数 |
| `Ntheta` | 8 | 周向单元数 |
| `Nz` | 10 | 轴向单元数 |
| `omega0` | 0.5 | Aitken 松弛初始因子 |
| `tol_fsi` | 10⁻⁶ | FSI 收敛容限 |
| `max_fsi` | 50 | 最大 FSI 子迭代次数 |
| `ngauss` | 3 | 每方向 Gauss 点数 |
