# Periodic initial-condition recipes

本文档给出 10 类周期边界下 Beris-Edwards / Qian-Shen 模型的初值构造方法。它们都适合放进 `initial_periodic()` 一类的初始化函数中，用来观察缺陷运动、取向重排、双轴性释放、畴壁弛豫、流致取向等瞬态现象。

## 0. Common notation

网格使用周期区域

```text
x, y in [-L/2, L/2)
wave = 2*pi/L
```

周期距离建议统一写成

```text
delta_L(a) = L/(2*pi) * atan2(sin(2*pi*a/L), cos(2*pi*a/L))
```

这样任意中心 `(xc, yc)` 到点 `(x, y)` 的周期距离为

```text
dx = delta_L(x - xc)
dy = delta_L(y - yc)
r  = sqrt(dx^2 + dy^2)
ang = atan2(dy, dx)
```

对单轴 Q 张量，使用

```text
Q = s * (n n^T - I/3)
```

若

```text
n = (cos(theta)*cos(beta), sin(theta)*cos(beta), sin(beta))
```

则 `beta = 0` 是纯平面 director，`beta != 0` 允许面外逃逸或螺旋扰动。

本代码的 5 个 Q 分量和矩阵 Q 的关系是

```text
Q11 =  2*q1/3
Q22 =  q2 - q1/3
Q33 = -q2 - q1/3
Q12 =  q3/2
Q13 =  q4/2
Q23 =  q5/2
```

从矩阵 Q 写回代码状态时使用

```text
q1 = 1.5 * Q11
q2 = Q22 + q1/3
q3 = 2.0 * Q12
q4 = 2.0 * Q13
q5 = 2.0 * Q23
```

安全参数建议：

- 单轴序参量 `s0 = 0.30` 到 `0.45` 通常比较稳。
- core 半径可取 `core = 0.04*L` 到 `0.10*L`。
- 所有 Q 初值都应满足 `lambda_i(Q) in (-1/3, 2/3)`。
- 周期总拓扑荷最好为 0，否则在周期环面上会引入全局不相容性。
- 若要给速度初值，优先使用散度为 0 的周期流。

## 1. Multi-defect lattice

用途：观察多个 `+1/2` 和 `-1/2` 缺陷的配对、交换、湮灭和局部强流。

参数：

```text
s0 = 0.35
theta0 = pi/6
core = 0.06*L
defects = [(xj, yj, mj), ...]
mj in {+0.5, -0.5}
sum_j mj = 0
```

构造步骤：

1. 在周期区域里选偶数个缺陷中心。常用布局是 2x2 或 4x4 棋盘格，正负缺陷交错。
2. 对每个网格点计算每个缺陷的周期角度 `ang_j = atan2(delta_L(y-yj), delta_L(x-xj))`。
3. director 角度取

```text
theta = theta0 + sum_j mj * ang_j
```

4. 为避免缺陷核处 Q 奇异，把序参量压低：

```text
s = s0
for each defect j:
    rj = sqrt(delta_L(x-xj)^2 + delta_L(y-yj)^2)
    s *= tanh(rj/core)
```

5. 设置 `n = (cos(theta), sin(theta), 0)`，再由 `Q = s(n n^T - I/3)` 写入 `q1..q5`。
6. 速度可先设 0；如果想看更强耦合，可叠加一个弱 Taylor-Green 流。

推荐中心示例：

```text
(-0.25L, -0.25L, +0.5)
( 0.25L, -0.25L, -0.5)
(-0.25L,  0.25L, -0.5)
( 0.25L,  0.25L, +0.5)
```

现象特征：相反电荷靠近后会湮灭；同号缺陷通常排斥或绕行；能量初期快速下降。

## 2. Smooth random director field

用途：观察随机取向场的粗化、畴合并和自然缺陷生成。

参数：

```text
s0 = 0.34
theta0 = pi/6
A = 0.8 to 1.5
K = 3 or 4
```

构造步骤：

1. 用少量低频 Fourier 模式构造平滑随机角度：

```text
theta = theta0
for kx = -K..K:
  for ky = -K..K:
    skip kx = ky = 0
    skip kx^2 + ky^2 > K^2
    theta += A * amp(k) * sin(wave*(kx*x + ky*y) + phase(kx,ky))

amp(k) = 1/(kx^2 + ky^2)
```

2. 相位 `phase(kx,ky)` 固定为确定性伪随机数，保证每次运行可复现。
3. 序参量可以先取常数 `s=s0`。若希望缺陷核更自然，可以根据角度梯度压低 `s`：

```text
s = s0 / (1 + c * |grad theta|^2)
```

4. 设置 `n=(cos(theta), sin(theta), 0)` 并写入 Q。
5. 速度初值通常设 0。

现象特征：角度场会向低弹性能方向重排；局部高梯度区域可能形成缺陷核或快速平滑。

## 3. Stripe and labyrinth state

用途：构造条纹、弯曲条纹或迷宫状 splay/bend 初值。

参数：

```text
s0 = 0.35
theta0 = 0
A = 0.7 to 1.2
k1 = 2 or 3
k2 = 3 or 4
```

构造方法 A：正弦条纹。

```text
theta = theta0
      + A * sin(k1*wave*x)
      + 0.35*A * sin(k2*wave*y + 0.4)
```

构造方法 B：迷宫角度。

```text
theta = 0.5 * atan2(sin(k1*wave*y), sin(k2*wave*x))
```

构造方法 C：条纹序参量。

```text
s = s0 * (1 - 0.25*cos(k1*wave*x)*cos(k2*wave*y))
```

之后统一设置 `n=(cos(theta), sin(theta), 0)`，写入 Q。速度可设 0。

现象特征：条纹会弯曲、合并或消失；迷宫角度的交汇处常出现较强弹性能密度。

## 4. Biaxial patch array

用途：观察局部双轴斑块向单轴背景弛豫，以及双轴区域之间的相互作用。

参数：

```text
s_bg = 0.32
sigma = 0.10*L to 0.18*L
patch centers = [(xj, yj), ...]
biaxial eigenvalues = (0.20, -0.05, -0.15)
```

构造步骤：

1. 先生成单轴背景：

```text
theta_bg = pi/6 + 0.12*sin(wave*x)*sin(wave*y)
Q_bg = s_bg * (n_bg n_bg^T - I/3)
```

2. 为每个斑块定义一个旋转矩阵 `R(phi, beta)`。例如绕 z 方向转 `phi`，再加一个面外倾角 `beta`。
3. 构造双轴目标：

```text
D = diag(0.20, -0.05, -0.15)
Q_biax = R * D * R^T
```

4. 斑块权重使用周期 Gaussian：

```text
w_j = exp(-(dx_j^2 + dy_j^2)/(2*sigma^2))
w = clamp(sum_j w_j, 0, 1)
```

5. 混合：

```text
Q = (1-w)*Q_bg + w*Q_biax
```

6. 写入 `q1..q5`。速度一般设 0。

现象特征：双轴区域会扩散、变形并逐渐回到更低能的单轴状态；斑块间可能产生局部流。

## 5. Nematic droplet or ordered island

用途：构造一个有序向列液滴嵌在接近各向同性背景中的初值。

参数：

```text
s0 = 0.38
R = 0.22*L to 0.35*L
eps = 0.03*L to 0.07*L
theta0 = pi/6
optional charge m = 0, +0.5, -0.5, or +1
```

构造步骤：

1. 以周期距离计算到液滴中心的半径 `r`。
2. 用平滑界面定义序参量：

```text
s = s0 * 0.5 * (1 - tanh((r - R)/eps))
```

3. 取向可以是均匀的：

```text
theta = theta0
```

也可以在液滴里放一个缺陷：

```text
theta = theta0 + m * atan2(dy, dx)
s *= tanh(r/core)
```

4. 设置 `n=(cos(theta), sin(theta), 0)` 并写入 Q。
5. 速度设 0；液滴边界和缺陷会自己产生应力驱动。

现象特征：液滴界面会收缩或圆化；带缺陷液滴会显示更明显的非对称变形。

## 6. Anti-parallel domain walls

用途：构造两个取向畴之间的平滑畴墙，观察畴墙弛豫、移动和湮灭。

周期边界下至少需要两条畴墙。一个简单构造是用周期正弦做平滑符号函数。

参数：

```text
s0 = 0.35
theta_left = 0
theta_right = pi/2
eps = 0.15 to 0.30
```

构造步骤：

```text
h = tanh(sin(2*wave*y)/eps)
theta = 0.5*(theta_left + theta_right)
      + 0.5*(theta_right - theta_left)*h
s = s0 * (1 - 0.15*(1 - h^2))
```

说明：

- `sin(2*wave*y)` 在周期区域内产生两条过渡带。
- `1-h^2` 在畴墙附近最大，用它略微降低 `s` 可以减少初始尖峰。
- 若想构造反平行 director，要记住 Q 中 `n` 和 `-n` 等价；因此 `theta` 与 `theta+pi` 对 Q 是同一状态。更有效的是让两侧差 `pi/2` 或使用空间变化的 splay/bend。

现象特征：畴墙会变宽、移动或互相吸引；能量集中在两条墙附近。

## 7. Taylor-Green flow with nontrivial Q

用途：观察周期涡旋对 director 的拉伸、翻转和流场衰减。

参数：

```text
s0 = 0.35
theta0 = pi/6
A = 0.15 to 0.35
U = 0.04 to 0.12
k = 1 or 2
```

Q 初值：

```text
theta = theta0 + A*sin(k*wave*x + 0.3)*sin(k*wave*y)
n = (cos(theta), sin(theta), 0)
Q = s0*(n n^T - I/3)
```

速度初值取散度为 0 的 Taylor-Green 涡：

```text
v1 =  U * sin(k*wave*x) * cos(k*wave*y)
v2 = -U * cos(k*wave*x) * sin(k*wave*y)
v3 =  0
```

可选增强：把第 1 类的缺陷对叠加到 `theta` 中：

```text
theta += 0.5*atan2_periodic(y-y1, x-x1)
       - 0.5*atan2_periodic(y-y2, x-x2)
s *= tanh(r1/core)*tanh(r2/core)
```

现象特征：涡旋先拉伸 director，随后黏性和 Q 应力使流场衰减；带缺陷时会出现缺陷漂移。

## 8. Periodic shear-alignment band

用途：观察流致取向、alignment 或 tumbling 类型的瞬态。

参数：

```text
s0 = 0.35
U = 0.04 to 0.10
eps_v = 0.002 to 0.010
A = 0.20 to 0.60
k = 1 or 2
```

Q 初值：

```text
theta = A * sin(k*wave*y)
n = (cos(theta), sin(theta), 0)
Q = s0*(n n^T - I/3)
```

周期剪切速度：

```text
v1 = U * sin(k*wave*y)
v2 = eps_v * sin(k*wave*x)
v3 = 0
```

这个速度场满足

```text
div v = d_x v1 + d_y v2 = 0
```

因为 `v1` 只依赖 `y`，`v2` 只依赖 `x`。

现象特征：director 会向剪切主方向重排；若参数较强，局部会出现翻转和波状结构。

## 9. Out-of-plane helical escape

用途：利用 2D 空间中的 3D Q 张量自由度，观察面外分量释放和平面缺陷的逃逸。

参数：

```text
s0 = 0.34
theta0 = pi/6
B = 0.25 to 0.60
kx = 1 or 2
ky = 1 or 2
```

构造步骤：

```text
theta = theta0 + 0.25*sin(kx*wave*x)*sin(ky*wave*y)
beta  = B * sin(kx*wave*x + 0.4) * cos(ky*wave*y)
n = (cos(theta)*cos(beta),
     sin(theta)*cos(beta),
     sin(beta))
Q = s0*(n n^T - I/3)
```

可选：在一个 `+1/2/-1/2` 缺陷对附近让 `beta` 在核附近变大：

```text
beta += Bcore * exp(-r1^2/(2*sigma^2))
beta -= Bcore * exp(-r2^2/(2*sigma^2))
```

现象特征：面外分量会改变 `q4,q5`，可产生比纯平面 director 更丰富的双轴性和弹性能释放路径。

## 10. High-low order quench

用途：模拟高低序参量混合淬火，观察有序区域粗化、缺陷形成和局部各向同性区消失。

参数：

```text
s_mean = 0.28 to 0.34
s_amp = 0.10 to 0.18
theta_amp = 1.0 to 2.0
K = 3 or 4
```

构造步骤：

1. 构造两个低频随机场 `noise_s` 和 `noise_theta`，方法与第 2 类相同。
2. 序参量取

```text
s = clamp(s_mean + s_amp*noise_s, 0.03, 0.48)
```

3. 取向角取

```text
theta = theta0 + theta_amp*noise_theta
```

4. 为制造接近各向同性区域，可再叠加几个低序斑块：

```text
for each isotropic patch j:
    wj = exp(-rj^2/(2*sigma^2))
    s *= (1 - 0.85*wj)
```

5. 设置 `n=(cos(theta), sin(theta), 0)` 并写入 Q。速度设 0 或给很弱的 Taylor-Green 流。

现象特征：低序区域会收缩或被有序相吞并；角度随机场会粗化，容易形成短寿命缺陷。

## Implementation checklist

添加新的 profile 时建议按以下顺序实现：

1. 在 `initial_periodic()` 中增加 profile 名称分支。
2. 对每个网格点先计算周期坐标、周期距离、`theta`、`s`、可选 `beta`。
3. 通过 `n` 和 `s` 生成矩阵 `Q`。
4. 用通用 `q_from_matrix()` 或等价公式写入 `q1..q5`。
5. 给 `v1,v2,v3` 赋值，优先保证 `d_x v1 + d_y v2 = 0`。
6. 保留启动时的 Q 特征值 admissibility 检查。
7. 小规模先用 `n=8`、`ntime=5`、较小 `time` 测试 Newton 收敛。

推荐首批实现顺序：

```text
multi_defect_lattice
random_director_smooth
taylor_green_defect_pair
biaxial_patch_array
out_of_plane_helical
```

