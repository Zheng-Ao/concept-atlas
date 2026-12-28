#!/usr/bin/env python3
"""
雅可比行列式与散度 (Jacobian Determinant & Divergence) 极简数值验证脚本
零第三方依赖（仅使用 Python 标准库），直接运行：
    python3 concepts/jacobian-determinant/verify.py
"""

import math
import random


# ---------- 基础线性代数与数值工具 ----------

def det_2x2(M):
    return M[0][0] * M[1][1] - M[0][1] * M[1][0]


def mat_mul(A, B):
    m, k, n = len(A), len(A[0]), len(B[0])
    return [
        [sum(A[i][t] * B[t][j] for t in range(k)) for j in range(n)]
        for i in range(m)
    ]


def mat_vec(A, v):
    return [sum(row[j] * v[j] for j in range(len(v))) for row in A]


def dot(u, v):
    return sum(a * b for a, b in zip(u, v))


def det_lu(A):
    """通用 n x n 矩阵行列式（列主元高斯消元）。"""
    n = len(A)
    M = [row[:] for row in A]
    sign = 1.0
    det = 1.0
    for c in range(n):
        pivot = max(range(c, n), key=lambda r: abs(M[r][c]))
        if abs(M[pivot][c]) < 1e-15:
            return 0.0
        if pivot != c:
            M[c], M[pivot] = M[pivot], M[c]
            sign = -sign
        p = M[c][c]
        det *= p
        for r in range(c + 1, n):
            factor = M[r][c] / p
            for k in range(c, n):
                M[r][k] -= factor * M[c][k]
    return sign * det


def polygon_area(pts):
    """鞋带公式计算简单多边形面积。"""
    s = 0.0
    n = len(pts)
    for i in range(n):
        x1, y1 = pts[i]
        x2, y2 = pts[(i + 1) % n]
        s += x1 * y2 - x2 * y1
    return 0.5 * abs(s)


def finite_diff_jacobian(f, x, h=1e-6):
    """中心差分数值雅可比矩阵。"""
    d = len(x)
    J = [[0.0] * d for _ in range(d)]
    for j in range(d):
        xp = x[:]
        xm = x[:]
        xp[j] += h
        xm[j] -= h
        fp = f(xp)
        fm = f(xm)
        for i in range(d):
            J[i][j] = (fp[i] - fm[i]) / (2.0 * h)
    return J


# ---------- 实验 1：非线性微元面积比极限 -> |det J| ----------

def verify_local_area_scaling():
    print("== [1] 局部微元面积比极限与有向雅可比行列式 ==")
    k = 1.25

    def f(p):
        x, y = p
        return [x + k * math.sin(y), y + k * math.cos(x)]

    def jac_f(p):
        x, y = p
        return [[1.0, k * math.cos(y)], [-k * math.sin(x), 1.0]]

    # 同时测试保向扩张点与定向翻转点 (det J < 0)
    test_points = [
        ("保向扩张点", [0.9, 0.3]),
        ("手性翻转点", [-math.pi / 2, 0.0]),
    ]

    for label, p in test_points:
        J_exact = jac_f(p)
        J_num = finite_diff_jacobian(f, p)
        det_exact = det_2x2(J_exact)
        det_num = det_2x2(J_num)
        assert abs(det_exact - det_num) < 1e-9

        eps = 1e-4
        x, y = p
        corners = [
            f([x - eps, y - eps]),
            f([x + eps, y - eps]),
            f([x + eps, y + eps]),
            f([x - eps, y + eps]),
        ]
        emp_ratio = polygon_area(corners) / ((2.0 * eps) ** 2)
        err = abs(emp_ratio - abs(det_exact))
        print(f"  {label} P=({x:+.2f}, {y:+.2f}): det J = {det_exact:+.6f}, "
              f"微元面积比 = {emp_ratio:.6f}, 误差 = {err:.2e}")
        assert err < 1e-6


# ---------- 实验 2：变量替换密度守恒与链式可加性 ----------

def verify_change_of_variables_and_chain_rule():
    print("\n== [2] 变量替换公式 (Change of Variables) 与链式可加性 ==")
    rng = random.Random(2026)

    # 构造 RealNVP 风格的仿射耦合可逆映射：
    # y1 = x1
    # y2 = x2 * exp(s(x1)) + t(x1)
    # 雅可比矩阵为下三角阵，det J = exp(s(x1))
    def s_fn(x1):
        return 0.55 * math.tanh(x1)

    def t_fn(x1):
        return 0.8 * math.sin(x1)

    def f_forward(p):
        x1, x2 = p
        return [x1, x2 * math.exp(s_fn(x1)) + t_fn(x1)]

    def f_inverse(q):
        y1, y2 = q
        return [y1, (y2 - t_fn(y1)) * math.exp(-s_fn(y1))]

    def log_abs_det_J(p):
        return s_fn(p[0])

    # 在多个采样点验证经验直方图密度 vs 精确解析变量替换密度
    n_samples = 120000
    ys = [f_forward([rng.gauss(0.0, 1.0), rng.gauss(0.0, 1.0)]) for _ in range(n_samples)]

    def std_normal_2d(p):
        return math.exp(-0.5 * (p[0] ** 2 + p[1] ** 2)) / (2.0 * math.pi)

    probe_y = [0.7, 0.9]
    x_pre = f_inverse(probe_y)
    p_y_theory = std_normal_2d(x_pre) * math.exp(-log_abs_det_J(x_pre))

    # 统计 probe_y 附近小方格中的经验密度
    half_box = 0.12
    count = sum(
        1 for y in ys
        if abs(y[0] - probe_y[0]) <= half_box and abs(y[1] - probe_y[1]) <= half_box
    )
    p_y_emp = count / (n_samples * (2.0 * half_box) ** 2)
    rel_err = abs(p_y_emp - p_y_theory) / p_y_theory
    print(f"  探针 y={probe_y}: 解析密度 p_Y(y) = {p_y_theory:.5f}, "
          f"蒙特卡洛经验密度 = {p_y_emp:.5f} (相对误差 {rel_err * 100:.2f}%)")
    assert rel_err < 0.06

    # 链式可加性验证：g(f(x))，其中 g 交换坐标再做第二层耦合
    def g_forward(q):
        u1, u2 = q
        return [u1 * math.exp(0.4 * math.sin(u2)) + 0.3 * u2, u2]

    x0 = [0.6, -0.4]
    Jf = finite_diff_jacobian(f_forward, x0)
    Jg = finite_diff_jacobian(g_forward, f_forward(x0))
    Jgf = finite_diff_jacobian(lambda p: g_forward(f_forward(p)), x0)
    lhs = math.log(abs(det_2x2(Jgf)))
    rhs = math.log(abs(det_2x2(Jg))) + math.log(abs(det_2x2(Jf)))
    print(f"  链式可加性: log|det J_(g∘f)| = {lhs:+.8f} vs "
          f"log|det J_g| + log|det J_f| = {rhs:+.8f} (误差 {abs(lhs - rhs):.2e})")
    assert abs(lhs - rhs) < 1e-8


# ---------- 实验 3：det(I + εA) 一阶展开与连续时间 Liouville 公式 ----------

def verify_liouville_continuous_flow():
    print("\n== [3] 从雅可比到散度：det(I + εA) 展开与 Liouville 积分 ==")

    # 1) 验证矩阵一阶展开 det(I + eps A) = 1 + eps * tr(A) + O(eps^2)
    A = [
        [1.2, -0.5, 0.3, 0.7],
        [0.4, -0.8, 1.1, -0.2],
        [-0.6, 0.9, 0.5, 0.1],
        [0.2, 0.3, -0.4, 1.6],
    ]
    tr_A = sum(A[i][i] for i in range(4))
    eps = 1e-6
    I_epsA = [[(1.0 if i == j else 0.0) + eps * A[i][j] for j in range(4)] for i in range(4)]
    num_deriv = (det_lu(I_epsA) - 1.0) / eps
    print(f"  4x4 矩阵导数检验: (det(I+εA)-1)/ε = {num_deriv:.8f} vs tr(A) = {tr_A:.8f}")
    assert abs(num_deriv - tr_A) < 1e-5

    # 2) 非恒定散度的非线性速度场：同时用 RK4 积分变分方程 dJ/dt = J_v J 与散度积分 ∫ ∇·v dt
    def v_field(x, y):
        return [-0.85 * y + 0.45 * math.sin(x), 0.85 * x - 0.45 * math.cos(y)]

    def jv_field(x, y):
        return [[0.45 * math.cos(x), -0.85], [0.85, 0.45 * math.sin(y)]]

    def rhs(state):
        x, y, j00, j01, j10, j11, _ = state
        vx, vy = v_field(x, y)
        Jv = jv_field(x, y)
        div = Jv[0][0] + Jv[1][1]
        return [
            vx,
            vy,
            Jv[0][0] * j00 + Jv[0][1] * j10,
            Jv[0][0] * j01 + Jv[0][1] * j11,
            Jv[1][0] * j00 + Jv[1][1] * j10,
            Jv[1][0] * j01 + Jv[1][1] * j11,
            div,
        ]

    # 初始状态：x0=(1.05, 0.65), J(0)=I, ∫div dt = 0
    s = [1.05, 0.65, 1.0, 0.0, 0.0, 1.0, 0.0]
    T, steps = 2.4, 600
    dt = T / steps
    for _ in range(steps):
        k1 = rhs(s)
        k2 = rhs([s[i] + 0.5 * dt * k1[i] for i in range(7)])
        k3 = rhs([s[i] + 0.5 * dt * k2[i] for i in range(7)])
        k4 = rhs([s[i] + dt * k3[i] for i in range(7)])
        s = [s[i] + (dt / 6.0) * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]) for i in range(7)]

    log_det_var = math.log(abs(s[2] * s[5] - s[3] * s[4]))
    log_det_div = s[6]
    err = abs(log_det_var - log_det_div)
    print(f"  非线性漩涡 (T={T}): 变分方程 log|det J(T)| = {log_det_var:+.9f}")
    print(f"                    散度积分 ∫₀ᵀ ∇·v dt    = {log_det_div:+.9f} (误差 {err:.2e})")
    assert err < 1e-8


# ---------- 实验 4：Hutchinson 迹估计器 (FFJORD) ----------

def verify_hutchinson_trace():
    print("\n== [4] 高维散度加速：Hutchinson 迹估计器 (Rademacher vs 高斯) ==")
    rng = random.Random(42)
    d = 20
    # 构造一个含非零对角线与非对角线的随机矩阵
    M = [[rng.gauss(0.0, 0.6) + (1.5 if i == j else 0.0) for j in range(d)] for i in range(d)]
    true_tr = sum(M[i][i] for i in range(d))

    trials = 8000
    rad_vals = []
    gau_vals = []
    for _ in range(trials):
        e_r = [1.0 if rng.random() < 0.5 else -1.0 for _ in range(d)]
        e_g = [rng.gauss(0.0, 1.0) for _ in range(d)]
        rad_vals.append(dot(e_r, mat_vec(M, e_r)))
        gau_vals.append(dot(e_g, mat_vec(M, e_g)))

    mean_r = sum(rad_vals) / trials
    mean_g = sum(gau_vals) / trials
    var_r = sum((v - mean_r) ** 2 for v in rad_vals) / (trials - 1)
    var_g = sum((v - mean_g) ** 2 for v in gau_vals) / (trials - 1)

    print(f"  真实迹 tr(M) = {true_tr:.4f}")
    print(f"  Rademacher (±1): 均值 = {mean_r:.4f}, 样本方差 = {var_r:.2f}")
    print(f"  标准高斯 N(0,I): 均值 = {mean_g:.4f}, 样本方差 = {var_g:.2f}")
    assert abs(mean_r - true_tr) < 0.5
    assert abs(mean_g - true_tr) < 0.6
    assert var_r < var_g  # Rademacher 消除对角项方差，严格更优


# ---------- 实验 5：失效边界验证 ----------

def verify_failure_modes():
    print("\n== [5] 失效边界与常见陷阱 ==")

    # 陷阱 A：二维点源场 v = (x, y) / (x^2 + y^2) 处处辐射向外，但原点外散度严格为 0
    def point_source(p):
        x, y = p
        r2 = x * x + y * y
        return [x / r2, y / r2]

    J_ps = finite_diff_jacobian(point_source, [1.3, -0.8])
    div_ps = J_ps[0][0] + J_ps[1][1]
    print(f"  陷阱 A (二维点源 v=r̂/r, 核外): ∇·v = {div_ps:+.2e} (看似发散向外，实则保面积无散)")
    assert abs(div_ps) < 1e-8

    # 陷阱 B：多对一折叠 y = x^2 (X ~ N(0,1))，必须对正负两支原像求和得卡方分布 χ²(1)
    y_val = 0.64  # 原像为 +0.8 和 -0.8
    x_pos = math.sqrt(y_val)
    p_x = math.exp(-0.5 * x_pos * x_pos) / math.sqrt(2.0 * math.pi)
    # 两支贡献之和：2 * p_X(sqrt(y)) / (2 * sqrt(y)) = exp(-y/2) / sqrt(2*pi*y)
    p_y_sum = (p_x / (2.0 * x_pos)) + (p_x / (2.0 * x_pos))
    p_y_chi2 = math.exp(-0.5 * y_val) / math.sqrt(2.0 * math.pi * y_val)
    print(f"  陷阱 B (多对一 y=x²): 两支原像求和 = {p_y_sum:.6f} vs χ²(1) 真值 = {p_y_chi2:.6f}")
    assert abs(p_y_sum - p_y_chi2) < 1e-12

    # 陷阱 C：纯旋转无散流 v=(-y, x) 下，显式欧拉步长导致的面积指数爆炸 vs RK4 保面积
    h = 0.20
    n_steps = 25  # T = 5.0
    # 追踪一个初始面积为 1 的正方形四顶点
    sq_euler = [[1.0, 0.0], [2.0, 0.0], [2.0, 1.0], [1.0, 1.0]]
    sq_rk4 = [pt[:] for pt in sq_euler]

    def v_rot(p):
        return [-p[1], p[0]]

    for _ in range(n_steps):
        for i in range(4):
            vx, vy = v_rot(sq_euler[i])
            sq_euler[i] = [sq_euler[i][0] + h * vx, sq_euler[i][1] + h * vy]

            p = sq_rk4[i]
            k1 = v_rot(p)
            k2 = v_rot([p[0] + 0.5 * h * k1[0], p[1] + 0.5 * h * k1[1]])
            k3 = v_rot([p[0] + 0.5 * h * k2[0], p[1] + 0.5 * h * k2[1]])
            k4 = v_rot([p[0] + h * k3[0], p[1] + h * k3[1]])
            sq_rk4[i] = [
                p[0] + (h / 6.0) * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0]),
                p[1] + (h / 6.0) * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1]),
            ]

    area_euler = polygon_area(sq_euler)
    area_euler_theory = (1.0 + h * h) ** n_steps
    area_rk4 = polygon_area(sq_rk4)
    print(f"  陷阱 C (纯旋转 T=5, h={h}): 理论面积 = 1.0000, "
          f"RK4 = {area_rk4:.6f}, 显式欧拉 = {area_euler:.4f} (精确等于 (1+h²)^N = {area_euler_theory:.4f})")
    assert abs(area_euler - area_euler_theory) < 1e-10
    assert abs(area_rk4 - 1.0) < 1e-3
    assert area_euler > 2.5


if __name__ == "__main__":
    verify_local_area_scaling()
    verify_change_of_variables_and_chain_rule()
    verify_liouville_continuous_flow()
    verify_hutchinson_trace()
    verify_failure_modes()
    print("\n全部数值验证通过 ✓")
