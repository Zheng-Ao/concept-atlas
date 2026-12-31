#!/usr/bin/env python3
"""
各向同性与各向异性 (Isotropy vs. Anisotropy) 极简数值验证脚本
零第三方依赖（仅使用 Python 标准库），直接运行：
    python3 concepts/isotropy-vs-anisotropy/verify.py
"""

import math
import random


# ---------- 基础线性代数工具（纯标准库） ----------

def mat_mul(A, B):
    m, k, n = len(A), len(A[0]), len(B[0])
    return [
        [sum(A[i][t] * B[t][j] for t in range(k)) for j in range(n)]
        for i in range(m)
    ]


def mat_T(A):
    return [list(row) for row in zip(*A)]


def mat_vec(A, v):
    return [sum(row[j] * v[j] for j in range(len(v))) for row in A]


def dot(u, v):
    return sum(a * b for a, b in zip(u, v))


def norm2(v):
    return math.sqrt(dot(v, v))


def jacobi_eig_sym(A, max_iter=80, tol=1e-12):
    """通用实对称矩阵 Jacobi 特征值分解（降序返回特征值与列特征向量）。"""
    d = len(A)
    M = [row[:] for row in A]
    V = [[1.0 if i == j else 0.0 for j in range(d)] for i in range(d)]

    for _ in range(max_iter * d):
        p, q, max_off = 0, 1, 0.0
        for i in range(d):
            for j in range(i + 1, d):
                val = abs(M[i][j])
                if val > max_off:
                    max_off, p, q = val, i, j
        if max_off < tol:
            break
        tau = (M[q][q] - M[p][p]) / (2.0 * M[p][q])
        t = 1.0 / (tau + math.hypot(1.0, tau)) if tau >= 0 else -1.0 / (-tau + math.hypot(1.0, tau))
        c = 1.0 / math.hypot(1.0, t)
        s = t * c
        app, aqq, apq = M[p][p], M[q][q], M[p][q]
        M[p][p] = app - t * apq
        M[q][q] = aqq + t * apq
        M[p][q] = M[q][p] = 0.0
        for r in range(d):
            if r != p and r != q:
                arp, arq = M[r][p], M[r][q]
                M[r][p] = M[p][r] = c * arp - s * arq
                M[r][q] = M[q][r] = s * arp + c * arq
            vrp, vrq = V[r][p], V[r][q]
            V[r][p] = c * vrp - s * vrq
            V[r][q] = s * vrp + c * vrq

    vals = [M[i][i] for i in range(d)]
    order = sorted(range(d), key=lambda i: vals[i], reverse=True)
    sorted_vals = [vals[i] for i in order]
    sorted_vecs = [[V[r][i] for r in range(d)] for i in order]
    return sorted_vals, sorted_vecs


def anisotropy_metrics(eigs):
    """计算条件数 κ、分数各向异性 FA、有效秩 PR。"""
    d = len(eigs)
    pos = [max(1e-15, v) for v in eigs]
    kappa = max(pos) / min(pos)
    s1 = sum(pos)
    s2 = sum(v * v for v in pos)
    mean = s1 / d
    var_sum = sum((v - mean) ** 2 for v in pos)
    fa = math.sqrt((d / (d - 1.0)) * (var_sum / s2))
    pr = (s1 * s1) / s2
    return kappa, fa, pr


def rot2(theta):
    c, s = math.cos(theta), math.sin(theta)
    return [[c, -s], [s, c]]


# ---------- 实验 1：O(d) 旋转不变性与各向异性不变量 ----------

def verify_rotation_symmetry():
    print("== [1] 旋转不变性 O(d) 与 FA / PR 谱不变量 ==")
    M_iso = [[3.5, 0.0], [0.0, 3.5]]
    M_aniso = [[12.0, 0.0], [0.0, 1.0]]

    # 任意旋转下各向同性矩阵严格不变；各向异性矩阵方向响应波动但 FA / PR 不变
    Q = rot2(math.radians(37.0))
    M_iso_rot = mat_mul(mat_mul(mat_T(Q), M_iso), Q)
    M_aniso_rot = mat_mul(mat_mul(mat_T(Q), M_aniso), Q)

    iso_diff = max(abs(M_iso_rot[i][j] - M_iso[i][j]) for i in range(2) for j in range(2))
    e_before, _ = jacobi_eig_sym(M_aniso)
    e_after, _ = jacobi_eig_sym(M_aniso_rot)
    k1, fa1, pr1 = anisotropy_metrics(e_before)
    k2, fa2, pr2 = anisotropy_metrics(e_after)

    print(f"  各向同性 3.5I 经 37° 旋转后矩阵差异: {iso_diff:.2e} (严格不变)")
    print(f"  各向异性 diag(12,1) 旋转前后: κ={k1:.2f}->{k2:.2f}, FA={fa1:.4f}->{fa2:.4f}, PR={pr1:.4f}->{pr2:.4f}")
    assert iso_diff < 1e-14
    assert abs(fa1 - fa2) < 1e-12 and abs(pr1 - pr2) < 1e-12
    assert abs(anisotropy_metrics([3.5, 3.5])[1]) < 1e-14  # FA(iso) == 0


# ---------- 实验 2：优化峡谷与 45° 对角预条件失效定理 ----------

def verify_optimization_and_diagonal_failure():
    print("\n== [2] 二次优化峡谷：GD vs 对角预条件 (θ=0° vs θ=45°) vs 牛顿白化 ==")
    kappa = 25.0
    x0 = [2.0, 1.5]
    steps = 20

    def build_H(theta_deg):
        R = rot2(math.radians(theta_deg))
        return mat_mul(mat_mul(R, [[kappa, 0.0], [0.0, 1.0]]), mat_T(R))

    def quad_loss(H, x):
        return 0.5 * dot(x, mat_vec(H, x))

    def run_gd(H, precond_mode):
        x = x0[:]
        if precond_mode == "gd":
            eta = 2.0 / (kappa + 1.0)
            for _ in range(steps):
                g = mat_vec(H, x)
                x = [x[0] - eta * g[0], x[1] - eta * g[1]]
        elif precond_mode == "diag":
            # 对角预条件后最优步长恒为 1.0
            for _ in range(steps):
                g = mat_vec(H, x)
                x = [x[0] - g[0] / H[0][0], x[1] - g[1] / H[1][1]]
        elif precond_mode == "newton":
            det = H[0][0] * H[1][1] - H[0][1] * H[1][0]
            g = mat_vec(H, x)
            dx = (H[1][1] * g[0] - H[0][1] * g[1]) / det
            dy = (-H[0][1] * g[0] + H[0][0] * g[1]) / det
            x = [x[0] - dx, x[1] - dy]
        return quad_loss(H, x)

    # 1) 各向同性 κ=1：GD 一步归零
    H_iso = [[1.0, 0.0], [0.0, 1.0]]
    x_one = [x0[0] - 1.0 * x0[0], x0[1] - 1.0 * x0[1]]
    assert quad_loss(H_iso, x_one) == 0.0

    # 2) 轴对齐 θ=0°：对角预条件把 κ 从 25 降至 1（1 步精确收敛），普通 GD 仍残留显著误差
    H_0 = build_H(0.0)
    l_gd_0 = run_gd(H_0, "gd")
    l_diag_0 = run_gd(H_0, "diag")

    # 3) 45° 旋转耦合：diag(H_45) == 13*I，对角预条件完全退化，与普通 GD 一样慢！
    H_45 = build_H(45.0)
    l_gd_45 = run_gd(H_45, "gd")
    l_diag_45 = run_gd(H_45, "diag")
    l_newt_45 = run_gd(H_45, "newton")

    rho_45 = abs(H_45[0][1]) / math.sqrt(H_45[0][0] * H_45[1][1])
    kappa_diag_45 = (1.0 + rho_45) / (1.0 - rho_45)

    print(f"  θ= 0° (20步后损失): GD = {l_gd_0:.4e}, 对角预条件 = {l_diag_0:.2e} (1步直达)")
    print(f"  θ=45° (20步后损失): GD = {l_gd_45:.4e}, 对角预条件 = {l_diag_45:.4e}, 牛顿白化 = {l_newt_45:.2e}")
    print(f"  θ=45° 对角预条件后有效条件数 κ_diag = {kappa_diag_45:.2f} (与原始 κ={kappa:.2f} 完全相同！)")

    assert l_diag_0 < 1e-24
    assert abs(kappa_diag_45 - kappa) < 1e-12
    assert abs(l_diag_45 - l_gd_45) < 1e-12  # 最优步长下完全等价！
    assert l_newt_45 < 1e-24


# ---------- 实验 3：物理扩散张量热核 Σ(t) = 2tD ----------

def verify_diffusion_tensor_kernel():
    print("\n== [3] 物理扩散张量验证：点脉冲协方差 Σ(t) = 2tD ==")
    N = 45
    mid = N // 2
    d_par, d_perp = 1.0, 0.1  # 理论轴比 sqrt(10) ≈ 3.1623
    dt, steps = 0.08, 60

    u = [[0.0] * N for _ in range(N)]
    u[mid][mid] = 1.0
    for _ in range(steps):
        un = [row[:] for row in u]
        for j in range(1, N - 1):
            for i in range(1, N - 1):
                uxx = u[j][i + 1] - 2.0 * u[j][i] + u[j][i - 1]
                uyy = u[j + 1][i] - 2.0 * u[j][i] + u[j - 1][i]
                un[j][i] = u[j][i] + dt * (d_par * uxx + d_perp * uyy)
        u = un

    # 计算热场的空间二阶矩（协方差）
    mass = sum(u[j][i] for j in range(N) for i in range(N))
    var_x = sum(u[j][i] * ((i - mid) ** 2) for j in range(N) for i in range(N)) / mass
    var_y = sum(u[j][i] * ((j - mid) ** 2) for j in range(N) for i in range(N)) / mass
    T = dt * steps
    theo_vx, theo_vy = 2.0 * T * d_par, 2.0 * T * d_perp
    emp_aspect = math.sqrt(var_x / var_y)
    theo_aspect = math.sqrt(d_par / d_perp)

    print(f"  T={T:.2f}: 实测 Var(x)={var_x:.4f} (理论 2Td∥={theo_vx:.4f}), "
          f"Var(y)={var_y:.4f} (理论 2Td⊥={theo_vy:.4f})")
    print(f"  实测热羽长短轴比 = {emp_aspect:.4f} vs 理论 √(d∥/d⊥) = {theo_aspect:.4f}")
    assert abs(var_x - theo_vx) / theo_vx < 0.02
    assert abs(var_y - theo_vy) / theo_vy < 0.02
    assert abs(emp_aspect - theo_aspect) / theo_aspect < 0.02


# ---------- 实验 4：表征圆锥坍缩与白化恢复各向同性 ----------

def verify_representation_cone_and_whitening():
    print("\n== [4] 表征圆锥坍缩 (Cone Effect) 与中心化白化恢复 ==")
    rng = random.Random(2026)
    d, n = 8, 400
    mu_dir = [1.0 / math.sqrt(d)] * d
    beta = 5.0

    # 构造强各向异性归一化嵌入
    raw = []
    for _ in range(n):
        v = [rng.gauss(0.0, 1.0) + beta * mu_dir[j] for j in range(d)]
        nv = norm2(v)
        raw.append([c / nv for c in v])

    def stats_of_embeddings(H):
        # 二阶矩矩阵 E[h h^T] 谱
        sec = [[0.0] * d for _ in range(d)]
        for h in H:
            for i in range(d):
                for j in range(i, d):
                    sec[i][j] += h[i] * h[j] / len(H)
        for i in range(d):
            for j in range(i):
                sec[i][j] = sec[j][i]
        eigs, _ = jacobi_eig_sym(sec)
        kappa, fa, pr = anisotropy_metrics(eigs)
        # 抽样平均成对余弦相似度
        cos_sum, cnt = 0.0, 0
        for i in range(0, len(H), 4):
            for j in range(i + 4, len(H), 4):
                cos_sum += dot(H[i], H[j])
                cnt += 1
        return cos_sum / cnt, fa, pr

    cos_raw, fa_raw, pr_raw = stats_of_embeddings(raw)

    # 中心化 + ZCA 协方差白化 + 重新单位化
    mean = [sum(h[j] for h in raw) / n for j in range(d)]
    cov = [[0.0] * d for _ in range(d)]
    for h in raw:
        c_vec = [h[j] - mean[j] for j in range(d)]
        for i in range(d):
            for j in range(i, d):
                cov[i][j] += c_vec[i] * c_vec[j] / n
    for i in range(d):
        for j in range(i):
            cov[i][j] = cov[j][i]

    evals, evecs = jacobi_eig_sym(cov)
    eps = 1e-3
    whitened = []
    for h in raw:
        c_vec = [h[j] - mean[j] for j in range(d)]
        out = [0.0] * d
        for k in range(d):
            u = evecs[k]
            coeff = dot(u, c_vec) / math.sqrt(max(1e-12, evals[k]) + eps)
            for j in range(d):
                out[j] += coeff * u[j]
        no = norm2(out)
        whitened.append([v / no for v in out])

    cos_w, fa_w, pr_w = stats_of_embeddings(whitened)
    print(f"  原始圆锥 (d={d}): 平均余弦 = {cos_raw:+.4f}, FA = {fa_raw:.4f}, 有效秩 PR = {pr_raw:.2f}/{d}")
    print(f"  中心白化后 (d={d}): 平均余弦 = {cos_w:+.4f}, FA = {fa_w:.4f}, 有效秩 PR = {pr_w:.2f}/{d}")
    assert cos_raw > 0.70 and pr_raw < 2.0
    assert abs(cos_w) < 0.05 and pr_w > d - 0.5 and fa_w < 0.25


# ---------- 实验 5：失效边界（过白化放大噪声 & 高维薄球壳） ----------

def verify_failure_modes():
    print("\n== [5] 失效边界：无正则白化噪声爆炸 & 高维各向同性薄球壳 ==")
    rng = random.Random(7)

    # 陷阱 A：真实信号沿 x1 (var=4.0)，纯观测噪声沿 x2 (var=0.0004)
    # 无正则白化 Σ^{-1/2} 把噪声通道放大 50 倍，信噪比从 10000:1 瞬间跌至 1:1！
    var_sig, var_noise = 4.0, 4e-4
    snr_raw = var_sig / var_noise
    snr_unreg = (var_sig / var_sig) / (var_noise / var_noise)
    eps = 0.05
    snr_reg = (var_sig / (var_sig + eps)) / (var_noise / (var_noise + eps))
    print(f"  陷阱 A (过白化放大噪声): 原始 SNR = {snr_raw:.0f}:1 -> "
          f"无正则白化 SNR = {snr_unreg:.2f}:1 (噪声暴增至与信号等强!) -> "
          f"收缩白化 (ε={eps}) SNR = {snr_reg:.1f}:1")
    assert snr_unreg == 1.0 and snr_reg > 100.0

    # 陷阱 B：d=100 维标准各向同性高斯 N(0, I_d) 的半径集中在 sqrt(d)=10 的薄球壳上
    d_hd, n_hd = 100, 2000
    radii = [
        math.sqrt(sum(rng.gauss(0.0, 1.0) ** 2 for _ in range(d_hd)))
        for _ in range(n_hd)
    ]
    mean_r = sum(radii) / n_hd
    min_r = min(radii)
    std_r = math.sqrt(sum((r - mean_r) ** 2 for r in radii) / n_hd)
    print(f"  陷阱 B (d={d_hd} 各向同性 N(0,I)): 样本半径均值 = {mean_r:.2f} ± {std_r:.2f} "
          f"(理论 √d = {math.sqrt(d_hd):.2f})，最近样本距原点仍达 {min_r:.2f}！")
    assert abs(mean_r - math.sqrt(d_hd)) < 0.25
    assert min_r > 6.5  # 尽管密度在原点最大，但几乎没有样本靠近原点


if __name__ == "__main__":
    verify_rotation_symmetry()
    verify_optimization_and_diagonal_failure()
    verify_diffusion_tensor_kernel()
    verify_representation_cone_and_whitening()
    verify_failure_modes()
    print("\n全部数值验证通过 ✓")
