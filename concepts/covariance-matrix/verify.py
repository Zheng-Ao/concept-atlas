#!/usr/bin/env python3
"""
协方差矩阵 (Covariance Matrix) 极简数值验证脚本
零第三方依赖（仅使用 Python 标准库），直接运行：
    python3 concepts/covariance-matrix/verify.py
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


def sample_cov(samples, ddof=1):
    """计算样本协方差矩阵，ddof=1 为无偏估计，ddof=0 为 MLE。"""
    n = len(samples)
    d = len(samples[0])
    mean = [sum(x[j] for x in samples) / n for j in range(d)]
    centered = [[x[j] - mean[j] for j in range(d)] for x in samples]
    denom = n - ddof
    cov = [[0.0] * d for _ in range(d)]
    for i in range(d):
        for j in range(i, d):
            val = sum(c[i] * c[j] for c in centered) / denom
            cov[i][j] = val
            cov[j][i] = val
    return mean, cov


def eig_2x2_sym(S):
    """2x2 实对称矩阵的解析谱分解 S = U @ diag(l1, l2) @ U^T。"""
    a, b, c = S[0][0], S[0][1], S[1][1]
    tr = a + c
    disc = math.hypot(a - c, 2.0 * b)
    l1 = 0.5 * (tr + disc)
    l2 = max(0.0, 0.5 * (tr - disc))
    theta = 0.5 * math.atan2(2.0 * b, a - c)
    ct, st = math.cos(theta), math.sin(theta)
    U = [[ct, -st], [st, ct]]  # 列向量为 u1, u2
    return (l1, l2), U, theta


def sym_power_2x2(S, power):
    """计算 2x2 对称正定矩阵的实数幂 S^power = U @ Lambda^power @ U^T。"""
    (l1, l2), U, _ = eig_2x2_sym(S)
    D = [[l1 ** power, 0.0], [0.0, l2 ** power]]
    return mat_mul(mat_mul(U, D), mat_T(U))


def cholesky_2x2(S):
    l00 = math.sqrt(S[0][0])
    l10 = S[1][0] / l00
    l11 = math.sqrt(max(0.0, S[1][1] - l10 * l10))
    return [[l00, 0.0], [l10, l11]]


def matrix_rank_approx(A, tol=1e-9):
    """通过高斯消元（列主元）估计矩阵数值秩。"""
    M = [row[:] for row in A]
    rows, cols = len(M), len(M[0])
    rank = 0
    for c in range(cols):
        pivot = max(range(rank, rows), key=lambda r: abs(M[r][c]))
        if abs(M[pivot][c]) <= tol:
            continue
        M[rank], M[pivot] = M[pivot], M[rank]
        p = M[rank][c]
        for r in range(rank + 1, rows):
            factor = M[r][c] / p
            if abs(factor) > 0:
                for k in range(c, cols):
                    M[r][k] -= factor * M[rank][k]
        rank += 1
        if rank == rows:
            break
    return rank


def fmt_mat(M):
    return "\n".join(
        "  [" + ", ".join(f"{v:8.4f}" for v in row) + "]"
        for row in M
    )


# ---------- 实验 1：Cholesky 生成、样本估计与贝塞尔校正 ----------

def verify_estimation_and_bessel():
    print("== [1] 样本估计与贝塞尔校正 (n-1 vs n) ==")
    rng = random.Random(2026)
    s1, s2, rho = 2.0, 1.3, 0.78
    Sigma = [[s1 * s1, rho * s1 * s2], [rho * s1 * s2, s2 * s2]]
    L = cholesky_2x2(Sigma)

    # 1) 大样本收敛性
    n_large = 20000
    samples = [
        mat_vec(L, [rng.gauss(0.0, 1.0), rng.gauss(0.0, 1.0)])
        for _ in range(n_large)
    ]
    _, S_hat = sample_cov(samples, ddof=1)
    max_err = max(abs(S_hat[i][j] - Sigma[i][j]) for i in range(2) for j in range(2))
    print(f"真实 Sigma:\n{fmt_mat(Sigma)}")
    print(f"大样本无偏估计 (n={n_large}):\n{fmt_mat(S_hat)}")
    print(f"最大元素误差: {max_err:.4f}")
    assert max_err < 0.12

    # 2) 小样本蒙特卡洛：验证 E[S_unbiased] == Sigma，而 MLE 系统性低估 (n-1)/n
    n_small, trials = 10, 4000
    avg_unbiased = [[0.0, 0.0], [0.0, 0.0]]
    avg_mle = [[0.0, 0.0], [0.0, 0.0]]
    for _ in range(trials):
        batch = [
            mat_vec(L, [rng.gauss(0.0, 1.0), rng.gauss(0.0, 1.0)])
            for _ in range(n_small)
        ]
        _, su = sample_cov(batch, ddof=1)
        _, sm = sample_cov(batch, ddof=0)
        for i in range(2):
            for j in range(2):
                avg_unbiased[i][j] += su[i][j] / trials
                avg_mle[i][j] += sm[i][j] / trials

    print(f"小样本均值 (n={n_small}, {trials}次): "
          f"无偏 Var(x1)={avg_unbiased[0][0]:.3f} (真值 {Sigma[0][0]:.3f}), "
          f"MLE Var(x1)={avg_mle[0][0]:.3f} (理论偏低至 {(n_small - 1) / n_small * Sigma[0][0]:.3f})")
    assert abs(avg_unbiased[0][0] - Sigma[0][0]) < 0.15
    assert avg_mle[0][0] < avg_unbiased[0][0]
    return Sigma, samples


# ---------- 实验 2：谱分解、半正定性与迹/行列式 ----------

def verify_spectral_properties(Sigma):
    print("\n== [2] 谱分解 Σ = UΛUᵀ、半正定性与不变量 ==")
    (l1, l2), U, theta = eig_2x2_sym(Sigma)
    reconstructed = mat_mul(mat_mul(U, [[l1, 0.0], [0.0, l2]]), mat_T(U))
    recon_err = max(abs(reconstructed[i][j] - Sigma[i][j]) for i in range(2) for j in range(2))

    trace_s = Sigma[0][0] + Sigma[1][1]
    det_s = Sigma[0][0] * Sigma[1][1] - Sigma[0][1] * Sigma[1][0]

    print(f"特征值: λ1 = {l1:.4f}, λ2 = {l2:.4f}, 主轴倾角 θ = {math.degrees(theta):.2f}°")
    print(f"迹验证:   tr(Σ) = {trace_s:.4f} vs λ1 + λ2 = {l1 + l2:.4f}")
    print(f"行列式:  det(Σ) = {det_s:.4f} vs λ1 · λ2 = {l1 * l2:.4f}")
    print(f"谱重建误差: {recon_err:.2e}")

    assert recon_err < 1e-12
    assert abs(trace_s - (l1 + l2)) < 1e-12
    assert abs(det_s - (l1 * l2)) < 1e-12

    # 半正定性检查：任意方向 v^T Sigma v >= 0
    for deg in range(0, 360, 15):
        v = [math.cos(math.radians(deg)), math.sin(math.radians(deg))]
        quad = dot(v, mat_vec(Sigma, v))
        assert quad >= -1e-12
    print("半正定性检查通过：所有投影方向均有 vᵀΣv >= 0")


# ---------- 实验 3：仿射变换、ZCA 白化与马氏距离 ----------

def verify_affine_whitening_mahalanobis(Sigma, samples):
    print("\n== [3] 仿射变换、ZCA 白化 (Σ⁻¹/²) 与马氏距离 ==")
    # 仿射变换 y = A x + b
    A = [[1.5, -0.4], [0.7, 0.9]]
    b = [3.0, -2.0]
    y_samples = [[mat_vec(A, x)[0] + b[0], mat_vec(A, x)[1] + b[1]] for x in samples]
    _, S_y_emp = sample_cov(y_samples, ddof=1)
    _, S_x_emp = sample_cov(samples, ddof=1)
    S_y_theory = mat_mul(mat_mul(A, S_x_emp), mat_T(A))
    affine_err = max(abs(S_y_emp[i][j] - S_y_theory[i][j]) for i in range(2) for j in range(2))
    print(f"仿射变换 Σ_y = A Σ_x Aᵀ 验证误差: {affine_err:.2e}")
    assert affine_err < 1e-10

    # ZCA 白化: z = Σ^{-1/2} x
    W = sym_power_2x2(Sigma, -0.5)
    z_samples = [mat_vec(W, x) for x in samples]
    _, S_z = sample_cov(z_samples, ddof=1)
    print(f"白化后样本协方差 Σ_z (应趋近 I):\n{fmt_mat(S_z)}")
    assert abs(S_z[0][0] - 1.0) < 0.05 and abs(S_z[1][1] - 1.0) < 0.05
    assert abs(S_z[0][1]) < 0.05

    # 探针点 P：马氏距离 == 白化后的欧氏距离
    P = [1.65, -1.15]
    Sigma_inv = sym_power_2x2(Sigma, -1.0)
    d_euc = math.hypot(*P)
    d_mah = math.sqrt(dot(P, mat_vec(Sigma_inv, P)))
    P_white = mat_vec(W, P)
    d_white_euc = math.hypot(*P_white)

    print(f"探针点 P = {P}:")
    print(f"  原始空间欧氏距离 ‖P‖₂     = {d_euc:.6f}")
    print(f"  原始空间马氏距离 d_M(P,0) = {d_mah:.6f}")
    print(f"  白化后欧氏距离 ‖Σ⁻¹/²P‖₂  = {d_white_euc:.6f}")
    assert abs(d_mah - d_white_euc) < 1e-12


# ---------- 实验 4：失效边界演示 ----------

def verify_failure_modes():
    print("\n== [4] 失效边界与常见陷阱 ==")
    rng = random.Random(7)

    # 陷阱 1：零协方差 != 统计独立 (x2 = x1^2)
    n = 20000
    xs = [rng.gauss(0.0, 1.0) for _ in range(n)]
    pair_samples = [[x, x * x] for x in xs]
    _, S_nl = sample_cov(pair_samples, ddof=1)
    corr_nl = S_nl[0][1] / math.sqrt(S_nl[0][0] * S_nl[1][1])
    print(f"陷阱 1 (x₂ = x₁²): Cov = {S_nl[0][1]:+.4f}, ρ = {corr_nl:+.4f} (完全确定性依赖，但线性相关 ≈ 0)")
    assert abs(corr_nl) < 0.03

    # 陷阱 2：高维小样本秩亏 (n < d)
    n_hd, d_hd = 6, 10
    hd_samples = [[rng.gauss(0.0, 1.0) for _ in range(d_hd)] for _ in range(n_hd)]
    _, S_hd = sample_cov(hd_samples, ddof=1)
    r_hd = matrix_rank_approx(S_hd)
    S_ridge = [
        [S_hd[i][j] + (0.1 if i == j else 0.0) for j in range(d_hd)]
        for i in range(d_hd)
    ]
    r_ridge = matrix_rank_approx(S_ridge)
    print(f"陷阱 2 (n={n_hd}, d={d_hd}): 样本协方差 rank = {r_hd} <= n-1={n_hd - 1} (不可逆); "
          f"岭正则 Σ̂ + 0.1I 后 rank = {r_ridge} (恢复满秩)")
    assert r_hd <= n_hd - 1 < d_hd
    assert r_ridge == d_hd

    # 陷阱 3：离群点对主轴方向与总方差的剧烈污染
    L_clean = cholesky_2x2([[2.0, 1.2], [1.2, 1.0]])
    clean = [mat_vec(L_clean, [rng.gauss(0.0, 1.0), rng.gauss(0.0, 1.0)]) for _ in range(100)]
    _, S_clean = sample_cov(clean, ddof=1)
    _, _, theta_clean = eig_2x2_sym(S_clean)

    polluted = clean + [[-12.0, 15.0], [14.0, -13.0]]  # 仅 2% 离群点
    _, S_polluted = sample_cov(polluted, ddof=1)
    _, _, theta_polluted = eig_2x2_sym(S_polluted)

    tr_clean = S_clean[0][0] + S_clean[1][1]
    tr_polluted = S_polluted[0][0] + S_polluted[1][1]
    print(f"陷阱 3 (2% 离群点): 主轴倾角 {math.degrees(theta_clean):+.1f}° -> {math.degrees(theta_polluted):+.1f}°, "
          f"总方差 tr(Σ) {tr_clean:.2f} -> {tr_polluted:.2f}")
    assert tr_polluted > 3.0 * tr_clean


if __name__ == "__main__":
    Sigma, samples = verify_estimation_and_bessel()
    verify_spectral_properties(Sigma)
    verify_affine_whitening_mahalanobis(Sigma, samples)
    verify_failure_modes()
    print("\n全部数值验证通过 ✓")
