#!/usr/bin/env python3
"""
算术张量几何 (Arithmetic Tensor Geometry, ATG) 极简数值验证脚本
零第三方依赖（仅使用 Python 标准库），直接运行：
    python3 concepts/arithmetic-tensor-geometry/verify.py
"""

import math
import random


# ---------- 几何基础工具（凸包、半周长、MST、Crofton 宽度） ----------

def dist(a, b):
    return math.hypot(a[0] - b[0], a[1] - b[1])


def cross(o, a, b):
    return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])


def convex_hull(pts):
    """Andrew 单调链求平面凸包顶点（逆时针）。"""
    uniq = sorted(set((float(p[0]), float(p[1])) for p in pts))
    if len(uniq) <= 1:
        return uniq
    lower = []
    for p in uniq:
        while len(lower) >= 2 and cross(lower[-2], lower[-1], p) <= 1e-12:
            lower.pop()
        lower.append(p)
    upper = []
    for p in reversed(uniq):
        while len(upper) >= 2 and cross(upper[-2], upper[-1], p) <= 1e-12:
            upper.pop()
        upper.append(p)
    hull = lower[:-1] + upper[:-1]
    return hull if hull else [uniq[0], uniq[-1]]


def half_perimeter(pts):
    h = convex_hull(pts)
    if len(h) <= 1:
        return 0.0
    if len(h) == 2:
        return dist(h[0], h[1])
    perim = sum(dist(h[i], h[(i + 1) % len(h)]) for i in range(len(h)))
    return 0.5 * perim


def mst_length(pts):
    n = len(pts)
    if n <= 1:
        return 0.0
    used = [False] * n
    used[0] = True
    total = 0.0
    for _ in range(n - 1):
        best_d, best_v = float("inf"), -1
        for u in range(n):
            if not used[u]:
                continue
            for v in range(n):
                if not used[v]:
                    d = dist(pts[u], pts[v])
                    if d < best_d:
                        best_d, best_v = d, v
        used[best_v] = True
        total += best_d
    return total


def matrix_rank(M, tol=1e-9):
    A = [row[:] for row in M]
    rows, cols = len(A), len(A[0])
    r = 0
    for c in range(cols):
        piv = max(range(r, rows), key=lambda i: abs(A[i][c]))
        if abs(A[piv][c]) <= tol:
            continue
        A[r], A[piv] = A[piv], A[r]
        p = A[r][c]
        for i in range(r + 1, rows):
            f = A[i][c] / p
            for k in range(c, cols):
                A[i][k] -= f * A[r][k]
        r += 1
        if r == rows:
            break
    return r


# ---------- 实验 1：经典构型的凸包半周长、MST 与齐次缩放 ----------

def verify_convex_hull_pricing():
    print("== [1] 平面张量凸包半周长 Δ(I)、内点不变性与齐次缩放 ==")
    wire = [(0.0, 0.0), (1.0, 0.0)]
    tri = [(0.0, 0.0), (1.0, 0.0), (0.5, math.sqrt(3.0) / 2.0)]
    collinear = [(0.0, 0.0), (0.35, 0.0), (1.0, 0.0)]
    square = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)]
    square_plus_interior = square + [(0.4, 0.6), (0.7, 0.2)]

    d_wire = half_perimeter(wire)
    d_tri = half_perimeter(tri)
    d_col = half_perimeter(collinear)
    d_sq = half_perimeter(square)
    d_sq_in = half_perimeter(square_plus_interior)
    mst_tri = mst_length(tri)

    print(f"  单位导线:       Δ = {d_wire:.4f} (真值 1.0000)")
    print(f"  单位等边三角形: Δ = {d_tri:.4f} (真值 1.5000) vs MST = {mst_tri:.4f} (Δ < MST)")
    print(f"  共线三点退化:   Δ = {d_col:.4f} (额外绕行代价 = 0)")
    print(f"  单位正方形:     Δ = {d_sq:.4f}, 加入 2 个内点后 Δ = {d_sq_in:.4f} (完全不变)")

    assert abs(d_wire - 1.0) < 1e-12
    assert abs(d_tri - 1.5) < 1e-12
    assert abs(d_col - 1.0) < 1e-12
    assert abs(d_sq - 2.0) < 1e-12 and abs(d_sq_in - d_sq) < 1e-12
    assert d_tri < mst_tri

    # 齐次缩放验证：Δ(t * I) = t * Δ(I)
    t = 2.7
    scaled_tri = [(t * x, t * y) for x, y in tri]
    assert abs(half_perimeter(scaled_tri) - t * d_tri) < 1e-12
    print(f"  齐次缩放 (t={t}): Δ(t·I) = {half_perimeter(scaled_tri):.4f} == t·Δ(I) = {t * d_tri:.4f}")


# ---------- 实验 2：Crofton 积分几何公式（平均宽度 == 凸包半周长） ----------

def verify_crofton_mean_width():
    print("\n== [2] Crofton 积分几何验证：(π/2)·E_θ[width_θ(I)] == Δ(I) ==")
    rng = random.Random(2026)
    poly = [(rng.uniform(-2.0, 2.0), rng.uniform(-2.0, 2.0)) for _ in range(9)]
    delta_exact = half_perimeter(poly)

    # 梯形法则对 [0, pi) 均匀采样（周期函数精度极高）
    m = 3600
    acc = 0.0
    for k in range(m):
        th = (math.pi * k) / m
        ux, uy = math.cos(th), math.sin(th)
        projs = [x * ux + y * uy for x, y in poly]
        acc += max(projs) - min(projs)
    crofton_est = (math.pi / 2.0) * (acc / m)
    err = abs(crofton_est - delta_exact)
    print(f"  随机 9 点点集: 精确半周长 Δ(I) = {delta_exact:.8f}, Crofton 均值 = {crofton_est:.8f} (误差 {err:.2e})")
    assert err < 1e-5


# ---------- 实验 3：张量限制单调性与 GHZ 三点不可还原性 ----------

def verify_tensor_restriction_and_ghz():
    print("\n== [3] 局部张量限制 (A⊗B⊗C) 秩单调性与三点共享不可还原性 ==")
    rng = random.Random(99)

    def apply_local_maps(T, A, B, C):
        """对 2x2x2 张量 T 施加各站点独立线性映射 (A, B, C)。"""
        out = [[[0.0] * 2 for _ in range(2)] for _ in range(2)]
        for i in range(2):
            for j in range(2):
                for k in range(2):
                    val = 0.0
                    for a in range(2):
                        for b in range(2):
                            for c in range(2):
                                val += A[i][a] * B[j][b] * C[k][c] * T[a][b][c]
                    out[i][j][k] = val
        return out

    def flattening_ranks(T):
        # Mode-1, Mode-2, Mode-3 展平为 2x4 矩阵
        f1 = [[T[i][j][k] for j in range(2) for k in range(2)] for i in range(2)]
        f2 = [[T[i][j][k] for i in range(2) for k in range(2)] for j in range(2)]
        f3 = [[T[i][j][k] for i in range(2) for j in range(2)] for k in range(2)]
        return (matrix_rank(f1), matrix_rank(f2), matrix_rank(f3))

    # 单导线张量 D_{x,y}(2) ⊗ e_0: 仅 (0,0,0) 和 (1,1,0) 为 1
    T_wire = [[[0.0] * 2 for _ in range(2)] for _ in range(2)]
    T_wire[0][0][0] = 1.0
    T_wire[1][1][0] = 1.0

    # 三点共享对角张量 (GHZ) D_{x,y,w}(2): (0,0,0) 和 (1,1,1) 为 1
    T_ghz = [[[0.0] * 2 for _ in range(2)] for _ in range(2)]
    T_ghz[0][0][0] = 1.0
    T_ghz[1][1][1] = 1.0

    r_wire = flattening_ranks(T_wire)
    r_ghz = flattening_ranks(T_ghz)
    print(f"  单导线 D_{{x,y}}(2) 三路展平秩 = {r_wire}")
    print(f"  三点共享 D_{{x,y,w}}(2) 展平秩 = {r_ghz}")
    assert r_wire == (2, 2, 1) and r_ghz == (2, 2, 2)

    # 随机尝试 50 组局部线性映射 (A, B, C)，单导线经限制后的第 3 路展平秩永远 <= 1
    for _ in range(50):
        A = [[rng.gauss(0, 1) for _ in range(2)] for _ in range(2)]
        B = [[rng.gauss(0, 1) for _ in range(2)] for _ in range(2)]
        C = [[rng.gauss(0, 1) for _ in range(2)] for _ in range(2)]
        r_after = flattening_ranks(apply_local_maps(T_wire, A, B, C))
        assert all(r_after[m] <= r_wire[m] for m in range(3))
    print("  50 组随机局部线性限制全部满足 rank(T') <= rank(T)：单导线绝无法局部造出三点共享！")


# ---------- 实验 4：双误差隔离带与 b/q -> 0 失效边界 ----------

def verify_two_error_isolation_boundary():
    print("\n== [4] 双误差分解 Y = Z + G + L 的隔离护城河与 b >= q 击穿反例 ==")
    # 目标条目 y = 1.0
    # 情况 A（安全区）：b = 3, q = 12, |L| <= 0.05
    # 若试图令 Z = 0（零导线作弊），则必须找整数 k 使 |1 - k * 2^q| <= 0.05，显然最小残差为 1.0 >> 0.05
    b_safe, q_safe, eps_safe = 3, 12, 0.05
    min_zero_z_err = min(abs(1.0 - k * (2 ** q_safe)) for k in (-1, 0, 1))
    amp_err_safe = (2 ** b_safe) * eps_safe
    print(f"  安全区 (b={b_safe}, q={q_safe}, ε={eps_safe}): 隔离护城河 = +{q_safe - b_safe} bits, "
          f"整数化误差 2^b·ε = {amp_err_safe:.2f} << 2^q = {2 ** q_safe}, Z=0 最小残差 = {min_zero_z_err:.2f} (作弊失败)")
    assert min_zero_z_err > eps_safe and amp_err_safe < (2 ** q_safe) * 0.01

    # 情况 B（违背 b/q -> 0）：若允许 b >= q，则 2^b * (2^-q) 已经覆盖整数尺度，
    # 即使极小欧氏误差 eps = 2^-(b-q) 在 2^b 整数化缩放下也会直接撞穿模长 2^q！
    b_bad, q_bad = 12, 8
    eps_small = 0.08
    amp_err_bad = (2 ** b_bad) * eps_small
    mod_bad = 2 ** q_bad
    print(f"  失控区 (b={b_bad}, q={q_bad}, ε={eps_small}): 隔离护城河 = {q_bad - b_bad} bits, "
          f"整数化误差 2^b·ε = {amp_err_bad:.1f} > 2^q = {mod_bad} (实数误差穿透 2-进模长壁垒！)")
    assert b_bad > q_bad and amp_err_bad > mod_bad


if __name__ == "__main__":
    verify_convex_hull_pricing()
    verify_crofton_mean_width()
    verify_tensor_restriction_and_ghz()
    verify_two_error_isolation_boundary()
    print("\n全部数值验证通过 ✓")
