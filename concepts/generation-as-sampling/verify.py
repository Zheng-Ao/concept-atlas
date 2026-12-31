#!/usr/bin/env python3
"""
生成即采样 (Generation as Sampling) 极简数值验证脚本
零第三方依赖（仅使用 Python 标准库），直接运行：
    python3 concepts/generation-as-sampling/verify.py
"""

import math
import random


# ---------- 辅助函数 ----------

def log_sum_exp(vals):
    m = max(vals)
    return m + math.log(sum(math.exp(v - m) for v in vals))


def gmm_1d_score(x, weights, means, sigma_eff):
    """一维高斯混合分布的精确 Score: d/dx log p(x)。"""
    s2 = sigma_eff * sigma_eff
    logs = [
        math.log(w) - 0.5 * ((x - mu) ** 2) / s2
        for w, mu in zip(weights, means)
    ]
    lse = log_sum_exp(logs)
    resps = [math.exp(lp - lse) for lp in logs]
    return sum(r * (-(x - mu) / s2) for r, mu in zip(resps, means))


def gmm_1d_logpdf(x, weights, means, sigma):
    s2 = sigma * sigma
    norm_c = -0.5 * math.log(2.0 * math.pi * s2)
    logs = [
        math.log(w) + norm_c - 0.5 * ((x - mu) ** 2) / s2
        for w, mu in zip(weights, means)
    ]
    return log_sum_exp(logs)


# ---------- 实验 1：高维典型集 vs 最大密度众数 ----------

def verify_typical_set_vs_mode():
    print("== [1] 高维典型集 vs 最大密度众数 (d=50 标准高斯) ==")
    rng = random.Random(2026)
    d, n = 50, 3000
    radii = [
        math.sqrt(sum(rng.gauss(0.0, 1.0) ** 2 for _ in range(d)))
        for _ in range(n)
    ]
    mean_r = sum(radii) / n
    near_origin = sum(1 for r in radii if r < 2.0) / n

    # 原点密度 / 典型半径 sqrt(d) 处密度的对数比值
    log_density_ratio = 0.5 * d  # exp(d/2) = exp(25) ≈ 7.2e10
    print(f"  原点密度是典型样本处密度的 exp({d}/2) ≈ {math.exp(log_density_ratio):.2e} 倍！")
    print(f"  但 {n} 个随机样本半径均值 = {mean_r:.2f} (理论 √d={math.sqrt(d):.2f})，"
          f"落在原点小球 r<2 内的概率质量 = {near_origin * 100:.2f}%")
    assert near_origin == 0.0
    assert abs(mean_r - math.sqrt(d)) < 0.25


# ---------- 实验 2：Langevin 稳态方差与温度缩放 ----------

def verify_langevin_temperature():
    print("\n== [2] Langevin 动力学稳态与温度连续谱 (T=0 / T=1 / T=2.5) ==")
    rng = random.Random(101)
    mu_true, sig_true = 2.0, 0.8
    var_true = sig_true ** 2
    eta = 0.02
    n_particles, steps = 1500, 300

    results = {}
    for T in (0.0, 1.0, 2.5):
        xs = [rng.gauss(0.0, 1.5) for _ in range(n_particles)]
        noise_std = math.sqrt(eta * T)
        for _ in range(steps):
            for i in range(n_particles):
                score = -(xs[i] - mu_true) / var_true
                xs[i] += 0.5 * eta * score + noise_std * rng.gauss(0.0, 1.0)
        mean_x = sum(xs) / n_particles
        var_x = sum((x - mean_x) ** 2 for x in xs) / (n_particles - 1)
        results[T] = (mean_x, var_x)
        print(f"  T={T:3.1f}: 样本均值 = {mean_x:.3f} (真值 {mu_true:.2f}), "
              f"样本方差 = {var_x:.4f} (理论 T·σ² = {T * var_true:.4f})")

    assert results[0.0][1] < 1e-3  # T=0 塌缩到众数，方差趋零
    assert abs(results[1.0][1] - var_true) / var_true < 0.12
    assert abs(results[2.5][1] - 2.5 * var_true) / (2.5 * var_true) < 0.15


# ---------- 实验 3：孤岛权重失明 vs 多尺度退火恢复 ----------

def verify_island_blindness_vs_annealing():
    print("\n== [3] 宽间距不对称双峰 (75% / 25%)：单尺度失明 vs 多尺度退火 ==")
    rng = random.Random(77)
    weights = [0.75, 0.25]
    means = [-2.5, 2.5]  # 间距 5.0 >> sigma=0.45，中间存在深谷鸿沟
    sigma = 0.45
    n_particles = 1200

    # 对称初始化：左右各约 50%
    init_xs = [rng.gauss(0.0, 1.5) for _ in range(n_particles)]

    # A) 单尺度 Langevin（直接用目标 sigma 采样）
    xs_single = init_xs[:]
    eta_s = 0.015
    for _ in range(400):
        for i in range(n_particles):
            sc = gmm_1d_score(xs_single[i], weights, means, sigma)
            xs_single[i] += 0.5 * eta_s * sc + math.sqrt(eta_s) * rng.gauss(0.0, 1.0)
    left_single = sum(1 for x in xs_single if x < 0.0) / n_particles

    # B) 多尺度退火 Langevin（噪声从 sigma_ann=3.0 逐步降至 0）
    xs_anneal = init_xs[:]
    schedule = [3.0 * ((1.0 - t / 12.0) ** 1.6) for t in range(13)]
    for sigma_ann in schedule:
        sig_eff = math.hypot(sigma, sigma_ann)
        eta_a = min(0.25, 0.02 * (sig_eff / sigma) ** 2)
        for _ in range(35):
            for i in range(n_particles):
                sc = gmm_1d_score(xs_anneal[i], weights, means, sig_eff)
                xs_anneal[i] += 0.5 * eta_a * sc + math.sqrt(eta_a) * rng.gauss(0.0, 1.0)
    left_anneal = sum(1 for x in xs_anneal if x < 0.0) / n_particles

    print(f"  理论左峰权重: 75.0%")
    print(f"  单尺度 Langevin 实测左峰占比: {left_single * 100:.1f}% (被低密度鸿沟困在 ~50% 附近)")
    print(f"  多尺度退火采样实测左峰占比:   {left_anneal * 100:.1f}% (跨越鸿沟精准还原 75%)")
    assert abs(left_single - 0.50) < 0.08
    assert abs(left_anneal - 0.75) < 0.05


# ---------- 实验 4：正向 KL (模式覆盖) vs 反向 KL (模式锁定) ----------

def verify_forward_vs_reverse_kl():
    print("\n== [4] 单高斯拟合对称双峰：正向 KL (覆盖) vs 反向 KL (锁定) ==")
    # 目标分布 p(x) = 0.5 N(-3, 0.5^2) + 0.5 N(+3, 0.5^2)
    weights, means, sigma = [0.5, 0.5], [-3.0, 3.0], 0.5

    # 正向 KL(p || q) 最优单高斯精确等于矩匹配：mu = E_p[x] = 0, var = E_p[x^2] = 3^2 + 0.5^2 = 9.25
    # 均值处 x=0 恰恰落在低密度真空区！
    mu_fwd, sig_fwd = 0.0, math.sqrt(9.25)
    p_at_fwd_mean = math.exp(gmm_1d_logpdf(mu_fwd, weights, means, sigma))

    # 反向 KL(q || p) 通过网格搜索最佳单高斯参数 (mu, sig)
    def reverse_kl(mu_q, sig_q):
        # 在 q 支撑 [-4σ, +4σ] 上做确定性高斯求积近似 E_q[log q - log p]
        m = 120
        lo, hi = mu_q - 4.5 * sig_q, mu_q + 4.5 * sig_q
        dx = (hi - lo) / m
        total = 0.0
        for i in range(m):
            x = lo + (i + 0.5) * dx
            lq = -0.5 * math.log(2.0 * math.pi * sig_q * sig_q) - 0.5 * ((x - mu_q) / sig_q) ** 2
            q = math.exp(lq)
            lp = gmm_1d_logpdf(x, weights, means, sigma)
            total += q * (lq - lp) * dx
        return total

    best = min(
        (reverse_kl(mu_c, sig_c), mu_c, sig_c)
        for mu_c in [0.0, 1.5, 3.0]
        for sig_c in [0.5, 1.5, 3.04]
    )
    _, mu_rev, sig_rev = best
    p_at_rev_mean = math.exp(gmm_1d_logpdf(mu_rev, weights, means, sigma))

    print(f"  正向 KL (MLE 矩匹配): q = N({mu_fwd:.1f}, {sig_fwd:.2f}²), 中心处真实密度 p(0) = {p_at_fwd_mean:.2e} (真空区！)")
    print(f"  反向 KL (模式锁定):   q = N({mu_rev:.1f}, {sig_rev:.2f}²), 中心处真实密度 p({mu_rev:.1f}) = {p_at_rev_mean:.3f} (锁死单峰)")
    assert p_at_fwd_mean < 1e-6
    assert abs(mu_rev - 3.0) < 1e-6 and abs(sig_rev - 0.5) < 1e-6


# ---------- 实验 5：离散 Temperature 与 Top-p 核采样 ----------

def verify_discrete_temperature_and_top_p():
    print("\n== [5] 离散自回归采样整形：温度熵单调性与 Top-p 截断 ==")
    logits = [5.4, 4.1, 3.3, 2.5, 1.6, 1.0, 0.4, -0.5, -0.8, -1.1, -1.4, -1.7]

    def softmax_temp(ls, T):
        scaled = [v / T for v in ls]
        m = max(scaled)
        exps = [math.exp(v - m) for v in scaled]
        s = sum(exps)
        return [e / s for e in exps]

    def entropy_bits(ps):
        return -sum(p * math.log2(p) for p in ps if p > 1e-15)

    def apply_top_p(ps, top_p):
        ranked = sorted(enumerate(ps), key=lambda kv: kv[1], reverse=True)
        kept = []
        cum = 0.0
        for idx, p in ranked:
            if not kept or cum < top_p:
                kept.append((idx, p))
            cum += p
        s = sum(p for _, p in kept)
        out = [0.0] * len(ps)
        for idx, p in kept:
            out[idx] = p / s
        return out, len(kept)

    temps = [0.1, 0.5, 1.0, 2.0]
    ents = [entropy_bits(softmax_temp(logits, T)) for T in temps]
    print("  温度与信息熵 (bits): " + ", ".join(f"T={T} -> H={h:.3f}" for T, h in zip(temps, ents)))
    for a, b in zip(ents, ents[1:]):
        assert a < b  # 熵随温度严格单调递增

    # 高温 T=2.0 时后 5 个长尾词累计质量显著；Top-p=0.80 截断后长尾清零且概率和仍为 1
    p_hot = softmax_temp(logits, 2.0)
    tail_before = sum(p_hot[7:])
    p_nuc, kept_cnt = apply_top_p(p_hot, 0.80)
    tail_after = sum(p_nuc[7:])
    print(f"  高温 T=2.0 长尾占比: 截断前 = {tail_before * 100:.1f}% -> "
          f"Top-p=0.80 (留 {kept_cnt} 词) 后 = {tail_after * 100:.1f}%, ∑q = {sum(p_nuc):.6f}")
    assert abs(sum(p_nuc) - 1.0) < 1e-12
    assert tail_before > 0.05 and tail_after == 0.0


if __name__ == "__main__":
    verify_typical_set_vs_mode()
    verify_langevin_temperature()
    verify_island_blindness_vs_annealing()
    verify_forward_vs_reverse_kl()
    verify_discrete_temperature_and_top_p()
    print("\n全部数值验证通过 ✓")
