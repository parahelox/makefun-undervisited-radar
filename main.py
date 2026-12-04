import json
import os
from math import erfc, exp, log, log2, sqrt

W = [1.0 / log2(i + 2) for i in range(10)]
D = [sum(W[:i + 1]) for i in range(10)]
GH = ((-1.7320508, 1.0 / 6.0), (0.0, 2.0 / 3.0), (1.7320508, 1.0 / 6.0))
LOG30 = log(30.0)
INV_S2 = 1.0 / sqrt(2.0)

# Regime parameters: (wd, eq95, eq98, frac_grow, mu_grow, sig_grow, latent_rate)
REGIMES = (
    (-0.0253, 0.0404, 0.0518, 0.0000, 0.080, 0.025, 0.002),
    (-0.0105, 0.0928, 0.1089, 0.0757, 0.103, 0.025, 0.004),
    (-0.0010, 0.1435, 0.1575, 0.1674, 0.125, 0.029, 0.014),
    (0.0249, 0.2197, 0.2406, 0.2565, 0.150, 0.045, 0.035),
)


def sigmoid(z):
    return 1.0 / (1.0 + exp(-z)) if z >= 0.0 else exp(z) / (1.0 + exp(z))


def norm_sf(z):
    return 0.5 * erfc(z * INV_S2)


def quantile(vals, q):
    if not vals:
        return 0.0
    s = sorted(vals)
    return s[min(len(s) - 1, max(0, int(len(s) * q)))]


def compound_log_rat(ex, wd, rho):
    tot = cum = 0.0
    g, drift = ex, 0.484 * wd
    for _ in range(30):
        g *= rho
        cum += drift + g
        tot += exp(cum if cum < 25.0 else 25.0)
    return log(tot / 30.0) - 0.14


def pb_remove(dp, p):
    if p <= 1e-5:
        return list(dp)
    if p >= 0.99999:
        return dp[1:] + [0.0]
    q, n = 1.0 - p, len(dp)
    out = [0.0] * n
    if p < 0.5:
        out[0] = dp[0] / q
        for m in range(1, n):
            out[m] = max(0.0, (dp[m] - p * out[m - 1]) / q)
    else:
        for m in range(n - 2, -1, -1):
            out[m] = max(0.0, (dp[m + 1] - q * out[m + 1]) / p)
    s = sum(out)
    return [v / s for v in out] if s > 0.0 else out


def choose_k(top, probs, r1, r2, r3):
    if r3 > 0.99:
        return len(top)

    max_m = 22
    dp = [1.0] + [0.0] * max_m
    for p in probs:
        if p > 1e-5:
            q = 1.0 - p
            for m in range(max_m, 0, -1):
                dp[m] = dp[m] * q + dp[m - 1] * p
            dp[0] *= q

    k_lim = min(len(top), 5 if r1 > 0.98 else (8 if r3 < 1e-4 else 10))
    regs = [(rw, a, b) for rw, a, b in ((r1, 2, 4), (r2, 4, 8), (r3, 11, 18)) if rw >= 1e-5]
    best_k, best_u = 1, -1.0
    rest, states = dp, [(1.0, 0, 0.0)]

    for k in range(1, k_lim + 1):
        pk = top[k - 1][0]
        qk, wk = 1.0 - pk, W[k - 1]
        rest = pb_remove(rest, pk)
        states = [
            st
            for pr, h, g in states
            for st in ((pr * qk, h, g), (pr * pk, h + 1, g + wk))
            if st[0] > 1e-12
        ]

        total_u = 0.0
        for rw, a_m, b_m in regs:
            u_num = u_den = 0.0
            for pr, h, g in states:
                for m in range(a_m, b_m + 1):
                    rem = m - h
                    if 0 <= rem <= max_m:
                        joint = pr * rest[rem]
                        if joint:
                            u_den += joint
                            sc = g / D[max(k, min(m, 10)) - 1]
                            bu = ((sc >= 0.2) + 1.3 * (sc >= 0.4) + 1.8 * (sc >= 0.6)) / 4.1
                            u_num += joint * (bu + 0.12 * sc)
            if u_den > 1e-15:
                total_u += rw * (u_num / u_den)
            else:
                inv_d = sum(1.0 / D[max(k, min(m, 10)) - 1] for m in range(a_m, b_m + 1)) / (b_m - a_m + 1)
                total_u += rw * sum(W[i] * top[i][0] for i in range(k)) * inv_d
        if total_u > best_u:
            best_u, best_k = total_u, k
    return best_k


def score_snapshot(snapshot):
    games = snapshot.get("games", [])
    if not games:
        return []

    est_s, elig_s, all_s, parsed = [], [], [], []
    for g in games:
        dv = g["daily_visits"]
        nz = [i for i, v in enumerate(dv) if v > 0]
        ys = [log(dv[i]) for i in nz]
        max_j, j_pos = 0.0, -1
        for k in range(1, len(ys)):
            j = ys[k] - ys[k - 1]
            if j > max_j:
                max_j, j_pos = j, k
        is_sp = len(nz) >= 3 and max_j > 1.4

        n = len(nz)
        if n >= 2:
            mx, my = sum(nz) / n, sum(ys) / n
            sxx = sum((x - mx) ** 2 for x in nz)
            slp = sum((x - mx) * (y - my) for x, y in zip(nz, ys)) / sxx if sxx else 0.0
        else:
            slp, my, mx, sxx = 0.0, (ys[0] if ys else 0.0), (nz[0] if nz else 0.0), 0.0

        parsed.append((g, nz, is_sp, j_pos, slp, my, mx, sxx))
        if n >= min(10, len(dv)) and not is_sp:
            all_s.append(slp)
            (est_s if g["visits"] >= 25000 else elig_s).append(slp)

    wd = quantile(est_s, 0.5) if est_s else quantile(all_s, 0.5)
    eq95 = quantile(elig_s, 0.95) if elig_s else 0.14
    eq98 = quantile(elig_s, 0.98) if elig_s else 0.16
    fg = sum(1 for s in elig_s if s > 0.08) / max(len(elig_s), 1)

    if len(games) >= 20:
        feats = (wd, eq95, eq98, fg)
        scales = (0.0055, 0.022, 0.028, 0.032)
        logps = [
            -0.5 * sum(((f - reg[i]) / sc) ** 2 for i, (f, sc) in enumerate(zip(feats, scales)))
            for reg in REGIMES
        ]
        m0 = max(logps)
        exps = [exp(lp - m0) for lp in logps]
        s_e = sum(exps)
        reg_p = [e / s_e for e in exps]
        if reg_p[0] > 0.5:
            return []
    else:
        reg_p = [0.0, 0.2, 0.6, 0.2]

    r_sum = max(sum(reg_p[1:]), 1e-12)
    r1, r2, r3 = reg_p[1] / r_sum, reg_p[2] / r_sum, reg_p[3] / r_sum
    mu_g, sig_g, lat_r = [
        r1 * REGIMES[1][i] + r2 * REGIMES[2][i] + r3 * REGIMES[3][i] for i in (4, 5, 6)
    ]
    pi_g_old = r1 * 0.09 + r2 * 0.13 + r3 * 0.18
    pi_g_new = r1 * 0.16 + r2 * 0.25 + r3 * 0.38

    sig_day2, sig_fut2 = 0.0361, 0.2116
    flat_drift = -0.006 + 5.95 * wd
    cands = []

    for g, nz, is_sp, jp, slp, y_mean, mx, sxx in parsed:
        vis = g["visits"]
        if vis >= 25000:
            continue
        log_need = log(max(100000 - vis, 1))
        dv, n_act = g["daily_visits"], len(nz)

        if n_act == 0:
            p_brk = 0.0
        elif is_sp:
            base = quantile([dv[nz[k]] for k in range(jp)], 0.5) if jp > 0 else 1.0
            mu = log(max(30.0 * base + 1.2 * max(dv[-1] - base, 0), 1.0))
            p_brk = norm_sf((log_need - mu) / 0.55)
        else:
            ex_obs = slp - wd
            dx_end = (len(dv) - 1) - mx
            sig_lvl2 = sig_day2 / n_act

            if n_act <= 4:
                vm = sum(dv[i] for i in nz) / n_act
                if vm > 1300.0:
                    pi_f = 0.45 + 0.51 * sigmoid((vm - 1480.0) / 160.0)
                    pi_g = (1.0 - pi_f) * (pi_g_new / 0.55)
                    pi_0 = 1.0 - pi_f - pi_g
                else:
                    pi_f, pi_g = 0.45, pi_g_new
                    pi_0 = max(1.0 - pi_f - pi_g, 0.05)
            else:
                pi_f = 0.55 if (g["days_since_release"] <= 13 and dv[nz[0]] > 1400) else 0.10
                pi_g = pi_g_old * (1.0 - pi_f) / 0.90
                pi_0 = max(1.0 - pi_f - pi_g, 0.05)

            log_w, posts = [], []
            for pi_c, mc, sc in ((pi_f, -0.085, 0.035), (pi_0, 0.0, 0.008), (pi_g, mu_g, sig_g)):
                if sxx > 0.0:
                    var_o = sig_day2 / sxx
                    sd_m = sqrt(sc * sc + var_o)
                    z = (ex_obs - mc) / sd_m
                    lw = log(max(pi_c, 1e-9)) - 0.5 * z * z - log(sd_m)
                    tc, to = 1.0 / (sc * sc), 1.0 / var_o
                    mp, sp = (tc * mc + to * ex_obs) / (tc + to), sqrt(1.0 / (tc + to))
                else:
                    lw, mp, sp = log(max(pi_c, 1e-9)), mc, sc
                log_w.append(lw)
                posts.append((mp, sp))

            mlw = max(log_w)
            ws = [exp(lw - mlw) for lw in log_w]
            sw = sum(ws)
            w0, w1, w2 = ws[0] / sw, ws[1] / sw, ws[2] / sw

            p_brk = 0.0
            if w0 > 1e-5:
                m0p, s0p = posts[0]
                mu0 = y_mean + (m0p + wd) * dx_end + LOG30 + flat_drift + 7.2 * m0p
                sig0 = sqrt(sig_fut2 + sig_lvl2 + ((dx_end + 7.2) * s0p) ** 2)
                p_brk += w0 * norm_sf((log_need - mu0) / sig0)

            if w1 > 1e-5:
                y_e1 = y_mean + (posts[1][0] + wd) * dx_end + LOG30
                p1_norm = norm_sf((log_need - (y_e1 + flat_drift)) / sqrt(0.1024 + sig_lvl2))
                p1_lat = lat_r * norm_sf((log_need - (y_e1 + 2.82 + 5.95 * wd)) / 0.99)
                p_brk += w1 * ((1.0 - lat_r) * p1_norm + p1_lat)

            if w2 > 1e-5:
                lfav = log(max(g["favorites"] / max(vis, 1), 1e-4) / 0.045)
                lses = log(max(g["avg_session_min"], 0.5) / 13.0)
                rho = 0.74 + 0.225 * sigmoid(1.72 + 1.41 * lfav + 1.48 * lses)
                m2p, s2p = posts[2]
                sig2 = sqrt(sig_fut2 + sig_lvl2)
                p2 = 0.0
                for gx, gw in GH:
                    g_val = max(0.0, m2p + gx * s2p)
                    mu2 = y_mean + (g_val + wd) * dx_end + LOG30 + compound_log_rat(g_val, wd, rho)
                    p2 += gw * norm_sf((log_need - mu2) / sig2)
                p_brk += w2 * p2

        cands.append((p_brk, g["id"]))

    if not cands:
        return []

    cands.sort(key=lambda x: (-x[0], x[1]))
    top = cands[:10]
    if len(games) < 20:
        return [gid for p, gid in top if p > 0.25] or [top[0][1]]

    k = choose_k(top, [p for p, _ in cands], r1, r2, r3)
    return [gid for _, gid in top[:k]]


def main():
    os.makedirs("/output", exist_ok=True)
    for name in sorted(os.listdir("/input")):
        if not name.endswith(".in"):
            continue
        with open("/input/" + name, encoding="utf-8") as f:
            ranked = score_snapshot(json.load(f))
        with open("/output/" + name[:-3] + ".out", "w", encoding="utf-8") as f:
            json.dump(ranked, f, separators=(",", ":"))


if __name__ == "__main__":
    main()
