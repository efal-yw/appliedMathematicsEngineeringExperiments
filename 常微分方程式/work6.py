import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT = "figs6"
os.makedirs(OUT, exist_ok=True)


def f(u):
    return (u - 1.0) * u


def rk4(u0, dt, T):
    N = int(round(T / dt))
    t = np.arange(N + 1) * dt
    u = np.full(N + 1, np.nan)
    u[0] = u0
    for n in range(N):
        if u[n] > 1e6:
            break
        k1 = f(u[n])
        k2 = f(u[n] + 0.5 * dt * k1)
        k3 = f(u[n] + 0.5 * dt * k2)
        k4 = f(u[n] + dt * k3)
        u[n + 1] = u[n] + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
    return t, u


def euler_plain(u0, dt, t_max=1.0, u_max=20.0):
    ts, us = [0.0], [u0]
    t, u = 0.0, u0
    while t < t_max and u < u_max:
        u = u + dt * f(u)
        t = t + dt
        ts.append(t); us.append(u)
    return np.array(ts), np.array(us)


def euler_arclength(u0, ds, u_max=20.0):
    ts, us = [0.0], [u0]
    t, u = 0.0, u0
    while u < u_max:
        fu = f(u)
        denom = np.sqrt(1.0 + fu * fu)
        u = u + ds * (fu / denom)
        t = t + ds * (1.0 / denom)
        ts.append(t); us.append(u)
    return np.array(ts), np.array(us)


if __name__ == "__main__":
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.2))

    # (a) 初期値 u0 による挙動の違い
    ax = axes[0]
    for u0 in (0.5, 0.9, 1.0, 1.1, 1.5, 2.0):
        t, u = rk4(u0, dt=0.005, T=3.0)
        ax.plot(t, u, lw=1.2, label=f"u0={u0}")
    ax.set_xlim(0.0, 3.0); ax.set_ylim(0.0, 5.0)
    ax.set_xlabel("t"); ax.set_ylabel("u(t)")
    ax.set_title("Solution behavior for various u0 (RK4)")
    ax.legend(fontsize=8)

    # (b) u0 = 2.0 の爆発解: 変数変換なし vs 弧長変数変換あり vs 解析解
    u0 = 2.0
    T_blow = np.log(u0 / (u0 - 1.0))  # log(2)
    ax = axes[1]
    t_ex = np.linspace(0.0, T_blow - 1e-4, 1000)
    u_ex = u0 / (u0 - (u0 - 1.0) * np.exp(t_ex))
    ax.plot(t_ex, u_ex, "k-", lw=1.5, label="exact")
    ax.axvline(T_blow, color="gray", ls=":", lw=1.0, label=f"T=log(2)={T_blow:.3f}")

    for dt, ls in ((0.08, "o--"), (0.02, "s--")):
        t, u = euler_plain(u0, dt, t_max=1.0, u_max=15.0)
        ax.plot(t, u, ls, ms=3, lw=1.0, label=f"no transform dt={dt}")
        print(f"plain dt={dt}: last t={t[-1]:.4f}, u={u[-1]:.4f}")

    for ds, ls in ((0.08, "-"), (0.02, "-.")):
        t, u = euler_arclength(u0, ds, u_max=15.0)
        ax.plot(t, u, ls, lw=1.2, label=f"arclength ds={ds}")
        print(f"arc   ds={ds}: last t={t[-1]:.4f}, u={u[-1]:.4f}")

    ax.set_xlim(0.0, 0.9); ax.set_ylim(0.0, 12.0)
    ax.set_xlabel("t"); ax.set_ylabel("u")
    ax.set_title("Blow-up solution (u0=2.0, Forward Euler)")
    ax.legend(fontsize=7.5)

    fig.tight_layout()
    fig.savefig(f"{OUT}/task6_allee.png", dpi=150)
    plt.close("all")
