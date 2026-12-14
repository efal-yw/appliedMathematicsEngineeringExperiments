import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ALPHA = 10.0
BETA = 1.0
U0 = 1.0
T_END = 10.0
OUT = "figs4"
os.makedirs(OUT, exist_ok=True)


def exact(t):
    return (U0 - BETA / ALPHA) * np.exp(-ALPHA * t) + BETA / ALPHA


def crank_nicolson(dt):
    N = int(round(T_END / dt))
    t = np.arange(N + 1) * dt
    u = np.zeros(N + 1)
    u[0] = U0
    c = ALPHA * dt / 2.0
    for n in range(1, N + 1):
        u[n] = ((1.0 - c) * u[n - 1] + BETA * dt) / (1.0 + c)
    return t, u


def heun(dt):
    N = int(round(T_END / dt))
    t = np.arange(N + 1) * dt
    u = np.zeros(N + 1)
    u[0] = U0
    for n in range(1, N + 1):
        f_prev = -ALPHA * u[n - 1] + BETA
        u_star = u[n - 1] + dt * f_prev
        f_star = -ALPHA * u_star + BETA
        u[n] = u[n - 1] + 0.5 * dt * (f_prev + f_star)
    return t, u


def predictor_corrector(dt):
    # 予測子: 2次 Adams-Bashforth, 修正子: 3次 Adams-Moulton
    N = int(round(T_END / dt))
    t = np.arange(N + 1) * dt
    u = np.zeros(N + 1)
    u[0] = U0
    u[1] = exact(dt)
    for n in range(2, N + 1):
        f1 = -ALPHA * u[n - 1] + BETA
        f2 = -ALPHA * u[n - 2] + BETA
        u_pred = u[n - 1] + 0.5 * dt * (3.0 * f1 - f2)
        f_pred = -ALPHA * u_pred + BETA
        u[n] = u[n - 1] + (dt / 12.0) * (5.0 * f_pred + 8.0 * f1 - f2)
    return t, u


if __name__ == "__main__":
    t_ex = np.linspace(0.0, T_END, 1000)
    u_ex = exact(t_ex)

    fig, axes = plt.subplots(1, 3, figsize=(13, 3.8))

    # (a) Crank-Nicolson (任意の dt > 0 で安定)
    ax = axes[0]
    for dt, ls in ((0.05, "-"), (0.25, "--"), (0.50, "-.")):
        t, u = crank_nicolson(dt)
        ax.plot(t, u, ls, lw=1.2, label=f"dt={dt}")
        print(f"CN  dt={dt:.3f}: u(10)={u[-1]:.6e}")
    ax.plot(t_ex, u_ex, "k:", lw=1.2, label="exact")
    ax.set_title("Crank-Nicolson")
    ax.set_xlabel("t"); ax.set_ylabel("u")
    ax.set_ylim(-0.5, 1.1); ax.legend(fontsize=8)

    # (b) Heun (0 < dt < 2/alpha = 0.2 で安定)
    ax = axes[1]
    for dt, ls in ((0.05, "-"), (0.19, "--"), (0.205, "-.")):
        t, u = heun(dt)
        ax.plot(t, u, ls, lw=1.2, label=f"dt={dt}")
        print(f"Heun dt={dt:.3f}: u(10)={u[-1]:.6e}")
    ax.plot(t_ex, u_ex, "k:", lw=1.2, label="exact")
    ax.set_title("Heun (limit dt=0.2)")
    ax.set_xlabel("t"); ax.set_ylabel("u")
    ax.set_ylim(-0.5, 3.0); ax.legend(fontsize=8)

    # (c) Predictor-Corrector AB2+AM3 (0 < dt < 12/(5*alpha) = 0.24 で安定)
    ax = axes[2]
    for dt, ls in ((0.05, "-"), (0.23, "--"), (0.25, "-.")):
        t, u = predictor_corrector(dt)
        ax.plot(t, u, ls, lw=1.2, label=f"dt={dt}")
        print(f"PC  dt={dt:.3f}: u(10)={u[-1]:.6e}")
    ax.plot(t_ex, u_ex, "k:", lw=1.2, label="exact")
    ax.set_title("AB2-AM3 PC (limit dt=0.24)")
    ax.set_xlabel("t"); ax.set_ylabel("u")
    ax.set_ylim(-2.0, 3.0); ax.legend(fontsize=8)

    fig.tight_layout()
    fig.savefig(f"{OUT}/task4_stability.png", dpi=150)
    plt.close("all")
