import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

T_END = 10.0
OUT = "figs5"
os.makedirs(OUT, exist_ok=True)


def exact(t):
    return 0.5 + 0.5 * np.exp(-2.0 * t)


def leapfrog(dt):
    N = int(round(T_END / dt))
    t = np.arange(N + 1) * dt
    u = np.zeros(N + 1)
    u[0] = 1.0
    u[1] = exact(dt)
    for n in range(2, N + 1):
        u[n] = u[n - 2] + 2.0 * (-2.0 * u[n - 1] + 1.0) * dt
    return t, u


if __name__ == "__main__":
    t_ex = np.linspace(0.0, T_END, 1000)
    dts = [0.1, 0.05, 0.01]

    fig, axes = plt.subplots(1, 2, figsize=(11, 4))

    ax = axes[0]
    for dt in dts:
        t, u = leapfrog(dt)
        ax.plot(t, u, lw=1.0, label=f"dt={dt}")
        err = np.abs(u - exact(t))
        print(f"dt={dt:.2f}: u(10)={u[-1]:.4e}, max|err|={err.max():.4e}")
    ax.plot(t_ex, exact(t_ex), "k--", lw=1.2, label="exact")
    ax.set_ylim(-5.0, 5.0)
    ax.set_xlabel("t"); ax.set_ylabel("u")
    ax.set_title("Numerical solution of eq. (5.27)")
    ax.legend(fontsize=8)

    ax = axes[1]
    for dt in dts:
        t, u = leapfrog(dt)
        err = np.abs(u - exact(t))
        ax.semilogy(t[1:], np.maximum(err[1:], 1e-16), lw=1.0, label=f"dt={dt}")
    ax.set_xlabel("t"); ax.set_ylabel("|u_n - u(t_n)|")
    ax.set_title("Error growth")
    ax.legend(fontsize=8)

    fig.tight_layout()
    fig.savefig(f"{OUT}/task5_leapfrog.png", dpi=150)
    plt.close("all")
