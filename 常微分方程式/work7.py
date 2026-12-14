# 課題7  Lorenz 方程式  x'=σ(y-x), y'=rx-y-xz, z'=xy-bz
# σ=10, b=8/3, r=28, (x0,y0,z0)=(1+ε,0,0), t∈[0,100]
# 前進Euler法(FE) と 4次Runge-Kutta法(RK4)
import os
import time
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

try:                       # numba があれば高速化（無くても動く）
    from numba import njit
except ImportError:
    def njit(f):
        return f

SIGMA, B, R = 10.0, 8.0 / 3.0, 28.0
T_END = 100.0
OUT = "figs7"
os.makedirs(OUT, exist_ok=True)


@njit
def integrate(method, x, y, z, dt, N, every):
    """method=0:FE, 1:RK4。N ステップ進め、every ステップごとに (x,y,z) を記録"""
    s, b, r = 10.0, 8.0 / 3.0, 28.0
    M = N // every + 1
    out = np.zeros((M, 3))
    out[0, 0], out[0, 1], out[0, 2] = x, y, z
    m = 1
    for n in range(1, N + 1):
        if method == 0:
            dx = s * (y - x)
            dy = r * x - y - x * z
            dz = x * y - b * z
            x, y, z = x + dt * dx, y + dt * dy, z + dt * dz
        else:
            k1x = s * (y - x); k1y = r * x - y - x * z; k1z = x * y - b * z
            x2 = x + 0.5 * dt * k1x; y2 = y + 0.5 * dt * k1y; z2 = z + 0.5 * dt * k1z
            k2x = s * (y2 - x2); k2y = r * x2 - y2 - x2 * z2; k2z = x2 * y2 - b * z2
            x3 = x + 0.5 * dt * k2x; y3 = y + 0.5 * dt * k2y; z3 = z + 0.5 * dt * k2z
            k3x = s * (y3 - x3); k3y = r * x3 - y3 - x3 * z3; k3z = x3 * y3 - b * z3
            x4 = x + dt * k3x; y4 = y + dt * k3y; z4 = z + dt * k3z
            k4x = s * (y4 - x4); k4y = r * x4 - y4 - x4 * z4; k4z = x4 * y4 - b * z4
            x = x + dt * (k1x + 2 * k2x + 2 * k3x + k4x) / 6
            y = y + dt * (k1y + 2 * k2y + 2 * k3y + k4y) / 6
            z = z + dt * (k1z + 2 * k2z + 2 * k3z + k4z) / 6
        if n % every == 0:
            out[m, 0], out[m, 1], out[m, 2] = x, y, z
            m += 1
    return out


def solve(method, eps, dt, T=T_END, dt_out=0.01):
    """t=0,dt_out,2dt_out,...,T での (x,y,z) を返す（dt_out は dt の整数倍とする）"""
    N = int(round(T / dt))
    every = max(1, int(round(dt_out / dt)))
    U = integrate(method, 1.0 + eps, 0.0, 0.0, dt, N, every)
    t = np.arange(U.shape[0]) * every * dt
    return t, U


NAMES = ["Forward Euler", "RK4"]

# ---------------- 1. ε=0 の解の挙動 ----------------
def task1():
    dt = 0.01 * 2 ** -5
    fig, ax = plt.subplots(2, 1, figsize=(10, 6), sharex=True)
    fig3 = plt.figure(figsize=(12, 5.5))
    for m in (0, 1):
        t, U = solve(m, 0.0, dt)
        ax[m].plot(t, U[:, 0], lw=0.6)
        ax[m].set_ylabel("x(t)")
        ax[m].set_title(f"{NAMES[m]}, dt = {dt:.2e}")
        a3 = fig3.add_subplot(1, 2, m + 1, projection="3d")
        a3.plot(U[:, 0], U[:, 1], U[:, 2], lw=0.3)
        a3.set_xlabel("x"); a3.set_ylabel("y"); a3.set_zlabel("z")
        a3.set_title(NAMES[m])
    ax[1].set_xlabel("t")
    fig.tight_layout(); fig.savefig(f"{OUT}/task1_x_t.png", dpi=150)
    fig3.tight_layout(); fig3.savefig(f"{OUT}/task1_xyz.png", dpi=150)
    plt.close("all")


# ---------------- 2. Δt を変えたときの x(15), x(30), x(60) ----------------
def task2():
    times = [15.0, 30.0, 60.0]
    I = np.arange(14)
    res = np.zeros((2, len(I), len(times)))
    cache = f"{OUT}/task2_values.npy"          # 計算結果があれば再利用
    done = os.path.exists(cache)
    if done:
        res = np.load(cache)
    for m in (0, 1):
        for i in ([] if done else I):
            dt = 0.01 * 2.0 ** -i
            t, U = solve(m, 0.0, dt, T=max(times), dt_out=5.0)   # t=0,5,...,60 を記録
            for k, tt in enumerate(times):
                res[m, i, k] = U[int(round(tt / 5.0)), 0]
        print(NAMES[m])
        print(" i        dt     x(15)       x(30)       x(60)")
        for i in I:
            print(f"{i:2d} {0.01*2.0**-i:9.2e}" + "".join(f"{v:12.6f}" for v in res[m, i]))
    np.save(f"{OUT}/task2_values.npy", res)

    fig, ax = plt.subplots(1, 3, figsize=(14, 4))
    for k, tt in enumerate(times):
        for m, mk in ((0, "o-"), (1, "s-")):
            ax[k].plot(I, res[m, :, k], mk, label=NAMES[m], ms=4)
        ax[k].set_title(f"x(t={tt:g})")
        ax[k].set_xlabel(r"i   ($\Delta t = 0.01 \times 2^{-i}$)")
    ax[0].set_ylabel("x"); ax[0].legend()
    fig.tight_layout(); fig.savefig(f"{OUT}/task2_x_vs_i.png", dpi=150)

    # 隣り合う i の差 |x^(i) - x^(i-1)|（収束の様子）
    fig, ax = plt.subplots(1, 3, figsize=(14, 4))
    for k, tt in enumerate(times):
        for m, mk in ((0, "o-"), (1, "s-")):
            d = np.abs(np.diff(res[m, :, k]))
            ax[k].semilogy(I[1:], np.maximum(d, 1e-16), mk, label=NAMES[m], ms=4)
        ax[k].set_title(f"|x^(i)(t) - x^(i-1)(t)|,  t={tt:g}")
        ax[k].set_xlabel("i")
    ax[0].legend()
    fig.tight_layout(); fig.savefig(f"{OUT}/task2_diff_vs_i.png", dpi=150)
    plt.close("all")


# ---------------- 3. 初期値の摂動 ε の影響 ----------------
def task3():
    i_use = 8
    dt = 0.01 * 2.0 ** -i_use
    epss = [0.0, 0.1, 0.01, 0.001]
    sol = {}
    for e in epss:
        t, U = solve(1, e, dt)
        sol[e] = U[:, 0]
    # 数値誤差の目安: 同じ ε=0 を Δt/2 で解いた解との差
    _, Uh = solve(1, 0.0, dt / 2)
    num_err = np.abs(Uh[:, 0] - sol[0.0])

    fig, ax = plt.subplots(len(epss), 1, figsize=(10, 9), sharex=True)
    for a, e in zip(ax, epss):
        a.plot(t, sol[0.0], lw=0.6, color="gray", label="eps=0")
        if e != 0.0:
            a.plot(t, sol[e], lw=0.6, color="C3", label=f"eps={e:g}")
        a.set_ylabel("x(t)"); a.legend(loc="upper right")
    ax[-1].set_xlabel("t")
    ax[0].set_title(f"RK4, dt = {dt:.2e}")
    fig.tight_layout(); fig.savefig(f"{OUT}/task3_x_t.png", dpi=150)

    fig, ax = plt.subplots(figsize=(9, 5))
    for e in epss[1:]:
        ax.semilogy(t, np.abs(sol[e] - sol[0.0]) + 1e-17, lw=0.7, label=f"eps={e:g}")
    ax.semilogy(t, num_err + 1e-17, lw=0.7, color="k", label="numerical error (dt vs dt/2, eps=0)")
    ax.set_ylim(1e-17, 1e3); ax.set_xlabel("t"); ax.set_ylabel(r"$|x_\varepsilon(t)-x_0(t)|$")
    ax.legend(fontsize=8)
    fig.tight_layout(); fig.savefig(f"{OUT}/task3_sep.png", dpi=150)
    plt.close("all")

    for e in epss[1:]:
        d = np.abs(sol[e] - sol[0.0])
        k = np.argmax(d > 5.0)
        print(f"eps={e:g}: |x_eps - x_0| が初めて 5 を超える時刻 t = {t[k]:.2f}")
    k = np.argmax(num_err > 1e-3)
    print(f"数値誤差の目安が 1e-3 を超える時刻 t = {t[k]:.2f}")


if __name__ == "__main__":
    for f in (task1, task2, task3):
        t0 = time.time(); f(); print(f.__name__, f"{time.time()-t0:.1f} s")
