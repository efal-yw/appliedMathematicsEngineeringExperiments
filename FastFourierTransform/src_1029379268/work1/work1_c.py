import numpy as np

def xA(t) : return t - np.floor(t)

def xB(t) : return np.abs(np.cos(np.pi / 2 * t))

def xAM(t, M):
    k = np.arange(1, M + 1)
    return 1 / 2 - np.sum(np.sin(2 * np.pi * np.outer(t, k)) / (np.pi * k), axis=1)

def xBM(t, M):
    k = np.arange(1, M + 1)
    a = (-1)**(k + 1) * 4 / (np.pi * (4 * k**2 - 1))
    return 2 / np.pi + np.sum(a * np.cos(np.pi * np.outer(t, k)), axis=1)


Ms = [10, 100, 1000, 10000]
eA = []
eB = []
for M in Ms:
    t = np.linspace(1 - 5 / M, 1, 2001, endpoint=False)
    eA.append(max(xAM(t, M)) - 1)
    t = np.linspace(-1, 1, 2001)
    eB.append(max(np.abs(xBM(t, M) - xB(t))))
    print(M, eA[-1], eB[-1], 2 / (np.pi * (2 * M + 1)))


import matplotlib.pyplot as plt

fig, ax = plt.subplots(1, 2, figsize=(10, 4))
for M in [10, 100, 1000]:
    t = np.linspace(1 - 5 / M, 1, 2000, endpoint=False)
    ax[0].plot(M * (t - 1), xAM(t, M), label="M=" + str(M))
ax[0].axhline(1, color="k", lw=0.8)
ax[0].axhline(1.0895, color="k", ls=":", lw=0.8)
ax[0].set_xlabel("M(t-1)")
ax[0].set_ylabel("x_M(t)")
ax[0].set_title("A: near t=1")
ax[0].legend()
ax[1].loglog(Ms, eA, "o-", label="A: max x_M - 1")
ax[1].loglog(Ms, eB, "s-", label="B: max|x_M - x|")
ax[1].set_xlabel("M")
ax[1].legend()
fig.tight_layout()
fig.savefig("work1_c.png")
