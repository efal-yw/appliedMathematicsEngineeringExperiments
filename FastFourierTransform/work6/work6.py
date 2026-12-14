import numpy as np

def bit_reverse(n, K):
    r = 0
    for _ in range(K):
        r = (r << 1) | (n & 1)
        n >>= 1
    return r

def fft(x):
    N = len(x)
    K = int(np.log2(N))
    X = np.zeros(N, dtype=complex)
    for n in range(N):
        X[bit_reverse(n, K)] = x[n]
    for k in range(1, K + 1):
        L = 2**k
        h = L // 2
        for s in range(0, N, L):
            for g in range(h):
                W = np.exp(-2j * np.pi * g / L)
                A = X[s + g]
                B = W * X[s + g + h]
                X[s + g] = A + B
                X[s + g + h] = A - B
    return X

data = np.loadtxt("../SPECMAPStack.tab", skiprows=10, encoding="utf-8")
t = data[:, 0]
x = data[:, 1]
tau = t[1] - t[0]

N = 2**int(np.log2(len(x)))

def w(N):
    n = np.arange(N)
    return (1 - np.cos(2 * np.pi * n / (N - 1))) / 2

def S(start):
    X = fft(w(N) * x[start:start + N])
    Wss = N * np.sum(w(N)**2)
    s = np.abs(X[:N//2 + 1])**2
    s[1:N//2] += np.abs(X[N-1:N//2:-1])**2
    return np.arange(N//2 + 1) / (N * tau), s / Wss

def peaks(start):
    fk, s = S(start)
    p = [k for k in range(4, N//2) if s[k] > s[k-1] and s[k] >= s[k+1]]
    p = sorted(p, key=lambda k: -s[k])[:3]
    return sorted(p)

starts = np.linspace(0, len(x) - N, 5).astype(int)
P = np.array([[N * tau / k for k in peaks(start)] for start in starts])

print(len(x), N, tau, 1 / (N * tau))
for i in range(len(starts)):
    print(t[starts[i]], t[starts[i] + N - 1], peaks(starts[i]), P[i])
print(np.mean(P, axis=0))


import matplotlib.pyplot as plt

plt.figure(figsize=(9, 3))
plt.plot(t, x, lw=0.8)
plt.xlabel("Age [ka BP]")
plt.ylabel(r"$\delta^{18}$O [‰]")
plt.xlim(t[0], t[-1])
plt.tight_layout()
plt.savefig("fig6a.png")

fk, s = S(0)
plt.figure(figsize=(8, 4))
plt.semilogy(fk, s, "o-", ms=3, lw=0.8)
for k in peaks(0):
    plt.axvline(fk[k], color="r", ls="--", lw=0.8)
    plt.text(fk[k], s[k] * 2, str(round(N * tau / k, 1)) + " ka", ha="center")
plt.axvspan(0, 3.5 / (N * tau), color="gray", alpha=0.2)
plt.xlim(0, 0.07)
plt.ylim(1e-6, 2)
plt.xlabel("f [1/ka]")
plt.ylabel("S")
plt.title(str(int(t[0])) + "–" + str(int(t[N - 1])) + " ka BP, N=" + str(N))
plt.tight_layout()
plt.savefig("fig6b.png")

plt.figure(figsize=(8, 4))
for start in starts:
    fk, s = S(start)
    plt.semilogy(fk, s, lw=0.9, label=str(int(t[start])) + "–" + str(int(t[start + N - 1])) + " ka BP")
plt.axvspan(0, 3.5 / (N * tau), color="gray", alpha=0.2)
plt.xlim(0, 0.07)
plt.ylim(1e-6, 2)
plt.xlabel("f [1/ka]")
plt.ylabel("S")
plt.legend(loc="upper right")
plt.tight_layout()
plt.savefig("fig6c.png")
