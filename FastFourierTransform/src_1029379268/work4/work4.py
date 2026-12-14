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

f = 10
tau = 1 / (5 * f)

deltas = [0.2, 0.1, 0.05]
windows = ["rect", "parzen", "hann"]

def x(t, delta) : return np.sin(2 * np.pi * (f - delta) * t) + np.sin(2 * np.pi * (f + delta) * t)

def w(name, N):
    n = np.arange(N)
    if name == "rect":
        return np.ones(N)
    if name == "parzen":
        return 1 - np.abs((n - (N - 1) / 2) / ((N + 1) / 2))
    if name == "hann":
        return (1 - np.cos(2 * np.pi * n / (N - 1))) / 2

def S(delta, N, name):
    X = fft(w(name, N) * x(np.arange(N) * tau, delta))
    Wss = N * np.sum(w(name, N)**2)
    s = np.abs(X[:N//2 + 1])**2
    s[1:N//2] += np.abs(X[N-1:N//2:-1])**2
    return np.arange(N//2 + 1) / (N * tau), s / Wss

def peaks(fk, s, delta):
    tol = min(fk[1], delta)
    p = [k for k in range(1, len(s) - 1) if s[k] > s[k-1] and s[k] >= s[k+1]]
    L = [k for k in p if abs(fk[k] - (f - delta)) <= tol]
    R = [k for k in p if abs(fk[k] - (f + delta)) <= tol]
    if len(L) == 0 or len(R) == 0:
        return None
    l = L[np.argmax(s[L])]
    r = R[np.argmax(s[R])]
    if l == r:
        return None
    return l, r

def resolved(fk, s, delta):
    lr = peaks(fk, s, delta)
    if lr == None:
        return False
    l, r = lr
    return min(s[l:r+1]) <= min(s[l], s[r]) / 2

def Nc(delta, name):
    N = 256
    while True:
        fk, s = S(delta, N, name)
        if resolved(fk, s, delta):
            return N
        N = N * 2


table = {}
for name in windows:
    for delta in deltas:
        table[(name, delta)] = Nc(delta, name)
    print(name, [table[(name, delta)] for delta in deltas])

for delta in deltas:
    for name in windows:
        for N in [table[(name, delta)] // 2, table[(name, delta)]]:
            fk, s = S(delta, N, name)
            lr = peaks(fk, s, delta)
            if lr == None:
                print(delta, name, N, 2 * delta * N * tau)
            else:
                l, r = lr
                print(delta, name, N, 2 * delta * N * tau, min(s[l:r+1]) / min(s[l], s[r]), fk[l], fk[r], s[l], s[r])

for name in windows:
    print(name, [table[(name, delta)] * delta for delta in deltas])

for name in windows:
    N = 256
    W = np.abs(fft(np.concatenate([w(name, N), np.zeros(N * 63)])))**2
    W = W[:N * 32] / W[0]
    i = np.argmax(np.diff(W) > 0)
    fk, s = S(0.1, 4096, name)
    print(name, i / 64, 10 * np.log10(max(W[i:])), s[np.argmin(np.abs(fk - 9))], sum(s))


import matplotlib.pyplot as plt

delta = 0.2
t = np.linspace(0, 10, 4000)
plt.figure(figsize=(9, 3))
plt.plot(t, x(t, delta), lw=0.6, label="x(t)")
plt.plot(t, 2 * np.cos(2 * np.pi * delta * t), "r--", label="±2cos(2πδt)")
plt.plot(t, -2 * np.cos(2 * np.pi * delta * t), "r--")
plt.xlabel("t")
plt.legend(loc="upper left", bbox_to_anchor=(1, 1))
plt.tight_layout()
plt.savefig("fig4a.png")

for delta in deltas:
    fig, ax = plt.subplots(3, 2, figsize=(9, 8))
    for i in range(3):
        name = windows[i]
        for j in range(2):
            N = table[(name, delta)] // 2 * (j + 1)
            fk, s = S(delta, N, name)
            m = np.abs(fk - f) <= 8 * delta
            ax[i, j].plot(fk[m], s[m], "o-", ms=3)
            ax[i, j].axvline(f - delta, color="r", ls="--", lw=0.8)
            ax[i, j].axvline(f + delta, color="r", ls="--", lw=0.8)
            ax[i, j].set_title(name + ", N=" + str(N))
            ax[i, j].set_xlabel("f")
    fig.suptitle("δ=" + str(delta))
    fig.tight_layout()
    fig.savefig("fig4b_delta" + str(delta) + ".png")

plt.figure(figsize=(5, 4))
for name in windows:
    plt.loglog(deltas, [table[(name, delta)] for delta in deltas], "o-", label=name)
plt.loglog(deltas, [51.2 / delta for delta in deltas], "k:", label="51.2/δ")
plt.loglog(deltas, [102.4 / delta for delta in deltas], "k--", label="102.4/δ")
plt.xlabel("δ")
plt.ylabel("Nc")
plt.legend()
plt.tight_layout()
plt.savefig("fig4c.png")

plt.figure(figsize=(8, 4))
for name in windows:
    fk, s = S(0.1, 4096, name)
    m = np.abs(fk - f) < 2
    plt.semilogy(fk[m], s[m], lw=0.9, label=name)
plt.ylim(1e-10, 1)
plt.xlabel("f")
plt.legend()
plt.tight_layout()
plt.savefig("fig4d.png")
