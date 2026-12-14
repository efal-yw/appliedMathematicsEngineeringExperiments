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

def w(N):
    n = np.arange(N)
    return (1 - np.cos(2 * np.pi * n / (N - 1))) / 2

def S(x, tau):
    N = len(x)
    X = fft(w(N) * x)
    Wss = N * np.sum(w(N)**2)
    s = np.abs(X[:N//2 + 1])**2
    s[1:N//2] += np.abs(X[N-1:N//2:-1])**2
    return np.arange(N//2 + 1) / (N * tau), s / Wss


y = np.loadtxt("SN_y_tot_V2.0.txt")
m = np.loadtxt("SN_m_tot_V2.0.txt")

tau = 1 / 12
K = int(np.log2(len(m)))
N = 2**K
x = m[:N, 3]
x = x - np.mean(x)
fk, s = S(x, tau)

k = np.argmax(s[1:]) + 1
print("N =", N, ",", m[0, 2], "-", m[N-1, 2])
print("k =", k, ", f =", fk[k], "1/year, T =", 1 / fk[k], "year ->", round(1 / fk[k]), "year")
print("df =", fk[1], "1/year, T(k-1) =", 1 / fk[k-1], ", T(k+1) =", 1 / fk[k+1])


import matplotlib.pyplot as plt

plt.figure(figsize=(10, 3.5))
plt.plot(y[:, 0], y[:, 1])
plt.xlabel("year")
plt.ylabel("sunspot number")
plt.tight_layout()
plt.savefig("work5_a.png")

fig, ax = plt.subplots(2, 1, figsize=(8, 7))
ax[0].plot(fk, s, ".-", ms=3)
ax[0].plot(fk[k], s[k], "ro")
ax[0].set_xlim(0, 1)
ax[0].set_xlabel("f [1/year]")
ax[0].set_ylabel("S")
ax[1].semilogy(fk, s, lw=0.8)
ax[1].plot(fk[k], s[k], "ro")
ax[1].set_xlim(0, 6)
ax[1].set_xlabel("f [1/year]")
ax[1].set_ylabel("S")
fig.tight_layout()
fig.savefig("work5_b.png")
