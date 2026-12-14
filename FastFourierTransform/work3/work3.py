import numpy as np
import matplotlib.pyplot as plt

f = 10.0         # 標本化周波数
tau = 1.0 / f    # 標本化周期
N = 256
fc = 1.0 / (2 * tau)   # ナイキスト周波数



#問題２のFFT
def bit_reverse(n, N):
    K = int(np.log2(N))
    r = 0
    for _ in range(K):
        r = (r << 1) | (n & 1)
        n = n >> 1
    return r

def fft(xn):
    N = len(xn)
    K = int(np.log2(N))

    X = np.zeros(N, dtype=complex)
    for n in range(N):
        X[bit_reverse(n, N)] = xn[n]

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





def periodogram(xn):
    X = fft(xn)
    P = np.abs(X)**2 / N**2
    S = np.zeros(N // 2 + 1)
    S[0] = P[0]
    for k in range(1, N // 2):
        S[k] = P[k] + P[N - k]   # |X_k|^2 + |X_{N-k}|^2
    S[N // 2] = P[N // 2]
    return S

t = np.arange(N) * tau
fk = np.arange(N // 2 + 1) / (N * tau)

cases = [("i", "f/10", f / 10), ("ii", "f/√14", f / np.sqrt(14)), ("iii", "f/√10", f / np.sqrt(10))]

fig, axes = plt.subplots(3, 1, figsize=(7, 9), sharex=True)

for (label, name, fs), ax in zip(cases, axes):
    xn = 0.5 * np.cos(np.pi * fs * t) + 0.25 * np.sin(2 * np.pi * fs * t) + np.cos(2 * np.sqrt(3) * np.pi * fs * t) / 6
    S = periodogram(xn)

    # x(t) の各成分の周波数とパワー A^2/2
    freqs = [fs / 2, fs, np.sqrt(3) * fs]
    powers = [0.5**2 / 2, 0.25**2 / 2, (1 / 6)**2 / 2]

    print(f"({label}) fs = {name} = {fs:.4f}")
    for fr, pw in zip(freqs, powers):
        fa = fr % f
        if fa > f / 2:
            fa = f - fa   # 折り返し後の位置
        print(f"  周波数 {fr:.4f} → 現れる位置 {fa:.4f}, パワー {pw:.5f}")
    print(f"  ΣS_k = {S.sum():.5f}, (1/N)Σx_n^2 = {np.mean(xn**2):.5f}")

    ax.plot(fk, S, "o-", ms=3, lw=1, label="periodogram")
    ax.vlines(freqs, 0, powers, colors="r", linestyles="--", label="PSD of x(t)")
    ax.axvline(fc, color="gray")
    ax.set_xlim(0, 6)
    ax.set_ylabel("PSD")
    ax.set_title(f"({label}) fs = {name} = {fs:.3f}")
    ax.legend()

axes[-1].set_xlabel("frequency")
fig.tight_layout()
plt.savefig("work3.png")
plt.show()
