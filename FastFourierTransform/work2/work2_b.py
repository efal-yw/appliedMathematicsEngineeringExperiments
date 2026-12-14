import numpy as np
xn = np.array([1, 1, 1, 1, 0, 0, 0, 0])

def bit_reverse(n, N): #n(10)とn(2)は区別されないよ
    K = int(np.log2(N))
    r=0
    for _ in range(K):
        r = (r<<1) | (n & 1)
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

X_ffts = fft(xn)
print("X_ffts: ", X_ffts)
Xks = np.array([4 if k == 0 else (1-(-1)**k)/(1-np.exp(-1j*np.pi*k/4)) for k in range(8)], dtype=complex)

max_error = np.max(np.abs(X_ffts - Xks))
K_order = -int(np.floor(np.log10(max_error)))
print(f"\n最大誤差 = {max_error:.3e}")