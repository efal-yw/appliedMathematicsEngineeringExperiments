import numpy as np


def N(i):
    return 2**i

def t(i):
    return [float(1/(2**i))*j for j in range(0, 2**i +1)]
#t(i)[n]=delta_t_i*n 離散時間の集合


def FE(t):
    U = np.zeros(len(t))
    U[0]=1
    dt = t[1]-t[0]
    for i in range(len(t)-1):
        U[i+1] = U[i] + U[i]*dt
    return U

def AB3(t):
    U = np.zeros(len(t))
    U[0]=1
    dt = t[1]-t[0]
    U[1] = np.exp(dt)
    U[2] = np.exp(2*dt)
    for i in range(len(t)-3):
        U[i+3]= U[i+2] + dt*(23*U[i+2]-16*U[i+1]+5*U[i])/12
    return U

def AB2(t):
    U = np.zeros(len(t))
    U[0]=1
    dt = t[1]-t[0]
    U[1] = U[0] + U[0]*dt
    for i in range(len(t)-2):
        U[i+2]= U[i+1] + dt*(3*U[i+1]-1*U[i])/2
    return U

def Heun(t):
    U = np.zeros(len(t))
    U[0]=1
    dt = t[1]-t[0]
    for i in range(len(t)-1):
        U_ = U[i] + U[i]*dt
        U[i+1]=U[i]+(U[i]+U_)*dt/2
    return U

def RK4(t):
    U = np.zeros(len(t))
    U[0]=1
    dt = t[1]-t[0]
    for i in range(len(t)-1):
        F1=U[i]
        F2=U[i]+F1*dt/2
        F3=U[i]+F2*dt/2
        F4=U[i]+F3*dt
        U[i+1]=U[i]+(F1+2*F2+2*F3+F4)*dt/6
    return U

RESULTS = [["i","E_FE","E_AB2","E_AB3","E_Heun","E_RK4"]]
for i in range(1,11):
    ts = t(i)
    n = N(i)
    U = np.exp(ts)
    U_FE = FE(ts)
    U_AB2 = AB2(ts)
    U_AB3 = AB3(ts)
    U_Heun = Heun(ts)
    U_RK4 = RK4(ts)
    DATA = [U_FE, U_AB2, U_AB3, U_Heun, U_RK4]
    Error = [i]
    for d in DATA:
        Error.append(np.abs(d[n]-U[n]))
    RESULTS.append(Error)

header = RESULTS[0]
print(f"{header[0]:>3}" + "".join(f"{h:>12}" for h in header[1:]))#こんな便利な書き方があるんやね
for r in RESULTS[1:]:
    print(f"{r[0]:>3}" + "".join(f"{e:>12.3e}" for e in r[1:]))
