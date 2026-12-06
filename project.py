
import numpy as np
import matplotlib.pyplot as plt


# 전자와 정공의 생성 및 재결합 방정식
Gn0 = 10
Gp0 = 5
kr = 0.01
tau_n = 2
tau_p = 4

# # 전자와 정공의 생성 및 재결합 방정식
# def lveq(t, y):

#     n = y[0]  # 전자 농도
#     p = y[1]  # 정공 농도

#     dydt0 = Gn - kr*n*p - n/tau_n
#     dydt1 = Gp - kr*n*p - p/tau_p

#     return np.array([dydt0, dydt1])

def lveq(t, y):
    n = y[0]
    p = y[1]

    # 5초 동안 빛을 비추고 이후에는 끔
    if  (t % 10) < 5:
        Gn = Gn0
        Gp = Gp0
    else:
        Gn = 0
        Gp = 0

    dydt0 = Gn - kr*n*p - n/tau_n
    dydt1 = Gp - kr*n*p - p/tau_p

    return np.array([dydt0, dydt1])


# RK4 수치해석 함수
def RK4(f, h, t0, tmax, y0):

    n = int((tmax - t0)/h)
    t = t0
    y = y0
    m = len(y0)

    tsol = np.zeros(n+1)
    ysol = np.zeros([n+1, m])

    tsol[0] = t
    ysol[0, :] = y

    for i in range(n):

        k1 = f(t, y)
        k2 = f(t+0.5*h, y+0.5*h*k1)
        k3 = f(t+0.5*h, y+0.5*h*k2)
        k4 = f(t+h, y+h*k3)

        y = y + h*(k1 + 2*k2 + 2*k3 + k4)/6

        t = t+h

        tsol[i+1] = t
        ysol[i+1, :] = y

    return tsol, ysol

h = 0.01
t0, tmax = 0, 20
y0 = np.array([0.0, 0.0])

t, y = RK4(lveq, h, t0, tmax, y0)


# 그래프 출력
plt.plot(t, y[:,0], label='Electron (n)')
plt.plot(t, y[:,1], label='Hole (p)')

plt.xlabel('Time (t)')
plt.ylabel('Concentration')
plt.legend()
plt.title('Electron and Hole Concentration')
plt.grid()
plt.show()