import numpy as np
import matplotlib.pyplot as plt

# 코드 작성 전 Chat gpt에게 강의자료에서의 로트카-볼테라 코드 해석 내용을 물어봄

# Chat gpt 프롬포트:
# 대상 반도체: 실리콘(Si) 반도체
# 분석 조건: 시간에 따른 전자와 정공의 농도 및 전기전도도 변화
# 이 조건으로 로트카–볼테라 응용 수학 모델, 계수의 의미, Python 시뮬레이션 코드를 설계해 줘.


# # 전자와 정공의 생성 및 재결합 방정식
# def lveq(t, y):

#     n = y[0]  # 전자 농도
#     p = y[1]  # 정공 농도

#     dydt0 = Gn - kr*n*p - n/tau_n
#     dydt1 = Gp - kr*n*p - p/tau_p

#     return np.array([dydt0, dydt1])

# 조건 설정
Gn0 = 10
Gp0 = 5
kr = 0.01
tau_n = 2
tau_p = 4


# 반도체에 빛을 비추는 상황을 적용했을 때의 전하 운반자 농도 변화율
# 파이썬 코드 구현을 물어봄
def lveq(t, y):
    n = y[0]
    p = y[1]

    # 5초 동안 빛을 비추고 이후에는 끔 (반복)
    if  (t % 10) < 5:
        Gn = Gn0
        Gp = Gp0
    else:
        Gn = 0
        Gp = 0

    dydt0 = Gn - kr*n*p - n/tau_n
    dydt1 = Gp - kr*n*p - p/tau_p

    return np.array([dydt0, dydt1])


# RK4 수치해석 함수 (강의자료 코드 활용)
# 시간에 따른 농도 변화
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

# 초기조건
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
