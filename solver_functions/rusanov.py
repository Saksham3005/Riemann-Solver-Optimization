import matplotlib.pyplot as plt
import numpy as np

def rusanov(alpha):

    def primitive_to_conservative(rho, u, p, gamma=1.4):
        E = p/(gamma-1) + 0.5*rho*u*u
        return np.array([rho, rho*u, E])

    def conservative_to_primitive(U, gamma=1.4):
        rho = U[0]
        u = U[1]/rho
        E = U[2]
        p = (gamma-1)*(E - 0.5*rho*u*u)
        return rho, u, p

    def flux(U, gamma=1.4):
        rho, u, p = conservative_to_primitive(U, gamma)
        return np.array([
            rho*u,
            rho*u*u + p,
            u*(U[2] + p)
        ])

    def speed_of_sound(rho, p, gamma = 1.4):

        return np.sqrt(gamma*p/rho)
        
    '''
    U[0] = rho
    U[1] = rho*u
    U[2] = E = p/(gamma - 1) + 0.5*rho*u*u

    '''
    gma = 1.4

    def adaptive_lambda(Ul, Ur, alpha):

        # --- Primitives ---
        rhoL, rhoR = Ul[0], Ur[0]
        uL, uR = Ul[1]/rhoL, Ur[1]/rhoR
        EL, ER = Ul[2], Ur[2]

        pL = (gma - 1.0) * (EL - 0.5 * rhoL * uL**2)
        pR = (gma - 1.0) * (ER - 0.5 * rhoR * uR**2)

        aL = np.sqrt(gma * pL / rhoL)
        aR = np.sqrt(gma * pR / rhoR)


        smax = max(abs(uL)+aL, abs(uR)+aR)

        dS = abs(np.log(pR/rhoR**gma) - np.log(pL/rhoL**gma))

        M = 0.5 * (abs(uL)/aL + abs(uR)/aR)

        KL = rhoL * np.log((rhoL+1e-12)/(rhoR+1e-12))


        Phi = np.tanh(alpha[0]*dS + alpha[1]*M + alpha[2]*KL)
        s_f = smax * (1 + Phi)


        return s_f


    def rusanov_flux(U_L, U_R, gamma, alpha):
        F_L = flux(U_L, gamma)
        F_R = flux(U_R, gamma)

        rhoL, uL, pL = conservative_to_primitive(U_L, gamma)
        rhoR, uR, pR = conservative_to_primitive(U_R, gamma)

        aL = np.sqrt(gamma*pL/rhoL)
        aR = np.sqrt(gamma*pR/rhoR)

        sf = adaptive_lambda(U_L, U_R, alpha)



        return 0.5*(F_L + F_R) - 0.5*sf*(U_R - U_L)

    def calc_dt(dx, a, CFL = 0.5):

        return CFL*dx/abs(a)




    def primitive_to_conservative(rho, u, p, gamma=1.4):

        E = p/(gamma-1) + 0.5*rho*u*u
        return np.array([rho, rho*u, E])

    def conservative_to_primitive(U, gamma=1.4):

        rho = U[0]
        u = U[1]/rho
        E = U[2]
        p = (gamma-1)*(E - 0.5*rho*u*u)
        return rho, u, p

    def speed_of_sound(rho, p, gamma = 1.4):

        return np.sqrt(gamma*p/rho)


    # final loop

    xmin = 0
    xmax = 1
    dx = 0.01
    x = np.arange(xmin + dx/2, xmax + dx/2, dx)

    t_final = 0.028
    # n = int((xmax - xmin)/dx)
    n= len(x)
    gamma = 1.4
    U = np.zeros((n, 3))

    t = 0.0
    N = U.shape[0]

    a = 2

    for i in range(n):
        if x[i] < 0.3:
            rho = 1.0
            u = 0.0
            p = 1.0
        else:
            rho = 0.125
            u = 0.0
            p = 0.1

        U[i] = primitive_to_conservative(rho, u, p, gamma)

    while t< t_final:

        max_speed = 0.0
        for i in range(0, N):

            # print(U.shape)


            rho = U[i, 0]
            u = U[i, 1]/rho
            p = (U[i, 2] - 0.5*u*u*rho)*(gamma - 1)
            a = speed_of_sound(rho, p)
            max_vel = max(max_speed, abs(u)+a)

        dt = calc_dt(dx, max_vel)

        if t + dt > t_final:
            dt = t_final - t

        # boundary conditions

        U[0] = U[1]
        U[-1] = U[-2]

        F = np.zeros((N-1, 3))

        for i in range(N-1):
            UL = U[i]
            UR = U[i+1]

            F[i] = rusanov_flux(UL, UR, 1.4, alpha)


        U_new = U.copy()


        for i in range(1, N-1):

            U_new[i] = U[i] - ((dt/dx)*(F[i] - F[i-1]))

        U = U_new

        t += dt

    return U, x



