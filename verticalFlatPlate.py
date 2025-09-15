import pandas as pd
import numpy as np

g = 9.81 # gravitational accel.

def get_properties(t_i):
    df = pd.read_csv('air_data.csv')
    ind = df[df["T"] == t_i]
    if not ind.empty:
        subset = df.loc[ind.index[0]]
        return subset.values
    if t_i > 1000:
        floor_temp = int(np.floor(t_i/100) * 100)
    else:
        floor_temp = (t_i//50)*50
    ind = df[df["T"] == floor_temp].index[0]
    subset = df.loc[ind:ind+1].to_numpy().T
    # print(subset)
    intp_prop = [t_i]
    for i in range(1, np.shape(subset)[0]):
        intp_prop.append(float(np.interp(t_i, subset[0], subset[i])))
    return intp_prop

def main():
    T_amb = 300
    L = 0.1 # characteristic length of the plate
    A = 0.01
    Q = 4 # W
    q_w = Q/A # flux

    h = 10 # W/m^2K
    h_calc = h
    T_s = q_w / h + T_amb

    for i in range(10):
        if abs(h - h_calc) < 0.01 and i != 0:
            break
        h = h_calc
        T_s = q_w/h + T_amb
        T_f = (T_s + T_amb)/2
        beta = 1/T_f

        nu, k, alpha, Pr = get_properties(T_f)[4:]
        # print(nu, k, Pr)
        Ra = g*beta*(T_s - T_amb)*L**3 * Pr / nu**2
        Gr_star = g*beta*q_w*L**4/(k*nu**2)

        if 10e11 > Gr_star > 10e5:
            Nu = 0.6*(Gr_star * Pr)**(1/5)
            # Nu = 0.68 + 0.67 * Ra**0.25/(1 + (0.492/Pr)**(9/16))**(4/9)
        elif Gr_star > 2*10e13:
            Nu = 0.17*(Gr_star*Pr)**(1/4)
            # Nu = (0.825 + (0.387*Ra**(1/6))/(1 + (0.492/Pr)**(9/16))**(8/27))**2
        else:
            print("Nusselt number out of range")
        h_calc = Nu * k/L
        print("T_s:", T_s, "h_conv:", h_calc)


if __name__ == '__main__':
    main()
