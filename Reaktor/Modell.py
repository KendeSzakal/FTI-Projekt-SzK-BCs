# Modul betöltés
import json
import numpy as np
from scipy.integrate import solve_ivp
import time as t
import argparse
from pathlib import Path

#Konfig betöltés file-ból
t_start = t.perf_counter()

R = 8.314
e = 2.718
pi = 3.142

#Interface más scripteknek
parser = argparse.ArgumentParser()
parser.add_argument(
    "--programmaticargs", type=json.loads, default=None,
    help="JSON array: [T (K), dV (m3/s), Vrea (m3), PP0s (Pa), system_p (Pa), reactions, RES]",
)
args = parser.parse_args()



if args.programmaticargs is not None:
    T, dV, Vrea, PP0s, system_p, rs, Res = args.programmaticargs

    DIAMHOSSZARANY = 0.07978845608028654
    hossz = (4 * Vrea / (pi * DIAMHOSSZARANY**2)) ** (1 / 3)
    A = Vrea / hossz  # m2
    called = True

else:
    with open(Path(__file__).resolve().with_name("Modell_conf.json"), "r", encoding="utf-8",) as f:
       parameters = json.load(f)

    T = parameters["T [K]"]
    dV = parameters["V. [m3/s]"]
    hossz = parameters["l [m]"]
    PP0s = parameters["PPinit [Pa]"]
    system_p = sum(PP0s)
    rs = parameters["reakciok"]
    d = parameters["d [mm]"]
    Res = parameters["RES"]
    del parameters

    A = (d/1000)**2 * pi /4
    called = False
v_flow = dV/A

if not called:
    print('Config Loaded, ' + f"took {round((t.perf_counter() - t_start) * 1000, 3)} ms")

# paraméter számítások
t_start = t.perf_counter()
n_init = []

for comp in PP0s:
    n = (comp)*A*hossz/(R*T)
    n_init.append(n)

del PP0s
c_init = []

for comp in n_init:
    c = comp/(hossz*A)
    c_init.append(c)

del n_init

rc = []

for r in rs:
    k = r['A [1/s]'] * e ** (-r['Ea [J/mol]']/(R*T))
    rc.append(k)

del rs
k1 = rc[0]
k2 = rc[1]
del rc


if not called:
    print('Calculations ready, ' + f"took {round((t.perf_counter() - t_start) * 1000, 3)} ms\n")

# Differnciálegyenletrendszer
t_start=t.perf_counter()

def miodell_ode(x, C):
    CA, CB, CC, CD, CE = C
    r1 = k1 * CA
    r2 = k2 * CA

    dCA_dx = (-r1-r2)/v_flow
    dCB_dx = r1/v_flow
    dCC_dx = r1/v_flow
    dCD_dx = r2/v_flow
    dCE_dx = r2/v_flow

    return [dCA_dx, dCB_dx, dCC_dx, dCD_dx, dCE_dx]

# Egyenletmegoldás

x_span = (0.0, hossz)
x_eval = np.linspace(0.0, hossz, Res)

solution = solve_ivp(miodell_ode, x_span, c_init, t_eval=x_eval, method="RK45")

tátl = hossz/v_flow
konverzio = (c_init[0] - solution.y[0][-1])/c_init[0]
#s = solution.y[1][-1]/(solution.y[3][-1]+solution.y[1][-1]) #A recirk VCM-et is számolná
celtermek = solution.y[1][-1] - c_init[1]
mellektermek = solution.y[3][-1] - c_init[3]
s = celtermek/(mellektermek+celtermek)

if not called:
    print(f'konverzió: {round(konverzio*100,2)} %\nszelektivitás: {round(s*100, 2)} %\nátlagos tartózkodási idő: {tátl} s\n' )
    print('Differential equations solved, ' + f"took {round((t.perf_counter() - t_start) * 1000, 3)} ms\n")

    import matplotlib.pyplot as plt

    plt.figure(figsize=(9, 5))
    plt.plot(solution.t, solution.y[0], label="1,2-diklóretán", color='red', lw = 2)
    plt.plot(solution.t, solution.y[1], label="Vinil-klorid = HCl", color='blue', lw = 2)
    plt.plot(solution.t, solution.y[3], label="etén = Cl2", color='black', lw = 2)
    #plt.plot(solution.t, (c_init[0] - solution.y[0])/c_init[0]*100, label="konverzió", color='black', lw = 2)
    plt.title("Szimuláció")
    plt.xlabel("Reaktor menti hossz")
    plt.ylabel("Koncentráció")
    plt.grid(True, linestyle="--", alpha=0.6)
    plt.legend()
    plt.tight_layout()
    plt.show()
else:
    for component in solution.y[:, -1]:
        print(f"{component:.8g}")
    print(f"{konverzio: .8g}")
    print(f"{s: .8g}")
