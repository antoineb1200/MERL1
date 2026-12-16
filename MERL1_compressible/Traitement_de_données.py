import h5py
import matplotlib.pyplot as plt

import math
import numpy as np
import matplotlib.cm as cm
from matplotlib.collections import PolyCollection

def affichage_champs(W, connectivite, x_vertex, y_vertex,title):
    verts = np.stack((x_vertex[connectivite],y_vertex[connectivite]),axis = -1)

    cmap = cm.get_cmap('viridis')

    fig, ax = plt.subplots()
    pc = PolyCollection(verts, array=np.asarray(W), cmap=cmap,
                        edgecolors="face", linewidths=0.2,antialiased=False)
    ax.add_collection(pc)
    ax.autoscale_view()
    ax.set_aspect("equal")
    fig.colorbar(pc, ax=ax)
    ax.set_title(title)

with h5py.File("Cas_NACA0012_Euler_M=0.5_L1_global_Hl.h5", "r") as f:
    # groupe
    m = f["mesh"]

    # datasets
    x_vertex = m["x_vertex"][:]
    y_vertex = m["y_vertex"][:]
    z_vertex = m["z_vertex"][:]

    x_cell = m["x_cell"][:]
    y_cell = m["y_cell"][:]
    z_cell = m["z_cell"][:]
    A_cell = m["A_cell"][:]

    connectivite = m["connectivite"][:]

    front = m["frontiere/front"][:]
    index_L = m["frontiere/index_L"][:]
    index_R = m["frontiere/index_R"][:]

    front_lim = m["frontiere_CL/front_CL"][:]
    type_front = m["frontiere_CL/type_front"][:]
    index_limite = m["frontiere_CL/index_limite"][:]
    d_limite = m["frontiere_CL/distance_limite"][:]

    rho = m["Champs/rho"][:]
    rhoU = m["Champs/rhoU"][:]
    rhoV = m["Champs/rhoV"][:]
    rhoW = m["Champs/rhoW"][:]
    rhoE = m["Champs/rhoE"][:]

    residu_rho = m["Residu/res_rho"][:]
    residu_rhoU = m["Residu/res_rhoU"][:]
    residu_rhoV = m["Residu/res_rhoV"][:]
    residu_rhoW = m["Residu/res_rhoW"][:]
    residu_rhoE = m["Residu/res_rhoE"][:]

connectivite = connectivite.reshape(-1, 4)

gamma = 1.4
R_gaz = 287.05
cp = gamma/(gamma - 1)*R_gaz
cv = R_gaz/(gamma - 1)

M0 = 0.5
T0 = 288 # -15°C
p0 = 101235
rho0 = p0 / (R_gaz * T0)
a0 = math.sqrt(gamma * R_gaz * T0)
U0 = M0 * a0

p_dyn = 1/2 * rho0 * U0 * U0

u_field = rhoU/rho
v_field = rhoV/rho
w_field = rhoW/rho
T_field = (rhoE/rho - (u_field*u_field + v_field*v_field + w_field*w_field)/2)/cv
p_field = rho*T_field*R_gaz

p_inf = rho0*R_gaz*T0
s = (p_field / p_inf) * (rho0 / rho)**gamma - 1

norm = 0
denom = 0

for i in range(len(s)):
    norm += s[i]*s[i] * A_cell[i]
    denom += A_cell[i]

norm = math.sqrt(norm/denom)
print(norm)

# nf_lim = len(index_limite)

# Fx = 0
# Fy = 0

# for i in range(nf_lim):
#     if type_front[i] >= 2 and type_front[i] <= 4:
#         L = front_lim[i,0]

#         Fx += p_field[index_limite[i]]*L*front_lim[i,1]
#         Fy += p_field[index_limite[i]]*L*front_lim[i,2]

# Fx /= p_dyn
# Fy /= p_dyn

# print("Fx = ",Fx)
# print("Fy = ",Fy)

# fig, ax = plt.subplots()

# ax.plot(residu_rho, label="rho")
# ax.plot(residu_rhoU, label="momX")
# ax.plot(residu_rhoV, label="momY")
# ax.plot(residu_rhoW, label="momZ")
# ax.plot(residu_rhoE, label="Energy")

# ax.grid()
# ax.legend()
# ax.set_yscale("log")

# affichage_champs(rho, connectivite, x_vertex, y_vertex, "density")
# affichage_champs(rhoU, connectivite, x_vertex, y_vertex, "mom X")
# affichage_champs(rhoV, connectivite, x_vertex, y_vertex, "mom Y")
# affichage_champs(rhoW, connectivite, x_vertex, y_vertex, "mom Z")
# affichage_champs(rhoE, connectivite, x_vertex, y_vertex, "energy")

# plt.show()
