import numpy as np
import math
import matplotlib.pyplot as plt
import ctypes as CT
import h5py
import time
import matplotlib.cm as cm
from matplotlib.collections import PolyCollection

import Def_struct as df


lib = CT.CDLL("./solver_inc.dll")

def norm(u):
    n = math.sqrt(u[0]**2 + u[1]**2)
    return n

def proj_dist_ortho(x_f1, y_f1, x_f2, y_f2, x_c, y_c):
    if x_f1 == x_f2:
        y_t = y_c
        x_t = x_f1
    elif y_f1 == y_f2:
        x_t = x_c
        y_t = y_f1

    else:
        a1 = (y_f2 - y_f1)/(x_f2 - x_f1)
        b1 = y_f2 - a1 * x_f2
        a2 = - 1/a1
        b2 = y_c - a2 * x_c

        x_t = (b1 - b2)/(a2 - a1)
        y_t = a2 * x_t + b2

    d = math.sqrt((x_t - x_c)**2 + (y_t - y_c)**2)
    return d

def scal(u,v):
    s = u[0]*v[0] + u[1]*v[1]
    return s

def affichage_champs(W, connectivite, x_vertex, y_vertex, title):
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

with h5py.File("Maillage_conduite.h5", "r") as f:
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
    distance_wall = m["distance_wall"][:]

    nc = m["nc"][:]
    nf = m["nf"][:]
    nf_lim = m["nf_lim"][:]

    front_tab = m["frontiere/front"][:]
    index_L = m["frontiere/index_L"][:]
    index_R = m["frontiere/index_R"][:]
    d_ctc = m["frontiere/d_ctc"][:]

    front_limite = m["frontiere_CL/front_CL"][:]
    type_front = m["frontiere_CL/type_front"][:]
    index_limite = m["frontiere_CL/index_limite"][:]
    d_limite = m["frontiere_CL/distance_limite"][:]

# Paramètres simulation
t = 0
max_ite = 10000
freq_ite = 50
CFL_conv = 0.9
CFL_diff = 0.9

# Conditions limites
U = 5
incidence = 2 * math.pi / 180
Re = 1000
nu = U/Re # L = c = 1
# nu = 1.85E-5

p_in = 10
p_out = 0

nu_diff = nu

# Initialisation champs ===================================================================================================================
idx_voisin = np.zeros((nc[0],4), dtype=np.int32)
coef_voisin = np.zeros((nc[0],4))
a_front = np.zeros((nc[0],4))
cmpt = np.zeros(nc[0])
a_cell = np.zeros(nc[0])

for i in range(nf[0]):
    iL = int(index_L[i])
    iR = int(index_R[i])
    dx = d_ctc[i,0]
    dy = d_ctc[i,1]
    dz = d_ctc[i,2]
    d = math.sqrt(dx*dx + dy*dy + dz*dz)
    a_front[iL,int(cmpt[iL])] = front_tab[i,0]/d
    a_front[iR,int(cmpt[iR])] = front_tab[i,0]/d
    idx_voisin[iL,int(cmpt[iL])] = iR
    idx_voisin[iR,int(cmpt[iR])] = iL
    coef_voisin[iL,int(cmpt[iL])] = iR
    coef_voisin[iR,int(cmpt[iR])] = iL
    a_cell[iL] += a_front[iL,int(cmpt[iL])]
    a_cell[iR] += a_front[iR,int(cmpt[iR])]

    cmpt[iL] += 1
    cmpt[iR] += 1

for i in range(nf_lim[0]):
    il = int(index_limite[i])
    if type_front[i] == 0: # wall no-slip
        idx_voisin[il,int(cmpt[il])] = -1
    if type_front[i] == 1: # wall slip
        idx_voisin[il,int(cmpt[il])] = -2
    if type_front[i] == 2: # outlet
        idx_voisin[il,int(cmpt[il])] = -3
    if type_front[i] == 3: # velocity inlet
        idx_voisin[il,int(cmpt[il])] = -4
    if type_front[i] == 4: # pressure inlet
        idx_voisin[il,int(cmpt[il])] = -5
    
    a_front[il,int(cmpt[il])] = front_limite[i,0]/(d_limite[i])
    a_cell[il] += a_front[il,int(cmpt[il])]

    cmpt[il] += 1

# Initialisation champs ===================================================================================================================
u = np.ones(nc[0]) * U * math.cos(incidence)
v = np.ones(nc[0]) * U * math.sin(incidence)
w = np.zeros(nc[0])
nut = np.ones(nc[0]) * 3 *nu

p = np.zeros(nc[0])

CFL_conv_tab = np.zeros(nc[0])
CFL_diff_tab = np.zeros(nc[0])
dt = np.zeros(nc[0])
lambda_impl = np.zeros(nc[0])

du_dt = np.zeros(nc[0])
dv_dt = np.zeros(nc[0])
dw_dt = np.zeros(nc[0])
dnut_dt = np.zeros(nc[0])

u_star = np.zeros(nc[0])
v_star = np.zeros(nc[0])
w_star = np.zeros(nc[0])
new_p = np.zeros(nc[0])

rhs_mat = np.zeros(nc[0])

grad_u = np.zeros((nc[0],3))
grad_v = np.zeros((nc[0],3))
grad_w = np.zeros((nc[0],3))
grad_p = np.zeros((nc[0],3))
grad_nut = np.zeros((nc[0],3))

residu_x = np.zeros(math.floor(max_ite/freq_ite))
residu_y = np.zeros(math.floor(max_ite/freq_ite))
residu_z = np.zeros(math.floor(max_ite/freq_ite))
residu_p = np.zeros(math.floor(max_ite/freq_ite))
residu_nut = np.zeros(math.floor(max_ite/freq_ite))

vort_z = np.zeros(nc[0])

index_L = np.ascontiguousarray(np.asarray(index_L, dtype = np.int32))
index_R = np.ascontiguousarray(np.asarray(index_R, dtype = np.int32))
index_limite = np.ascontiguousarray(np.asarray(index_limite, dtype = np.int32))

# # Initialisation spécial cas vortex
# u = U*np.sin(x_cell)*np.cos(y_cell)
# v = - U*np.cos(x_cell)*np.sin(y_cell)

# Paramètres simulation
index_equation = np.ones(1, dtype=np.int32)*1 # 0 = Euler, 1 = Navier-Stokes
index_conv = np.ones(1, dtype=np.int32)*0 # 0 = Upwind, 1 = Rhusanov, 2 = Roe, 3 = Godunov
index_limiteur = np.ones(1, dtype=np.int32)*1 # 0 = Sans limiteur, 1 = van albada, 2 = van Leer
index_turbulence = np.ones(1, dtype=np.int32)*0 # 0 = Aucun, 1 = Spalart-Allmaras
index_pression = np.ones(1, dtype=np.int32)*1 # 0 = Jacobi, 1 = SOR
index_temp = np.ones(1, dtype=np.int32)*0 # 0 = Explicite global, 1 = Explicite local

U_in = np.array([U * math.cos(incidence), U * math.sin(incidence), 0])
p_in = np.ones(1, dtype=np.float64)*p_in
p_out = np.ones(1, dtype=np.float64)*p_out
nut_in = np.ones(1, dtype=np.float64)*3*nu

CFL_conv = np.ones(1)*CFL_conv
CFL_diff = np.ones(1)*CFL_diff

rho = np.ones(1, dtype=np.float64)*1 
nu = np.ones(1, dtype=np.float64)*nu
max_ite_p = np.ones(1, dtype=np.int32)*15000 # Nombre d'itérations max pour la convergence du champs de pression
res_min = np.ones(1, dtype=np.float64)*1.5E-7 # Résidu à partir du quel le champs de pression est considéré comme convergé
omega_relax = np.ones(1, dtype=np.float64)*1.9 # Paramètre de relaxation (uniquement utilisé pour le SOR)

max_ite = np.ones(1, dtype = np.int32)*max_ite
freq_ite = np.ones(1, dtype = np.int32)*freq_ite

n_cell = np.ones(1, dtype = np.int32)*nc

f = np.float64
i = np.int32

Vertex = df.Coo_array(df.pt(x_vertex,f),df.pt(y_vertex,f),df.pt(z_vertex,f))
Cell = df.Coo_array(df.pt(x_cell,f),df.pt(y_cell,f),df.pt(z_cell,f))
front = df.front(df.pt(front_tab,f),df.pt(index_L,i),df.pt(index_R,i),df.pt(d_ctc,f))

dict_lim = df.Dict_limite((CT.c_double*3)(*U_in), df.pt(p_in,f), df.pt(p_out,f), df.pt(nut_in,f))
front_lim = df.front_limite(df.pt(front_limite,f),df.pt(index_limite,i),df.pt(d_limite,f),df.pt(type_front,i),dict_lim)

mesh = df.MeshData(Vertex,Cell,df.pt(A_cell,f),df.pt(idx_voisin,i),df.pt(a_front,f),df.pt(a_cell,f),front,front_lim,df.pt(distance_wall,f),df.pt(nc,i),df.pt(nf,i),df.pt(nf_lim,i))

CFL_tab = df.CFL_tab(df.pt(dt,f),df.pt(CFL_conv_tab,f),df.pt(CFL_diff_tab,f),df.pt(CFL_conv,f),df.pt(CFL_diff,f))
P = df.Primitive(df.pt(u,f),df.pt(v,f),df.pt(w,f),df.pt(p,f))
dU_dt = df.Speed(df.pt(du_dt,f),df.pt(dv_dt,f),df.pt(dw_dt,f))
P_star = df.Primitive(df.pt(u_star,f),df.pt(v_star,f),df.pt(w_star,f),df.pt(new_p,f))
res_P = df.Primitive(df.pt(residu_x,f),df.pt(residu_y,f),df.pt(residu_z,f),df.pt(residu_p,f))
grad_P = df.Gradient_Primitive(df.pt(grad_u,f),df.pt(grad_v,f),df.pt(grad_w,f),df.pt(grad_p,f))

Turb = df.Turbulence(df.pt(nut,f),df.pt(dnut_dt,f),df.pt(grad_nut,f),df.pt(residu_nut,f),df.pt(lambda_impl,f))

field = df.Fields(CFL_tab,P,dU_dt,P_star,res_P,df.pt(rhs_mat,f),grad_P,Turb,df.pt(vort_z,f))

Const = df.Constant(df.pt(rho,f),df.pt(nu,f),df.pt(max_ite_p,i),df.pt(res_min,f),df.pt(omega_relax,f))

dS = df.Data_Simulation(df.pt(max_ite,i),df.pt(freq_ite,i),Const,df.pt(index_equation,i),df.pt(index_conv,i),df.pt(index_limiteur,i),df.pt(index_turbulence,i),df.pt(index_pression,i),df.pt(index_temp,i))

print("Début calcul CFD")
start_time = time.perf_counter()
lib.solve.argtypes = [CT.POINTER(df.MeshData), CT.POINTER(df.Fields), CT.POINTER(df.Data_Simulation)]
lib.solve.restype = None
lib.solve(CT.byref(mesh), CT.byref(field), CT.byref(dS))
end_time = time.perf_counter()

print("Temps de calcul : ",end_time - start_time,"s")

with h5py.File("Cas_consuite.h5", "w") as f:
    # groupe
    m = f.create_group("mesh")

    # datasets
    m.create_dataset("x_vertex", data=x_vertex, dtype="float64")
    m.create_dataset("y_vertex", data=y_vertex, dtype="float64")
    m.create_dataset("z_vertex", data=z_vertex, dtype="float64")
    m.create_dataset("x_cell", data=x_cell, dtype="float64")
    m.create_dataset("y_cell", data=y_cell, dtype="float64")
    m.create_dataset("z_cell", data=z_cell, dtype="float64")
    m.create_dataset("A_cell", data=A_cell, dtype="float64")
    m.create_dataset("connectivite", data=connectivite, dtype="int32")
    m.create_dataset("distance_wall", data=distance_wall, dtype="float64")

    m.create_dataset("nc", data=nc, dtype="int32")
    m.create_dataset("nf", data=nf, dtype="int32")
    m.create_dataset("nf_lim", data=nf_lim, dtype="int32")

    # sous-groupe pour les frontières
    f = m.create_group("frontiere")
    f.create_dataset("front", data=front_tab)
    f.create_dataset("index_L", data=index_L, dtype="int32")
    f.create_dataset("index_R", data=index_R, dtype="int32")
    f.create_dataset("d_ctc", data=d_ctc, dtype="float64")

    # sous-groupe pour les frontières des conditions limites
    f_CL = m.create_group("frontiere_CL")
    f_CL.create_dataset("front_CL", data=front_limite)
    f_CL.create_dataset("type_front", data=type_front)
    f_CL.create_dataset("index_limite", data=index_limite, dtype="int32")
    f_CL.create_dataset("distance_limite", data=d_limite, dtype="float64")

    # sous-groupe pour les champs conservatifs
    f_F = m.create_group("Champs")
    f_F.create_dataset("Pressure", data=p, dtype="float64")
    f_F.create_dataset("SpeedX", data=u, dtype="float64")
    f_F.create_dataset("SpeedY", data=v, dtype="float64")
    f_F.create_dataset("SpeedZ", data=w, dtype="float64")
    f_F.create_dataset("Nut", data=nut, dtype="float64")

    # sous-groupe pour les champs conservatifs
    f_R = m.create_group("Residu")
    f_R.create_dataset("res_P", data=residu_p, dtype="float64")
    f_R.create_dataset("res_U", data=residu_x, dtype="float64")
    f_R.create_dataset("res_V", data=residu_y, dtype="float64")
    f_R.create_dataset("res_W", data=residu_z, dtype="float64")
    f_R.create_dataset("res_nut", data=residu_nut, dtype="float64")

    # sous-groupe pour les champs des dérivés temporelles
    f_R = m.create_group("dW_dt") 
    f_R.create_dataset("dU_dt", data=du_dt, dtype="float64")
    f_R.create_dataset("dV_dt", data=dv_dt, dtype="float64")
    f_R.create_dataset("dW_dt", data=dw_dt, dtype="float64")
    f_R.create_dataset("dnut_dt", data=dnut_dt, dtype="float64")


# Post-traitement
fig, ax = plt.subplots()

ax.plot(residu_p, label="Pression")
ax.plot(residu_x, label="U")
ax.plot(residu_y, label="V")
ax.plot(residu_z, label="W")
ax.plot(residu_nut, label="Turbulence")

ax.grid()
ax.legend()
ax.set_yscale("log")

print("Re = ",U/nu) # rho n'est pas utilisé dans le solveur

affichage_champs(p, connectivite, x_vertex, y_vertex,"Pression")
affichage_champs(vort_z, connectivite, x_vertex, y_vertex,"Vorticité")
affichage_champs(np.sqrt(u*u + v*v), connectivite, x_vertex, y_vertex,"Speed")
affichage_champs(u, connectivite, x_vertex, y_vertex,"U")
affichage_champs(v, connectivite, x_vertex, y_vertex,"V")
affichage_champs(nut, connectivite, x_vertex, y_vertex,"nut")
affichage_champs(rhs_mat, connectivite, x_vertex, y_vertex,"rhs")

# id_x_cell = int((dim_x - 1)*5/6)

# idx_cell_extract = np.zeros(dim_y - 1, dtype = np.int32)

# for i in range(dim_y - 1):
#     idx_cell_extract[i] = int((dim_x - 1)*i + id_x_cell)

# u_expected = (p_in - p_out)/(2*nu*L)* ((h/2)**2 - (y_cell_CGNS - h/2)**2)

# plt.figure()
# plt.plot(y_cell_CGNS[idx_cell_extract], u[idx_cell_extract], 'o-', color = 'red')
# plt.plot(y_cell_CGNS[idx_cell_extract], u_expected[idx_cell_extract], '--', color = 'green')

# rmse = 0
# for i in range(dim_y - 1):
#     rmse += (u_expected[idx_cell_extract[i]] - u[idx_cell_extract[i]])*(u_expected[idx_cell_extract[i]] - u[idx_cell_extract[i]])

# rmse = math.sqrt(rmse/(dim_y - 1))

# print(rmse)
# print(rmse/max(u_expected)*100)

# id_y_cell = np.zeros(dim_x - 1, dtype = np.int32)
# for i in range(dim_x - 1):
#     id_y_cell[i] = i



plt.show()
