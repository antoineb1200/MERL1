import numpy as np
import math
import matplotlib.pyplot as plt
import ctypes as CT
import h5py
import time
import matplotlib.cm as cm
from matplotlib.collections import PolyCollection

import Modification_Maillage_AMR as modif

import Def_struct as df

lib = CT.CDLL("./solver_comp.dll")

def proj_dist_ortho(x_f1,y_f1,x_f2,y_f2,x_c,y_c):
    if x_f1 == x_f2:
        y_t = y_c
        x_t = x_f1
    elif y_f1 == y_f2:
        x_t = x_c
        y_t = y_f1

    else:
        a1 = (y_f2 - y_f1)/(x_f2 - x_f1)
        b1 = y_f2 - a1 * x_f2
        # print(a1,y_f2 - y_f1,x_f2 - x_f1)
        a2 = - 1/a1
        b2 = y_c - a2 * x_c

        x_t = (b1 - b2)/(a2 - a1)
        y_t = a2 * x_t + b2

    d = math.sqrt((x_t - x_c)**2 + (y_t - y_c)**2)
    return d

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

def affichage_maillage(W, connectivite, x_vertex, y_vertex):
    verts = np.stack((x_vertex[connectivite],y_vertex[connectivite]),axis = -1)

    fig, ax = plt.subplots()
    pc = PolyCollection(verts,
                        edgecolors="face", linewidths=0.2, antialiased=False)
    ax.add_collection(pc)
    ax.autoscale_view()
    ax.set_aspect("equal")
    fig.colorbar(pc, ax=ax)
    ax.set_title("Maillage")

def algo_traitement_distance(d0, d1, d2, d3, x_center, y_center, L_front, eps):
    elem = np.array([d0,
                     d1,
                     d2,
                     d3])

    index = np.array([0,
                      1,
                      2,
                      3])
    i=0

    while i<3:
        if elem[i]>elem[i + 1] + eps:
            stock1 = elem[i]
            elem[i] = elem[i+1]
            elem[i+1] = stock1

            stock2 = index[i]
            index[i] = index[i+1]
            index[i+1] = stock2

            i = 0

        else:
            i += 1

    L_comp = math.sqrt((x_center[int(index[0])] - x_center[int(index[1])])**2 + (y_center[int(index[0])] - y_center[int(index[1])])**2)
    
    if L_comp > 0.75*L_front:
        return np.array([index[0]])
    else:
        return np.array([index[0],
                         index[1]])

with h5py.File("Maillage_choc_oblique_15_deg.h5", "r") as f:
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

index_L = np.ascontiguousarray(np.asarray(index_L, dtype = np.int32))
index_R = np.ascontiguousarray(np.asarray(index_R, dtype = np.int32))
index_limite = np.ascontiguousarray(np.asarray(index_limite, dtype = np.int32))
type_front = np.ascontiguousarray(np.asarray(type_front, dtype = np.int32))

# Paramètres simulation
t = np.zeros(1)
max_ite = 50000
freq_ite = 1000
CFL_conv = 0.1
CFL_diff = 0.1
pctrad = 0.01

# Paramètres solveur
index_equation = np.ones(1, dtype=np.int32)*0 # 0 = Euler, 1 = Navier-Stokes
index_conv = np.ones(1, dtype=np.int32)*3 # 0 = Roe, 1 = HLLC, 2 = AUSM+-up, 3 = HLLE
index_limiteur = np.ones(1, dtype=np.int32)*1 # 0 = Aucun (o1), 1 = van Albada (o2), 2 = van Leer (o2), 3 = vankatakrishnan (o2)
index_turbulence = np.ones(1, dtype=np.int32)*0 # 0 = Aucun, 1 = Spalart-Allmaras
index_temp = np.ones(1, dtype=np.int32)*0 # 0 = Explicite global, 1 = Explicite local
# Paramètres AMR
freq_ite_AMR = np.ones(1, dtype=np.int32)*1000
detec_min = np.ones(1)*80
rafin_max = np.ones(1)*3
niv_raffinement = np.zeros(nc[0])

# Conditions limites
Impose_Mach = True

incidence = 0 * math.pi / 180
gamma = 1.4
R_gaz = 287.05
cp = gamma/(gamma - 1)*R_gaz
cv = R_gaz/(gamma - 1)

if Impose_Mach == True:
    M0 = 2
    T0 = 288 # -15°C
    p0 = 101235
    rho0 = p0 / (R_gaz * T0)
    a0 = math.sqrt(gamma * R_gaz * T0)
    U0 = M0 * a0
    u0 = U0*math.cos(incidence)
    v0 = U0*math.sin(incidence)
    w0 = 0

else:
    U0 = 50
    rho0 = 1.2
    u0 = U0*math.cos(incidence)
    v0 = U0*math.sin(incidence)
    w0 = 0
    T0 = 288 # 15°C
    a0 = math.sqrt(gamma * R_gaz * T0)
    M0 = u0 / a0

T_wall = 278 # 5°C
Tt = T0 * (1 + (gamma - 1)/2 * M0**2)
rhot = rho0 * (1 + (gamma - 1)/2*M0**2)**(1/(gamma - 1))
Pt = rhot * R_gaz * Tt
E0 = cv*T0 + (u0**2 + v0**2 + w0**2)/2
p0 = (gamma - 1)*(rho0*E0 - rho0/2*(u0**2 + v0**2 + w0**2))
Pr = 0.72
Pr_t = 0.9

mu_ref = 1.716e-5
T_ref = 273.15
S = 110.4

mu0 = mu_ref * math.sqrt(T0/T_ref)*(T0/T_ref) * (T_ref + S)/(T0 + S);
nu0 = mu0/rho0
nut_in = 3*nu0

V_inf = max(U0, a0)

P_ref = np.array([rho0,
                  V_inf,
                  V_inf,
                  V_inf,
                  T0])

CFL_conv_tab = np.zeros(nc[0])
CFL_diff_tab = np.zeros(nc[0])
CFL_conv = np.ones(1)*CFL_conv
CFL_diff = np.ones(1)*CFL_diff

gamma = np.ones(1)*gamma
R_gaz = np.ones(1)*R_gaz
cv = np.ones(1)*cv
cp = np.ones(1)*cp
Pr = np.ones(1)*Pr
Pr_t = np.ones(1)*Pr_t

residu_rho = np.zeros(math.floor(max_ite/freq_ite))
residu_rhoU = np.zeros(math.floor(max_ite/freq_ite))
residu_rhoV = np.zeros(math.floor(max_ite/freq_ite))
residu_rhoW = np.zeros(math.floor(max_ite/freq_ite))
residu_rhoE = np.zeros(math.floor(max_ite/freq_ite))
residu_rhoNut = np.zeros(math.floor(max_ite/freq_ite))
Cl = np.zeros(math.floor(max_ite/freq_ite))
Cd = np.zeros(math.floor(max_ite/freq_ite))

rho = np.ones(nc[0]) * rho0
rhoU = np.ones(nc[0]) * rho0 * u0
rhoV = np.ones(nc[0]) * rho0 * v0
rhoW = np.ones(nc[0]) * rho0 * w0
rhoE = np.ones(nc[0]) * rho0 * E0
rhoNut = np.ones(nc[0]) * rho0 * nut_in

rho_dt = np.zeros(nc[0])
rhoU_dt = np.zeros(nc[0])
rhoV_dt = np.zeros(nc[0])
rhoW_dt = np.zeros(nc[0])
rhoE_dt = np.zeros(nc[0])
rhoNut_dt = np.zeros(nc[0])

# Champs primitive
u_field = np.ones(nc[0]) * u0
v_field = np.ones(nc[0]) * v0
w_field = np.ones(nc[0]) * w0
p_field = np.ones(nc[0]) * p0
T_field = np.ones(nc[0]) * T0

grad_rho = np.zeros((nc[0],3))
grad_u = np.zeros((nc[0],3))
grad_v = np.zeros((nc[0],3))
grad_w = np.zeros((nc[0],3))
grad_T = np.zeros((nc[0],3))
grad_nut = np.zeros((nc[0],3))

lambda_impl = np.zeros(nc[0])

P_inf = np.array([rho0 , u0, v0, w0, T0])
W_inf = np.array([rho0, rho0 * u0, rho0 * v0, rho0 * w0, rho0 * E0])
n_inlet = np.array([math.cos(incidence), math.sin(incidence), 0])

max_ite = np.ones(1, dtype = np.int32)*max_ite
freq_ite = np.ones(1, dtype = np.int32)*freq_ite

psi = np.zeros((nc[0],5))
phi_max = np.zeros((nc[0],5))
phi_min = np.zeros((nc[0],5))

# print(type_front, type_front.dtype)

Nb_boucle = math.floor(max_ite[0]/freq_ite_AMR[0])
Nb_restant = max_ite[0] - Nb_boucle*freq_ite_AMR[0]

start_time = time.perf_counter()

for k in range(Nb_boucle):
    f = np.float64
    i = np.int32

    Vertex = df.Coo_array(df.pt(x_vertex,f),df.pt(y_vertex,f),df.pt(z_vertex,f))
    Cell = df.Coo_array(df.pt(x_cell,f),df.pt(y_cell,f),df.pt(z_cell,f))
    front = df.front(df.pt(front_tab,f),df.pt(index_L,i),df.pt(index_R,i),df.pt(d_ctc,f))
    dict_lim = df.Dict_limite((CT.c_double*5)(*P_inf), (CT.c_double*5)(*W_inf),(CT.c_double*3)(*n_inlet), Tt, Pt, T_wall, nut_in)
    front_lim = df.front_limite(df.pt(front_limite,f),df.pt(index_limite,i),df.pt(d_limite,f),df.pt(type_front,i),dict_lim)

    mesh = df.MeshData(Vertex,Cell,df.pt(A_cell,f),front,front_lim,df.pt(distance_wall,f),df.pt(nc,i),df.pt(nf,i),df.pt(nf_lim,i))

    CFL_tab = df.CFL_tab(df.pt(CFL_conv_tab,f),df.pt(CFL_diff_tab,f),df.pt(CFL_conv,f),df.pt(CFL_diff,f))
    W = df.Conservative(df.pt(rho,f),df.pt(rhoU,f),df.pt(rhoV,f),df.pt(rhoW,f),df.pt(rhoE,f))
    dW_dt = df.Conservative(df.pt(rho_dt,f),df.pt(rhoU_dt,f),df.pt(rhoV_dt,f),df.pt(rhoW_dt,f),df.pt(rhoE_dt,f))
    res_W = df.Conservative(df.pt(residu_rho,f),df.pt(residu_rhoU,f),df.pt(residu_rhoV,f),df.pt(residu_rhoW,f),df.pt(residu_rhoE,f))
    P = df.Primitive(df.pt(rho,f),df.pt(u_field,f),df.pt(v_field,f),df.pt(w_field,f),df.pt(T_field,f))
    grad_P = df.Gradient_Primitive(df.pt(grad_rho,f),df.pt(grad_u,f),df.pt(grad_v,f),df.pt(grad_w,f),df.pt(grad_T,f))

    Turb = df.Turbulence(df.pt(rhoNut,f),df.pt(rhoNut_dt,f),df.pt(grad_nut,f),df.pt(residu_rhoNut,f),df.pt(lambda_impl,f))
    lim_array = df.lim(df.pt(psi,f),df.pt(phi_max,f),df.pt(phi_min,f))

    field = df.Fields(CFL_tab,W,dW_dt,res_W,P,grad_P,df.pt(p_field,f),Turb,lim_array,df.pt(Cl,f),df.pt(Cd,f))

    Const = df.Constant(df.pt(gamma,f),df.pt(R_gaz,f),df.pt(cp,f),df.pt(cv,f),df.pt(Pr,f),df.pt(Pr_t,f))

    dS = df.Data_Simulation(df.pt(t,f),df.pt(freq_ite_AMR,i),df.pt(freq_ite,i),Const,df.pt(index_equation,i),df.pt(index_conv,i),df.pt(index_limiteur,i),df.pt(index_turbulence,i),df.pt(index_temp,i))

    
    lib.solve.argtypes = [CT.POINTER(df.MeshData), CT.POINTER(df.Fields), CT.POINTER(df.Data_Simulation)]
    lib.solve.restype = None
    lib.solve(CT.byref(mesh), CT.byref(field), CT.byref(dS))

    (grad_rho, detec_min, rafin_max, x_vertex, y_vertex, z_vertex , x_cell, y_cell, z_cell, A_cell, connectivite, distance_wall,
    front_tab, index_L, index_R, d_ctc, front_limite, index_limite, type_front, d_limite, nc, nf, nf_lim,
    CFL_conv_tab, CFL_diff_tab, rho, rhoU, rhoV, rhoW, rhoE, rho_dt, rhoU_dt, rhoV_dt, rhoW_dt, rhoE_dt, 
    grad_u, grad_v, grad_w, grad_T, u_field, v_field, w_field, p_field, T_field, rhoNut, rhoNut_dt, grad_nut, lambda_impl, psi, phi_max, phi_min, 
    niv_raffinement) = modif.Modif_mesh_AMR(grad_rho, detec_min, rafin_max, x_vertex, y_vertex, z_vertex , x_cell, y_cell, z_cell, A_cell, connectivite, distance_wall,
    front_tab, index_L, index_R, d_ctc, front_limite, index_limite, type_front, d_limite, nc, nf, nf_lim,
    CFL_conv_tab, CFL_diff_tab, rho, rhoU, rhoV, rhoW, rhoE, rho_dt, rhoU_dt, rhoV_dt, rhoW_dt, rhoE_dt, 
    grad_u, grad_v, grad_w, grad_T, u_field, v_field, w_field, p_field, T_field, rhoNut, rhoNut_dt, grad_nut, lambda_impl, psi, phi_max, phi_min, niv_raffinement)

    

# Itérations hors boucle final
max_ite[0] = Nb_restant
Vertex = df.Coo_array(df.pt(x_vertex,f),df.pt(y_vertex,f),df.pt(z_vertex,f))
Cell = df.Coo_array(df.pt(x_cell,f),df.pt(y_cell,f),df.pt(z_cell,f))
front = df.front(df.pt(front_tab,f),df.pt(index_L,i),df.pt(index_R,i),df.pt(d_ctc,f))
dict_lim = df.Dict_limite((CT.c_double*5)(*P_inf), (CT.c_double*5)(*W_inf),(CT.c_double*3)(*n_inlet), Tt, Pt, T_wall, nut_in)
front_lim = df.front_limite(df.pt(front_limite,f),df.pt(index_limite,i),df.pt(d_limite,f),df.pt(type_front,i),dict_lim)

mesh = df.MeshData(Vertex,Cell,df.pt(A_cell,f),front,front_lim,df.pt(distance_wall,f),df.pt(nc,i),df.pt(nf,i),df.pt(nf_lim,i))

CFL_tab = df.CFL_tab(df.pt(CFL_conv_tab,f),df.pt(CFL_diff_tab,f),df.pt(CFL_conv,f),df.pt(CFL_diff,f))
W = df.Conservative(df.pt(rho,f),df.pt(rhoU,f),df.pt(rhoV,f),df.pt(rhoW,f),df.pt(rhoE,f))
dW_dt = df.Conservative(df.pt(rho_dt,f),df.pt(rhoU_dt,f),df.pt(rhoV_dt,f),df.pt(rhoW_dt,f),df.pt(rhoE_dt,f))
res_W = df.Conservative(df.pt(residu_rho,f),df.pt(residu_rhoU,f),df.pt(residu_rhoV,f),df.pt(residu_rhoW,f),df.pt(residu_rhoE,f))
P = df.Primitive(df.pt(rho,f),df.pt(u_field,f),df.pt(v_field,f),df.pt(w_field,f),df.pt(T_field,f))
grad_P = df.Gradient_Primitive(df.pt(grad_rho,f),df.pt(grad_u,f),df.pt(grad_v,f),df.pt(grad_w,f),df.pt(grad_T,f))

Turb = df.Turbulence(df.pt(rhoNut,f),df.pt(rhoNut_dt,f),df.pt(grad_nut,f),df.pt(residu_rhoNut,f),df.pt(lambda_impl,f))
lim_array = df.lim(df.pt(psi,f),df.pt(phi_max,f),df.pt(phi_min,f))

field = df.Fields(CFL_tab,W,dW_dt,res_W,P,grad_P,df.pt(p_field,f),Turb,lim_array,df.pt(Cl,f),df.pt(Cd,f))

Const = df.Constant(df.pt(gamma,f),df.pt(R_gaz,f),df.pt(cp,f),df.pt(cv,f),df.pt(Pr,f),df.pt(Pr_t,f))

dS = df.Data_Simulation(df.pt(t,f),df.pt(max_ite,i),df.pt(freq_ite,i),Const,df.pt(index_equation,i),df.pt(index_conv,i),df.pt(index_limiteur,i),df.pt(index_turbulence,i),df.pt(index_temp,i))

lib.solve.argtypes = [CT.POINTER(df.MeshData), CT.POINTER(df.Fields), CT.POINTER(df.Data_Simulation)]
lib.solve.restype = None
lib.solve(CT.byref(mesh), CT.byref(field), CT.byref(dS))

end_time = time.perf_counter()

print("Temps de calcul : ",end_time - start_time,"s")

p_inf = rho0*R_gaz[0]*T0
s = (p_field / p_inf) * (rho0 / rho)**gamma - 1

with h5py.File("Cas_choc_oblique_15_deg.h5", "w") as f:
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
    f_F.create_dataset("rho", data=rho, dtype="float64")
    f_F.create_dataset("rhoU", data=rhoU, dtype="float64")
    f_F.create_dataset("rhoV", data=rhoV, dtype="float64")
    f_F.create_dataset("rhoW", data=rhoW, dtype="float64")
    f_F.create_dataset("rhoE", data=rhoE, dtype="float64")
    f_F.create_dataset("rhoNut", data=rhoNut, dtype="float64")

    # sous-groupe pour les champs conservatifs
    f_R = m.create_group("Residu")
    f_R.create_dataset("res_rho", data=residu_rho, dtype="float64")
    f_R.create_dataset("res_rhoU", data=residu_rhoU, dtype="float64")
    f_R.create_dataset("res_rhoV", data=residu_rhoV, dtype="float64")
    f_R.create_dataset("res_rhoW", data=residu_rhoW, dtype="float64")
    f_R.create_dataset("res_rhoE", data=residu_rhoE, dtype="float64")
    f_R.create_dataset("res_rhoNut", data=residu_rhoNut, dtype="float64")

    # sous-groupe pour les champs des dérivés temporelles
    f_R = m.create_group("dW_dt")
    f_R.create_dataset("drho_dt", data=rho_dt, dtype="float64")
    f_R.create_dataset("drhoU_dt", data=rhoU_dt, dtype="float64")
    f_R.create_dataset("drhoV_dt", data=rhoV_dt, dtype="float64")
    f_R.create_dataset("drhoW_dt", data=rhoW_dt, dtype="float64")
    f_R.create_dataset("drhoE_dt", data=rhoE_dt, dtype="float64")
    f_R.create_dataset("drhoNut_dt", data=rhoNut_dt, dtype="float64")

    f_R.create_dataset("psi", data=psi, dtype="float64")

x_ite = np.zeros(math.floor(max_ite[0]/freq_ite[0]))

for i in range(math.floor(max_ite[0]/freq_ite[0])):
    x_ite[i] = (i+1)*freq_ite[0]

# fig, ax = plt.subplots()

# ax.plot(x_ite,residu_rho, label="rho")
# ax.plot(x_ite,residu_rhoU, label="momX")
# ax.plot(x_ite,residu_rhoV, label="momY")
# ax.plot(x_ite,residu_rhoW, label="momZ")
# ax.plot(x_ite,residu_rhoE, label="Energy")
# ax.plot(x_ite,residu_rhoNut, label="Turbulence")

# ax.grid()
# ax.legend()
# ax.set_yscale("log")

# affichage_champs(rho,connectivite,x_vertex_CGNS,y_vertex_CGNS,"Density")
# affichage_champs(rhoU,connectivite,x_vertex_CGNS,y_vertex_CGNS,"Mom X")
# affichage_champs(rhoV,connectivite,x_vertex_CGNS,y_vertex_CGNS,"Mom Y")
# affichage_champs(rhoE,connectivite,x_vertex_CGNS,y_vertex_CGNS,"Energy")
# affichage_champs(p_field,connectivite,x_vertex_CGNS,y_vertex_CGNS,"Pressure")
# affichage_champs(rhoNut,connectivite,x_vertex_CGNS,y_vertex,"Turbulence")
affichage_champs(s,connectivite,x_vertex,y_vertex,"Entropie")

affichage_champs(rho,connectivite,x_vertex,y_vertex,"rho")
affichage_champs(u_field,connectivite,x_vertex,y_vertex,"u")
affichage_champs(v_field,connectivite,x_vertex,y_vertex,"v")
affichage_champs(T_field,connectivite,x_vertex,y_vertex,"T")
affichage_champs(p_field,connectivite,x_vertex,y_vertex,"Pressure")
affichage_champs(np.sqrt(u_field*u_field + v_field*v_field + w_field*w_field),connectivite,x_vertex,y_vertex,"Speed")
affichage_champs(rhoNut/rho,connectivite,x_vertex,y_vertex,"Turbulence (nut)")

# affichage_champs(phi_max[:,0],connectivite,x_vertex_CGNS,y_vertex_CGNS,"rho")
# affichage_champs(phi_max[:,1],connectivite,x_vertex_CGNS,y_vertex_CGNS,"u")
# affichage_champs(phi_max[:,2],connectivite,x_vertex_CGNS,y_vertex_CGNS,"v")
# affichage_champs(phi_max[:,3],connectivite,x_vertex_CGNS,y_vertex_CGNS,"w")
# affichage_champs(phi_max[:,4],connectivite,x_vertex_CGNS,y_vertex_CGNS,"T")

# affichage_champs(phi_min[:,0],connectivite,x_vertex_CGNS,y_vertex_CGNS,"rho")
# affichage_champs(phi_min[:,1],connectivite,x_vertex_CGNS,y_vertex_CGNS,"u")
# affichage_champs(phi_min[:,2],connectivite,x_vertex_CGNS,y_vertex_CGNS,"v")
# affichage_champs(phi_min[:,3],connectivite,x_vertex_CGNS,y_vertex_CGNS,"w")
# affichage_champs(phi_min[:,4],connectivite,x_vertex_CGNS,y_vertex_CGNS,"T")

# fig, ax = plt.subplots()

# ax.plot(x_ite, Cl, label="Cl")
# ax.plot(x_ite, Cd, label="Cd")

# ax.grid()
# ax.legend()

# Fx = 0
# Fy = 0

# Sx = 0
# Sy = 0

# p_inf = rho0*R_gaz[0]*T0
# p_dyn = 1/2 * rho0 * U0 * U0

# for i in range(dim_limite[0]):
#     if type_front_int[i] == 2 or type_front_int[i] == 3 or type_front_int[i] == 4:
#         n_front = np.array([front_limite[i,1], front_limite[i,2], front_limite[i,3]])
#         L = front_limite[i,0]

#         Fx += (p_field[int(index_limite[i])] - p_inf)*L*n_front[0]
#         Fy += (p_field[int(index_limite[i])] - p_inf)*L*n_front[1]

#         Sx += L*n_front[0]
#         Sy += L*n_front[1]

# Cd = (Fx*math.cos(incidence) + Fy*math.sin(incidence))/p_dyn
# Cl = (-Fx*math.sin(incidence) + Fy*math.cos(incidence))/p_dyn

# print("Cl = ", Cl," || Cd = ", Cd)
# print("Sx = ", Sx," || Sy = ", Sy)

# cmpt = 0
# for i in range(dim_limite[0]):
#     if type_front_int[i] == 2 or type_front_int[i] == 3 or type_front_int[i] == 4:
#         scal = u_field[int(index_limite[i])]*front_limite[i,2] - v_field[int(index_limite[i])]*front_limite[i,1]

#         if abs(scal) < 1.E-3:
#             print(scal)
#             cmpt += 1
# print(cmpt)

print("Info maillage : ")
print("Nombre de cellules = ",nc[0])
print("Nombre de frontières = ",nf[0])
print("Nombre de frontières limites = ",nf_lim[0])

plt.show()
