import numpy as np
import math
import matplotlib.pyplot as plt
import h5py
import matplotlib.cm as cm
from matplotlib.collections import PolyCollection

import Def_struct as df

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

L = 1
h = 0.05

dx_min = 0.01

Nx = int(np.ceil(L/dx_min))
dx = L/Nx

x_vertex = np.zeros(2*(Nx + 1))
y_vertex = np.zeros(2*(Nx + 1))
z_vertex = np.zeros(2*(Nx + 1))

x = 0

# Calcul des coordonnées des sommets
for i in range(Nx + 1):
    x_vertex[i] = x
    x_vertex[i + Nx + 1] = x

    y_vertex[i + Nx + 1] = h

    x += dx

x_cell = np.zeros(Nx)
y_cell = np.zeros(Nx)
z_cell = np.zeros(Nx)
A_cell = np.zeros(Nx)
connectivite = np.zeros((Nx, 4), dtype = np.int32)

# Calcul des données liées aux cellules
for i in range(Nx):
    x_cell[i] = (x_vertex[i] + x_vertex[i + 1]) / 2
    y_cell[i] = (y_vertex[i] + y_vertex[i + Nx + 2]) / 2
    z_cell[i] = 0
    A_cell[i] = dx * h

    connectivite[i, 0] = i
    connectivite[i, 1] = i + 1
    connectivite[i, 2] = i + 1 + Nx + 1
    connectivite[i, 3] = i + Nx + 1

index_L = np.zeros(Nx - 1, dtype = np.int32)
index_R = np.zeros(Nx - 1, dtype = np.int32)
front_CGNS = np.zeros((Nx - 1, 5))
d_ctc = np.zeros((Nx - 1, 3))

for i in range(Nx - 1):
    index_L[i] = i
    index_R[i] = i + 1

    front_CGNS[i, 0] = h
    front_CGNS[i, 1] = 0
    front_CGNS[i, 2] = 1
    front_CGNS[i, 3] = 0
    front_CGNS[i, 4] = 1/2

    d_ctc[i, 0] = dx

d_wall = np.ones(Nx)*10000 # Pas de mur dans le domaine

nc = np.array([Nx])
nf = np.array([Nx - 1])
nf_lim = np.array([0])

front_limite = np.zeros((0, 4))
index_limite = np.zeros(0, dtype = np.int32)
type_front = np.zeros(0, dtype = np.int32)
d_limite = np.zeros(0)

print("Info maillage : ")
print("Nombre de cellules = ",nc[0])
print("Nombre de frontières = ",nf[0])
print("Nombre de frontières limites = ",nf_lim[0])

with h5py.File("Maillage_tube_a_choc.h5", "w") as f:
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
    m.create_dataset("distance_wall", data=d_wall, dtype="float64")

    m.create_dataset("nc", data=nc, dtype="int32")
    m.create_dataset("nf", data=nf, dtype="int32")
    m.create_dataset("nf_lim", data=nf_lim, dtype="int32")

    # sous-groupe pour les frontières
    f = m.create_group("frontiere")
    f.create_dataset("front", data=front_CGNS)
    f.create_dataset("index_L", data=index_L, dtype="int32")
    f.create_dataset("index_R", data=index_R, dtype="int32")
    f.create_dataset("d_ctc", data=d_ctc, dtype="float64")

    # sous-groupe pour les frontières des conditions limites
    f_CL = m.create_group("frontiere_CL")
    f_CL.create_dataset("front_CL", data=front_limite)
    f_CL.create_dataset("type_front", data=type_front)
    f_CL.create_dataset("index_limite", data=index_limite, dtype="int32")
    f_CL.create_dataset("distance_limite", data=d_limite, dtype="float64")

# affichage_champs(A_cell, connectivite, x_vertex, y_vertex, "Aire des cellules")
# plt.plot(x_cell, y_cell, 'o', color = 'blue')
# plt.show()