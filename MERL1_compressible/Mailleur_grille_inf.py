import numpy as np
import math
import matplotlib.pyplot as plt
import h5py
import matplotlib.cm as cm
from matplotlib.collections import PolyCollection

import Def_struct as df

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

# Calcul maillage ----------------------------------------------------------------------------------------------------------------
# Paramètres géométriques/maillage
L = 2 * math.pi # Longueur conduite
h = L # Hauteur conduite

dx_cell_max = 0.05
dy_cell_max = 0.05

# Paramètre inflation
prem_cell = dy_cell_max
nb_couche = 1
coeff_inf = 1

# Calcul inflation
Y_inflation = np.zeros(nb_couche + 2)
y_inflation = prem_cell
y_curseur = prem_cell
Y_inflation[1] = prem_cell
for i in range (nb_couche):
    y_inflation *= coeff_inf
    y_curseur += y_inflation
    Y_inflation[i+2] = y_curseur

# Symétrie inflation
y_restant = h/2 - Y_inflation[-1]
nb_cell_need_y = np.ceil(y_restant / dy_cell_max)
taille_cell_dy = y_restant / nb_cell_need_y

# Calcul direction perpendiculaire à l'inflation
Y_restant = np.linspace(Y_inflation[-1],h/2 ,int(nb_cell_need_y + 1))
Y_restant = np.delete(Y_restant,0)

Y_nodes_1 = np.append(Y_inflation,Y_restant)
Y_nodes_2 = np.append(np.flip(h - Y_restant),np.flip(h - Y_inflation))
Y_nodes_2 = np.delete(Y_nodes_2,0)
Y_nodes = np.append(Y_nodes_1,Y_nodes_2)

# Assemblage vertex
nb_cell_need_x = np.ceil(L / dx_cell_max)
X_nodes = np.linspace(0,L,int(nb_cell_need_x + 1))

dim_x = len(X_nodes)
dim_y = len(Y_nodes)

x_vertex = np.zeros((dim_x, dim_y))
y_vertex = np.zeros((dim_x, dim_y))
z_vertex = np.zeros((dim_x, dim_y))

x_vertex, y_vertex = np.meshgrid(X_nodes, Y_nodes, indexing='ij')

# Calcul point centre cellule + frontière
x_cell = np.zeros((dim_x - 1, dim_y - 1))
y_cell = np.zeros((dim_x - 1, dim_y - 1))
z_cell = np.zeros((dim_x - 1, dim_y - 1))
A_cell = np.zeros((dim_x - 1, dim_y - 1))

vert_front = np.zeros((dim_x - 2, dim_y - 1, 4))
hori_front = np.zeros((dim_x - 1, dim_y - 2, 4))

# Calcul en coordonnées structuré
for i in range(dim_x - 1):
    for j in range(dim_y - 1):
        x_cell[i,j] = (x_vertex[i,j] + x_vertex[i+1,j] + x_vertex[i,j+1] + x_vertex[i+1,j+1])/4
        y_cell[i,j] = (y_vertex[i,j] + y_vertex[i+1,j] + y_vertex[i,j+1] + y_vertex[i+1,j+1])/4
        A_cell[i,j] = (x_vertex[i+1,j+1] - x_vertex[i,j]) * (y_vertex[i+1,j+1] - y_vertex[i,j])
        
        if i !=0 and j != dim_y - 1:
            x_vert_front = x_vertex[i,j + 1] - x_vertex[i,j]
            y_vert_front = y_vertex[i,j + 1] - y_vertex[i,j]
            vert_front[i - 1,j,0] = math.sqrt(x_vert_front**2 + y_vert_front**2)

            dx = x_vert_front 
            dy = y_vert_front

            vert_front[i - 1,j,1] = dy / vert_front[i - 1, j,0]
            vert_front[i - 1,j,2] = dx / vert_front[i - 1, j,0]

            plt.plot([x_vertex[i,j + 1], x_vertex[i,j]], [y_vertex[i,j + 1], y_vertex[i,j]],color = 'black', linewidth=0.2)

        if j !=0 and i != dim_x - 1:
            x_hori_front = x_vertex[i + 1,j] - x_vertex[i,j]
            y_hori_front = y_vertex[i + 1,j] - y_vertex[i,j]
            hori_front[i,j - 1,0] = math.sqrt(x_hori_front**2 + y_hori_front**2)

            dx = x_hori_front
            dy = y_hori_front

            hori_front[i,j - 1,1] = dy / hori_front[i, j - 1,0]
            hori_front[i,j - 1,2] = dx / hori_front[i, j - 1,0]

            plt.plot([x_vertex[i + 1,j], x_vertex[i,j]], [y_vertex[i + 1,j], y_vertex[i,j]],color = 'black', linewidth=0.2)


# Calcul coefficient d'interpolation à la frontière
for i in range(dim_x - 2):
    for j in range(dim_y - 1):
        x_cell1 = x_cell[i,j]
        y_cell1 = y_cell[i,j]
        x_cell2 = x_cell[i+1,j]
        y_cell2 = y_cell[i+1,j]
        x_front = (x_vertex[i+1,j] + x_vertex[i+1,j+1])/2
        y_front = (y_vertex[i+1,j] + y_vertex[i+1,j+1])/2

        # plt.plot(x_cell[i,j],y_cell[i,j],'o',color="blue")
        # plt.plot(x_cell[i+1,j],y_cell[i+1,j],'o',color="red")
        # plt.plot([x_vertex[i+1,j], x_vertex[i+1,j+1]],[y_vertex[i+1,j], y_vertex[i+1,j+1]],'o',color="green")

        alpha_sup = math.sqrt((x_cell1 - x_front)**2 + (y_cell1 - y_front)**2)
        alpha_sub = math.sqrt((x_cell1 - x_cell2)**2 + (y_cell1 - y_cell2)**2)
        vert_front[i,j,3] = alpha_sup/alpha_sub


for i in range(dim_x - 1):
    for j in range(dim_y - 2):
        x_cell1 = x_cell[i,j]
        y_cell1 = y_cell[i,j]
        x_cell2 = x_cell[i,j+1]
        y_cell2 = y_cell[i,j+1]
        x_front = (x_vertex[i,j+1] + x_vertex[i+1,j+1])/2
        y_front = (y_vertex[i,j+1] + y_vertex[i+1,j+1])/2

        # plt.plot(x_cell1,y_cell1,'o',color="blue")
        # plt.plot(x_cell2,y_cell2,'o',color="red")
        # plt.plot([x_vertex[i,j+1], x_vertex[i+1,j+1]],[y_vertex[i,j+1], y_vertex[i+1,j+1]],'o',color="green")

        alpha_sup = math.sqrt((x_cell1 - x_front)**2 + (y_cell1 - y_front)**2)
        alpha_sub = math.sqrt((x_cell1 - x_cell2)**2 + (y_cell1 - y_cell2)**2)
        hori_front[i,j,3] = alpha_sup/alpha_sub

# Partie transferts de données array 2D en 1D pour tendre vers le format CGNS (Structuré -> destructuré)
x_cell_CGNS = np.zeros((dim_x - 1)*(dim_y - 1))
y_cell_CGNS = np.zeros((dim_x - 1)*(dim_y - 1))
z_cell_CGNS = np.zeros((dim_x - 1)*(dim_y - 1))
A_cell_CGNS = np.zeros((dim_x - 1)*(dim_y - 1))
connectivite = np.zeros(((dim_x - 1)*(dim_y - 1),4),dtype= np.int32)

x_vertex_CGNS = np.zeros(dim_x * dim_y)
y_vertex_CGNS = np.zeros(dim_x * dim_y)
z_vertex_CGNS = np.zeros(dim_x * dim_y)

front_CGNS = np.zeros(((dim_x - 2)*(dim_y - 1) + (dim_x - 1)*(dim_y - 2), 5))
index_R = np.zeros((dim_x - 2)*(dim_y - 1) + (dim_x - 1)*(dim_y - 2))
index_L = np.zeros((dim_x - 2)*(dim_y - 1) + (dim_x - 1)*(dim_y - 2))
d_ctc = np.zeros(((dim_x - 2)*(dim_y - 1) + (dim_x - 1)*(dim_y - 2), 3))
                   
# Partie centre cellule et vertex
for i in range(dim_x):
    for j in range(dim_y):
        if (i < (dim_x - 1) and j < (dim_y - 1)):
            x_cell_CGNS[i + j * (dim_x - 1)] = x_cell[i,j]
            y_cell_CGNS[i + j * (dim_x - 1)] = y_cell[i,j]
            z_cell_CGNS[i + j * (dim_x - 1)] = z_cell[i,j]
            A_cell_CGNS[i + j * (dim_x - 1)] = A_cell[i,j]
            connectivite[i + j * (dim_x - 1),0] = i + j * dim_x
            connectivite[i + j * (dim_x - 1),1] = i + 1 + j * dim_x
            connectivite[i + j * (dim_x - 1),2] = i + 1 + (j + 1) * dim_x
            connectivite[i + j * (dim_x - 1),3] = i + (j + 1) * dim_x
                
        x_vertex_CGNS[i + j * dim_x] = x_vertex[i,j]
        y_vertex_CGNS[i + j * dim_x] = y_vertex[i,j]
        z_vertex_CGNS[i + j * dim_x] = z_vertex[i,j]

# Partie frontière
for i in range(dim_x - 1):
    for j in range(dim_y - 2):
        front_CGNS[i + j * (dim_x - 1), 0] = hori_front[i,j,0]
        front_CGNS[i + j * (dim_x - 1), 1] = hori_front[i,j,1]
        front_CGNS[i + j * (dim_x - 1), 2] = hori_front[i,j,2]
        front_CGNS[i + j * (dim_x - 1), 3] = 0
        front_CGNS[i + j * (dim_x - 1), 4] = hori_front[i,j,3]

        # vecteur normal de L vers R (vers le haut)

        index_L[i + j * (dim_x - 1)] = i + j * (dim_x - 1)
        index_R[i + j * (dim_x - 1)] = i + (j + 1) * (dim_x - 1)

dec = i + j * (dim_x - 1) + 1

for i in range(dim_x - 2):
    for j in range(dim_y - 1):
        front_CGNS[i + j * (dim_x - 2) + dec, 0] = vert_front[i,j,0]
        front_CGNS[i + j * (dim_x - 2) + dec, 1] = vert_front[i,j,1]
        front_CGNS[i + j * (dim_x - 2) + dec, 2] = vert_front[i,j,2]
        front_CGNS[i + j * (dim_x - 2) + dec, 3] = 0
        front_CGNS[i + j * (dim_x - 2) + dec, 4] = vert_front[i,j,3]

        # vecteur normal de L vers R (vers la droite)

        index_L[i + j * (dim_x - 2) + dec] = i + j * (dim_x - 1)
        index_R[i + j * (dim_x - 2) + dec] = i + 1 + j * (dim_x - 1)

for i in range(len(d_ctc)):
    i_L = int(index_L[i])
    i_R = int(index_R[i])

    d_ctc[i, 0] = (x_cell_CGNS[i_R] - x_cell_CGNS[i_L])
    d_ctc[i, 1] = (y_cell_CGNS[i_R] - y_cell_CGNS[i_L])
    d_ctc[i, 2] = (z_cell_CGNS[i_R] - z_cell_CGNS[i_L])

# Calcul frontière aux limites (Faire partie périodique)
front_peri_CGNS = np.zeros((dim_x - 1 + dim_y - 1, 5))
index_peri_R = np.zeros(dim_x - 1 + dim_y - 1)
index_peri_L = np.zeros(dim_x - 1 + dim_y - 1)
d_ctc_peri = np.zeros((dim_x - 1 + dim_y - 1, 3))

# Calcul frontière inlet
for j in range(dim_y - 1):
    x_front = x_vertex[0,j + 1] - x_vertex[0,j]
    y_front = y_vertex[0,j + 1] - y_vertex[0,j]
    z_front = z_vertex[0,j + 1] - z_vertex[0,j]

    front_peri_CGNS[j,0] = math.sqrt(x_front**2 + y_front**2 + z_front**2)

    dx = x_front
    dy = y_front

    front_peri_CGNS[j,1] = -1
    front_peri_CGNS[j,2] = 0
    front_peri_CGNS[j,3] = 0
    front_peri_CGNS[j,4] = 1/2

    index_peri_L[j] = j * (dim_x - 1)
    index_peri_R[j] = (j + 1) * (dim_x - 1) - 1

    d_ctc_peri[j, 1] = - (A_cell_CGNS[int(j * (dim_x - 1))] + A_cell_CGNS[int((j + 1) * (dim_x - 1) - 1)]) / front_peri_CGNS[j,0]


# Calcul frontière mur
for i in range(dim_x - 1):
    x_front = x_vertex[i + 1,0] - x_vertex[i,0]
    y_front = y_vertex[i + 1,0] - y_vertex[i,0]
    z_front = z_vertex[i + 1,0] - z_vertex[i,0]

    front_peri_CGNS[i + dim_y - 1,0] = math.sqrt(x_front**2 + y_front**2 + z_front**2)

    dx = x_front
    dy = y_front

    front_peri_CGNS[i + dim_y - 1,1] = 0
    front_peri_CGNS[i + dim_y - 1,2] = - 1
    front_peri_CGNS[i + dim_y - 1,3] = 0
    
    front_peri_CGNS[i + dim_y - 1,4] = 1/2

    index_peri_L[i + dim_y - 1] = i 
    index_peri_R[i + dim_y - 1] = i + (dim_y - 2) * (dim_x - 1)

    d_ctc_peri[i + dim_y - 1, 0] = - (A_cell_CGNS[int(i)] + A_cell_CGNS[int(i + (dim_y - 2) * (dim_x - 1))]) / front_peri_CGNS[i + dim_y - 1,0]

index_R = np.append(index_R, index_peri_R)
index_L = np.append(index_L, index_peri_L)
front_CGNS = np.vstack((front_CGNS, front_peri_CGNS))
d_ctc = np.vstack((d_ctc, d_ctc_peri))

front_limite = np.array([])
type_front = np.array([])
index_limite = np.array([])
d_limite = np.array([])

nc = np.array([(dim_x - 1)*(dim_y - 1)])
dim, _ = front_CGNS.shape
dim_limite = 0

dim = np.array([dim])
dim_limite = np.array([dim_limite])

distance_wall = np.zeros(nc)

print("Info maillage : ")
print("Nombre de cellules = ",nc[0])
print("Nombre de frontières = ",dim[0])
print("Nombre de frontières limites = ",dim_limite[0])


with h5py.File("Maillage_grille_inf.h5", "w") as f:
    # groupe
    m = f.create_group("mesh")

    # datasets
    m.create_dataset("x_vertex", data=x_vertex_CGNS, dtype="float64")
    m.create_dataset("y_vertex", data=y_vertex_CGNS, dtype="float64")
    m.create_dataset("z_vertex", data=z_vertex_CGNS, dtype="float64")
    m.create_dataset("x_cell", data=x_cell_CGNS, dtype="float64")
    m.create_dataset("y_cell", data=y_cell_CGNS, dtype="float64")
    m.create_dataset("z_cell", data=z_cell_CGNS, dtype="float64")
    m.create_dataset("A_cell", data=A_cell_CGNS, dtype="float64")
    m.create_dataset("connectivite", data=connectivite, dtype="int32")
    m.create_dataset("distance_wall", data=distance_wall, dtype="float64")

    m.create_dataset("nc", data=nc, dtype="int32")
    m.create_dataset("nf", data=dim, dtype="int32")
    m.create_dataset("nf_lim", data=dim_limite, dtype="int32")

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
