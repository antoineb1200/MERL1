import numpy as np
import math
import matplotlib.pyplot as plt
import h5py
import matplotlib.cm as cm
from matplotlib.collections import PolyCollection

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


h = 0.1
L1 = 0.05
L2 = 0.1
theta = 15 * math.pi / 180

dx_min = 0.002
dy_min = 0.002

plt.figure()

dim_x1 = int(np.ceil(L1/dx_min))
dim_x2 = int(np.ceil(L2/dx_min))

dim_x = int(dim_x1 + dim_x2 + 1)

dim_y = int(np.ceil(h/dy_min) + 1)

x_vertex = np.zeros((dim_x,dim_y))
y_vertex = np.zeros((dim_x,dim_y))
z_vertex = np.zeros((dim_x,dim_y))

y_vertex[0,:] = np.linspace(0,h,dim_y)

deltax1_sup = (L1 - h*math.tan(theta/2))/dim_x1
deltax1_inf = L1/dim_x1

y_vertex[0,-1] = h

for i in range(dim_x1):
    x_vertex[i + 1,0] = x_vertex[i,0] + deltax1_inf
    x_vertex[i + 1,-1] = x_vertex[i,-1] + deltax1_sup
    y_vertex[i + 1,-1] = h

deltax2_inf = (L2*math.cos(theta))/dim_x2
deltay2_inf = (L2*math.sin(theta))/dim_x2

deltax2_sup = (L2 - h*math.tan(theta/2))*math.cos(theta)/dim_x2
deltay2_sup = (L2 - h*math.tan(theta/2))*math.sin(theta)/dim_x2

for i in range(dim_x2):
    x_vertex[i + 1 + dim_x1,0] = x_vertex[i + dim_x1,0] + deltax2_inf
    y_vertex[i + 1 + dim_x1,0] = y_vertex[i + dim_x1,0] + deltay2_inf
    x_vertex[i + 1 + dim_x1,-1] = x_vertex[i + dim_x1,-1] + deltax2_sup
    y_vertex[i + 1 + dim_x1,-1] = y_vertex[i + dim_x1,-1] + deltay2_sup

for i in range(dim_x1):
    x_inf = x_vertex[i + 1,0] # Attention pour cette partie x et y sont inversé car on veut trouver x à partir de y
    y_inf = y_vertex[i + 1,0]
    x_sup = x_vertex[i + 1,-1]
    y_sup = y_vertex[i + 1,-1]       

    a = (x_inf - x_sup)/(y_inf - y_sup)        
    b = x_inf - a*y_inf

    for j in range(dim_y):
        y_vertex[i + 1,j] = y_vertex[i,j]
        x_vertex[i + 1,j] = a*y_vertex[i + 1,j] + b

a2 = 1/math.tan(theta)

for i in range(dim_x2):
    x_inf = x_vertex[i + dim_x1 + 1, 0] # Attention pour cette partie x et y sont inversé car on veut trouver x à partir de y
    y_inf = y_vertex[i + dim_x1 + 1, 0]
    x_sup = x_vertex[i + dim_x1 + 1, -1]
    y_sup = y_vertex[i + dim_x1 + 1, -1]

    a1 = (x_inf - x_sup)/(y_inf - y_sup)
    b1 = x_inf - a1*y_inf

    for j in range(dim_y):
        b2 = x_vertex[i + dim_x1,j] - a2 * y_vertex[i + dim_x1,j]

        y_vertex[i + dim_x1 + 1,j] = (b2 - b1)/(a1 - a2)
        x_vertex[i + dim_x1 + 1,j] = a1 * y_vertex[i + dim_x1 + 1,j] + b1

x_vertex_CGNS = np.zeros((dim_x * dim_y))
y_vertex_CGNS = np.zeros((dim_x * dim_y))
z_vertex_CGNS = np.zeros((dim_x * dim_y))

for i in range(dim_x):
    for j in range(dim_y):
        x_vertex_CGNS[i + j * dim_x] = x_vertex[i,j]
        y_vertex_CGNS[i + j * dim_x] = y_vertex[i,j]

# for i in range(dim_x - 1):
#     for j in range(dim_y - 1):
#         plt.plot([x_vertex[i,j],x_vertex[i + 1,j]],[y_vertex[i,j],y_vertex[i + 1,j]],color = 'black')
#         plt.plot([x_vertex[i,j],x_vertex[i,j + 1]],[y_vertex[i,j],y_vertex[i,j + 1]],color = 'black')

# for i in range(dim_x - 1):
#     plt.plot([x_vertex[i,-1],x_vertex[i + 1,-1]],[y_vertex[i,-1],y_vertex[i + 1,-1]],color = 'black')

# for j in range(dim_y - 1):
#     plt.plot([x_vertex[-1,j],x_vertex[-1,j + 1]],[y_vertex[-1,j],y_vertex[-1,j + 1]],color = 'black')

coo_wall_1 = np.zeros((dim_x - 1,3))
coo_wall_2 = np.zeros((dim_x - 1,3))

for i in range(dim_x - 1):
    coo_wall_1[i,0] = x_vertex[i,0]
    coo_wall_1[i,1] = y_vertex[i,0]
    coo_wall_2[i,0] = x_vertex[i + 1,0]
    coo_wall_2[i,1] = y_vertex[i + 1,0]

x_cell_2D = np.zeros(((dim_x - 1),(dim_y - 1)))
y_cell_2D = np.zeros(((dim_x - 1),(dim_y - 1)))
z_cell_2D = np.zeros(((dim_x - 1),(dim_y - 1)))

x_cell = np.zeros((dim_x - 1)*(dim_y - 1))
y_cell = np.zeros((dim_x - 1)*(dim_y - 1))
z_cell = np.zeros((dim_x - 1)*(dim_y - 1))
A_cell = np.zeros((dim_x - 1)*(dim_y - 1))

connectivite = np.zeros(((dim_x - 1) * (dim_y - 1), 4), dtype = np.int32)

plt.plot(x_vertex[:,0],y_vertex[:,0],color = 'red')
plt.plot(x_vertex[:,-1],y_vertex[:,-1],color = 'red')
plt.plot(x_vertex[0,:],y_vertex[0,:],color = 'red')
plt.plot(x_vertex[-1,:],y_vertex[-1,:],color = 'red')

for i in range(dim_x - 1):
    for j in range(dim_y - 1):
        x1 = x_vertex[i,j]
        y1 = y_vertex[i,j]

        x2 = x_vertex[i + 1,j]
        y2 = y_vertex[i + 1,j]

        x3 = x_vertex[i,j + 1]
        y3 = y_vertex[i,j + 1]

        x4 = x_vertex[i + 1,j + 1]
        y4 = y_vertex[i + 1,j + 1]

        x_cell[i + j * (dim_x - 1)] = (x1 + x2 + x3 + x4)/4
        y_cell[i + j * (dim_x - 1)] = (y1 + y2 + y3 + y4)/4
        x_cell_2D[i,j] = (x1 + x2 + x3 + x4)/4
        y_cell_2D[i,j] = (y1 + y2 + y3 + y4)/4

        
        connectivite[i + j * (dim_x - 1), 0] = i + j * dim_x
        connectivite[i + j * (dim_x - 1), 1] = i + 1 + j * dim_x
        connectivite[i + j * (dim_x - 1), 2] = i + 1 + (j + 1) * dim_x
        connectivite[i + j * (dim_x - 1), 3] = i + (j + 1) * dim_x

        L1_cell = (math.sqrt((x2 - x1)**2 + (y2 - y1)**2) + math.sqrt((x3 - x4)**2 + (y3 - y4)**2))/2
        L2_cell = (math.sqrt((x3 - x1)**2 + (y3 - y1)**2) + math.sqrt((x2 - x4)**2 + (y2 - y4)**2))/2

        A_cell[i + j * (dim_x - 1)] = L1_cell * L2_cell

front_CGNS = np.zeros(((dim_x - 1)*(dim_y - 2) + (dim_x - 2)*(dim_y - 1), 5))
index_R = np.zeros((dim_x - 1)*(dim_y - 2) + (dim_x - 2)*(dim_y - 1))
index_L = np.zeros((dim_x - 1)*(dim_y - 2) + (dim_x - 2)*(dim_y - 1))

for i in range(dim_x - 2):
    for j in range(dim_y - 1):
        dx_front = x_vertex[i + 1,j + 1] - x_vertex[i + 1,j]
        dy_front = y_vertex[i + 1,j + 1] - y_vertex[i + 1,j]
        L = math.sqrt(dx_front**2 + dy_front**2)

        front_CGNS[i + j * (dim_x - 2),0] = L
        front_CGNS[i + j * (dim_x - 2),1] = dy_front/L
        front_CGNS[i + j * (dim_x - 2),2] = - dx_front/L

        index_L[i + j * (dim_x - 2)] = i + j * (dim_x - 1) 
        index_R[i + j * (dim_x - 2)] = i + 1 + j * (dim_x - 1)

        x_cell1 = x_cell[int(index_L[i + j * (dim_x - 2)])]
        y_cell1 = y_cell[int(index_L[i + j * (dim_x - 2)])]
        x_cell2 = x_cell[int(index_R[i + j * (dim_x - 2)])]
        y_cell2 = y_cell[int(index_R[i + j * (dim_x - 2)])]
        x_front = (x_vertex[i+1,j] + x_vertex[i+1,j+1])/2
        y_front = (y_vertex[i+1,j] + y_vertex[i+1,j+1])/2
        
        alpha_sup = math.sqrt((x_cell1 - x_front)**2 + (y_cell1 - y_front)**2)
        alpha_sub = math.sqrt((x_cell1 - x_cell2)**2 + (y_cell1 - y_cell2)**2)
        front_CGNS[i + j * (dim_x - 2),4] = alpha_sup/alpha_sub

        plt.plot([x_vertex[i + 1,j],x_vertex[i + 1,j + 1]],[y_vertex[i + 1,j],y_vertex[i + 1,j + 1]],color = 'black')

dec = (dim_x - 2)*(dim_y - 1)

for i in range(dim_x - 1):
    for j in range(dim_y - 2):
        dx_front = x_vertex[i + 1,j + 1] - x_vertex[i,j + 1]
        dy_front = y_vertex[i + 1,j + 1] - y_vertex[i,j + 1]
        L = math.sqrt(dx_front**2 + dy_front**2)

        front_CGNS[i + j * (dim_x - 1) + dec,0] = L
        front_CGNS[i + j * (dim_x - 1) + dec,1] = - dy_front/L
        front_CGNS[i + j * (dim_x - 1) + dec,2] = dx_front/L

        index_L[i + j * (dim_x - 1) + dec] = i + j * (dim_x - 1)
        index_R[i + j * (dim_x - 1) + dec] = i + (j + 1) * (dim_x - 1)

        x_cell1 = x_cell[int(index_L[i + j * (dim_x - 1) + dec])]
        y_cell1 = y_cell[int(index_L[i + j * (dim_x - 1) + dec])]
        x_cell2 = x_cell[int(index_R[i + j * (dim_x - 1) + dec])]
        y_cell2 = y_cell[int(index_R[i + j * (dim_x - 1) + dec])]
        x_front = (x_vertex[i,j+1] + x_vertex[i+1,j+1])/2
        y_front = (y_vertex[i,j+1] + y_vertex[i+1,j+1])/2
        
        alpha_sup = math.sqrt((x_cell1 - x_front)**2 + (y_cell1 - y_front)**2)
        alpha_sub = math.sqrt((x_cell1 - x_cell2)**2 + (y_cell1 - y_cell2)**2)
        front_CGNS[i + j * (dim_x - 1) + dec,4] = alpha_sup/alpha_sub

        plt.plot([x_vertex[i,j + 1],x_vertex[i + 1,j + 1]],[y_vertex[i,j + 1],y_vertex[i + 1,j + 1]],color = 'black')

front_limite = np.zeros((2 * (dim_x - 1) + 2 * (dim_y - 1),4))
index_limite = np.zeros(2 * (dim_x - 1) + 2 * (dim_y - 1))
d_limite = np.zeros(2 * (dim_x - 1) + 2 * (dim_y - 1))
type_front = np.empty(2 * (dim_x - 1) + 2 * (dim_y - 1), dtype=object)

# Frontière bas
for i in range(dim_x - 1):
    dx_front = x_vertex[i + 1, 0] - x_vertex[i, 0]
    dy_front = y_vertex[i + 1, 0] - y_vertex[i, 0]
    L = math.sqrt(dx_front**2 + dy_front**2)

    front_limite[i, 0] = L
    front_limite[i, 1] = dy_front/L
    front_limite[i, 2] = - dx_front/L

    index_limite[i] = i
    type_front[i] = "wall slip"

    d_limite[i] = proj_dist_ortho(x_vertex[i + 1,0],y_vertex[i + 1,0], x_vertex[i,0], y_vertex[i,0],x_cell[int(index_limite[i])],y_cell[int(index_limite[i])])

    # plt.plot(x_cell[int(index_limite[i])],y_cell[int(index_limite[i])],'o',color = 'green')

dec = dim_x - 1
# Frontière haut
for i in range(dim_x - 1):
    dx_front = x_vertex[i + 1,dim_y - 1] - x_vertex[i,dim_y - 1]
    dy_front = y_vertex[i + 1,dim_y - 1] - y_vertex[i,dim_y - 1]
    L = math.sqrt(dx_front**2 + dy_front**2)

    front_limite[i + dec, 0] = L
    front_limite[i + dec, 1] = - dy_front/L
    front_limite[i + dec, 2] = dx_front/L
    
    index_limite[i + dec] = i + (dim_y - 2) * (dim_x - 1)
    type_front[i + dec] = "inlet"

    d_limite[i + dec] = proj_dist_ortho(x_vertex[i + 1,dim_y - 1],y_vertex[i + 1,dim_y - 1], x_vertex[i,dim_y - 1], y_vertex[i,dim_y - 1],x_cell[int(index_limite[i + dec])],y_cell[int(index_limite[i + dec])])

    # plt.plot(x_cell[int(index_limite[i + dec])],y_cell[int(index_limite[i + dec])],'o',color = 'green')

dec += dim_x - 1

# Frontière gauche
for i in range(dim_y - 1):
    dx_front = x_vertex[0,i + 1] - x_vertex[0,i]
    dy_front = y_vertex[0,i + 1] - y_vertex[0,i]
    L = math.sqrt(dx_front**2 + dy_front**2)

    front_limite[i + dec, 0] = L
    front_limite[i + dec, 1] = - dy_front/L
    front_limite[i + dec, 2] = dx_front/L
    
    index_limite[i + dec] = i * (dim_x - 1)
    type_front[i + dec] = "inlet"

    d_limite[i + dec] = proj_dist_ortho(x_vertex[0,i + 1],y_vertex[0,i + 1], x_vertex[0,i], y_vertex[0,i],x_cell[int(index_limite[i + dec])],y_cell[int(index_limite[i + dec])])
    
    # plt.plot(x_cell[int(index_limite[i + dec])],y_cell[int(index_limite[i + dec])],'o',color = 'green')

dec += dim_y - 1
# Frontière droite
for i in range(dim_y - 1):
    dx_front = x_vertex[dim_x - 1,i + 1] - x_vertex[dim_x - 1,i]
    dy_front = y_vertex[dim_x - 1,i + 1] - y_vertex[dim_x - 1,i]
    L = math.sqrt(dx_front**2 + dy_front**2)

    front_limite[i + dec, 0] = L
    front_limite[i + dec, 1] = dy_front/L
    front_limite[i + dec, 2] = - dx_front/L
    
    index_limite[i + dec] = dim_x - 2 + i * (dim_x - 1)
    type_front[i + dec] = "outlet"

    d_limite[i + dec] = proj_dist_ortho(x_vertex[dim_x - 1,i + 1],y_vertex[dim_x - 1,i + 1], x_vertex[dim_x - 1,i], y_vertex[dim_x - 1,i],x_cell[int(index_limite[i + dec])],y_cell[int(index_limite[i + dec])])

    # plt.plot(x_cell[int(index_limite[i + dec])],y_cell[int(index_limite[i + dec])],'o',color = 'green')

dim, _ = front_CGNS.shape
dim_limite, _ = front_limite.shape

d_ctc = np.zeros((dim, 3))
for i in range(dim):
    i_L = int(index_L[i])
    i_R = int(index_R[i])

    d_ctc[i, 0] = x_cell[i_R] - x_cell[i_L]
    d_ctc[i, 1] = y_cell[i_R] - y_cell[i_L]
    d_ctc[i, 2] = z_cell[i_R] - z_cell[i_L]

nc = np.array([(dim_x - 1) * (dim_y - 1)])
nf = np.array([dim])
nf_lim = np.array([dim_limite])

distance_wall = np.ones((dim_x - 1)*(dim_y - 1)) * np.inf
for i in range(len(x_cell)):
    x_c = x_cell[i]
    y_c = y_cell[i]
    for j in range(dim_x - 1):
        x_f1 = coo_wall_1[j,0]
        y_f1 = coo_wall_1[j,1]
        x_f2 = coo_wall_2[j,0]
        y_f2 = coo_wall_2[j,1]

        d_1 = math.sqrt((x_f1 - x_c)**2 + (y_f1 - y_c)**2)
        d_2 = math.sqrt((x_f2 - x_c)**2 + (y_f2 - y_c)**2)
        d_f = math.sqrt((x_f1 - x_f2)**2 + (y_f1 - y_f2)**2)

        if d_1**2 > d_2**2 + d_f**2:
            d_cell = d_2
        elif d_2**2 > d_1**2 + d_f**2:
            d_cell = d_1
        else:
            d_cell = proj_dist_ortho(x_f1,y_f1,x_f2,y_f2,x_c,y_c)

        distance_wall[i] = min(distance_wall[i],d_cell)

type_front_int = np.zeros(len(type_front),dtype=np.int32)

for i in range(len(type_front)):
    if type_front[i] == "velocity inlet":
        type_front_int[i] = 0
    if type_front[i] == "pressure inlet":
        type_front_int[i] = 1
    if type_front[i] == "wall adiabatique":
        type_front_int[i] = 2
    if type_front[i] == "wall isotherme":
        type_front_int[i] = 3
    if type_front[i] == "wall slip":
        type_front_int[i] = 4
    if type_front[i] == "outlet":
        type_front_int[i] = 5

print("Info maillage : ")
print("Nombre de cellules = ",nc[0])
print("Nombre de frontières = ",nf[0])
print("Nombre de frontières limites = ",nf_lim[0])

with h5py.File("Maillage_choc_oblique_15_deg.h5", "w") as f:
    # groupe
    m = f.create_group("mesh")

    # datasets
    m.create_dataset("x_vertex", data=x_vertex_CGNS, dtype="float64")
    m.create_dataset("y_vertex", data=y_vertex_CGNS, dtype="float64")
    m.create_dataset("z_vertex", data=z_vertex_CGNS, dtype="float64")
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
    f.create_dataset("front", data=front_CGNS)
    f.create_dataset("index_L", data=index_L, dtype="int32")
    f.create_dataset("index_R", data=index_R, dtype="int32")
    f.create_dataset("d_ctc", data=d_ctc, dtype="float64")

    # sous-groupe pour les frontières
    f_CL = m.create_group("frontiere_CL")
    f_CL.create_dataset("front_CL", data=front_limite)
    f_CL.create_dataset("type_front", data=type_front_int)
    f_CL.create_dataset("index_limite", data=index_limite, dtype="int32")
    f_CL.create_dataset("distance_limite", data=d_limite, dtype="float64")