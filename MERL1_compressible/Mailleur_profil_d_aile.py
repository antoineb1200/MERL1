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

# Paramètre profil d'aile ----------------------------------------------------------------
N_profil = 200 # Nombre de points sur le profil
ep = 0.12 # Epaisseur relative du profil (sur 1)
c_max = 0.00 # Cambrure relative du profil (sur 1)

# Paramètre maillage ----------------------------------------------------------------------
rayon = 8 # Rayon de l'inlet
longueur_ar = 6 # Longueur du maillage derrière le profil

pre_couche = 0.001 # Paramètre pour l'inflation maillage (taille premiere couche inflation)
coeff_inf = 1.248 # Paramètre pour l'inflation maillage (coefficient de la suite géométrique)
nb_inf = 24 # Paramètre pour l'inflation maillage (nombre de couche de l'inflation)

taille_lim = 0.4 # Paramètre pour le maillage (zone autour du profil d'aile)

pre_couche2 = 0.005 # Paramètre pour l'inflation maillage (taille premiere couche inflation)
coeff_inf2 = 1.248 # Paramètre pour l'inflation maillage (coefficient de la suite géométrique)
nb_inf2 = 18 # Paramètre pour l'inflation maillage (nombre de couche de l'inflation)

taille_lim2 = 0.4 # Paramètre pour le maillage (zone après le profil d'aile) # A rajouter inflation arrière profil

# Initialisation coordonnées en x du profil
x_profil = np.array([- 1])
x_base = np.linspace(0, 1, N_profil)

for i in range (1, N_profil):
    x_profil = np.append(x_profil, pow(x_base[i], 2) - 1) # Permet une meilleure répartition des points

plt.figure()

# Initialisation coordonnées en y du profil
y_profil_p = np.array([0])
y_profil_m = np.array([0])

# Création équation pour la cambrure
y_sq = np.array([0])
a = - 4 * c_max
b = 4 * c_max

# Calcul de la cambrure
for i in range (1, N_profil):
    y_sq = np.append(y_sq, a * pow(x_base[i], 2) + b * x_base[i])

scale = 1.008930411365

for i in range (1, N_profil):
    # Equation du profil épais maison
    # y = 2 * ep * (math.sqrt(x_profil[i] + 1) - x_profil[i] - 1)

    # Equation du profil épais NACA
    y = 5*ep*(0.2969*math.sqrt(abs((x_profil[i]+ 1)*scale)) - 0.1260*((x_profil[i] + 1)*scale) - 0.3516*pow((x_profil[i]+ 1)*scale,2) + 0.2843*pow((x_profil[i] + 1)*scale,3)  - 0.1015*pow((x_profil[i] + 1)*scale,4))

    # Profil extrados
    y_profil_p = np.append(y_profil_p, y + y_sq[i])

    # Profil intrados
    y_profil_m = np.append(y_profil_m, - y + y_sq[i])


x_profil_sauv = x_profil

# Calcul longueur curviligne
s_p = np.zeros(len(y_profil_p))
s_m = np.zeros(len(y_profil_p))
sum_s_m = 0
sum_s_p = 0

# Stockage nouveelle coordonnées du profil
y_prof_p_repart = np.zeros(len(y_profil_p) + 1)
x_prof_p_repart = np.zeros(len(y_profil_p) + 1)
y_prof_m_repart = np.zeros(len(y_profil_p) + 1)
x_prof_m_repart = np.zeros(len(y_profil_p) + 1)


for i in range(0, len(y_profil_p) - 1):
    sum_s_p += math.sqrt(pow(x_profil[i] - x_profil[i + 1], 2) + pow(y_profil_p[i] - y_profil_p[i + 1], 2))
    sum_s_m += math.sqrt(pow(x_profil[i] - x_profil[i + 1], 2) + pow(y_profil_m[i] - y_profil_m[i + 1], 2))

    s_p[i + 1] = sum_s_p 
    s_m[i + 1] = sum_s_m 

# Calcul longueur curviligne entre chaque points afin d'avoir une répartition régulière
moy_s_p = sum_s_p / N_profil
moy_s_m = sum_s_m / N_profil

repart_s_p = np.linspace(0, sum_s_p, N_profil + 1)
repart_s_m = np.linspace(0, sum_s_m, N_profil + 1)

# Interpolation pour le profil partie +
j = 0
for i in range(len(repart_s_p)):
    while s_p[j + 1] < repart_s_p[i]:
        j += 1
    
    coeff = (repart_s_p[i] - s_p[j+1]) / (s_p[j] - s_p[j+1])
    y_prof_p_repart[i] = y_profil_p[j]*coeff + y_profil_p[j+1]*(1-coeff)
    x_prof_p_repart[i] = x_profil[j]*coeff + x_profil[j+1]*(1-coeff)

# Interpolation pour le profil partie -
j = 0
for i in range(len(repart_s_m)):
    while s_m[j+1] < repart_s_m[i]:
        j += 1
    
    coeff = (repart_s_m[i] - s_m[j+1]) / (s_m[j] - s_m[j+1])
    y_prof_m_repart[i] = y_profil_m[j]*coeff + y_profil_m[j+1]*(1-coeff)
    x_prof_m_repart[i] = x_profil[j]*coeff + x_profil[j+1]*(1-coeff)


# Retirer un élement afin d'éviter un doublon en particulier
x_prof_m_repart = np.delete(x_prof_m_repart,0)
y_prof_m_repart = np.delete(y_prof_m_repart,0)

# Calcul partie arrière
nb_cell_arr = math.ceil(longueur_ar / taille_lim2) 

# Calcul frontière maillage sillage du profil : Attention à ajouter maillage sillage en fonction de l'incidence (A rajouter l'inflation sur la partie arrière du maillage)
# Vérification nombre d'éléments à stocker
x_inflation = 0
taille_cell = pre_couche2

for i in range(nb_inf2):

    x_inflation += taille_cell
    taille_cell *= coeff_inf2

x_restant = longueur_ar - x_inflation

if x_restant < 0:
    print("Erreur : Inflation 2 trop grande pour le domaine défini")

nb_cell_hors_inf = x_restant / taille_lim2
nb_cell_hors_inf = math.ceil(nb_cell_hors_inf)

new_taille2 = x_restant / nb_cell_hors_inf

x_arr = np.zeros(nb_cell_hors_inf + nb_inf2 + 1)
y_arr = np.zeros(nb_cell_hors_inf + nb_inf2 + 1)

delta_x = pre_couche2

for i in range(len(x_arr) - 1):
    x_arr[i + 1] = x_arr[i] + delta_x
    delta_x *= coeff_inf2
    if i > nb_inf2:
        delta_x = new_taille2

# Retirer un élement afin d'éviter un doublon en particulier
x_arr = np.delete(x_arr,0)
y_arr = np.delete(y_arr,0)


# Assemblage des frontières proche du profil d'aile
x_profil1 = np.append(np.flip(x_arr),np.flip(x_prof_p_repart))
x_profil2 = np.append(x_prof_m_repart,x_arr)
x_profil = np.append(x_profil1,x_profil2)

y_profil1 = np.append(np.flip(y_arr),np.flip(y_prof_p_repart))
y_profil2 = np.append(y_prof_m_repart,y_arr)
y_profil = np.append(y_profil1,y_profil2)

# Calcul frontière extérieur -----------------------------------------------------------------------------------

# Determination du point d'épaisseur max (simplifié)
N_incr = 0
x_work = np.flip(x_prof_p_repart)
y_work = np.flip(y_prof_p_repart)
x_ep_max = 0
ep_max = 0

for i in range(len(x_work)):
    if y_work[i] > ep_max:
        ep_max = y_work[i]
        x_ep_max = x_work[i]
        N_incr = i

x_bord = np.zeros(N_incr)
y_bord = np.zeros(N_incr)

for i in range(len(x_bord)):
    x_bord[i] = x_work[i]
    y_bord[i] = rayon

# Calcul maillage frontière extérieur
y_arr = y_arr + rayon

# Autre méthode avec cellule normale au profil

x_rond1 = np.zeros(len(x_prof_p_repart)-N_incr)
y_rond1 = np.zeros(len(x_prof_p_repart)-N_incr)

for i in range(len(x_prof_p_repart)-N_incr-1):
    dx = x_prof_p_repart[i+1] - x_prof_p_repart[i]
    dy = y_prof_p_repart[i+1] - y_prof_p_repart[i]

    # Coordonnées vecteur normale
    xn = -dy
    yn = dx

    # Coefficient droite linéaire normale à la cellule
    a = yn / xn
    b = y_prof_p_repart[i+1] - a * x_prof_p_repart[i+1]

    A = 1 + pow(a,2)
    B = (-2*x_ep_max + 2*a*b)
    C = pow(rayon,2) - pow(b,2) - pow(x_ep_max,2)

    x = (- B -  math.sqrt(pow(B,2)+4*A*C))/(2*A)
    y = a*x+b

    # A rajouter probleme vérifier que la projection de la droite est bien sur la gauche du domaine (sécurité)
    # if x>x_prof_p_repart[i+1]:
    #     x=

    x_rond1[i+1]=x
    y_rond1[i+1]=y


x_prof_m_repart = np.append(-1,x_prof_m_repart)
y_prof_m_repart = np.append(0,y_prof_m_repart)

x_rond2 = np.zeros(len(x_prof_m_repart)-N_incr)
y_rond2 = np.zeros(len(x_prof_m_repart)-N_incr)

x_rond2[0] = -rayon + x_ep_max

for i in range(len(x_prof_m_repart)-N_incr-1):
    dx = x_prof_m_repart[i+1] - x_prof_m_repart[i]
    dy = y_prof_m_repart[i+1] - y_prof_m_repart[i]

    # Coordonnées vecteur normale
    xn = -dy
    yn = dx

    # Coefficient droite linéaire normale à la cellule
    a = yn / xn
    b = y_prof_m_repart[i+1] - a * x_prof_m_repart[i+1]

    A = 1 + pow(a,2)
    B = (-2*x_ep_max + 2*a*b)
    C = pow(rayon,2) - pow(b,2) - pow(x_ep_max,2)

    x = (- B -  math.sqrt(pow(B,2)+4*A*C))/(2*A)
    y = a*x+b

    x_rond2[i+1]=x
    y_rond2[i+1]=y

x_rond1 = np.delete(x_rond1,0)
y_rond1 = np.delete(y_rond1,0)

x_bord_in = np.append(np.flip(x_rond1),x_rond2)
y_bord_in = np.append(np.flip(y_rond1),y_rond2)

x_ext = np.append(np.flip(x_arr), x_bord)
x_ext = np.append(x_ext, x_bord_in)
x_ext2 = np.append(np.flip(x_bord),x_arr)
x_ext = np.append(x_ext,x_ext2)

y_ext = np.append(np.flip(y_arr), y_bord)
y_ext = np.append(y_ext, y_bord_in)
y_ext2 = np.append(np.flip(-y_bord),-y_arr)
y_ext = np.append(y_ext,y_ext2)

# Calcul point du maillage 

# Calcul inflation ATTENTION A REFAIRE ERREUR POUR LE CALCUL ET L'EVOLUTION DE x et x_cell 
x = 0
x_cell = pre_couche/coeff_inf
nb_max = nb_inf

for i in range(nb_inf):
    x_cell *= coeff_inf 
    x += x_cell

    if x > rayon:
        nb_max = i
        print("ERREUR : Partie non fini")
        break

if x < rayon:
    Nb_cell = math.ceil((rayon - (x_ep_max + 1) - x)/ taille_lim)
    new_taille = (rayon - (x_ep_max + 1) - x)/ Nb_cell

x_base = np.zeros(Nb_cell + nb_inf + 1)
y_base = np.zeros(Nb_cell + nb_inf + 1)
x_base[0] = 0

x = 0
x_cell = -pre_couche/coeff_inf

for i in range(Nb_cell + nb_inf):
    if i < nb_inf:
        x_cell *= coeff_inf 
        x += x_cell
        x_base[i+1] = x
        
    else:
        x -= new_taille
        x_base[i+1] = x

x_base = x_base - 1

# Initialisation boucle
x_point_p = np.zeros((int((len(x_profil) - 1)/2 + 1), len(x_base)))
y_point_p = np.zeros((int((len(x_profil) - 1)/2 + 1), len(x_base)))
x_point_m = np.zeros((int((len(x_profil) - 1)/2 + 1), len(x_base)))
y_point_m = np.zeros((int((len(x_profil) - 1)/2 + 1), len(x_base)))

x_point_p[0,:] = x_base[:]
y_point_p[0,:] = y_base[:]
x_point_m[0,:] = x_base[:]
y_point_m[0,:] = y_base[:]

# Boucle qui calcule les coordonées de chaque vortex/points du maillage pour la partie supérieur
for i in range(len(x_point_p)-1):

    x1 = x_ext[len(x_point_p) - (i + 2)]
    y1 = y_ext[len(x_point_p) - (i + 2)]
    x2 = x_profil[len(x_point_p) - (i + 2)]
    y2 = y_profil[len(x_point_p) - (i + 2)]

    dx_prof = x_profil[len(x_point_p) - (i + 2)] - x_profil[len(x_point_p) - (i + 1)]
    dy_prof = y_profil[len(x_point_p) - (i + 2)] - y_profil[len(x_point_p) - (i + 1)]
    a_parall_prof = dy_prof / dx_prof

    dx_front = x_ext[len(x_point_p) - (i + 2)] - x_ext[len(x_point_p) - (i + 1)]
    dy_front = y_ext[len(x_point_p) - (i + 2)] - y_ext[len(x_point_p) - (i + 1)]
    a_parall_front = dy_front / dx_front

    dx_prec = x_point_p[i,0] - x_point_p[i,-1]
    dy_prec = y_point_p[i,0] - y_point_p[i,-1]
    L_prec = math.sqrt(dx_prec*dx_prec + dy_prec*dy_prec)

    if x1 == x2 :

        for j in range(len(x_base)):
            x0 = x_point_p[i,j]
            y0 = y_point_p[i,j]
            L = math.sqrt(pow(x_point_p[i,0] - x0, 2) + pow(y_point_p[i,0] - y0, 2))

            dx = x_point_p[i,0]


            coeff_interp = L / L_prec
            a_parall = coeff_interp * a_parall_front + (1 - coeff_interp) * a_parall_prof

            b_parall = y0 - a_parall * x0
            x = x1
            y = a_parall * x + b_parall
            # plt.plot([x0,x],[y0,y])

            x_point_p[i+1,j] = x
            y_point_p[i+1,j] = y


    else:
        a_base = (y1 - y2)/(x1 - x2)
        b_base = y2 - a_base * x2        

        for j in range(len(x_base)):
            x0 = x_point_p[i,j]
            y0 = y_point_p[i,j]
            L = math.sqrt(pow(x_point_p[i,0] - x0, 2) + pow(y_point_p[i,0] - y0, 2))

            coeff_interp = L / L_prec
            a_parall = coeff_interp * a_parall_front + (1 - coeff_interp) * a_parall_prof

            b_parall = y0 - a_parall * x0
            x = (b_parall - b_base)/(a_base - a_parall) 
            y = a_base * x + b_base
            # plt.plot([x0,x],[y0,y])

            x_point_p[i+1,j] = x
            y_point_p[i+1,j] = y

# Boucle qui calcule les coordonées de chaque vortex/points du maillage pour la partie inférieur
for i in range(len(x_point_m) - 1): 
    x1 = x_ext[len(x_point_m) + i]
    y1 = y_ext[len(x_point_m) + i]
    x2 = x_profil[len(x_point_m) + i]
    y2 = y_profil[len(x_point_m) + i]

    dx_prof = x_profil[len(x_point_m) + i] - x_profil[len(x_point_m) + (i - 1)]
    dy_prof = y_profil[len(x_point_m) + i] - y_profil[len(x_point_m) + (i - 1)]
    a_parall_prof = dy_prof / dx_prof

    dx_front = x_ext[len(x_point_m) + i] - x_ext[len(x_point_m) + (i - 1)]
    dy_front = y_ext[len(x_point_m) + i] - y_ext[len(x_point_m) + (i - 1)]
    a_parall_front = dy_front / dx_front

    dx_prec = x_point_m[i,0] - x_point_m[i,-1]
    dy_prec = y_point_m[i,0] - y_point_m[i,-1]
    L_prec = math.sqrt(dx_prec*dx_prec + dy_prec*dy_prec)

    if x1 == x2 :

        for j in range(len(x_base)):
            x0 = x_point_m[i,j]
            y0 = y_point_m[i,j]
            L = math.sqrt(pow(x_point_m[i,0] - x0, 2) + pow(y_point_m[i,0] - y0, 2))

            coeff_interp = L / L_prec
            a_parall = coeff_interp * a_parall_front + (1 - coeff_interp) * a_parall_prof

            b_parall = y0 - a_parall * x0
            x = x1
            y = a_parall * x + b_parall
            # plt.plot([x0,x],[y0,y])

            x_point_m[i+1,j] = x
            y_point_m[i+1,j] = y

    else:
        a_base = (y1 - y2)/(x1 - x2)
        b_base = y2 - a_base * x2        

        for j in range(len(x_base)):
            x0 = x_point_m[i,j]
            y0 = y_point_m[i,j]
            L = math.sqrt(pow(x_point_m[i,0] - x0, 2) + pow(y_point_m[i,0] - y0, 2))

            coeff_interp = L / L_prec
            a_parall = coeff_interp * a_parall_front + (1 - coeff_interp) * a_parall_prof

            b_parall = y0 - a_parall * x0
            x = (b_parall - b_base)/(a_base - a_parall) 
            y = a_base * x + b_base
            # plt.plot([x0,x],[y0,y])

            x_point_m[i+1,j] = x
            y_point_m[i+1,j] = y

x_point_p = np.delete(x_point_p, 0, axis=0)
y_point_p = np.delete(y_point_p, 0, axis=0)

x_vertex = np.vstack((np.flip(x_point_m, axis = 0), x_point_p))
y_vertex = np.vstack((np.flip(y_point_m, axis = 0), y_point_p))
z_vertex = np.zeros_like(x_vertex)

dim_x, dim_y = x_vertex.shape

for i in range(dim_x):
    if x_vertex[i,0] >= 0:
        y_vertex[i,0] = 0

x_cell = np.zeros((dim_x - 1, dim_y - 1))
y_cell = np.zeros((dim_x - 1, dim_y - 1))
z_cell = np.zeros_like(x_cell)
A_cell = np.zeros((dim_x - 1, dim_y - 1))

for i in range(dim_x - 1):
    for j in range(dim_y - 1):
        x_cell[i,j] = (x_vertex[i,j] + x_vertex[i+1,j] + x_vertex[i,j+1] + x_vertex[i+1,j+1]) / 4
        y_cell[i,j] = (y_vertex[i,j] + y_vertex[i+1,j] + y_vertex[i,j+1] + y_vertex[i+1,j+1]) / 4
        # plt.plot(x_centre[i,j],y_centre[i,j],'o')

        p12 = x_vertex[i,j]*y_vertex[i+1,j] - y_vertex[i,j]*x_vertex[i+1,j]
        p23 = x_vertex[i+1,j]*y_vertex[i+1,j+1] - y_vertex[i+1,j]*x_vertex[i+1,j+1]
        p34 = x_vertex[i+1,j+1]*y_vertex[i,j+1] - y_vertex[i+1,j+1]*x_vertex[i,j+1]
        p41 = x_vertex[i,j+1]*y_vertex[i,j] - y_vertex[i,j+1]*x_vertex[i,j]

        A_cell[i,j] = abs(p12 + p23 + p34 + p41)/2

# Calcul Maillage fini ===================================================================================
# Calcul des frontières entre cellules ===================================================================
L_vert_front = np.zeros((dim_x - 2 , dim_y - 1))
L_hori_front = np.zeros((dim_x - 1 , dim_y - 1))
nx_vert_front = np.zeros((dim_x - 2 , dim_y - 1))
nx_hori_front = np.zeros((dim_x - 1 , dim_y - 1))
ny_vert_front = np.zeros((dim_x - 2 , dim_y - 1))
ny_hori_front = np.zeros((dim_x - 1 , dim_y - 1))
alpha_vert_front = np.zeros((dim_x - 2 , dim_y - 1))
alpha_hori_front = np.zeros((dim_x - 1 , dim_y - 1))

for i in range(dim_x - 2):
    for j in range(dim_y-1):
        # Coordonnées selon x
        x_vert_front = x_vertex[i+1,j] - x_vertex[i+1,j+1]
        # Coordonnées selon y
        y_vert_front = y_vertex[i+1,j] - y_vertex[i+1,j+1]
        # Longueur frontière
        L_vert_front[i,j] = math.sqrt(pow(x_vert_front,2)+pow(y_vert_front,2))

        # Calcul vecteur normal à la frontière
        dx = x_vert_front
        dy = y_vert_front

        # Coordonnées selon x de la normal à la frontière
        nx_vert_front[i, j] = - dy / L_vert_front[i, j]
        # Coordonnées selon y de la normal à la frontière
        ny_vert_front[i, j] = dx / L_vert_front[i, j]

        # Zone test
        plt.plot([x_vertex[i + 1, j], x_vertex[i + 1, j + 1]], [y_vertex[i + 1, j], y_vertex[i + 1, j + 1]], color = 'black', linewidth = 0.2)
        # plt.plot(vertical_front[i, j, 5],vertical_front[i, j, 6],'o')


for i in range(dim_x - 1):
    for j in range(dim_y - 1):
        # Coordonnées selon x
        x_hori_front = x_vertex[i, j] - x_vertex[i + 1, j]
        # Coordonnées selon y
        y_hori_front = y_vertex[i, j] - y_vertex[i + 1, j]
        # Longueur frontière
        L_hori_front[i, j] = math.sqrt(pow(x_hori_front,2)+pow(y_hori_front,2))

        # Calcul vecteur normal à la frontière
        dx = x_hori_front
        dy = y_hori_front

        # Coordonnées selon x de la normal à la frontière
        nx_hori_front[i, j] = - dy / L_hori_front[i, j]
        # Coordonnées selon y de la normal à la frontière
        ny_hori_front[i, j] = dx / L_hori_front[i, j]

        # Zone test
        plt.plot([x_vertex[i,j], x_vertex[i + 1, j]], [y_vertex[i, j], y_vertex[i + 1, j]], color = 'black', linewidth = 0.2)
        # plt.plot(horizontal_front[i, j, 5],horizontal_front[i, j, 6],'o')

# Calculer le coefficient d'interpollation alpha pour les frontières vertical
for i in range(dim_x - 2):
    for j in range(dim_y - 1):
        x_cell_R = x_cell[i,j]
        y_cell_R = y_cell[i,j]
        x_cell_L = x_cell[i+1,j]
        y_cell_L = y_cell[i+1,j]
        x_front = (x_vertex[i+1,j] + x_vertex[i+1,j+1])/2
        y_front = (y_vertex[i+1,j] + y_vertex[i+1,j+1])/2
        
        # plt.plot(x_cell[i,j],y_cell[i,j],'o',color="blue")
        # plt.plot(x_cell[i+1,j],y_cell[i+1,j],'o',color="red")
        # plt.plot([x_vertex[i+1,j], x_vertex[i+1,j+1]],[y_vertex[i+1,j], y_vertex[i+1,j+1]],'o',color="green")

        alpha_sup = math.sqrt((x_cell_L - x_front)**2 + (y_cell_L - y_front)**2)
        alpha_sub = math.sqrt((x_cell_R - x_cell_L)**2 + (y_cell_R - y_cell_L)**2)
        alpha_vert_front[i,j] = alpha_sup/alpha_sub


for i in range(dim_x - 1):
    for j in range(dim_y - 2):
        x_cell_R = x_cell[i,j]
        y_cell_R = y_cell[i,j]
        x_cell_L = x_cell[i,j+1]
        y_cell_L = y_cell[i,j+1]
        x_front = (x_vertex[i,j+1] + x_vertex[i+1,j+1])/2
        y_front = (y_vertex[i,j+1] + y_vertex[i+1,j+1])/2

        # plt.plot(x_cell1,y_cell1,'o',color="blue")
        # plt.plot(x_cell2,y_cell2,'o',color="red")
        # plt.plot([x_vertex[i,j+1], x_vertex[i+1,j+1]],[y_vertex[i,j+1], y_vertex[i+1,j+1]],'o',color="green")

        alpha_sup = math.sqrt((x_cell_L - x_front)**2 + (y_cell_L - y_front)**2)
        alpha_sub = math.sqrt((x_cell_R - x_cell_L)**2 + (y_cell_R - y_cell_L)**2)
        alpha_hori_front[i,j] = alpha_sup/alpha_sub


N_sillage = int((dim_x - 2 * N_profil + 1)/2)

L_front_sillage = np.zeros(N_sillage - 1)
nx_front_sillage = np.zeros(N_sillage - 1)
ny_front_sillage = np.zeros(N_sillage - 1)

alpha_front_sillage = np.zeros(N_sillage - 1)

index_R_sillage = np.zeros(N_sillage - 1)
index_L_sillage = np.zeros(N_sillage - 1)

for i in range(N_sillage - 1):
    dx_front = x_vertex[i,0] - x_vertex[i + 1,0]
    dy_front = y_vertex[i,0] - y_vertex[i + 1,0]
    L_front_sillage[i] = math.sqrt(dx_front**2 + dy_front**2)

    nx_front_sillage[i] = - dy_front / L_front_sillage[i]
    ny_front_sillage[i] = dx_front / L_front_sillage[i]

    index_L_sillage[i] = i
    index_R_sillage[i] = dim_x - i - 2

    alpha_front_sillage[i] = 1/2

    # plt.plot(x_cell[i,0],y_cell[i,0],'o',color='red')
    # plt.plot(x_cell[dim_x - i - 2,0],y_cell[dim_x - i - 2,0],'o',color='blue')

# Tous rassembler dans un tableau
# Partie transferts de données array 2D en 1D pour tendre vers le format CGNS (Structuré -> destructuré)
x_cell_CGNS = np.zeros((dim_x - 1)*(dim_y - 1))
y_cell_CGNS = np.zeros((dim_x - 1)*(dim_y - 1))
z_cell_CGNS = np.zeros((dim_x - 1)*(dim_y - 1))
A_cell_CGNS = np.zeros((dim_x - 1)*(dim_y - 1))
connectivite = np.zeros(((dim_x - 1)*(dim_y - 1),4),dtype= np.int32)

x_vertex_CGNS = np.zeros(dim_x * dim_y)
y_vertex_CGNS = np.zeros(dim_x * dim_y)
z_vertex_CGNS = np.zeros(dim_x * dim_y)

front_CGNS = np.zeros(((dim_x - 2)*(dim_y - 1) + (dim_x - 1)*(dim_y - 2) + N_sillage - 1, 5))
index_R = np.zeros((dim_x - 2)*(dim_y - 1) + (dim_x - 1)*(dim_y - 2) + N_sillage - 1)
index_L = np.zeros((dim_x - 2)*(dim_y - 1) + (dim_x - 1)*(dim_y - 2) + N_sillage - 1)

# Données pour le calcul de la distance jusqu'au mur :
coo_wall_1 = np.zeros((2*N_profil,3))
coo_wall_2 = np.zeros((2*N_profil,3))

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
        front_CGNS[i + j * (dim_x - 1), 0] = L_hori_front[i,j + 1] # A éclaircir
        front_CGNS[i + j * (dim_x - 1), 1] = nx_hori_front[i,j + 1] # A éclaircir
        front_CGNS[i + j * (dim_x - 1), 2] = ny_hori_front[i,j + 1] # A éclaircir
        front_CGNS[i + j * (dim_x - 1), 3] = 0
        front_CGNS[i + j * (dim_x - 1), 4] = alpha_hori_front[i,j]

        index_R[i + j * (dim_x - 1)] = i + j * (dim_x - 1)
        index_L[i + j * (dim_x - 1)] = i + (j + 1) * (dim_x - 1)

dec = i + j * (dim_x - 1) + 1
# print(dec)

for i in range(dim_x - 2):
    for j in range(dim_y - 1):
        front_CGNS[i + j * (dim_x - 2) + dec, 0] = L_vert_front[i,j]
        front_CGNS[i + j * (dim_x - 2) + dec, 1] = nx_vert_front[i,j]
        front_CGNS[i + j * (dim_x - 2) + dec, 2] = ny_vert_front[i,j]
        front_CGNS[i + j * (dim_x - 2) + dec, 3] = 0
        front_CGNS[i + j * (dim_x - 2) + dec, 4] = alpha_vert_front[i,j]

        index_R[i + j * (dim_x - 2) + dec] = i + j * (dim_x - 1)
        index_L[i + j * (dim_x - 2) + dec] = i + 1 + j * (dim_x - 1)

dec = (dim_x - 2)*(dim_y - 1) + (dim_x - 1)*(dim_y - 2)

for i in range(N_sillage - 1):
    front_CGNS[i + dec, 0] = L_front_sillage[i]
    front_CGNS[i + dec, 1] = nx_front_sillage[i]
    front_CGNS[i + dec, 2] = ny_front_sillage[i]
    front_CGNS[i + dec, 3] = 0
    front_CGNS[i + dec, 4] = alpha_front_sillage[i]
    
    index_R[i + dec] = index_R_sillage[i]
    index_L[i + dec] = index_L_sillage[i]

# Définir les conditions limites
front_limite = np.zeros((2*(dim_y - 1) + dim_x - 1 + 2*N_profil,4))
index_limite = np.zeros(2*(dim_y - 1) + dim_x - 1 + 2*N_profil)
type_front = np.empty(2*(dim_y - 1) + dim_x - 1 + 2*N_profil, dtype=object)
d_limite = np.zeros(2*(dim_y - 1) + dim_x - 1 + 2*N_profil)
# Outlet
for i in range(dim_y - 1):
    dx_front = x_vertex[0,i] - x_vertex[0,i+1]
    dy_front = y_vertex[0,i] - y_vertex[0,i+1]

    front_limite[i,0] = math.sqrt(dx_front**2 + dy_front**2)

    front_limite[i,1] = - dy_front / front_limite[i,0]
    front_limite[i,2] = dx_front / front_limite[i,0]

    index_limite[i] = i * (dim_x - 1)
    type_front[i] = "outlet"

    d_limite[i] = abs(x_cell_CGNS[int(index_limite[i])] - x_vertex[0,i])

    # print(d_limite[i])

    # plt.plot(x_cell_CGNS[int(index_limite[i])],y_cell_CGNS[int(index_limite[i])],'o',color = 'red')
    plt.plot([x_vertex[0,i],x_vertex[0,i+1]],[y_vertex[0,i],y_vertex[0,i+1]],color='red')

dec = i + 1

for i in range(dim_y - 1):
    dx_front = x_vertex[dim_x - 1,i] - x_vertex[dim_x - 1,i + 1]
    dy_front = y_vertex[dim_x - 1,i] - y_vertex[dim_x - 1,i + 1]
    
    front_limite[i + dec,0] = math.sqrt(dx_front**2 + dy_front**2)
    
    front_limite[i + dec,1] = - dy_front / front_limite[i + dec,0]
    front_limite[i + dec,2] = dx_front / front_limite[i + dec,0]
    
    index_limite[i + dec] = dim_x - 2 + i * (dim_x - 1)
    type_front[i + dec] = "outlet"

    d_limite[i + dec] = abs(x_cell_CGNS[int(index_limite[i + dec])] - x_vertex[dim_x - 1,i])
    # print(d_limite[i])
    # print(i + dec)

    # plt.plot(x_cell_CGNS[int(index_limite[i + dec])],y_cell_CGNS[int(index_limite[i + dec])],'o',color = 'red')
    plt.plot([x_vertex[dim_x - 1,i],x_vertex[dim_x - 1,i+1]],[y_vertex[dim_x - 1,i],y_vertex[dim_x - 1,i+1]],color='red')

dec += i + 1
# Inlet (peut être a séparé en deux partie)
for i in range(dim_x - 1):
    dx_front = x_vertex[i,dim_y - 1] - x_vertex[i + 1,dim_y - 1]
    dy_front = y_vertex[i,dim_y - 1] - y_vertex[i + 1,dim_y - 1]
    
    front_limite[i + dec,0] = math.sqrt(dx_front**2 + dy_front**2)
    
    front_limite[i + dec,1] = - dy_front / front_limite[i + dec,0]
    front_limite[i + dec,2] = dx_front / front_limite[i + dec,0]
    
    index_limite[i + dec] = i + (dim_y - 2) * (dim_x - 1)
    type_front[i + dec] = "velocity inlet"

    x_f1 = x_vertex[i,dim_y - 1]
    y_f1 = y_vertex[i,dim_y - 1]
    x_f2 = x_vertex[i + 1,dim_y - 1]
    y_f2 = y_vertex[i + 1,dim_y - 1]
    x_c = x_cell[i,dim_y - 2]
    y_c = y_cell[i,dim_y - 2]

    d_limite[i + dec] = proj_dist_ortho(x_f1, y_f1, x_f2, y_f2, x_c, y_c)

    # print(i + dec)
    plt.plot([x_vertex[i,dim_y - 1],x_vertex[i + 1,dim_y - 1]],[y_vertex[i,dim_y - 1],y_vertex[i + 1,dim_y - 1]],color='green')

dec += i + 1
# Wall (airfoil)
for i in range(2 * N_profil):
    dx_front = x_vertex[i + N_sillage - 1,0] - x_vertex[i + N_sillage,0]
    dy_front = y_vertex[i + N_sillage - 1,0] - y_vertex[i + N_sillage,0]

    coo_wall_1[i,0] = x_vertex[i + N_sillage,0]
    coo_wall_1[i,1] = y_vertex[i + N_sillage,0]
    
    coo_wall_2[i,0] = x_vertex[i + N_sillage - 1,0]
    coo_wall_2[i,1] = y_vertex[i + N_sillage - 1,0]

    front_limite[i + dec,0] = math.sqrt(dx_front**2 + dy_front**2)
        
    front_limite[i + dec,1] = - dy_front / front_limite[i + dec,0]
    front_limite[i + dec,2] = dx_front / front_limite[i + dec,0]
        
    index_limite[i + dec] = i + N_sillage - 1
    type_front[i + dec] = "wall adiabatique"
    
    x_f1 = x_vertex[i + N_sillage - 1,0]
    y_f1 = y_vertex[i + N_sillage - 1,0]
    x_f2 = x_vertex[i + N_sillage,0]
    y_f2 = y_vertex[i + N_sillage,0]
    x_c = x_cell[i + N_sillage - 1,0]
    y_c = y_cell[i + N_sillage - 1,0]
    
    d_limite[i + dec] = proj_dist_ortho(x_f1, y_f1, x_f2, y_f2, x_c, y_c)

    # print(i + dec)

    # plt.plot([x_vertex[i + N_sillage - 1,0],x_vertex[i + N_sillage,0]],[y_vertex[i + N_sillage - 1,0],y_vertex[i + N_sillage,0]],color='blue')

# Test direction normale (VALIDE)
for i in range(len(index_R)):
    n_front = np.array([front_CGNS[i,1],
                        front_CGNS[i,2],
                        front_CGNS[i,3]])

    n_cell = np.array([x_cell_CGNS[int(index_R[i])] - x_cell_CGNS[int(index_L[i])],
                       y_cell_CGNS[int(index_R[i])] - y_cell_CGNS[int(index_L[i])],
                       z_cell_CGNS[int(index_R[i])] - z_cell_CGNS[int(index_L[i])]])

    prod = n_front[0]*n_cell[0] + n_front[1]*n_cell[1] + n_front[2]*n_cell[2]

    if prod < 0:
        front_CGNS[i,1] *= -1
        front_CGNS[i,2] *= -1
        front_CGNS[i,3] *= -1

for i in range(len(type_front)):
    n_front = np.array([front_limite[i,1],
                        front_limite[i,2],
                        front_limite[i,3]])

    n_cell = np.array([x_cell_CGNS[int(index_limite[i])],
                       y_cell_CGNS[int(index_limite[i])],
                       z_cell_CGNS[int(index_limite[i])]])

    prod = n_front[0]*n_cell[0] + n_front[1]*n_cell[1] + n_front[2]*n_cell[2]

    if type_front[i] == "wall isotherme" or type_front[i] == "wall adiabatique" or type_front[i] == "wall slip":
        if prod > 0:
            front_limite[i,1] *= -1
            front_limite[i,2] *= -1
            front_limite[i,3] *= -1

    else:
        if prod < 0:
            front_limite[i,1] *= -1
            front_limite[i,2] *= -1
            front_limite[i,3] *= -1

# Création fichier stockage

# Utiliser le solveur MERL1 compressible
dim, _ = front_CGNS.shape
dim_limite, _ = front_limite.shape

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

print("Fin Calcul maillage")

distance_wall = np.ones((dim_x - 1)*(dim_y - 1)) * np.inf
for i in range(len(x_cell_CGNS)):
    x_c = x_cell_CGNS[i]
    y_c = y_cell_CGNS[i]
    for j in range(2 * N_profil):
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

nc = np.array([len(A_cell_CGNS)])
nf = np.array([dim])
nf_lim = np.array([dim_limite])

d_ctc = np.zeros((dim, 3))

for i in range(dim):
    d_ctc[i, 0] = x_cell_CGNS[int(index_R[i])] - x_cell_CGNS[int(index_L[i])]
    d_ctc[i, 1] = y_cell_CGNS[int(index_R[i])] - y_cell_CGNS[int(index_L[i])]
    d_ctc[i, 2] = z_cell_CGNS[int(index_R[i])] - z_cell_CGNS[int(index_L[i])]

print("Info maillage : ")
print("Nombre de cellules = ",nc[0])
print("Nombre de frontières = ",nf[0])
print("Nombre de frontières limites = ",nf_lim[0])


with h5py.File("Maillage_profil_d_aile_compressible.h5", "w") as f:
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
    f_CL.create_dataset("type_front", data=type_front_int)
    f_CL.create_dataset("index_limite", data=index_limite, dtype="int32")
    f_CL.create_dataset("distance_limite", data=d_limite, dtype="float64")



plt.show()
