import h5py
import matplotlib.pyplot as plt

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

with h5py.File("Cas_choc_oblique_fullAMR_M=2_theta=15.h5", "r") as f:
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

affichage_champs(rho, connectivite, x_vertex, y_vertex, "density")
affichage_champs(rhoU, connectivite, x_vertex, y_vertex, "mom X")
affichage_champs(rhoV, connectivite, x_vertex, y_vertex, "mom Y")
affichage_champs(rhoW, connectivite, x_vertex, y_vertex, "mom Z")
affichage_champs(rhoE, connectivite, x_vertex, y_vertex, "energy")

plt.show()

