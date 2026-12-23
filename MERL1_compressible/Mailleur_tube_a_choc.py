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