# MERL1
CFD solver FVM - incompressible et compressible

This solver is supposed to resolve the Euler or Navier-Stokes equation in 3D inside a mesh (personnaly made for now with the file : "Mailleur profil d'aile.py"). Then with the h5py library we stock this mesh and it can be transferred in the "Initialisation_MERL1_compressible.py" were the solution is initialized and can be also saved with h5py. 
The simulation can be restarted with the file "Reprise_MERL1_compressible.py" and the data can be analysed within the file "Traitement_de_données.py"
