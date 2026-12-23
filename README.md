# MERL1
CFD solver FVM - incompressible et compressible

This solver is supposed to resolve the Euler or Navier-Stokes equation in 3D inside a mesh (personnaly made for now with the file : "Mailleur_profil_d_aile_compressible.py" and "Mailleur_profil_d_aile_incompressible.py"). Then with the h5py library we stock this mesh and it can be transferred in the "Initialisation_MERL1_compressible.py" or "Initialisation_MERL1_incompressible.py" were the solution is initialized and can be also saved with h5py.

To have a fast solver we use the library ctypes that can use a C++ algorithme inside a python code. This C++ algorithme is generate inside the "main_MERL1_compressible.cpp" with the name "solver_comp.dll" (and respectively "main_MERL1_incompressible.cpp" and "solver_inc.dll"). The command to generate the .dll is directly inside the .cpp

The simulation can be restarted with the file "Reprise_MERL1_compressible.py" and the data can be analysed within the file "Traitement_de_données.py"
