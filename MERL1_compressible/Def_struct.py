import ctypes as C
import numpy as np

P_D = C.POINTER(C.c_double)
P_I = C.POINTER(C.c_int32) 

class Coo_array(C.Structure):
    _fields_ = [("x_Coo",P_D),("y_Coo",P_D),("z_Coo",P_D)]

class front(C.Structure):
    _fields_ = [("front_tab",P_D),("index_L",P_I),("index_R",P_I),("d_ctc",P_D)]

class Dict_limite(C.Structure):
    _fields_ = [("P_inf",C.c_double * 5),("W_inf",C.c_double * 5),("n_inlet",C.c_double * 3),("T0",C.c_double),("P0",C.c_double),("T_wall",C.c_double),("nut_in",C.c_double)]

class front_limite(C.Structure):
    _fields_ = [("front_limite",P_D),("index_limite",P_I),("d_limite",P_D),("type_front",P_I),("dict_limite",Dict_limite)]

class MeshData(C.Structure):
    _fields_ = [("Coo_vertex",Coo_array),("Coo_cell",Coo_array),("A_cell",P_D),("front_CGNS",front),("front_lim",front_limite),("distance_wall",P_D),("n_cell",P_I),("n_front",P_I),("n_front_limite",P_I),("d_wall",P_D)]

class Conservative(C.Structure):
    _fields_ = [("rho",P_D),("rhoU",P_D),("rhoV",P_D),("rhoW",P_D),("rhoE",P_D)]

class Primitive(C.Structure):
    _fields_ = [("rho",P_D),("u",P_D),("v",P_D),("w",P_D),("T",P_D)]

class Gradient_Primitive(C.Structure):
    _fields_ = [("rho",P_D),("u",P_D),("v",P_D),("w",P_D),("T",P_D)]

class CFL_tab(C.Structure):
    _fields_ = [("conv_tab",P_D),("diff_tab",P_D),("CFL_diff",P_D),("CFL_conv",P_D)]

class Turbulence(C.Structure):
    _fields_ = [("rhoNut",P_D),("rhoNut_dt",P_D),("grad_nut",P_D),("res_rhoNut",P_D),("lambda_impl",P_D)]

class lim(C.Structure):
    _fields_ = [("psi",P_D),("phi_max",P_D),("phi_min",P_D)]

class Fields(C.Structure):
    _fields_ = [("CFL",CFL_tab),("W",Conservative),("dW_dt",Conservative),("R",Conservative),("P",Primitive),("grad_P",Gradient_Primitive),("p",P_D),("Turbulence",Turbulence),("lim_array",lim),("Cl",P_D),("Cd",P_D)]

class Constant(C.Structure):
    _fields_ = [("gamma",P_D),("R_gaz",P_D),("cp",P_D),("cv",P_D),("Pr",P_D),("Pr_t",P_D)]

class Data_Simulation(C.Structure):
    _fields_ = [("t",P_D),("ite0",P_I),("max_ite",P_I),("freq_ite",P_I),("Gaz_p",Constant),("equation",P_I),("schem_conv",P_I),("limiteur",P_I),("turbulence",P_I),("int_temp",P_I),("post_trait",P_I)]

def pt(a, dtype):
    return a.ctypes.data_as(C.POINTER(np.ctypeslib.as_ctypes_type(dtype)))
