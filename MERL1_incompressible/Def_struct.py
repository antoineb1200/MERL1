import ctypes as C
import numpy as np

P_D = C.POINTER(C.c_double)
P_I = C.POINTER(C.c_int32) 

class Coo_array(C.Structure):
    _fields_ = [("x_Coo",P_D),("y_Coo",P_D),("z_Coo",P_D)]

class front(C.Structure):
    _fields_ = [("front_tab",P_D),("index_L",P_I),("index_R",P_I),("d_ctc",P_D)]

class Dict_limite(C.Structure):
    _fields_ = [("U_in",C.c_double * 3),("p_in",P_D),("p_out",P_D),("nut_in",P_D)]

class front_limite(C.Structure):
    _fields_ = [("front_limite",P_D),("index_limite",P_I),("d_limite",P_D),("type_front",P_I),("dict_limite",Dict_limite)]

class MeshData(C.Structure):
    _fields_ = [("Coo_vertex",Coo_array),("Coo_cell",Coo_array),("A_cell",P_D),("index_voisin",P_I),("a_front",P_D),("a_cell",P_D),("front_CGNS",front),("front_lim",front_limite),("distance_wall",P_D),("n_cell",P_I),("n_front",P_I),("n_front_limite",P_I)]

class Speed(C.Structure):
    _fields_ = [("u",P_D),("v",P_D),("w",P_D)]

class Primitive(C.Structure):
    _fields_ = [("u",P_D),("v",P_D),("w",P_D),("p",P_D)]

class Gradient_Primitive(C.Structure):
    _fields_ = [("grad_u",P_D),("grad_v",P_D),("grad_w",P_D),("grad_p",P_D)]

class CFL_tab(C.Structure):
    _fields_ = [("dt",P_D),("conv_tab",P_D),("diff_tab",P_D),("CFL_conv",P_D),("CFL_diff",P_D)]

class Turbulence(C.Structure):
    _fields_ = [("nut",P_D),("nut_dt",P_D),("grad_nut",P_D),("res_nut",P_D),("lambda_impl",P_D)]

class Fields(C.Structure):
    _fields_ = [("CFL",CFL_tab),("P",Primitive),("dU_dt",Speed),("U_star",Primitive),("R",Primitive),("mat_RHS",P_D),("grad_P",Gradient_Primitive),("Turb",Turbulence),("vort_z",P_D)]

class Constant(C.Structure):
    _fields_ = [("rho",P_D),("nu",P_D),("max_ite_p",P_I),("res_min",P_D),("omega_relax",P_D)]

class Data_Simulation(C.Structure):
    _fields_ = [("max_ite",P_I),("freq_ite",P_I),("Gaz_p",Constant),("equation",P_I),("schem_conv",P_I),("limiteur",P_I),("turbulence",P_I),("pression",P_I),("int_temp",P_I)]

def pt(a, dtype):
    return a.ctypes.data_as(C.POINTER(np.ctypeslib.as_ctypes_type(dtype)))
