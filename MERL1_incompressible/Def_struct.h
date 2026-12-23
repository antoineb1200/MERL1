#pragma once

#include <cmath>
#include <vector>
#include <array>
#include <cstdint>
#include <algorithm>

// using Primitive = std::array<double, 4>;
using Grad = std::array<std::array<double, 3>, 4>;
using Vect = std::array<double, 3>;
using Flux = std::array<double, 5>;
using Res_vect = std::array<double, 5>;

struct Coo_array {
    const double* x_Coo; 
    const double* y_Coo; 
    const double* z_Coo;   

};

struct front {
    const double* front_tab;
    const int32_t* index_L;
    const int32_t* index_R;
    const double* d_ctc;
};

struct Dict_limite {
    Vect U_in;
    const double* p_in;
    const double* p_out;
    const double* nut_in;
};

struct front_limite
{
    const double* front_limite;
    const int32_t* index_limite;
    const double* d_limite;
    const int32_t* type_front;
    Dict_limite dict_limite;
};


struct MeshData {
    Coo_array Coo_vertex;    
    Coo_array Coo_cell;
    const double* A_cell;
    const int32_t* index_voisin;
    const double* a_front;
    const double* a_cell;
    front front_CGNS;
    front_limite front_lim;
    const double* d_wall;
    const int32_t* n_cell; 
    const int32_t* n_front; 
    const int32_t* n_front_limite; 
};

struct Speed {
    double* u;
    double* v;
    double* w;
};

struct Primitive {
    double* u;
    double* v;
    double* w;
    double* p;
};

struct Gradient_Primitive {
    double* u;
    double* v;
    double* w;
    double* p;
};

struct CFL_tab{
    double* dt;
    double* conv_tab;
    double* diff_tab;
    const double* CFL_conv;
    const double* CFL_diff;
};

struct Turbulence
{
    double* nut;
    double* nut_dt;
    double* grad_nut;
    double* res_nut;
    double* lambda_impl;
};

struct Fields {
    CFL_tab CFL;

    Primitive P;
    Speed dU_dt;
    Primitive P_star;
    Primitive R;
    double* mat_RHS;
    Gradient_Primitive grad_P;

    Turbulence Turb;
    double* vort_z;
};

struct Constant {
    const double* rho;
    const double* nu;
    const int32_t* max_ite_p;
    const double* res_min;
    const double* omega_relax;
};

struct Data_Simulation {
    const int32_t* max_ite;
    const int32_t* freq_ite;
    Constant cons;

    const int32_t* equation;
    const int32_t* schem_conv;
    const int32_t* limiteur;
    const int32_t* turbulence;
    const int32_t* pression;
    const int32_t* int_temp;
};