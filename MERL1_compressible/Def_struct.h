#pragma once

#include <cmath>
#include <vector>
#include <array>
#include <cstdint>
#include <algorithm>

using State = std::array<double, 5>;
using Grad = std::array<std::array<double, 3>, 5>;
using Vect = std::array<double, 3>;
using Flux = std::array<double, 6>;
using Res_vect = std::array<double, 6>;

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
    State P_inf;
    State W_inf;
    Vect n_inlet;
    double T0;
    double P0;
    double T_wall;
    double nut_in;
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
    front front_CGNS;
    front_limite front_lim;
    const double* d_wall;
    const int32_t* n_cell; 
    const int32_t* n_front; 
    const int32_t* n_front_limite; 
};

struct Conservative {
    double* rho;
    double* rhoU;
    double* rhoV;
    double* rhoW;
    double* rhoE;
};

struct Primitive {
    double* rho;
    double* u;
    double* v;
    double* w;
    double* T;
};

struct Gradient_Primitive {
    double* rho;
    double* u;
    double* v;
    double* w;
    double* T;
};

struct CFL_tab{
    double* conv_tab;
    double* diff_tab;
    const double* CFL_conv;
    const double* CFL_diff;
};

struct Turbulence
{
    double* rhoNut;
    double* rhoNut_dt;
    double* grad_nut;
    double* res_rhoNut;
    double* lambda_impl;
};

struct Lim
{
    double* psi;
    double* phi_max;
    double* phi_min;
};


struct Fields {
    CFL_tab CFL;

    Conservative W;
    Conservative dW_dt;
    Conservative R;
    Primitive P;
    Gradient_Primitive grad_P;

    double* p;
    Turbulence Turb;
    Lim lim_array;
    double* Cl;
    double* Cd;
};

struct Constant {
    const double* gamma;
    const double* R_gaz;
    const double* cp;
    const double* cv;
    const double* Pr;
    const double* Pr_t;
};

struct Data_Simulation {
    double* t;
    const int32_t* ite0;
    const int32_t* max_ite;
    const int32_t* freq_ite;
    Constant Gaz_p;

    const int32_t* equation;
    const int32_t* schem_conv;
    const int32_t* limiteur;
    const int32_t* turbulence;
    const int32_t* int_temp;
    const int32_t* post_trait;
};

inline State W_to_P(State W, double cv)
{
    double rho = W[0];
    double u = W[1]/W[0];
    double v = W[2]/W[0];
    double w = W[3]/W[0];
    double q = (u*u + v*v + w*w)/2;
    double T = (W[4]/W[0] - q)/cv;

    return {rho,u,v,w,T};
}

inline State P_to_W(State P, double cv)
{
    double rho = P[0];
    double rhoU = P[1]*P[0];
    double rhoV = P[2]*P[0];
    double rhoW = P[3]*P[0];
    double q = (P[1]*P[1] + P[2]*P[2] + P[3]*P[3])/2;
    double rhoE = P[0]*(cv*P[4] + q);

    return {rho,rhoU,rhoV,rhoW,rhoE};
}

inline Vect vec_tang1(Vect n_front)
{
    return {-n_front[1],n_front[0],0};
}

inline Vect vec_tang2(Vect n_front)
{
    return {0,0,0};
}
