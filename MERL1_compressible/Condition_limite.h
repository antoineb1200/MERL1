#pragma once

#include "Def_struct.h"

inline State etat_extrap(const State &P_R, const Vect &n_front, const Grad &Grad_P, const double &d)
{
    Vect grad_rho = {Grad_P[0][0], Grad_P[0][1], Grad_P[0][2]};
    Vect grad_u = {Grad_P[1][0], Grad_P[1][1], Grad_P[1][2]};
    Vect grad_v = {Grad_P[2][0], Grad_P[2][1], Grad_P[2][2]};
    Vect grad_w = {Grad_P[3][0], Grad_P[3][1], Grad_P[3][2]};
    Vect grad_T = {Grad_P[4][0], Grad_P[4][1], Grad_P[4][2]};

    double rho_e = P_R[0] + d*(grad_rho[0]*n_front[0] + grad_rho[1]*n_front[1] + grad_rho[2]*n_front[2]);
    double u_e = P_R[1] + d*(grad_u[0]*n_front[0] + grad_u[1]*n_front[1] + grad_u[2]*n_front[2]);
    double v_e = P_R[2] + d*(grad_v[0]*n_front[0] + grad_v[1]*n_front[1] + grad_v[2]*n_front[2]);
    double w_e = P_R[3] + d*(grad_w[0]*n_front[0] + grad_w[1]*n_front[1] + grad_w[2]*n_front[2]);
    double T_e = P_R[4] + d*(grad_T[0]*n_front[0] + grad_T[1]*n_front[1] + grad_T[2]*n_front[2]);

    double rho_lim = 1.E-12;
    double T_lim = 1.E-10;

    if (rho_e < rho_lim) rho_e = rho_lim;
    if (T_e < T_lim) T_e = T_lim;

    return {rho_e, u_e, v_e, w_e, T_e};
}

inline State etat_frontiere(const State &P_R, const Vect &n_front, const Grad &grad_P, const double &dist, const int32_t &type_front, const Dict_limite* dL, const Constant* gaz_p)
{

    State P_e = etat_extrap(P_R, n_front, grad_P, dist);

    double rho_f;
    double u_f;
    double v_f;
    double w_f;
    double T_f;

    if(type_front == 0) // Velocity inlet 
    {
        rho_f = dL->P_inf[0];
        u_f = dL->P_inf[1];
        v_f = dL->P_inf[2];
        w_f = dL->P_inf[3];
        T_f = dL->P_inf[4];
    }
    if(type_front == 1) // Pressure inlet 
    {
        double un_R = (P_e[1] * n_front[0] + P_e[2] * n_front[1] + P_e[3] * n_front[2]);
        double a_R = std::sqrt((*gaz_p->gamma) * (*gaz_p->R_gaz) * P_e[4]);

        double K = std::sqrt((*gaz_p->gamma)*(*gaz_p->R_gaz)*dL->T0);
        double C = (*gaz_p->gamma - 1)/2;
        double J = un_R + 2 * a_R / (*gaz_p->gamma - 1);
        Vect d = {dL->n_inlet[0],dL->n_inlet[1],dL->n_inlet[2]};

        double mu = - (d[0]*n_front[0] + d[1]*n_front[1] + d[2]*n_front[2]);
        // Fonction pour retrouver M_R (en utilisant Newton) avec la fonction : 
        // math.sqrt(gamma*R_gaz*T0/(1+(gamma-1)/2*M_R**2))*(2/(gamma-1)-mu*M_R) = J
        double M_R = 0;
        double new_M_R = std::abs(un_R)/a_R;
        double tol_Newton = 0.000001;
        while (std::abs(new_M_R - M_R) > tol_Newton)
        {
            M_R = new_M_R;
            double M_R2 = M_R*M_R;
            double f_M_R = K / std::sqrt(1 + C * M_R2) * (2/(*gaz_p->gamma - 1) - mu * M_R) - J;
            double deriv_f_M_R = - K * C * M_R / ((1 + C * M_R2) * std::sqrt(1 + C * M_R2)) * (2/(*gaz_p->gamma - 1) - mu* M_R) - K * mu / std::sqrt(1 + C * M_R2);
            new_M_R = M_R - f_M_R/deriv_f_M_R;
        }

        M_R = new_M_R;

        // Reconstruction de W_L à partir de M_R
        double T_L = dL->T0 / (1 + (*gaz_p->gamma - 1)/2 * M_R*M_R);
        double P_L = dL->P0 * std::pow((T_L/dL->T0),(*gaz_p->gamma/(*gaz_p->gamma-1)));
        double rho_L = P_L/((*gaz_p->R_gaz) * T_L);
        double a_L = std::sqrt(*gaz_p->gamma*(*gaz_p->R_gaz)*T_L);
        double norm_U_L = a_L * M_R;
        
        rho_f = (rho_L + P_e[0])/2;
        u_f = (norm_U_L * d[0] + P_e[1])/2;
        v_f = (norm_U_L * d[1] + P_e[2])/2;
        w_f = (norm_U_L * d[2] + P_e[3])/2;
        T_f = (T_L + P_e[4])/2;
    }
    if(type_front == 2) // Wall adiabatique 
    {
        rho_f = P_R[0];
        u_f = 0;
        v_f = 0;
        w_f = 0;
        T_f = P_R[4];
    }
    if(type_front == 3) // Wall isotherme
    {
        rho_f = P_R[0];
        u_f = 0;
        v_f = 0;
        w_f = 0;
        T_f = dL->T_wall;
    }
    if(type_front == 4) // Wall slip
    {
        double un = P_e[1]*n_front[0] + P_e[2]*n_front[1] + P_e[3]*n_front[2];
        rho_f = P_e[0];
        u_f = P_e[1] - un*n_front[0];
        v_f = P_e[2] - un*n_front[1];
        w_f = P_e[3] - un*n_front[2];
        T_f = P_e[4];
    }
    if(type_front == 5) // Outlet 
    {
        rho_f = P_e[0];
        u_f = P_e[1];
        v_f = P_e[2];
        w_f = P_e[3];
        T_f = P_e[4];
    }

    return{rho_f,u_f,v_f,w_f,T_f};
}

inline State etat_ghost(const State &P_R, const Vect &n_front, const Grad &grad_P, const double &dist, const int32_t &type_front, const Dict_limite* dL, const Constant* gaz_p)
{
    State P_e = etat_extrap(P_R, n_front, grad_P, dist);
    State P_f = etat_frontiere(P_R, n_front, grad_P, dist,type_front, dL, gaz_p);

    return{2*P_f[0] - P_e[0], 2*P_f[1] - P_e[1], 2*P_f[2] - P_e[2], 2*P_f[3] - P_e[3], 2*P_f[4] - P_e[4]};
}
