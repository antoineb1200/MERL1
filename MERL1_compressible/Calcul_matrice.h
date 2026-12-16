#pragma once

#include "Def_struct.h"

inline double Calcul_norm_L2(const double* F, const int &nc)
{
    double norm = 0;
    for(int i = 0; i < nc; i ++)
    {
        norm += F[i]*F[i];
    }

    return std::sqrt(norm)/nc;
}

inline State Calcul_norm_L2_State(const double* F1,const double* F2,const double* F3,const double* F4,const double* F5, const int& nc)
{
    double norm1 = 0;
    double norm2 = 0;
    double norm3 = 0;
    double norm4 = 0;
    double norm5 = 0;

    for(int i = 0; i < nc; i ++)
    {
        norm1 += F1[i]*F1[i];
        norm2 += F2[i]*F2[i];
        norm3 += F3[i]*F3[i];
        norm4 += F4[i]*F4[i];
        norm5 += F5[i]*F5[i];
    }

    return {std::sqrt(norm1)/nc,std::sqrt(norm2)/nc,std::sqrt(norm3)/nc,std::sqrt(norm4)/nc,std::sqrt(norm5)/nc};
}

inline double min_tab(const double* F, const int& nc)
{
    double min = F[0];
    for(int i = 0; i < nc; i ++)
    {
        if(min > F[i])
        {
            min = F[i];
        }
    }

    return min;
}

inline void calcul_Coeff_aero(double &Cl, double &Cd, const front_limite* dL, const int dim_limite, const double* Pressure, const double &p_dyn, const double &alpha, const double &p_inf, const double R_gaz, const double* rho, const double* grad_rho, const double* T, const double* grad_T)
{
    double Fx = 0;
    double Fy = 0;
    double Fz = 0;

    for(int i = 0; i < dim_limite; i ++)
    {
        if((dL->type_front[i] == 2)||(dL->type_front[i] == 3)||(dL->type_front[i] == 4))
        {
            int32_t i_lim = dL->index_limite[i];
            Vect n_front = {dL->front_limite[4*i + 1],dL->front_limite[4*i + 2],dL->front_limite[4*i + 3]};
            double L = dL->front_limite[4*i];

            // Vect Grad_p = {R_gaz*(rho[i_lim]*grad_T[3*i_lim] + T[i_lim]*grad_rho[3*i_lim]),R_gaz*(rho[i_lim]*grad_T[3*i_lim+1] + T[i_lim]*grad_rho[3*i_lim+1]),R_gaz*(rho[i_lim]*grad_T[3*i_lim+2] + T[i_lim]*grad_rho[3*i_lim+2])};
            // Vect to_cell = {dL.d_limite[i]*n_front[0],dL.d_limite[i]*n_front[1],dL.d_limite[i]*n_front[2]};

            // double p_f = Pressure[i_lim] + Grad_p[0]*to_cell[0] + Grad_p[1]*to_cell[1] + Grad_p[2]*to_cell[2];
            double p_f = Pressure[i_lim];

            Fx += (p_f - p_inf)*L*n_front[0];
            Fy += (p_f - p_inf)*L*n_front[1];
            Fz += (p_f - p_inf)*L*n_front[2];
        }
    }
    Cd = (Fx*std::cos(alpha) + Fy*std::sin(alpha))/p_dyn;
    Cl = ( - Fx*std::sin(alpha) + Fy*std::cos(alpha))/p_dyn;
}
