#pragma once
#include <cstdio>

#include "Def_struct.h"
#include "Calcul_matrice.h"

inline void Euler_explicite_global(Speed &dU_dt, Primitive &P_star, const Primitive &P,  const double nc, const double *CFL_conv_tab, const double *CFL_diff_tab, double *dt, const int &eq)
{
    double dt_step = min_tab(CFL_conv_tab, nc);

    if(eq == 1)
    {
        dt_step = std::min(dt_step,min_tab(CFL_diff_tab, nc));
    }

    for(int i = 0; i < nc; i ++)
    {
        P_star.u[i] = P.u[i] + dU_dt.u[i]*dt_step;
        P_star.v[i] = P.v[i] + dU_dt.v[i]*dt_step;
        P_star.w[i] = P.w[i] + dU_dt.w[i]*dt_step;

        dt[i] = dt_step;
    }
}

inline void Euler_explicite_local(Speed &dU_dt, Primitive &P_star, const Primitive &P,  const double nc, const double *CFL_conv_tab, const double *CFL_diff_tab, double *dt, const int &eq)
{


    for(int i = 0; i < nc; i ++)
    {
        double dt_step = CFL_conv_tab[i];

        if(eq == 1)
        {
            dt_step = std::min(dt_step,CFL_diff_tab[i]);
        }

        P_star.u[i] = P.u[i] + dU_dt.u[i]*dt_step;
        P_star.v[i] = P.v[i] + dU_dt.v[i]*dt_step;
        P_star.w[i] = P.w[i] + dU_dt.w[i]*dt_step;

        dt[i] = dt_step;
    }
}

inline double Euler_explicite_global_SA(double *dt, double *nut, const double *nut_dt, const double *lambda_impl, const double &nc, const double *A_cell, const bool &calcul_res)
{
    double res = 0;

    for(int i = 0; i < nc; i ++)
    {
        double delta = nut_dt[i] / (A_cell[i]/dt[i] + lambda_impl[i]);

        nut[i] += delta;

        if(calcul_res) res += delta*delta;

        nut[i] = std::max(nut[i],0.);
    }

    if(calcul_res) res = std::sqrt(res/nc);

    return res;
}

inline double Euler_explicite_local_SA(double *dt, double *nut, const double *nut_dt, const double *lambda_impl, const double &nc, const double *A_cell, const bool &calcul_res)
{
    double res = 0;

    for(int i = 0; i < nc; i ++)
    {
        double delta = nut_dt[i] / (A_cell[i]/dt[i] + lambda_impl[i]);
        
        nut[i] += delta;

        if(calcul_res) res += delta*delta;

        nut[i] = std::max(nut[i],0.);
    }
    
    if(calcul_res) res = std::sqrt(res/nc);

    return res;
}