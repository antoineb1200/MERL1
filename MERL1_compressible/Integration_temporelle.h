#pragma once
#include <cstdio>

#include "Def_struct.h"
#include "Calcul_matrice.h"

inline void Euler_explicite_global(Conservative &dW_dt, Conservative &W, Primitive &P, double *p, const double nc, const double *CFL_conv_tab, const double *CFL_diff_tab, Constant &Gaz_p, const int &eq, const int &turb, double *rhoNut, double *rhoNut_dt, double *lambda_impl, bool &calcul_res, Res_vect &res_v)
{
    double dt = min_tab(CFL_conv_tab, nc);

    if(eq == 1)
    {
        dt = std::min(dt,min_tab(CFL_diff_tab, nc));
    }

    double d_nut = 0;

    if(calcul_res)
    {
        res_v = {0,0,0,0,0,0};
    }

    for(int i = 0; i < nc; i ++)
    {
        W.rho[i] += dW_dt.rho[i]*dt;
        W.rhoU[i] += dW_dt.rhoU[i]*dt;
        W.rhoV[i] += dW_dt.rhoV[i]*dt;
        W.rhoW[i] += dW_dt.rhoW[i]*dt;
        W.rhoE[i] += dW_dt.rhoE[i]*dt;

        P.u[i] = W.rhoU[i]/W.rho[i];
        P.v[i] = W.rhoV[i]/W.rho[i];
        P.w[i] = W.rhoW[i]/W.rho[i];
        P.T[i] = (W.rhoE[i]/W.rho[i] - (P.u[i]*P.u[i] + P.v[i]*P.v[i] + P.w[i]*P.w[i])/2)/(*Gaz_p.cv);
        p[i] = P.T[i] * W.rho[i] * (*Gaz_p.R_gaz);

        if(turb == 1)
        {
            d_nut = dt * rhoNut_dt[i] / ((1 + dt*lambda_impl[i]));
            rhoNut[i] = std::max(rhoNut[i] + d_nut,0.);
        }

        if(calcul_res)
        {
            res_v[0] += dW_dt.rho[i]*dW_dt.rho[i]*dt*dt;
            res_v[1] += dW_dt.rhoU[i]*dW_dt.rhoU[i]*dt*dt;
            res_v[2] += dW_dt.rhoV[i]*dW_dt.rhoV[i]*dt*dt;
            res_v[3] += dW_dt.rhoW[i]*dW_dt.rhoW[i]*dt*dt;
            res_v[4] += dW_dt.rhoE[i]*dW_dt.rhoE[i]*dt*dt;

            if(turb == 1)
            {
                res_v[5] += d_nut*d_nut;
            }
        }
    }
    if(calcul_res)
    {
        res_v[0] = std::sqrt(res_v[0]/nc);
        res_v[1] = std::sqrt(res_v[1]/nc);
        res_v[2] = std::sqrt(res_v[2]/nc);
        res_v[3] = std::sqrt(res_v[3]/nc);
        res_v[4] = std::sqrt(res_v[4]/nc);

        if(turb == 1)
        {
            res_v[5] = std::sqrt(res_v[5]/nc);
        }
    }
}

inline void Euler_explicite_local(Conservative &dW_dt, Conservative &W, Primitive &P, double *p, const double nc, const double *CFL_conv_tab, const double *CFL_diff_tab, Constant &Gaz_p, const int &eq, const int &turb, double *rhoNut, double *rhoNut_dt, double *lambda_impl, bool &calcul_res, Res_vect &res_v)
{
    double d_nut = 0;

    if(calcul_res)
    {
        res_v = {0,0,0,0,0,0};
    }

    for(int i = 0; i < nc; i ++)
    {
        double dt = CFL_conv_tab[i];

        if(eq == 1)
        {
            dt = std::min(dt,CFL_diff_tab[i]);
        }

        W.rho[i] += dW_dt.rho[i]*dt;
        W.rhoU[i] += dW_dt.rhoU[i]*dt;
        W.rhoV[i] += dW_dt.rhoV[i]*dt;
        W.rhoW[i] += dW_dt.rhoW[i]*dt;
        W.rhoE[i] += dW_dt.rhoE[i]*dt;

        P.u[i] = W.rhoU[i]/W.rho[i];
        P.v[i] = W.rhoV[i]/W.rho[i];
        P.w[i] = W.rhoW[i]/W.rho[i];
        P.T[i] = (W.rhoE[i]/W.rho[i] - (P.u[i]*P.u[i] + P.v[i]*P.v[i] + P.w[i]*P.w[i])/2)/(*Gaz_p.cv);
        p[i] = P.T[i] * W.rho[i] * (*Gaz_p.R_gaz);

        if(turb == 1)
        {
            d_nut = dt * rhoNut_dt[i] / ((1 + dt*lambda_impl[i]));
            rhoNut[i] = std::max(rhoNut[i] + d_nut,0.);
        }
        if(calcul_res)
        {
            res_v[0] += dW_dt.rho[i]*dW_dt.rho[i]*dt*dt;
            res_v[1] += dW_dt.rhoU[i]*dW_dt.rhoU[i]*dt*dt;
            res_v[2] += dW_dt.rhoV[i]*dW_dt.rhoV[i]*dt*dt;
            res_v[3] += dW_dt.rhoW[i]*dW_dt.rhoW[i]*dt*dt;
            res_v[4] += dW_dt.rhoE[i]*dW_dt.rhoE[i]*dt*dt;

            if(turb == 1)
            {
                res_v[5] += d_nut*d_nut;
            }
        }
    }
    if(calcul_res)
    {
        res_v[0] = std::sqrt(res_v[0]/nc);
        res_v[1] = std::sqrt(res_v[1]/nc);
        res_v[2] = std::sqrt(res_v[2]/nc);
        res_v[3] = std::sqrt(res_v[3]/nc);
        res_v[4] = std::sqrt(res_v[4]/nc);

        if(turb == 1)
        {
            res_v[5] = std::sqrt(res_v[5]/nc);
        }
    }
}
