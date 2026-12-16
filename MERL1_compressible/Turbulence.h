#pragma once

#include "Def_struct.h"

inline double etat_frontiere_nu_tilde(const double &nut_lim, const int32_t &type_front, const Dict_limite* dL)
{
    double nu_t_f;

    if(type_front == 0)
    {
        nu_t_f = dL->nut_in;
    }
    if(type_front == 1) // Pressure inlet 
    {
        nu_t_f = dL->nut_in;
    }
    if(type_front == 2) // Wall adiabatique 
    {
        nu_t_f = 0;
    }
    if(type_front == 3) // Wall isotherme
    {
        nu_t_f = 0;
    }
    if(type_front == 4) // Wall slip
    {
        nu_t_f = 0;
    }
    if(type_front == 5) // Outlet 
    {
        nu_t_f = nut_lim;
    }

    return nu_t_f;
}

inline void calcul_grad_nu_t(double* grad_nut, double* rhoNut, double* rho, const MeshData* m)
{
    int nf = *m->n_front;
    int nf_lim = *m->n_front_limite;
    int nc = *m->n_cell;
    for(int i = 0; i < 3 * nc; i++)
    {
        grad_nut[i] = 0;
    }

    for (int i = 0; i<nf; i++)
    {
        int iL = m->front_CGNS.index_L[i];
        int iR = m->front_CGNS.index_R[i];

        double L = m->front_CGNS.front_tab[5*i + 0];
        double alpha = m->front_CGNS.front_tab[5*i + 4];

        Vect n_front = {m->front_CGNS.front_tab[5*i + 1], m->front_CGNS.front_tab[5*i + 2], m->front_CGNS.front_tab[5*i + 3]};

        double nu_t_f = (rhoNut[iL]/rho[iL]*(1 - alpha) + rhoNut[iR]/rho[iR]*alpha)*L;

        for(int j = 0; j < 3; j++)
        {
            grad_nut[3*iL+j] += nu_t_f * n_front[j];

            grad_nut[3*iR+j] -= nu_t_f * n_front[j];
        }
    }
    for (int i = 0; i < nf_lim; i ++)
    {
        int i_lim = m->front_lim.index_limite[i];

        double L_lim = m->front_lim.front_limite[4*i];

        Vect n_front = {m->front_lim.front_limite[4*i + 1], m->front_lim.front_limite[4*i + 2], m->front_lim.front_limite[4*i + 3]};

        double nu_t_lim = etat_frontiere_nu_tilde(rhoNut[i_lim]/rho[i_lim], m->front_lim.type_front[i], &m->front_lim.dict_limite);

        for(int j = 0; j < 3; j++)
        {
            grad_nut[3*i_lim+j] += nu_t_lim * n_front[j] * L_lim;
        }
    }

    for(int i = 0; i < nc; i ++)
    {
        for (int j =0; j < 3;j++)
        {
            grad_nut[3*i+j] /= m->A_cell[i];
        }
    }
}

inline void Calcul_SA_source_term(const Primitive &P, const Gradient_Primitive &grad_P, const Constant &Gaz_p, double *nu_tilde_dt, double *lambda_impl, const double *A_cell, const int32_t &nc, const double *rhoNut, const double *d_wall, const double *grad_nu_tilde)
{
    const double K_sq = 0.1681; // 0.41**2
    const double cv1_cube = 357.911; // 7.1**3
    const double cw2 = 0.3;
    const double cb1 = 0.1355;
    const double ct3 = 1.2;
    const double ct4 = 0.5;
    const double cb2 = 0.622;
    const double cw3_six = 64; // 2**6
    const double cw1 = 3.23907; // cb1/K_sq + (1 + cb2)/sigma = 0.1355/0.1681 + (1 + 0.622)/(2/3)
    const double sigma = 2./3.;

    const double c5 = 3.5; // implémenter correction de compréssibilité ( C_comp = -c5*(nu_tilde/a)**2 *(grad(u)**2) )

    for(int i = 0; i < nc; i ++)
    {
        double nut = rhoNut[i]/P.rho[i];
        double d_sq = d_wall[i]*d_wall[i];

        double mu_ref = 1.716e-5;
        double T_ref = 273.15;
        double S_ref = 110.4;

        double mu = mu_ref * std::sqrt(P.T[i]/T_ref)*(P.T[i]/T_ref) * (T_ref + S_ref)/(P.T[i] + S_ref);
        double nu = mu/P.rho[i];

        double chi = nut/nu;
        double chi3 = chi*chi*chi;
        double vort_x = grad_P.w[3*i + 1] - grad_P.v[3*i + 2];
        double vort_y = grad_P.u[3*i + 2] - grad_P.w[3*i];
        double vort_z = grad_P.v[3*i] - grad_P.u[3*i + 1];

        double omega = std::sqrt(vort_x*vort_x + vort_y*vort_y + vort_z*vort_z);
        double fv1 = chi3/(chi3 + cv1_cube);
        double fv2 = 1 - chi/(1 + chi*fv1);
        double S_tilde = omega + nut/(K_sq * d_sq)*fv2;
        S_tilde = std::max(S_tilde, 0.3*omega);
        S_tilde = std::max(S_tilde, 1.E-12);
        
        double r = std::min(nut/(S_tilde*K_sq*d_sq),10.);
        double r2 = r*r;
        double r6 = r2*r2*r2;
        double g = r + cw2*(r6 - r);
        double g2 = g*g;
        double g6 = g2*g2*g2;

        // Partie production 
        double ft2 = ct3 * std::exp(-ct4*chi*chi); // 0 (SA-noft2) ou ct3 * std::exp(-ct4*chi*chi) (classique SA)
        double prod = cb1*(1 - ft2)*S_tilde*nut;

        // Partie destruction
        double fw = g * std::pow((1 + cw3_six)/(g6 + cw3_six),1./6.);
        double nut_sq = nut*nut;
        double dest = (cw1 * fw - cb1/K_sq*ft2)*nut_sq / d_sq;

        // Partie compressible
        double a_sq = (*Gaz_p.gamma) * (*Gaz_p.R_gaz) * P.T[i];
        double gr_u_x = grad_P.u[3*i]*grad_P.u[3*i] + grad_P.u[3*i+1]*grad_P.u[3*i+1] + grad_P.u[3*i+2]*grad_P.u[3*i+2];
        double gr_u_y = grad_P.v[3*i]*grad_P.v[3*i] + grad_P.v[3*i+1]*grad_P.v[3*i+1] + grad_P.v[3*i+2]*grad_P.v[3*i+2];
        double gr_u_z = grad_P.w[3*i]*grad_P.w[3*i] + grad_P.w[3*i+1]*grad_P.w[3*i+1] + grad_P.w[3*i+2]*grad_P.w[3*i+2];
        double C_comp = - c5 * nut_sq / a_sq * (gr_u_x + gr_u_y + gr_u_z);

        double cross_term = cb2/sigma * (grad_nu_tilde[3*i]*grad_nu_tilde[3*i] + grad_nu_tilde[3*i+1]*grad_nu_tilde[3*i+1] + grad_nu_tilde[3*i+2]*grad_nu_tilde[3*i+2]);
        double grad_cross = grad_nu_tilde[3*i]*grad_P.rho[3*i] + grad_nu_tilde[3*i+1]*grad_P.rho[3*i+1] + grad_nu_tilde[3*i+2]*grad_P.rho[3*i+2];
        double S = P.rho[i]*(prod + cross_term - dest + C_comp) - (nut + nu)/sigma*grad_cross;
        nu_tilde_dt[i] = S * A_cell[i];
        lambda_impl[i] = 2*cw1*fw*nut/d_sq;
    }
}

inline double conv_SA(const double &F_conv_rho, const double &nut_L, const double &nut_R)
{
    double nut_transp = 0;
    if(F_conv_rho >= 0)
    {
        nut_transp = nut_L;
    }
    else
    {
        nut_transp = nut_R;
    }

    return F_conv_rho*nut_transp;
}

inline double conv_SA_lim(const double &F_conv_rho, const double &nut_lim, const int32_t &type_front, const Dict_limite* dL)
{
    double F_conv;

    if(type_front == 0) // Velocity inlet
    {
        double nut_transp;
        if(F_conv_rho >= 0)
        {
            nut_transp = nut_lim;
        }
        else
        {
            nut_transp = dL->nut_in;
        }
        F_conv = F_conv_rho * nut_transp;
    }
    if(type_front == 1) // Pressure inlet 
    {
        double nut_transp;
        if(F_conv_rho >= 0)
        {
            nut_transp = nut_lim;
        }
        else
        {
            nut_transp = dL->nut_in;
        }
        F_conv = F_conv_rho * nut_transp;
    }
    if(type_front == 2) // Wall adiabatique 
    {
        F_conv = 0;
    }
    if(type_front == 3) // Wall isotherme
    {
        F_conv = 0;
    }
    if(type_front == 4) // Wall slip
    {
        F_conv = 0;
    }
    if(type_front == 5) // Outlet 
    {
        F_conv = F_conv_rho * nut_lim;
    }

    return F_conv;
}


inline double diff_SA(const Vect &grad_nut, const Vect &n_front, const double &diff_nut, const Vect &cell_to_cell, const double &rho_f, const double &mu, const double &nut)
{
    double grad_d = diff_nut - (grad_nut[0]*cell_to_cell[0] + grad_nut[1]*cell_to_cell[1] + grad_nut[2]*cell_to_cell[2]);
    double d2 = cell_to_cell[0]*cell_to_cell[0] + cell_to_cell[1]*cell_to_cell[1] + cell_to_cell[2]*cell_to_cell[2];
    Vect grad_nut_f = {grad_nut[0] + grad_d*cell_to_cell[0]/d2, grad_nut[1] + grad_d*cell_to_cell[1]/d2, grad_nut[2] + grad_d*cell_to_cell[2]/d2};

    double gra_nut_dn = grad_nut_f[0]*n_front[0] + grad_nut_f[1]*n_front[1] + grad_nut_f[2]*n_front[2];

    double nu = mu/rho_f;

    double F_diff = (rho_f*3./2.) * (nut + nu) * gra_nut_dn;

    return F_diff;
}


inline double diff_SA_lim(const double &rho_nu, const double &d_lim, const double &nut_lim, const int32_t &type_front)
{
    double F_diff;
    double sigma  = 2./3.;

    if(type_front == 0) // Velocity inlet
    {
        F_diff = 0;
    }
    if(type_front == 1) // Pressure inlet 
    {
        F_diff = 0;
    }
    if(type_front == 2) // Wall adiabatique 
    {
        F_diff = rho_nu/sigma*nut_lim/d_lim;
    }
    if(type_front == 3) // Wall isotherme
    {
        F_diff = rho_nu/sigma*nut_lim/d_lim;
    }
    if(type_front == 4) // Wall slip
    {
        F_diff = rho_nu/sigma*nut_lim/d_lim;
    }
    if(type_front == 5) // Outlet 
    {
        F_diff = 0;
    }

    return F_diff;
}
