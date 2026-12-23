#pragma once

#include "Def_struct.h"
#include "Condition_limite.h"

#include <cstdio>

inline double min_tab(const double* F, const int& nc)
{
    double min = F[0];
    for(int i = 0; i < nc; i ++)
    {
        if(min > F[i]) min = F[i];
    }

    return min;
}

inline Vect calcul_coeff_aero(const Primitive &P, Gradient_Primitive &grad_P, const MeshData* m, const double &rho, const double &nu, const double &incidence)
{
    int nf_lim = *m->n_front_limite;
    Vect F_aero = {0, 0, 0};
    double grad_xx = 0;
    double grad_yy = 0;
    double grad_zz = 0;
    double grad_xy = 0;
    double grad_yz = 0;
    double grad_xz = 0;

    double mu = rho*nu;
    double u0 = m->front_lim.dict_limite.U_in[0];
    double v0 = m->front_lim.dict_limite.U_in[1];
    double w0 = m->front_lim.dict_limite.U_in[2];
    double U = std::sqrt(u0*u0 + v0*v0 +w0*w0);
    double p_dyn = rho*U*U/2;

    for(int i = 0; i < nf_lim; i ++)
    {
        if(m->front_lim.type_front[i] < 1.5)
        {
            int i_lim = m->front_lim.index_limite[i];

            grad_xx = 2*grad_P.u[3*i_lim];
            grad_yy = 2*grad_P.v[3*i_lim + 1];
            grad_zz = 2*grad_P.w[3*i_lim + 2];
            grad_xy = grad_P.u[3*i_lim + 1] + grad_P.v[3*i_lim];
            grad_yz = grad_P.w[3*i_lim + 1] + grad_P.v[3*i_lim + 2];
            grad_xz = grad_P.u[3*i_lim + 2] + grad_P.w[3*i_lim];

            Vect n_front = {m->front_lim.front_limite[4*i+1], m->front_lim.front_limite[4*i+2], m->front_lim.front_limite[4*i+3]};
            double L = m->front_lim.front_limite[4*i];
            double d = m->front_lim.d_limite[i];

            Vect ctrb_visc = {0, 0, 0};


            if(m->front_lim.type_front[i] == 0)
            {
                ctrb_visc = {- mu*(grad_xx*n_front[0] + grad_xy*n_front[1] + grad_xz*n_front[2]),
                              - mu*(grad_xy*n_front[0] + grad_yy*n_front[1] + grad_yz*n_front[2]),
                              - mu*(grad_xz*n_front[0] + grad_yz*n_front[1] + grad_zz*n_front[2])};
            }
            double p_rct = P.p[i_lim] + d*(grad_P.p[3*i_lim]*n_front[0] + grad_P.p[3*i_lim + 1]*n_front[1] + grad_P.p[3*i_lim + 2]*n_front[2]);
            Vect ctrb_pres = {p_rct*rho*n_front[0], p_rct*rho*n_front[1], p_rct*rho*n_front[2]};
            for(int j = 0; j < 3; j ++) F_aero[j] += (ctrb_visc[j] + ctrb_pres[j])*L;

        }
    }
    Vect Coef_aero = {(F_aero[0]*std::cos(incidence) + F_aero[1]*std::sin(incidence))/p_dyn, 
                      ( - F_aero[0]*std::sin(incidence) + F_aero[1]*std::cos(incidence))/p_dyn, 
                      (F_aero[2]/p_dyn)};

    return Coef_aero; // Coef_aero[0] = Cd, Coef_aero[1] = Cl, Coef_aero[2] = Cz
}


inline void calcul_rhs(double* rhs_mat, Primitive &U_star, const MeshData* m)
{
    int nf = *m->n_front;
    int nf_lim = *m->n_front_limite;
    int nc = *m->n_cell;
    for(int i = 0; i < nc; i++)
    {
        rhs_mat[i] = 0;
    }

    for (int i = 0; i<nf; i++)
    {
        int iL = m->front_CGNS.index_L[i];
        int iR = m->front_CGNS.index_R[i];

        double L = m->front_CGNS.front_tab[5*i + 0];
        double alpha = m->front_CGNS.front_tab[5*i + 4];

        Vect n_front = {m->front_CGNS.front_tab[5*i + 1], m->front_CGNS.front_tab[5*i + 2], m->front_CGNS.front_tab[5*i + 3]};

        double dx = m->Coo_cell.x_Coo[iR] - m->Coo_cell.x_Coo[iL];
        double dy = m->Coo_cell.y_Coo[iR] - m->Coo_cell.y_Coo[iL];
        double dz = m->Coo_cell.z_Coo[iR] - m->Coo_cell.z_Coo[iL];

        double d = std::sqrt(dx*dx + dy*dy + dz*dz);

        double flux = (U_star.u[iL]*(1-alpha)+U_star.u[iR]*alpha)*n_front[0] + (U_star.v[iL]*(1-alpha)+U_star.v[iR]*alpha)*n_front[1] + (U_star.w[iL]*(1-alpha)+U_star.w[iR]*alpha)*n_front[2];

        rhs_mat[iL] += flux*L;
        rhs_mat[iR] -= flux*L;

    }
    for (int i = 0; i < nf_lim; i ++)
    {
        int i_lim = m->front_lim.index_limite[i];

        double L_lim = m->front_lim.front_limite[4*i];

        Vect U_lim = {U_star.u[i_lim],U_star.v[i_lim],U_star.w[i_lim]};
        Vect n_front = {m->front_lim.front_limite[4*i + 1], m->front_lim.front_limite[4*i + 2], m->front_lim.front_limite[4*i + 3]};

        Vect U_star_f = etat_frontiere(U_lim, n_front, m->front_lim.type_front[i], m->front_lim.dict_limite);

        double flux = U_star_f[0]*n_front[0] + U_star_f[1]*n_front[1] + U_star_f[2]*n_front[2];

        rhs_mat[i_lim] += flux*L_lim;
    }
}

inline double Jacobi(double* p, double* p_star, const double* rhs_mat, const MeshData* m,const Constant &param)
{
    int max_ite = *param.max_ite_p;
    double res_min = *param.res_min;

    double res_p;

    int nc = *m->n_cell;

    for(int ite = 0; ite < max_ite; ite ++)
    {
        res_p = 0;
        for(int i = 0; i < nc; i ++)
        {
            p_star[i] = 0;
            for(int j = 0; j < 4; j ++)
            {
                int i_v = m->index_voisin[4*i + j];
                if(i_v > -0.5)
                {
                    p_star[i] += p[i_v] * m->a_front[4*i + j];
                }
                else // if((i_v == -3) || (i_v == -5))
                {
                    double p_f = Calcul_pression_frontiere(p[i], i_v, m->front_lim.dict_limite);
                    p_star[i] += p_f * m->a_front[4*i + j];
                }
            }

            p_star[i] = (p_star[i] - rhs_mat[i])/m->a_cell[i];
            double new_p = p_star[i];

            res_p += (new_p - p[i])*(new_p - p[i]);
            p[i] = new_p;
        }

        res_p = std::sqrt(res_p/nc);
        if(res_p < res_min)
        {
            return res_p;
        }
    }
    return res_p;
}

inline double SOR(double* p, double* p_star, const double* rhs_mat, const MeshData* m,const Constant &param)
{
    int max_ite = *param.max_ite_p;
    double omega = *param.omega_relax;
    double res_min = *param.res_min;

    double res_p;
    double a_cell = 0;

    int nc = *m->n_cell;

    for(int ite = 0; ite < max_ite; ite ++)
    {
        res_p = 0;
        for(int i = 0; i < nc; i ++)
        {
            p_star[i] = 0;
            for(int j = 0; j < 4; j ++)
            {
                int i_v = m->index_voisin[4*i + j];
                if(i_v > -0.5)
                {
                    p_star[i] += p[i_v] * m->a_front[4*i + j];
                    a_cell += m->a_front[4*i + j];
                }
                else // if((i_v == -3) || (i_v == -5))
                {
                    double p_f = Calcul_pression_frontiere(p[i], i_v, m->front_lim.dict_limite);
                    p_star[i] += p_f * m->a_front[4*i + j];
                    a_cell += m->a_front[4*i + j];
                }
            }

            p_star[i] = (p_star[i] - rhs_mat[i])/m->a_cell[i];
            double new_p = p_star[i] * omega + p[i] * (1 - omega);

            res_p += (new_p - p[i])*(new_p - p[i]);
            p[i] = new_p;
        }

        res_p = std::sqrt(res_p/nc);

        if(res_p < res_min)
        {
            return res_p;
        }
    }
    return res_p;
}

inline void Cholesky(double* p, const double* L, const double* rhs_mat, const int nc)
{
    std::vector<double> y(nc);

    size_t index_ligne = 0; 
    double new_y = 0;
    
    // Descente (colonne par colonne) matrice triangulaire inférieure (L)
    for(int i = 0; i < nc; i ++)
    {
        new_y = -rhs_mat[i];
        index_ligne = (size_t)i*(i+1)/2;

        for(int j = 0; j < i; j ++)
        {
            new_y -= y[j]*L[index_ligne + j];
        }
        y[i] = new_y/L[index_ligne + i];
    }

    // Remonté (ligne par ligne) matrice triangulaire supérieur (transposé de L)
    for(int i = nc-1; i >= 0; i --)
    {
        index_ligne = (size_t)i*(i+1)/2;
        
        p[i] = y[i]/L[index_ligne + i];

        for(int j = 0; j < i; j ++)
        {
            y[j] -= p[i]*L[index_ligne + j];
        }
    }   
    // for(int i = nc-1; i >= 0; i --) Version (naïve plus compréhensive)
    // {
    //     index_ligne = (size_t)i*(i+1)/2;
    //     new_y = y[i];

    //     for(int j = i+1; j < nc; j ++)
    //     {
    //         new_y -= p[j]*L[index_ligne + j];
    //     }
    //     p[i] = new_y/L[index_ligne + i];
    // }  
}

inline double Jacobi_dt(double* p, double* p_star, const double* rhs_mat, const MeshData* m,const Constant &param, const double *dt)
{
    int max_ite = *param.max_ite_p;
    double res_min = *param.res_min;

    double res_p;

    int nc = *m->n_cell;

    double coeff;
    double a_cell;

    for(int ite = 0; ite < max_ite; ite ++)
    {
        res_p = 0;
        for(int i = 0; i < nc; i ++)
        {
            p_star[i] = 0;
            a_cell = 0;
            for(int j = 0; j < 4; j ++)
            {
                int i_v = m->index_voisin[4*i + j];
                if(i_v > -0.5)
                {
                    coeff = m->a_front[4*i + j] * 0.5 * (dt[i] + dt[i_v]);
                    p_star[i] += p[i_v] * coeff;
                    a_cell += coeff;
                }
                else // if((i_v == -3) || (i_v == -5))
                {
                    double p_f = Calcul_pression_frontiere(p[i], i_v, m->front_lim.dict_limite);
                    coeff = m->a_front[4*i + j]*dt[i];
                    p_star[i] += p_f * coeff;
                    a_cell += coeff;
                }
            }

            p_star[i] = (p_star[i] - rhs_mat[i])/a_cell;
            double new_p = p_star[i];

            res_p += (new_p - p[i])*(new_p - p[i]);
            p[i] = new_p;
        }

        res_p = std::sqrt(res_p/nc);
        if(res_p < res_min)
        {
            return res_p;
        }
    }
    return res_p;
}

inline double SOR_dt(double* p, double* p_star, const double* rhs_mat, const MeshData* m,const Constant &param, const double *dt)
{
    double max_ite = *param.max_ite_p;
    double omega = *param.omega_relax;
    double res_min = *param.res_min;

    double res_p;


    int nc = *m->n_cell;

    double coeff;
    double a_cell;

    for(int ite = 0; ite < max_ite; ite ++)
    {
        res_p = 0;
        for(int i = 0; i < nc; i ++)
        {
            p_star[i] = 0;
            a_cell = 0;
            for(int j = 0; j < 4; j ++)
            {
                int i_v = m->index_voisin[4*i + j];
                if(i_v > -0.5)
                {
                    coeff = m->a_front[4*i + j] * 0.5 * (dt[i_v] + dt[i]);
                    p_star[i] += p[i_v] * coeff;
                    a_cell += coeff;
                }
                else // if((i_v == -3) || (i_v == -5))
                {
                    coeff = m->a_front[4*i + j] * dt[i];
                    double p_f = Calcul_pression_frontiere(p[i], i_v, m->front_lim.dict_limite);
                    p_star[i] += p_f * coeff;
                    a_cell += coeff;
                }
            }

            p_star[i] = (p_star[i] - rhs_mat[i])/a_cell;
            double new_p = p_star[i] * omega + p[i] * (1 - omega);

            res_p += (new_p - p[i])*(new_p - p[i]);
            p[i] = new_p;
        }

        res_p = std::sqrt(res_p/nc);

        if(res_p < res_min)
        {
            return res_p;
        }
    }
    return res_p;
}