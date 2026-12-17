#pragma once

#include "Def_struct.h"
#include "Condition_limite.h"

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
                else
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
    double max_ite = *param.max_ite_p;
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
                else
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
                else
                {
                    double p_f = Calcul_pression_ghost(p[i], i_v, m->front_lim.dict_limite);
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
                else
                {
                    coeff = m->a_front[4*i + j] * dt[i];
                    double p_f = Calcul_pression_ghost(p[i], i_v, m->front_lim.dict_limite);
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