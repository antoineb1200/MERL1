#pragma once
#include <vector>

#include "Def_struct.h"
#include "Condition_limite.h"

inline void calcul_gradient(Gradient_Primitive* grad_P, Primitive* P, const MeshData* m, const Constant& gaz_p)
{
    int nf = *m->n_front;
    int nf_lim = *m->n_front_limite;
    int nc = *m->n_cell;

    std::vector<State> P_f_lim(nf_lim);

    for(int i = 0; i < nf_lim; i ++)
    {
        int i_lim = m->front_lim.index_limite[i];

        State P_lim = {P->rho[i_lim], P->u[i_lim], P->v[i_lim], P->w[i_lim], P->T[i_lim]};
        Grad grad_P_lim = {{
                {grad_P->rho[3*i_lim], grad_P->rho[3*i_lim+1], grad_P->rho[3*i_lim+2]},
                {grad_P->u[3*i_lim], grad_P->u[3*i_lim+1], grad_P->u[3*i_lim+2]},
                {grad_P->v[3*i_lim], grad_P->v[3*i_lim+1], grad_P->v[3*i_lim+2]},
                {grad_P->w[3*i_lim], grad_P->w[3*i_lim+1], grad_P->w[3*i_lim+2]},
                {grad_P->T[3*i_lim], grad_P->T[3*i_lim+1], grad_P->T[3*i_lim+2]},
            }};

        Vect n_front = {m->front_lim.front_limite[4*i+1], m->front_lim.front_limite[4*i+2], m->front_lim.front_limite[4*i+3]};

        P_f_lim[i] = etat_frontiere(P_lim, n_front, grad_P_lim, m->front_lim.d_limite[i], m->front_lim.type_front[i], &m->front_lim.dict_limite, &gaz_p);
    }


    for(int i = 0; i < 3 * nc; i++)
    {
        grad_P->rho[i] = 0;
        grad_P->u[i] = 0;
        grad_P->v[i] = 0;
        grad_P->w[i] = 0;
        grad_P->T[i] = 0;
    }

    for (int i = 0; i<nf; i++)
    {
        int iL = m->front_CGNS.index_L[i];
        int iR = m->front_CGNS.index_R[i];

        double L = m->front_CGNS.front_tab[5*i + 0];
        double alpha = m->front_CGNS.front_tab[5*i + 4];

        Vect n_front = {m->front_CGNS.front_tab[5*i + 1], m->front_CGNS.front_tab[5*i + 2], m->front_CGNS.front_tab[5*i + 3]};

        double rho_f = (P->rho[iL]*(1 - alpha) + P->rho[iR]*alpha)*L;
        double u_f = (P->u[iL]*(1 - alpha) + P->u[iR]*alpha)*L;
        double v_f = (P->v[iL]*(1 - alpha) + P->v[iR]*alpha)*L;
        double w_f = (P->w[iL]*(1 - alpha) + P->w[iR]*alpha)*L;
        double T_f = (P->T[iL]*(1 - alpha) + P->T[iR]*alpha)*L;

        for(int j = 0; j < 3; j++)
        {
            grad_P->rho[3*iL+j] += rho_f * n_front[j];
            grad_P->u[3*iL+j] += u_f * n_front[j];
            grad_P->v[3*iL+j] += v_f * n_front[j];
            grad_P->w[3*iL+j] += w_f * n_front[j];
            grad_P->T[3*iL+j] += T_f * n_front[j];

            grad_P->rho[3*iR+j] -= rho_f * n_front[j];
            grad_P->u[3*iR+j] -= u_f * n_front[j];
            grad_P->v[3*iR+j] -= v_f * n_front[j];
            grad_P->w[3*iR+j] -= w_f * n_front[j];
            grad_P->T[3*iR+j] -= T_f * n_front[j];
        }
    }
    for (int i = 0; i < nf_lim; i ++)
    {
        int i_lim = m->front_lim.index_limite[i];

        double L_lim = m->front_lim.front_limite[4*i];

        Vect n_front = {m->front_lim.front_limite[4*i + 1], m->front_lim.front_limite[4*i + 2], m->front_lim.front_limite[4*i + 3]};

        State P_lim = P_f_lim[i];

        for(int j = 0; j < 3; j++)
        {
            grad_P->rho[3*i_lim+j] += P_lim[0] * n_front[j] * L_lim;
            grad_P->u[3*i_lim+j] += P_lim[1] * n_front[j] * L_lim;
            grad_P->v[3*i_lim+j] += P_lim[2] * n_front[j] * L_lim;
            grad_P->w[3*i_lim+j] += P_lim[3] * n_front[j] * L_lim;
            grad_P->T[3*i_lim+j] += P_lim[4] * n_front[j] * L_lim;
        }
    }

    for(int i = 0; i < nc; i ++)
    {
        for (int j =0; j < 3;j++)
        {
            grad_P->rho[3*i+j] /= m->A_cell[i];
            grad_P->u[3*i+j] /= m->A_cell[i];
            grad_P->v[3*i+j] /= m->A_cell[i];
            grad_P->w[3*i+j] /= m->A_cell[i];
            grad_P->T[3*i+j] /= m->A_cell[i];
        }
    }
}
