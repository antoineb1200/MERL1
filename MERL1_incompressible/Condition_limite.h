#pragma once

#include "Def_struct.h"

inline Vect etat_ghost(const Vect &U_lim, const Vect &n_front, const int &type_front, const Dict_limite &dict_lim)
{
    double u_g;
    double v_g;
    double w_g;
    
    if(type_front == 0) // wall no-slip 
    {
        u_g = - U_lim[0];
        v_g = - U_lim[1];
        w_g = - U_lim[2];
    }
    if(type_front == 1) // wall slip 
    {
        double un = (U_lim[0])*n_front[0] + (U_lim[1])*n_front[1] + (U_lim[2])*n_front[2];

        u_g = U_lim[0] - 2*un*n_front[0];
        v_g = U_lim[1] - 2*un*n_front[1];
        w_g = U_lim[2] - 2*un*n_front[2];
    }
    if(type_front == 2) // outlet
    {
        u_g = U_lim[0];
        v_g = U_lim[1];
        w_g = U_lim[2];
    }
    if(type_front == 3) // velocity inlet
    {
        u_g = 2*dict_lim.U_in[0] - U_lim[0];
        v_g = 2*dict_lim.U_in[1] - U_lim[1];
        w_g = 2*dict_lim.U_in[2] - U_lim[2];
    }
    if(type_front == 4) // pressure inlet
    {
        u_g = U_lim[0];
        v_g = U_lim[1];
        w_g = U_lim[2];
    }

    return {u_g, v_g, w_g};
}

inline Vect etat_frontiere(const Vect &U_lim, const Vect &n_front, const int &type_front, const Dict_limite &dict_lim)
{
    double u_f;
    double v_f;
    double w_f;
    
    if(type_front == 0) // wall no-slip 
    {
        u_f = 0;
        v_f = 0;
        w_f = 0;
    }
    if(type_front == 1) // wall slip 
    {
        double un = (U_lim[0])*n_front[0] + (U_lim[1])*n_front[1] + (U_lim[2])*n_front[2];

        u_f = U_lim[0] - un*n_front[0];
        v_f = U_lim[1] - un*n_front[1];
        w_f = U_lim[2] - un*n_front[2];
    }
    if(type_front == 2) // outlet
    {
        u_f = U_lim[0];
        v_f = U_lim[1];
        w_f = U_lim[2];
    }
    if(type_front == 3) // velocity inlet
    {
        u_f = dict_lim.U_in[0];
        v_f = dict_lim.U_in[1];
        w_f = dict_lim.U_in[2];
    }
    if(type_front == 4) // pressure inlet
    {
        u_f = U_lim[0];
        v_f = U_lim[1];
        w_f = U_lim[2];
    }

    return {u_f, v_f, w_f};
}

inline double Calcul_pression_ghost(const double &p, const int &i_v, const Dict_limite &dL)
{
    double p_g;

    if(i_v == -1) // wall no-slip
    {
        p_g = p;
    }
    if(i_v == -2) // wall slip
    {
        p_g = p;
    }
    if(i_v == -3) // outlet
    {
        p_g = 2*(*dL.p_out)-p;
    }
    if(i_v == -4) // velocity inlet
    {
        p_g = p;
    }
    if(i_v == -5) // pressure inlet
    {
        p_g = 2*(*dL.p_in)-p;
    }
    return p_g;
}

inline double Calcul_pression_frontiere(const double &p, const int &i_v, const Dict_limite &dL)
{
    double p_f;

    if(i_v == -1) // wall no-slip
    {
        p_f = p;
    }
    if(i_v == -2) // wall slip
    {
        p_f = p;
    }
    if(i_v == -3) // outlet
    {
        p_f = *dL.p_out;
    }
    if(i_v == -4) // velocity inlet
    {
        p_f = p;
    }
    if(i_v == -5) // pressure inlet
    {
        p_f = *dL.p_in;
    }

    return p_f;

}