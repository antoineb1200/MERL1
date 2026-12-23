#pragma once

#include "Def_struct.h"

inline double sign(const double A)
{
    if(A > 0.) return 1.;
    if(A < 0.) return -1.;
    return 0.; 
}

inline Vect Upwind(const Vect &u_L, const Vect &u_R, const Vect &n_front, const double &alpha)
{
    double u_f = (u_L[0]*(1 - alpha) + u_R[0]*alpha);
    double v_f = (u_L[1]*(1 - alpha) + u_R[1]*alpha);
    double w_f = (u_L[2]*(1 - alpha) + u_R[2]*alpha);

    double un_f = u_f*n_front[0] + v_f*n_front[1] + w_f*n_front[2];

    if(un_f > 0)
    {
        return {un_f*u_L[0], un_f*u_L[1], un_f*u_L[2]};
    }
    else
    {
        return {un_f*u_R[0], un_f*u_R[1], un_f*u_R[2]};
    }
}

inline Vect Rhusanov(const Vect &u_L, const Vect &u_R, const Vect &n_front)
{
    double un_L = u_L[0]*n_front[0] + u_L[1]*n_front[1] + u_L[2]*n_front[2];
    double un_R = u_R[0]*n_front[0] + u_R[1]*n_front[1] + u_R[2]*n_front[2];

    Vect F_L = {un_L * u_L[0], un_L * u_L[1], un_L * u_L[2]};
    Vect F_R = {un_R * u_R[0], un_R * u_R[1], un_R * u_R[2]};

    double smax = 2*std::max(std::abs(un_L), std::abs(un_R));

    return{(F_L[0] + F_R[0])/2 - smax*(u_R[0] - u_L[0])/2, (F_L[1] + F_R[1])/2 - smax*(u_R[1] - u_L[1])/2, (F_L[2] + F_R[2])/2 - smax*(u_R[2] - u_L[2])/2};
}

inline Vect Roe(const Vect &u_L, const Vect &u_R, const Vect &n_front)
{
    double un_L = u_L[0]*n_front[0] + u_L[1]*n_front[1] + u_L[2]*n_front[2];
    double un_R = u_R[0]*n_front[0] + u_R[1]*n_front[1] + u_R[2]*n_front[2];

    Vect F_L = {un_L * u_L[0], un_L * u_L[1], un_L * u_L[2]};
    Vect F_R = {un_R * u_R[0], un_R * u_R[1], un_R * u_R[2]};

    Vect du = {u_R[0] - u_L[0], u_R[1] - u_L[1], u_R[2] - u_L[2]};
    Vect u_f = {(u_R[0] + u_L[0])/2, (u_R[1] + u_L[1])/2, (u_R[2] + u_L[2])/2};

    double un_f = u_f[0]*n_front[0] + u_f[1]*n_front[1] + u_f[2]*n_front[2];
    double abs_un_f = std::abs(un_f);

    Vect abs_A = {abs_un_f*du[0], abs_un_f*du[1], abs_un_f*du[2]};
    double si = sign(un_f)*(du[0]*n_front[0] + du[1]*n_front[1] + du[2]*n_front[2]);

    return{(F_L[0] + F_R[0])/2 - abs_A[0]/2 - si*u_f[0]/2, (F_L[1] + F_R[1])/2 - abs_A[1]/2 - si*u_f[1]/2, (F_L[2] + F_R[2])/2 - abs_A[2]/2 - si*u_f[2]/2};
}


inline Vect Godunov(const Vect &u_L, const Vect &u_R, const Vect &n_front)
{
    double un_L = u_L[0]*n_front[0] + u_L[1]*n_front[1] + u_L[2]*n_front[2];
    double un_R = u_R[0]*n_front[0] + u_R[1]*n_front[1] + u_R[2]*n_front[2];

    Vect F_L = {un_L * u_L[0], un_L * u_L[1], un_L * u_L[2]};
    Vect F_R = {un_R * u_R[0], un_R * u_R[1], un_R * u_R[2]};

    if(un_L > un_R)
    {
        double s = (un_L + un_R)/2;
        if(s > 0) return F_L;
        else return F_R;
    }
    else
    {
        if(un_L >= 0.) return F_L;
        if(un_R <= 0.) return F_R;
        else return {0.,0.,0.};
    }
}


inline Vect Diff(const double &nu, const Vect &u_L, const Vect &u_R, const double &d)
{
    return {nu * (u_L[0] - u_R[0])/d, nu * (u_L[1] - u_R[1])/d, nu * (u_L[2] - u_R[2])/d};
}
