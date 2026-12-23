#pragma once

#include "Def_struct.h"

inline void van_Albada(Vect &U_L, Vect &U_R, const Grad &grad_P_L, const Grad &grad_P_R, const Vect &vec, const double &alpha, const double &eps, const Vect &U_ref)
{
    Vect eps_v = {U_ref[0]*U_ref[0] * eps*eps, U_ref[1]*U_ref[1] * eps*eps, U_ref[2]*U_ref[2] * eps*eps};

    Vect b_L = {U_R[0] - U_L[0], U_R[1] - U_L[1], U_R[2] - U_L[2]};
    Vect b_R = {- b_L[0], - b_L[1], - b_L[2]};

    Vect grad_L_vec = {grad_P_L[0][0]*vec[0] + grad_P_L[0][1]*vec[1] + grad_P_L[0][2]*vec[2],grad_P_L[1][0]*vec[0] + grad_P_L[1][1]*vec[1] + grad_P_L[1][2]*vec[2],grad_P_L[2][0]*vec[0] + grad_P_L[2][1]*vec[1] + grad_P_L[2][2]*vec[2]};
    Vect grad_R_vec = {- grad_P_R[0][0]*vec[0] - grad_P_R[0][1]*vec[1] - grad_P_R[0][2]*vec[2],-grad_P_R[1][0]*vec[0] - grad_P_R[1][1]*vec[1] - grad_P_R[1][2]*vec[2],-grad_P_R[2][0]*vec[0] - grad_P_R[2][1]*vec[1] - grad_P_R[2][2]*vec[2]};

    Vect a_L = {2*(grad_L_vec[0])-b_L[0], 2*(grad_L_vec[1])-b_L[1], 2*(grad_L_vec[2])-b_L[2]};
    Vect a_R = {2*(grad_R_vec[0])-b_R[0], 2*(grad_R_vec[1])-b_R[1], 2*(grad_R_vec[2])-b_R[2]};

    Vect a_L2 = {a_L[0]*a_L[0], a_L[1]*a_L[1], a_L[2]*a_L[2]};
    Vect a_R2 = {a_R[0]*a_R[0], a_R[1]*a_R[1], a_R[2]*a_R[2]};

    Vect b_L2 = {b_L[0]*b_L[0], b_L[1]*b_L[1], b_L[2]*b_L[2]};
    Vect b_R2 = {b_R[0]*b_R[0], b_R[1]*b_R[1], b_R[2]*b_R[2]};

    // s = phi*b avec r=a/b et ici phi = (r + r**2)/(1 + r**2)
    Vect s_L = {(a_L[0]*(b_L2[0]+eps_v[0])+b_L[0]*(a_L2[0]+eps_v[0]))/(a_L2[0]+b_L2[0]+2*eps_v[0]), (a_L[1]*(b_L2[1]+eps_v[1])+b_L[1]*(a_L2[1]+eps_v[1]))/(a_L2[1]+b_L2[1]+2*eps_v[1]), (a_L[2]*(b_L2[2]+eps_v[2])+b_L[2]*(a_L2[2]+eps_v[2]))/(a_L2[2]+b_L2[2]+2*eps_v[2])};
    Vect s_R = {(a_R[0]*(b_R2[0]+eps_v[0])+b_R[0]*(a_R2[0]+eps_v[0]))/(a_R2[0]+b_R2[0]+2*eps_v[0]), (a_R[1]*(b_R2[1]+eps_v[1])+b_R[1]*(a_R2[1]+eps_v[1]))/(a_R2[1]+b_R2[1]+2*eps_v[1]), (a_R[2]*(b_R2[2]+eps_v[2])+b_R[2]*(a_R2[2]+eps_v[2]))/(a_R2[2]+b_R2[2]+2*eps_v[2])};

    for(int i =0; i < 3; i ++)
    {
        if(a_L[i]*b_L[i] < 0)
        {
            s_L[i] = 0;
        }
        if(a_R[i]*b_R[i] < 0)
        {
            s_R[i] = 0;
        }
        U_L[i] += alpha * s_L[i];
        U_R[i] += (1 - alpha) * s_R[i];
    }
}

inline void van_Albada_lisse(Vect &U_L, Vect &U_R, const Grad &grad_P_L, const Grad &grad_P_R, const Vect &vec, const double &alpha, const double &eps, const Vect &U_ref)
{
    Vect eps_v = {U_ref[0]*U_ref[0] * eps*eps, U_ref[1]*U_ref[1] * eps*eps, U_ref[2]*U_ref[2] * eps*eps};

    Vect b_L = {U_R[0] - U_L[0], U_R[1] - U_L[1], U_R[2] - U_L[2]};
    Vect b_R = {- b_L[0], - b_L[1], - b_L[2]};

    Vect grad_L_vec = {grad_P_L[0][0]*vec[0] + grad_P_L[0][1]*vec[1] + grad_P_L[0][2]*vec[2],grad_P_L[1][0]*vec[0] + grad_P_L[1][1]*vec[1] + grad_P_L[1][2]*vec[2],grad_P_L[2][0]*vec[0] + grad_P_L[2][1]*vec[1] + grad_P_L[2][2]*vec[2]};
    Vect grad_R_vec = {-grad_P_R[0][0]*vec[0] - grad_P_R[0][1]*vec[1] - grad_P_R[0][2]*vec[2],-grad_P_R[1][0]*vec[0] - grad_P_R[1][1]*vec[1] - grad_P_R[1][2]*vec[2],-grad_P_R[2][0]*vec[0] - grad_P_R[2][1]*vec[1] - grad_P_R[2][2]*vec[2]};

    Vect a_L = {2*(grad_L_vec[0])-b_L[0], 2*(grad_L_vec[1])-b_L[1], 2*(grad_L_vec[2])-b_L[2]};
    Vect a_R = {2*(grad_R_vec[0])-b_R[0], 2*(grad_R_vec[1])-b_R[1], 2*(grad_R_vec[2])-b_R[2]};

    Vect a_L2 = {a_L[0]*a_L[0], a_L[1]*a_L[1], a_L[2]*a_L[2]};
    Vect a_R2 = {a_R[0]*a_R[0], a_R[1]*a_R[1], a_R[2]*a_R[2]};

    Vect b_L2 = {b_L[0]*b_L[0], b_L[1]*b_L[1], b_L[2]*b_L[2]};
    Vect b_R2 = {b_R[0]*b_R[0], b_R[1]*b_R[1], b_R[2]*b_R[2]};

    // s = phi*b avec r=a/b et ici phi = (r + r**2)/(1 + r**2)
    Vect s_L = {(a_L[0]*(b_L2[0]+eps_v[0])+b_L[0]*(a_L2[0]+eps_v[0]))/(a_L2[0]+b_L2[0]+2*eps_v[0]), (a_L[1]*(b_L2[1]+eps_v[1])+b_L[1]*(a_L2[1]+eps_v[1]))/(a_L2[1]+b_L2[1]+2*eps_v[1]), (a_L[2]*(b_L2[2]+eps_v[2])+b_L[2]*(a_L2[2]+eps_v[2]))/(a_L2[2]+b_L2[2]+2*eps_v[2])};
    Vect s_R = {(a_R[0]*(b_R2[0]+eps_v[0])+b_R[0]*(a_R2[0]+eps_v[0]))/(a_R2[0]+b_R2[0]+2*eps_v[0]), (a_R[1]*(b_R2[1]+eps_v[1])+b_R[1]*(a_R2[1]+eps_v[1]))/(a_R2[1]+b_R2[1]+2*eps_v[1]), (a_R[2]*(b_R2[2]+eps_v[2])+b_R[2]*(a_R2[2]+eps_v[2]))/(a_R2[2]+b_R2[2]+2*eps_v[2])};

    for(int i =0; i < 3; i ++)
    {
        double ab_L = a_L[i]*b_L[i];
        double ab_R = a_R[i]*b_R[i];
        
        s_L[i] *= (1 + ab_L/std::sqrt(ab_L*ab_L + eps_v[i]*eps_v[i]))/2;
        s_R[i] *= (1 + ab_R/std::sqrt(ab_R*ab_R + eps_v[i]*eps_v[i]))/2;

        U_L[i] += alpha * s_L[i];
        U_R[i] += (1 - alpha) * s_R[i];
    }
}

inline void van_Leer(Vect &U_L, Vect &U_R, const Grad &grad_P_L, const Grad &grad_P_R, const Vect &vec, const double &alpha, const double &eps, const Vect &U_ref)
{
    Vect eps_v = {U_ref[0] * eps, U_ref[1] * eps, U_ref[2] * eps};

    Vect b_L = {U_R[0] - U_L[0], U_R[1] - U_L[1], U_R[2] - U_L[2]};
    Vect b_R = {- b_L[0], - b_L[1], - b_L[2]};

    Vect grad_L_vec = {grad_P_L[0][0]*vec[0] + grad_P_L[0][1]*vec[1] + grad_P_L[0][2]*vec[2],grad_P_L[1][0]*vec[0] + grad_P_L[1][1]*vec[1] + grad_P_L[1][2]*vec[2],grad_P_L[2][0]*vec[0] + grad_P_L[2][1]*vec[1] + grad_P_L[2][2]*vec[2]};
    Vect grad_R_vec = {-grad_P_R[0][0]*vec[0] - grad_P_R[0][1]*vec[1] - grad_P_R[0][2]*vec[2],-grad_P_R[1][0]*vec[0] - grad_P_R[1][1]*vec[1] - grad_P_R[1][2]*vec[2],-grad_P_R[2][0]*vec[0] - grad_P_R[2][1]*vec[1] - grad_P_R[2][2]*vec[2]};

    Vect a_L = {2*(grad_L_vec[0])-b_L[0], 2*(grad_L_vec[1])-b_L[1], 2*(grad_L_vec[2])-b_L[2]};
    Vect a_R = {2*(grad_R_vec[0])-b_R[0], 2*(grad_R_vec[1])-b_R[1], 2*(grad_R_vec[2])-b_R[2]};

    Vect abs_a_L = {std::abs(a_L[0]), std::abs(a_L[1]), std::abs(a_L[2])};
    Vect abs_a_R = {std::abs(a_R[0]), std::abs(a_R[1]), std::abs(a_R[2])};

    Vect abs_b_L = {std::abs(b_L[0]), std::abs(b_L[1]), std::abs(b_L[2])};
    Vect abs_b_R = {std::abs(b_R[0]), std::abs(b_R[1]), std::abs(b_R[2])};

    // s = phi*b avec r=a/b et ici phi = (r + abs(r))/(1 + abs(r))
    Vect s_L = {(a_L[0]*abs_b_L[0]+b_L[0]*abs_a_L[0])/(abs_a_L[0]+abs_b_L[0]+eps_v[0]), (a_L[1]*abs_b_L[1]+b_L[1]*abs_a_L[1])/(abs_a_L[1]+abs_b_L[1]+eps_v[1]), (a_L[2]*abs_b_L[2]+b_L[2]*abs_a_L[2])/(abs_a_L[2]+abs_b_L[2]+eps_v[2])};
    Vect s_R = {(a_R[0]*abs_b_R[0]+b_R[0]*abs_a_R[0])/(abs_a_R[0]+abs_b_R[0]+eps_v[0]), (a_R[1]*abs_b_R[1]+b_R[1]*abs_a_R[1])/(abs_a_R[1]+abs_b_R[1]+eps_v[1]), (a_R[2]*abs_b_R[2]+b_R[2]*abs_a_R[2])/(abs_a_R[2]+abs_b_R[2]+eps_v[2])};

    for(int i =0; i < 3; i ++)
    {
        U_L[i] += alpha * s_L[i];
        U_R[i] += (1 - alpha) * s_R[i];
    }
}

inline void van_Leer_lisse(Vect &U_L, Vect &U_R, const Grad &grad_P_L, const Grad &grad_P_R, const Vect &vec, const double &alpha, const double &eps, const Vect &U_ref)
{
    Vect eps_v = {U_ref[0] * eps, U_ref[1] * eps, U_ref[2] * eps};

    Vect b_L = {U_R[0] - U_L[0], U_R[1] - U_L[1], U_R[2] - U_L[2]};
    Vect b_R = {- b_L[0], - b_L[1], - b_L[2]};

    Vect grad_L_vec = {grad_P_L[0][0]*vec[0] + grad_P_L[0][1]*vec[1] + grad_P_L[0][2]*vec[2],grad_P_L[1][0]*vec[0] + grad_P_L[1][1]*vec[1] + grad_P_L[1][2]*vec[2],grad_P_L[2][0]*vec[0] + grad_P_L[2][1]*vec[1] + grad_P_L[2][2]*vec[2]};
    Vect grad_R_vec = {-grad_P_R[0][0]*vec[0] - grad_P_R[0][1]*vec[1] - grad_P_R[0][2]*vec[2],-grad_P_R[1][0]*vec[0] - grad_P_R[1][1]*vec[1] - grad_P_R[1][2]*vec[2],-grad_P_R[2][0]*vec[0] - grad_P_R[2][1]*vec[1] - grad_P_R[2][2]*vec[2]};

    Vect a_L = {2*(grad_L_vec[0])-b_L[0], 2*(grad_L_vec[1])-b_L[1], 2*(grad_L_vec[2])-b_L[2]};
    Vect a_R = {2*(grad_R_vec[0])-b_R[0], 2*(grad_R_vec[1])-b_R[1], 2*(grad_R_vec[2])-b_R[2]};

    Vect abs_a_L = {std::sqrt(a_L[0]*a_L[0] + eps_v[0]*eps_v[0]), std::sqrt(a_L[1]*a_L[1] + eps_v[1]*eps_v[1]), std::sqrt(a_L[2]*a_L[2] + eps_v[2]*eps_v[2])};
    Vect abs_a_R = {std::sqrt(a_R[0]*a_R[0] + eps_v[0]*eps_v[0]), std::sqrt(a_R[1]*a_R[1] + eps_v[1]*eps_v[1]), std::sqrt(a_R[2]*a_R[2] + eps_v[2]*eps_v[2])};

    Vect abs_b_L = {std::sqrt(b_L[0]*b_L[0] + eps_v[0]*eps_v[0]), std::sqrt(b_L[1]*b_L[1] + eps_v[1]*eps_v[1]), std::sqrt(b_L[2]*b_L[2] + eps_v[2]*eps_v[2])};
    Vect abs_b_R = {std::sqrt(b_R[0]*b_R[0] + eps_v[0]*eps_v[0]), std::sqrt(b_R[1]*b_R[1] + eps_v[1]*eps_v[1]), std::sqrt(b_R[2]*b_R[2] + eps_v[2]*eps_v[2])};

    // s = phi*b avec r=a/b et ici phi = (r + abs(r))/(1 + abs(r))
    Vect s_L = {(a_L[0]*abs_b_L[0]+b_L[0]*abs_a_L[0])/(abs_a_L[0]+abs_b_L[0]+eps_v[0]), (a_L[1]*abs_b_L[1]+b_L[1]*abs_a_L[1])/(abs_a_L[1]+abs_b_L[1]+eps_v[1]), (a_L[2]*abs_b_L[2]+b_L[2]*abs_a_L[2])/(abs_a_L[2]+abs_b_L[2]+eps_v[2])};
    Vect s_R = {(a_R[0]*abs_b_R[0]+b_R[0]*abs_a_R[0])/(abs_a_R[0]+abs_b_R[0]+eps_v[0]), (a_R[1]*abs_b_R[1]+b_R[1]*abs_a_R[1])/(abs_a_R[1]+abs_b_R[1]+eps_v[1]), (a_R[2]*abs_b_R[2]+b_R[2]*abs_a_R[2])/(abs_a_R[2]+abs_b_R[2]+eps_v[2])};

    for(int i =0; i < 3; i ++)
    {
        U_L[i] += alpha * s_L[i];
        U_R[i] += (1 - alpha) * s_R[i];
    }
}