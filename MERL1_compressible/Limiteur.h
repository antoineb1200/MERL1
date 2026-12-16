#pragma once

#include "Def_struct.h"

inline void van_Albada(State &P_L, State &P_R, const Grad &grad_P_L, const Grad &grad_P_R, const Vect &vec, const double &alpha, const double &eps, const State &P_ref)
{
    State eps_v = {P_ref[0]*P_ref[0] * eps*eps, P_ref[1]*P_ref[1] * eps*eps, P_ref[2]*P_ref[2] * eps*eps, P_ref[3]*P_ref[3] * eps*eps, P_ref[4]*P_ref[4] * eps*eps};

    State b_L = {P_R[0] - P_L[0], P_R[1] - P_L[1], P_R[2] - P_L[2], P_R[3] - P_L[3], P_R[4] - P_L[4]};
    State b_R = {- b_L[0], - b_L[1], - b_L[2], - b_L[3], - b_L[4]};

    State grad_L_vec = {grad_P_L[0][0]*vec[0] + grad_P_L[0][1]*vec[1] + grad_P_L[0][2]*vec[2],grad_P_L[1][0]*vec[0] + grad_P_L[1][1]*vec[1] + grad_P_L[1][2]*vec[2],grad_P_L[2][0]*vec[0] + grad_P_L[2][1]*vec[1] + grad_P_L[2][2]*vec[2],grad_P_L[3][0]*vec[0] + grad_P_L[3][1]*vec[1] + grad_P_L[3][2]*vec[2],grad_P_L[4][0]*vec[0] + grad_P_L[4][1]*vec[1] + grad_P_L[4][2]*vec[2]};
    State grad_R_vec = {-grad_P_R[0][0]*vec[0] - grad_P_R[0][1]*vec[1] - grad_P_R[0][2]*vec[2],-grad_P_R[1][0]*vec[0] - grad_P_R[1][1]*vec[1] - grad_P_R[1][2]*vec[2],-grad_P_R[2][0]*vec[0] - grad_P_R[2][1]*vec[1] - grad_P_R[2][2]*vec[2],-grad_P_R[3][0]*vec[0] - grad_P_R[3][1]*vec[1] - grad_P_R[3][2]*vec[2],-grad_P_R[4][0]*vec[0] - grad_P_R[4][1]*vec[1] - grad_P_R[4][2]*vec[2]};

    State a_L = {2*(grad_L_vec[0])-b_L[0], 2*(grad_L_vec[1])-b_L[1], 2*(grad_L_vec[2])-b_L[2], 2*(grad_L_vec[3])-b_L[3], 2*(grad_L_vec[4])-b_L[4]};
    State a_R = {2*(grad_R_vec[0])-b_R[0], 2*(grad_R_vec[1])-b_R[1], 2*(grad_R_vec[2])-b_R[2], 2*(grad_R_vec[3])-b_R[3], 2*(grad_R_vec[4])-b_R[4]};

    State a_L2 = {a_L[0]*a_L[0], a_L[1]*a_L[1], a_L[2]*a_L[2], a_L[3]*a_L[3], a_L[4]*a_L[4]};
    State a_R2 = {a_R[0]*a_R[0], a_R[1]*a_R[1], a_R[2]*a_R[2], a_R[3]*a_R[3], a_R[4]*a_R[4]};

    State b_L2 = {b_L[0]*b_L[0], b_L[1]*b_L[1], b_L[2]*b_L[2], b_L[3]*b_L[3], b_L[4]*b_L[4]};
    State b_R2 = {b_R[0]*b_R[0], b_R[1]*b_R[1], b_R[2]*b_R[2], b_R[3]*b_R[3], b_R[4]*b_R[4]};

    // s = phi*b avec r=a/b et ici phi = (r + r**2)/(1 + r**2)
    State s_L = {(a_L[0]*(b_L2[0]+eps_v[0])+b_L[0]*(a_L2[0]+eps_v[0]))/(a_L2[0]+b_L2[0]+2*eps_v[0]), (a_L[1]*(b_L2[1]+eps_v[1])+b_L[1]*(a_L2[1]+eps_v[1]))/(a_L2[1]+b_L2[1]+2*eps_v[1]), (a_L[2]*(b_L2[2]+eps_v[2])+b_L[2]*(a_L2[2]+eps_v[2]))/(a_L2[2]+b_L2[2]+2*eps_v[2]), (a_L[3]*(b_L2[3]+eps_v[3])+b_L[3]*(a_L2[3]+eps_v[3]))/(a_L2[3]+b_L2[3]+2*eps_v[3]), (a_L[4]*(b_L2[4]+eps_v[4])+b_L[4]*(a_L2[4]+eps_v[4]))/(a_L2[4]+b_L2[4]+2*eps_v[4])};
    State s_R = {(a_R[0]*(b_R2[0]+eps_v[0])+b_R[0]*(a_R2[0]+eps_v[0]))/(a_R2[0]+b_R2[0]+2*eps_v[0]), (a_R[1]*(b_R2[1]+eps_v[1])+b_R[1]*(a_R2[1]+eps_v[1]))/(a_R2[1]+b_R2[1]+2*eps_v[1]), (a_R[2]*(b_R2[2]+eps_v[2])+b_R[2]*(a_R2[2]+eps_v[2]))/(a_R2[2]+b_R2[2]+2*eps_v[2]), (a_R[3]*(b_R2[3]+eps_v[3])+b_R[3]*(a_R2[3]+eps_v[3]))/(a_R2[3]+b_R2[3]+2*eps_v[3]), (a_R[4]*(b_R2[4]+eps_v[4])+b_R[4]*(a_R2[4]+eps_v[4]))/(a_R2[4]+b_R2[4]+2*eps_v[4])};

    for(int i =0; i < 5; i ++)
    {
        if(a_L[i]*b_L[i] < 0)
        {
            s_L[i] = 0;
        }
        if(a_R[i]*b_R[i] < 0)
        {
            s_R[i] = 0;
        }
        P_L[i] += alpha * s_L[i];
        P_R[i] += (1 - alpha) * s_R[i];
    }
}

inline void van_Albada_lisse(State &P_L, State &P_R, const Grad &grad_P_L, const Grad &grad_P_R, const Vect &vec, const double &alpha, const double &eps, const State &P_ref)
{
    State eps_v = {P_ref[0]*P_ref[0] * eps*eps, P_ref[1]*P_ref[1] * eps*eps, P_ref[2]*P_ref[2] * eps*eps, P_ref[3]*P_ref[3] * eps*eps, P_ref[4]*P_ref[4] * eps*eps};

    State b_L = {P_R[0] - P_L[0], P_R[1] - P_L[1], P_R[2] - P_L[2], P_R[3] - P_L[3], P_R[4] - P_L[4]};
    State b_R = {- b_L[0], - b_L[1], - b_L[2], - b_L[3], - b_L[4]};

    State grad_L_vec = {grad_P_L[0][0]*vec[0] + grad_P_L[0][1]*vec[1] + grad_P_L[0][2]*vec[2],grad_P_L[1][0]*vec[0] + grad_P_L[1][1]*vec[1] + grad_P_L[1][2]*vec[2],grad_P_L[2][0]*vec[0] + grad_P_L[2][1]*vec[1] + grad_P_L[2][2]*vec[2],grad_P_L[3][0]*vec[0] + grad_P_L[3][1]*vec[1] + grad_P_L[3][2]*vec[2],grad_P_L[4][0]*vec[0] + grad_P_L[4][1]*vec[1] + grad_P_L[4][2]*vec[2]};
    State grad_R_vec = {-grad_P_R[0][0]*vec[0] - grad_P_R[0][1]*vec[1] - grad_P_R[0][2]*vec[2],-grad_P_R[1][0]*vec[0] - grad_P_R[1][1]*vec[1] - grad_P_R[1][2]*vec[2],-grad_P_R[2][0]*vec[0] - grad_P_R[2][1]*vec[1] - grad_P_R[2][2]*vec[2],-grad_P_R[3][0]*vec[0] - grad_P_R[3][1]*vec[1] - grad_P_R[3][2]*vec[2],-grad_P_R[4][0]*vec[0] - grad_P_R[4][1]*vec[1] - grad_P_R[4][2]*vec[2]};

    State a_L = {2*(grad_L_vec[0])-b_L[0], 2*(grad_L_vec[1])-b_L[1], 2*(grad_L_vec[2])-b_L[2], 2*(grad_L_vec[3])-b_L[3], 2*(grad_L_vec[4])-b_L[4]};
    State a_R = {2*(grad_R_vec[0])-b_R[0], 2*(grad_R_vec[1])-b_R[1], 2*(grad_R_vec[2])-b_R[2], 2*(grad_R_vec[3])-b_R[3], 2*(grad_R_vec[4])-b_R[4]};

    State a_L2 = {a_L[0]*a_L[0], a_L[1]*a_L[1], a_L[2]*a_L[2], a_L[3]*a_L[3], a_L[4]*a_L[4]};
    State a_R2 = {a_R[0]*a_R[0], a_R[1]*a_R[1], a_R[2]*a_R[2], a_R[3]*a_R[3], a_R[4]*a_R[4]};

    State b_L2 = {b_L[0]*b_L[0], b_L[1]*b_L[1], b_L[2]*b_L[2], b_L[3]*b_L[3], b_L[4]*b_L[4]};
    State b_R2 = {b_R[0]*b_R[0], b_R[1]*b_R[1], b_R[2]*b_R[2], b_R[3]*b_R[3], b_R[4]*b_R[4]};

    // s = phi*b avec r=a/b et ici phi = (r + r**2)/(1 + r**2)
    State s_L = {(a_L[0]*(b_L2[0]+eps_v[0])+b_L[0]*(a_L2[0]+eps_v[0]))/(a_L2[0]+b_L2[0]+2*eps_v[0]), (a_L[1]*(b_L2[1]+eps_v[1])+b_L[1]*(a_L2[1]+eps_v[1]))/(a_L2[1]+b_L2[1]+2*eps_v[1]), (a_L[2]*(b_L2[2]+eps_v[2])+b_L[2]*(a_L2[2]+eps_v[2]))/(a_L2[2]+b_L2[2]+2*eps_v[2]), (a_L[3]*(b_L2[3]+eps_v[3])+b_L[3]*(a_L2[3]+eps_v[3]))/(a_L2[3]+b_L2[3]+2*eps_v[3]), (a_L[4]*(b_L2[4]+eps_v[4])+b_L[4]*(a_L2[4]+eps_v[4]))/(a_L2[4]+b_L2[4]+2*eps_v[4])};
    State s_R = {(a_R[0]*(b_R2[0]+eps_v[0])+b_R[0]*(a_R2[0]+eps_v[0]))/(a_R2[0]+b_R2[0]+2*eps_v[0]), (a_R[1]*(b_R2[1]+eps_v[1])+b_R[1]*(a_R2[1]+eps_v[1]))/(a_R2[1]+b_R2[1]+2*eps_v[1]), (a_R[2]*(b_R2[2]+eps_v[2])+b_R[2]*(a_R2[2]+eps_v[2]))/(a_R2[2]+b_R2[2]+2*eps_v[2]), (a_R[3]*(b_R2[3]+eps_v[3])+b_R[3]*(a_R2[3]+eps_v[3]))/(a_R2[3]+b_R2[3]+2*eps_v[3]), (a_R[4]*(b_R2[4]+eps_v[4])+b_R[4]*(a_R2[4]+eps_v[4]))/(a_R2[4]+b_R2[4]+2*eps_v[4])};

    for(int i =0; i < 5; i ++)
    {
        double ab_L = a_L[i]*b_L[i];
        double ab_R = a_R[i]*b_R[i];
        
        s_L[i] *= (1 + ab_L/std::sqrt(ab_L*ab_L + eps_v[i]*eps_v[i]))/2;
        s_R[i] *= (1 + ab_R/std::sqrt(ab_R*ab_R + eps_v[i]*eps_v[i]))/2;

        P_L[i] += alpha * s_L[i];
        P_R[i] += (1 - alpha) * s_R[i];
    }
}

inline void van_Leer(State &P_L, State &P_R, const Grad &grad_P_L, const Grad &grad_P_R, const Vect &vec, const double &alpha, const double &eps, const State &P_ref)
{
    State eps_v = {P_ref[0] * eps, P_ref[1] * eps, P_ref[2] * eps, P_ref[3] * eps, P_ref[4] * eps};

    State b_L = {P_R[0] - P_L[0], P_R[1] - P_L[1], P_R[2] - P_L[2], P_R[3] - P_L[3], P_R[4] - P_L[4]};
    State b_R = {- b_L[0], - b_L[1], - b_L[2], - b_L[3], - b_L[4]};

    State grad_L_vec = {grad_P_L[0][0]*vec[0] + grad_P_L[0][1]*vec[1] + grad_P_L[0][2]*vec[2],grad_P_L[1][0]*vec[0] + grad_P_L[1][1]*vec[1] + grad_P_L[1][2]*vec[2],grad_P_L[2][0]*vec[0] + grad_P_L[2][1]*vec[1] + grad_P_L[2][2]*vec[2],grad_P_L[3][0]*vec[0] + grad_P_L[3][1]*vec[1] + grad_P_L[3][2]*vec[2],grad_P_L[4][0]*vec[0] + grad_P_L[4][1]*vec[1] + grad_P_L[4][2]*vec[2]};
    State grad_R_vec = {-grad_P_R[0][0]*vec[0] - grad_P_R[0][1]*vec[1] - grad_P_R[0][2]*vec[2],-grad_P_R[1][0]*vec[0] - grad_P_R[1][1]*vec[1] - grad_P_R[1][2]*vec[2],-grad_P_R[2][0]*vec[0] - grad_P_R[2][1]*vec[1] - grad_P_R[2][2]*vec[2],-grad_P_R[3][0]*vec[0] - grad_P_R[3][1]*vec[1] - grad_P_R[3][2]*vec[2],-grad_P_R[4][0]*vec[0] - grad_P_R[4][1]*vec[1] - grad_P_R[4][2]*vec[2]};

    State a_L = {2*(grad_L_vec[0])-b_L[0], 2*(grad_L_vec[1])-b_L[1], 2*(grad_L_vec[2])-b_L[2], 2*(grad_L_vec[3])-b_L[3], 2*(grad_L_vec[4])-b_L[4]};
    State a_R = {2*(grad_R_vec[0])-b_R[0], 2*(grad_R_vec[1])-b_R[1], 2*(grad_R_vec[2])-b_R[2], 2*(grad_R_vec[3])-b_R[3], 2*(grad_R_vec[4])-b_R[4]};

    State abs_a_L = {std::abs(a_L[0]), std::abs(a_L[1]), std::abs(a_L[2]), std::abs(a_L[3]), std::abs(a_L[4])};
    State abs_a_R = {std::abs(a_R[0]), std::abs(a_R[1]), std::abs(a_R[2]), std::abs(a_R[3]), std::abs(a_R[4])};

    State abs_b_L = {std::abs(b_L[0]), std::abs(b_L[1]), std::abs(b_L[2]), std::abs(b_L[3]), std::abs(b_L[4])};
    State abs_b_R = {std::abs(b_R[0]), std::abs(b_R[1]), std::abs(b_R[2]), std::abs(b_R[3]), std::abs(b_R[4])};

    // s = phi*b avec r=a/b et ici phi = (r + abs(r))/(1 + abs(r))
    State s_L = {(a_L[0]*abs_b_L[0]+b_L[0]*abs_a_L[0])/(abs_a_L[0]+abs_b_L[0]+eps_v[0]), (a_L[1]*abs_b_L[1]+b_L[1]*abs_a_L[1])/(abs_a_L[1]+abs_b_L[1]+eps_v[1]), (a_L[2]*abs_b_L[2]+b_L[2]*abs_a_L[2])/(abs_a_L[2]+abs_b_L[2]+eps_v[2]), (a_L[3]*abs_b_L[3]+b_L[3]*abs_a_L[3])/(abs_a_L[3]+abs_b_L[3]+eps_v[3]), (a_L[4]*abs_b_L[4]+b_L[4]*abs_a_L[4])/(abs_a_L[4]+abs_b_L[4]+eps_v[4])};
    State s_R = {(a_R[0]*abs_b_R[0]+b_R[0]*abs_a_R[0])/(abs_a_R[0]+abs_b_R[0]+eps_v[0]), (a_R[1]*abs_b_R[1]+b_R[1]*abs_a_R[1])/(abs_a_R[1]+abs_b_R[1]+eps_v[1]), (a_R[2]*abs_b_R[2]+b_R[2]*abs_a_R[2])/(abs_a_R[2]+abs_b_R[2]+eps_v[2]), (a_R[3]*abs_b_R[3]+b_R[3]*abs_a_R[3])/(abs_a_R[3]+abs_b_R[3]+eps_v[3]), (a_R[4]*abs_b_R[4]+b_R[4]*abs_a_R[4])/(abs_a_R[4]+abs_b_R[4]+eps_v[4])};

    for(int i =0; i < 5; i ++)
    {
        P_L[i] += alpha * s_L[i];
        P_R[i] += (1 - alpha) * s_R[i];
    }
}

inline void van_Leer_lisse(State &P_L, State &P_R, const Grad &grad_P_L, const Grad &grad_P_R, const Vect &vec, const double &alpha, const double &eps, const State &P_ref)
{
    State eps_v = {P_ref[0] * eps, P_ref[1] * eps, P_ref[2] * eps, P_ref[3] * eps, P_ref[4] * eps};

    State b_L = {P_R[0] - P_L[0], P_R[1] - P_L[1], P_R[2] - P_L[2], P_R[3] - P_L[3], P_R[4] - P_L[4]};
    State b_R = {- b_L[0], - b_L[1], - b_L[2], - b_L[3], - b_L[4]};

    State grad_L_vec = {grad_P_L[0][0]*vec[0] + grad_P_L[0][1]*vec[1] + grad_P_L[0][2]*vec[2],grad_P_L[1][0]*vec[0] + grad_P_L[1][1]*vec[1] + grad_P_L[1][2]*vec[2],grad_P_L[2][0]*vec[0] + grad_P_L[2][1]*vec[1] + grad_P_L[2][2]*vec[2],grad_P_L[3][0]*vec[0] + grad_P_L[3][1]*vec[1] + grad_P_L[3][2]*vec[2],grad_P_L[4][0]*vec[0] + grad_P_L[4][1]*vec[1] + grad_P_L[4][2]*vec[2]};
    State grad_R_vec = {-grad_P_R[0][0]*vec[0] - grad_P_R[0][1]*vec[1] - grad_P_R[0][2]*vec[2],-grad_P_R[1][0]*vec[0] - grad_P_R[1][1]*vec[1] - grad_P_R[1][2]*vec[2],-grad_P_R[2][0]*vec[0] - grad_P_R[2][1]*vec[1] - grad_P_R[2][2]*vec[2],-grad_P_R[3][0]*vec[0] - grad_P_R[3][1]*vec[1] - grad_P_R[3][2]*vec[2],-grad_P_R[4][0]*vec[0] - grad_P_R[4][1]*vec[1] - grad_P_R[4][2]*vec[2]};

    State a_L = {2*(grad_L_vec[0])-b_L[0], 2*(grad_L_vec[1])-b_L[1], 2*(grad_L_vec[2])-b_L[2], 2*(grad_L_vec[3])-b_L[3], 2*(grad_L_vec[4])-b_L[4]};
    State a_R = {2*(grad_R_vec[0])-b_R[0], 2*(grad_R_vec[1])-b_R[1], 2*(grad_R_vec[2])-b_R[2], 2*(grad_R_vec[3])-b_R[3], 2*(grad_R_vec[4])-b_R[4]};

    State abs_a_L = {std::sqrt(a_L[0]*a_L[0] + eps_v[0]*eps_v[0]), std::sqrt(a_L[1]*a_L[1] + eps_v[1]*eps_v[1]), std::sqrt(a_L[2]*a_L[2] + eps_v[2]*eps_v[2]), std::sqrt(a_L[3]*a_L[3] + eps_v[3]*eps_v[3]), std::sqrt(a_L[4]*a_L[4] + eps_v[4]*eps_v[4])};
    State abs_a_R = {std::sqrt(a_R[0]*a_R[0] + eps_v[0]*eps_v[0]), std::sqrt(a_R[1]*a_R[1] + eps_v[1]*eps_v[1]), std::sqrt(a_R[2]*a_R[2] + eps_v[2]*eps_v[2]), std::sqrt(a_R[3]*a_R[3] + eps_v[3]*eps_v[3]), std::sqrt(a_R[4]*a_R[4] + eps_v[4]*eps_v[4])};

    State abs_b_L = {std::sqrt(b_L[0]*b_L[0] + eps_v[0]*eps_v[0]), std::sqrt(b_L[1]*b_L[1] + eps_v[1]*eps_v[1]), std::sqrt(b_L[2]*b_L[2] + eps_v[2]*eps_v[2]), std::sqrt(b_L[3]*b_L[3] + eps_v[3]*eps_v[3]), std::sqrt(b_L[4]*b_L[4] + eps_v[4]*eps_v[4])};
    State abs_b_R = {std::sqrt(b_R[0]*b_R[0] + eps_v[0]*eps_v[0]), std::sqrt(b_R[1]*b_R[1] + eps_v[1]*eps_v[1]), std::sqrt(b_R[2]*b_R[2] + eps_v[2]*eps_v[2]), std::sqrt(b_R[3]*b_R[3] + eps_v[3]*eps_v[3]), std::sqrt(b_R[4]*b_R[4] + eps_v[4]*eps_v[4])};

    // s = phi*b avec r=a/b et ici phi = (r + abs(r))/(1 + abs(r))
    State s_L = {(a_L[0]*abs_b_L[0]+b_L[0]*abs_a_L[0])/(abs_a_L[0]+abs_b_L[0]+eps_v[0]), (a_L[1]*abs_b_L[1]+b_L[1]*abs_a_L[1])/(abs_a_L[1]+abs_b_L[1]+eps_v[1]), (a_L[2]*abs_b_L[2]+b_L[2]*abs_a_L[2])/(abs_a_L[2]+abs_b_L[2]+eps_v[2]), (a_L[3]*abs_b_L[3]+b_L[3]*abs_a_L[3])/(abs_a_L[3]+abs_b_L[3]+eps_v[3]), (a_L[4]*abs_b_L[4]+b_L[4]*abs_a_L[4])/(abs_a_L[4]+abs_b_L[4]+eps_v[4])};
    State s_R = {(a_R[0]*abs_b_R[0]+b_R[0]*abs_a_R[0])/(abs_a_R[0]+abs_b_R[0]+eps_v[0]), (a_R[1]*abs_b_R[1]+b_R[1]*abs_a_R[1])/(abs_a_R[1]+abs_b_R[1]+eps_v[1]), (a_R[2]*abs_b_R[2]+b_R[2]*abs_a_R[2])/(abs_a_R[2]+abs_b_R[2]+eps_v[2]), (a_R[3]*abs_b_R[3]+b_R[3]*abs_a_R[3])/(abs_a_R[3]+abs_b_R[3]+eps_v[3]), (a_R[4]*abs_b_R[4]+b_R[4]*abs_a_R[4])/(abs_a_R[4]+abs_b_R[4]+eps_v[4])};

    for(int i =0; i < 5; i ++)
    {
        P_L[i] += alpha * s_L[i];
        P_R[i] += (1 - alpha) * s_R[i];
    }
}

inline void corr_vankatakrishnan(const int &iL, const int &iR, const Grad &grad_P_L, const Grad &grad_P_R, const State &phi_max_L, const State &phi_max_R, const State &phi_min_L, const State &phi_min_R, const State &P_L, State &P_R, const double &alpha, Vect &vec_ctc, const double &A_cell_L, const double &A_cell_R, const double &K, const Constant &gaz_p, double* psi)
{
    State d_2L = {0,0,0,0,0};
    State d_2R = {0,0,0,0,0};
    State d_1L = {0,0,0,0,0};
    State d_1R = {0,0,0,0,0};

    d_2L[0] = alpha*(grad_P_L[0][0] * vec_ctc[0] + grad_P_L[0][1] * vec_ctc[1] + grad_P_L[0][2] * vec_ctc[2]);
    d_2L[1] = alpha*(grad_P_L[1][0] * vec_ctc[0] + grad_P_L[1][1] * vec_ctc[1] + grad_P_L[1][2] * vec_ctc[2]);
    d_2L[2] = alpha*(grad_P_L[2][0] * vec_ctc[0] + grad_P_L[2][1] * vec_ctc[1] + grad_P_L[2][2] * vec_ctc[2]);
    d_2L[3] = alpha*(grad_P_L[3][0] * vec_ctc[0] + grad_P_L[3][1] * vec_ctc[1] + grad_P_L[3][2] * vec_ctc[2]);
    d_2L[4] = alpha*(grad_P_L[4][0] * vec_ctc[0] + grad_P_L[4][1] * vec_ctc[1] + grad_P_L[4][2] * vec_ctc[2]);

    d_2R[0] = (alpha - 1)*(grad_P_R[0][0] * vec_ctc[0] + grad_P_R[0][1] * vec_ctc[1] + grad_P_R[0][2] * vec_ctc[2]);
    d_2R[1] = (alpha - 1)*(grad_P_R[1][0] * vec_ctc[0] + grad_P_R[1][1] * vec_ctc[1] + grad_P_R[1][2] * vec_ctc[2]);
    d_2R[2] = (alpha - 1)*(grad_P_R[2][0] * vec_ctc[0] + grad_P_R[2][1] * vec_ctc[1] + grad_P_R[2][2] * vec_ctc[2]);
    d_2R[3] = (alpha - 1)*(grad_P_R[3][0] * vec_ctc[0] + grad_P_R[3][1] * vec_ctc[1] + grad_P_R[3][2] * vec_ctc[2]);
    d_2R[4] = (alpha - 1)*(grad_P_R[4][0] * vec_ctc[0] + grad_P_R[4][1] * vec_ctc[1] + grad_P_R[4][2] * vec_ctc[2]);

    for(int i = 0; i < 5; i ++)
    {
        if(d_2L[i] > 0)
        {
            d_1L[i] = phi_max_L[i] - P_L[i];
        }
        else
        {
            d_1L[i] = phi_min_L[i] - P_L[i];
        }
        if(d_2R[i] > 0)
        {
            d_1R[i] = phi_max_R[i] - P_R[i];
        }
        else
        {
            d_1R[i] = phi_min_R[i] - P_R[i];
        }
    }

    double rho_f = P_L[0] * (1 - alpha) + P_R[0] * alpha;
    double rho_f_sq = rho_f*rho_f;
    double u_f = P_L[1] * (1 - alpha) + P_R[1] * alpha;
    double v_f = P_L[2] * (1 - alpha) + P_R[2] * alpha;
    double w_f = P_L[3] * (1 - alpha) + P_R[3] * alpha;
    double T_f = P_L[4] * (1 - alpha) + P_R[4] * alpha;
    double T_f_sq = T_f*T_f;

    double c_inf_sq = (*gaz_p.gamma) * (*gaz_p.R_gaz) * T_f;
    double V_inf_sq = std::max(u_f*u_f + v_f*v_f + w_f*w_f,c_inf_sq);

    double A_cell_L_sqrt = std::sqrt(A_cell_L);
    double A_cell_R_sqrt = std::sqrt(A_cell_R);

    double coeff_L = K*K*K*A_cell_L_sqrt*A_cell_L_sqrt*A_cell_L_sqrt;
    double coeff_R = K*K*K*A_cell_R_sqrt*A_cell_R_sqrt*A_cell_R_sqrt;

    State eps_sqrd_L = {coeff_L*rho_f_sq, coeff_L*V_inf_sq, coeff_L*V_inf_sq, coeff_L*V_inf_sq, coeff_L*T_f_sq};
    State eps_sqrd_R = {coeff_R*rho_f_sq, coeff_R*V_inf_sq, coeff_R*V_inf_sq, coeff_R*V_inf_sq, coeff_R*T_f_sq};

    State psi_L = {0,0,0,0,0};
    State psi_R = {0,0,0,0,0};

    for(int i = 0; i < 5; i ++)
    {
        double denom_L = d_2L[i]*(d_1L[i]*d_1L[i] + 2*d_2L[i]*d_2L[i] + d_1L[i]*d_2L[i] + eps_sqrd_L[i]);
        if(denom_L != 0)
        {
            psi_L[i] = ((d_1L[i]*d_1L[i] + eps_sqrd_L[i])*d_2L[i] + 2*d_2L[i]*d_2L[i]*d_1L[i])/denom_L;
        }
        else 
        {
            psi_L[i] = 1;
        }

        double denom_R = d_2R[i]*(d_1R[i]*d_1R[i] + 2*d_2R[i]*d_2R[i] + d_1R[i]*d_2R[i] + eps_sqrd_R[i]);
        if(denom_R != 0)
        {
            psi_R[i] = ((d_1R[i]*d_1R[i] + eps_sqrd_R[i])*d_2R[i] + 2*d_2R[i]*d_2R[i]*d_1R[i])/denom_R;
        }
        else 
        {
            psi_R[i] = 1;
        }
    }

    psi[5*iL] = std::min(psi[5*iL],psi_L[0]);
    psi[5*iR] = std::min(psi[5*iR],psi_R[0]);

    psi[5*iL + 1] = std::min(psi[5*iL + 1],psi_L[1]);
    psi[5*iR + 1] = std::min(psi[5*iR + 1],psi_R[1]);

    psi[5*iL + 2] = std::min(psi[5*iL + 2],psi_L[2]);
    psi[5*iR + 2] = std::min(psi[5*iR + 2],psi_R[2]);

    psi[5*iL + 3] = std::min(psi[5*iL + 3],psi_L[3]);
    psi[5*iR + 3] = std::min(psi[5*iR + 3],psi_R[3]);

    psi[5*iL + 4] = std::min(psi[5*iL + 4],psi_L[4]);
    psi[5*iR + 4] = std::min(psi[5*iR + 4],psi_R[4]);
}

inline void corr_vankatakrishnan_lim(const int &i_lim, const Grad &grad_P_L, const State &phi_max_L, const State &phi_min_L, const State &P_L, const Vect &vec_ctc, const double &A_cell_L, const Vect &n_front, const int &type_front,const Dict_limite &dL, const double &K, const Constant &gaz_p, double* psi)
{
    State d_2L = {0,0,0,0,0};
    State d_1L = {0,0,0,0,0};

    d_2L[0] = (grad_P_L[0][0] * vec_ctc[0] + grad_P_L[0][1] * vec_ctc[1] + grad_P_L[0][2] * vec_ctc[2]);
    d_2L[1] = (grad_P_L[1][0] * vec_ctc[0] + grad_P_L[1][1] * vec_ctc[1] + grad_P_L[1][2] * vec_ctc[2]);
    d_2L[2] = (grad_P_L[2][0] * vec_ctc[0] + grad_P_L[2][1] * vec_ctc[1] + grad_P_L[2][2] * vec_ctc[2]);
    d_2L[3] = (grad_P_L[3][0] * vec_ctc[0] + grad_P_L[3][1] * vec_ctc[1] + grad_P_L[3][2] * vec_ctc[2]);
    d_2L[4] = (grad_P_L[4][0] * vec_ctc[0] + grad_P_L[4][1] * vec_ctc[1] + grad_P_L[4][2] * vec_ctc[2]);

    for(int i = 0; i < 5; i ++)
    {
        if(d_2L[i] > 0)
        {
            d_1L[i] = phi_max_L[i] - P_L[i];
        }
        else
        {
            d_1L[i] = phi_min_L[i] - P_L[i];
        }
    }

    Grad Grad_p = {};
    double d = 0;
    State P_f = etat_frontiere(P_L, n_front, Grad_p, d, type_front, &dL, &gaz_p);

    double rho_f_sq = P_f[0]*P_f[0];
    double T_f_sq = P_f[4]*P_f[4];

    double c_inf_sq = (*gaz_p.gamma) * (*gaz_p.R_gaz) * P_f[4];
    double V_inf_sq = std::max(P_f[1]*P_f[1] + P_f[2]*P_f[2] + P_f[3]*P_f[3],c_inf_sq);

    double A_cell_L_sqrt = std::sqrt(A_cell_L);

    double coeff_L = K*K*K*A_cell_L_sqrt*A_cell_L_sqrt*A_cell_L_sqrt;

    State eps_sqrd_L = {coeff_L*rho_f_sq, coeff_L*V_inf_sq, coeff_L*V_inf_sq, coeff_L*V_inf_sq, coeff_L*T_f_sq};

    State psi_L = {0,0,0,0,0};

    for(int i = 0; i < 5; i ++)
    {
        double denom_L = d_2L[i]*(d_1L[i]*d_1L[i] + 2*d_2L[i]*d_2L[i] + d_1L[i]*d_2L[i] + eps_sqrd_L[i]);
        if(denom_L != 0)
        {
            psi_L[i] = ((d_1L[i]*d_1L[i] + eps_sqrd_L[i])*d_2L[i] + 2*d_2L[i]*d_2L[i]*d_1L[i])/denom_L;
        }
        else 
        {
            psi_L[i] = 1;
        }
    }

    psi[5*i_lim] = std::min(psi[5*i_lim],psi_L[0]);
    psi[5*i_lim + 1] = std::min(psi[5*i_lim + 1],psi_L[1]);
    psi[5*i_lim + 2] = std::min(psi[5*i_lim + 2],psi_L[2]);
    psi[5*i_lim + 3] = std::min(psi[5*i_lim + 3],psi_L[3]);
    psi[5*i_lim + 4] = std::min(psi[5*i_lim + 4],psi_L[4]);
}

inline void init_vankatakrishnan(double *psi, double *phi_min, double *phi_max, const Gradient_Primitive &Grad_P, const Primitive &P, const MeshData &m, const Constant &gaz_p, const double &K)
{
    for(int i = 0; i < *m.n_cell; i ++)
    {
        for(int k = 0; k < 5; k ++ )
        {
            psi[5*i + k] = 1;
            phi_max[5*i + k] = 1;
        }

        phi_max[5*i] = P.rho[i];
        phi_min[5*i] = P.rho[i];

        phi_max[5*i+1] = P.u[i];
        phi_min[5*i+1] = P.u[i];

        phi_max[5*i+2] = P.v[i];
        phi_min[5*i+2] = P.v[i];

        phi_max[5*i+3] = P.w[i];
        phi_min[5*i+3] = P.w[i];

        phi_max[5*i+4] = P.T[i];
        phi_min[5*i+4] = P.T[i];
    }
    for(int i = 0; i < *m.n_front; i ++)
    {
        int iL = m.front_CGNS.index_L[i];
        int iR = m.front_CGNS.index_R[i];

        phi_max[5*iL] = std::max(P.rho[iR],phi_max[5*iL]);
        phi_max[5*iR] = std::max(P.rho[iL],phi_max[5*iR]);
        phi_min[5*iL] = std::min(P.rho[iR],phi_min[5*iL]);
        phi_min[5*iR] = std::min(P.rho[iL],phi_min[5*iR]);

        phi_max[5*iL+1] = std::max(P.u[iR],phi_max[5*iL+1]);
        phi_max[5*iR+1] = std::max(P.u[iL],phi_max[5*iR+1]);
        phi_min[5*iL+1] = std::min(P.u[iR],phi_min[5*iL+1]);
        phi_min[5*iR+1] = std::min(P.u[iL],phi_min[5*iR+1]);

        phi_max[5*iL+2] = std::max(P.v[iR],phi_max[5*iL+2]);
        phi_max[5*iR+2] = std::max(P.v[iL],phi_max[5*iR+2]);
        phi_min[5*iL+2] = std::min(P.v[iR],phi_min[5*iL+2]);
        phi_min[5*iR+2] = std::min(P.v[iL],phi_min[5*iR+2]);

        phi_max[5*iL+3] = std::max(P.w[iR],phi_max[5*iL+3]);
        phi_max[5*iR+3] = std::max(P.w[iL],phi_max[5*iR+3]);
        phi_min[5*iL+3] = std::min(P.w[iR],phi_min[5*iL+3]);
        phi_min[5*iR+3] = std::min(P.w[iL],phi_min[5*iR+3]);

        phi_max[5*iL+4] = std::max(P.T[iR],phi_max[5*iL+4]);
        phi_max[5*iR+4] = std::max(P.T[iL],phi_max[5*iR+4]);
        phi_min[5*iL+4] = std::min(P.T[iR],phi_min[5*iL+4]);
        phi_min[5*iR+4] = std::min(P.T[iL],phi_min[5*iR+4]);
    }
    for(int i = 0; i < *m.n_front_limite; i ++)
    {
        int i_lim = m.front_lim.index_limite[i];

        State P_R = {P.rho[i_lim],P.u[i_lim],P.v[i_lim],P.w[i_lim],P.T[i_lim]};
        Vect n_front = {m.front_lim.front_limite[4*i + 1],m.front_lim.front_limite[4*i + 2],m.front_lim.front_limite[4*i + 3]};
        
        Grad Grad_p = {};
        double d = 0;
        State P_f = etat_frontiere(P_R, n_front, Grad_p, d, m.front_lim.type_front[i], &m.front_lim.dict_limite, &gaz_p);

        phi_max[5*i_lim] = std::max(P_f[0],phi_max[5*i_lim]);
        phi_min[5*i_lim] = std::min(P_f[0],phi_min[5*i_lim]);

        phi_max[5*i_lim+1] = std::max(P_f[1],phi_max[5*i_lim+1]);
        phi_min[5*i_lim+1] = std::min(P_f[1],phi_min[5*i_lim+1]);

        phi_max[5*i_lim+2] = std::max(P_f[2],phi_max[5*i_lim+2]);
        phi_min[5*i_lim+2] = std::min(P_f[2],phi_min[5*i_lim+2]);

        phi_max[5*i_lim+3] = std::max(P_f[3],phi_max[5*i_lim+3]);
        phi_min[5*i_lim+3] = std::min(P_f[3],phi_min[5*i_lim+3]);

        phi_max[5*i_lim+4] = std::max(P_f[4],phi_max[5*i_lim+4]);
        phi_min[5*i_lim+4] = std::min(P_f[4],phi_min[5*i_lim+4]);
    }
    for(int i = 0; i < *m.n_front; i ++)
    {
        int iL = m.front_CGNS.index_L[i];
        int iR = m.front_CGNS.index_R[i];

        Grad grad_P_L = {{
        {Grad_P.rho[3*iL],Grad_P.rho[3*iL+1],Grad_P.rho[3*iL+2]},
        {Grad_P.u[3*iL],Grad_P.u[3*iL+1],Grad_P.u[3*iL+2]},
        {Grad_P.v[3*iL],Grad_P.v[3*iL+1],Grad_P.v[3*iL+2]},
        {Grad_P.w[3*iL],Grad_P.w[3*iL+1],Grad_P.w[3*iL+2]},
        {Grad_P.T[3*iL],Grad_P.T[3*iL+1],Grad_P.T[3*iL+2]},
        }};

        Grad grad_P_R = {{
        {Grad_P.rho[3*iR],Grad_P.rho[3*iR+1],Grad_P.rho[3*iR+2]},
        {Grad_P.u[3*iR],Grad_P.u[3*iR+1],Grad_P.u[3*iR+2]},
        {Grad_P.v[3*iR],Grad_P.v[3*iR+1],Grad_P.v[3*iR+2]},
        {Grad_P.w[3*iR],Grad_P.w[3*iR+1],Grad_P.w[3*iR+2]},
        {Grad_P.T[3*iR],Grad_P.T[3*iR+1],Grad_P.T[3*iR+2]},
        }} ;

        State phi_max_L = {phi_max[5*iL],phi_max[5*iL+1],phi_max[5*iL+2],phi_max[5*iL+3],phi_max[5*iL+4]};
        State phi_max_R = {phi_max[5*iR],phi_max[5*iR+1],phi_max[5*iR+2],phi_max[5*iR+3],phi_max[5*iR+4]};

        State phi_min_L = {phi_min[5*iL],phi_min[5*iL+1],phi_min[5*iL+2],phi_min[5*iL+3],phi_min[5*iL+4]};
        State phi_min_R = {phi_min[5*iR],phi_min[5*iR+1],phi_min[5*iR+2],phi_min[5*iR+3],phi_min[5*iR+4]};

        State P_L = {P.rho[iL],P.u[iL],P.v[iL],P.w[iL],P.T[iL]};
        State P_R = {P.rho[iR],P.u[iR],P.v[iR],P.w[iR],P.T[iR]};

        double alpha = m.front_CGNS.front_tab[5*i + 4];

        Vect vec_ctc = {m.Coo_cell.x_Coo[iR]-m.Coo_cell.x_Coo[iL], m.Coo_cell.y_Coo[iR]-m.Coo_cell.y_Coo[iL], m.Coo_cell.z_Coo[iR]-m.Coo_cell.z_Coo[iL]};

        corr_vankatakrishnan(iL, iR, grad_P_L, grad_P_R, phi_max_L, phi_max_R, phi_min_L, phi_min_R, P_L, P_R, alpha, vec_ctc, m.A_cell[iL], m.A_cell[iR], K, gaz_p, psi);
    }
    for(int i = 0; i < *m.n_front_limite; i ++)
    {
        int i_lim = m.front_lim.index_limite[i];

        Grad grad_P_lim = {{
        {Grad_P.rho[3*i_lim],Grad_P.rho[3*i_lim+1],Grad_P.rho[3*i_lim+2]},
        {Grad_P.u[3*i_lim],Grad_P.u[3*i_lim+1],Grad_P.u[3*i_lim+2]},
        {Grad_P.v[3*i_lim],Grad_P.v[3*i_lim+1],Grad_P.v[3*i_lim+2]},
        {Grad_P.w[3*i_lim],Grad_P.w[3*i_lim+1],Grad_P.w[3*i_lim+2]},
        {Grad_P.T[3*i_lim],Grad_P.T[3*i_lim+1],Grad_P.T[3*i_lim+2]},
        }};

        State phi_max_lim = {phi_max[5*i_lim],phi_max[5*i_lim+1],phi_max[5*i_lim+2],phi_max[5*i_lim+3],phi_max[5*i_lim+4]};

        State phi_min_lim = {phi_min[5*i_lim],phi_min[5*i_lim+1],phi_min[5*i_lim+2],phi_min[5*i_lim+3],phi_min[5*i_lim+4]};

        State P_lim = {P.rho[i_lim],P.u[i_lim],P.v[i_lim],P.w[i_lim],P.T[i_lim]};

        Vect vec_ctc = {m.front_lim.front_limite[4*i+1]*m.front_lim.d_limite[i],m.front_lim.front_limite[4*i+2]*m.front_lim.d_limite[i],m.front_lim.front_limite[4*i+3]*m.front_lim.d_limite[i]};
        Vect n_front = {m.front_lim.front_limite[4*i+1],m.front_lim.front_limite[4*i+2],m.front_lim.front_limite[4*i+3]};

        corr_vankatakrishnan_lim(i_lim, grad_P_lim, phi_max_lim, phi_min_lim, P_lim, vec_ctc, m.A_cell[i_lim], n_front, m.front_lim.type_front[i], m.front_lim.dict_limite, K, gaz_p, psi);
    }
}

inline void MUSCL_vankatakrishnan(State &P_L, State &P_R, const State &psi_L, const State &psi_R, const Grad &grad_P_L, const Grad &grad_P_R, Vect vec_ctc, const double alpha)
{
    Vect dx_L = {alpha*vec_ctc[0], alpha*vec_ctc[1], alpha*vec_ctc[2]};
    Vect dx_R = {- (1 - alpha)*vec_ctc[0], - (1 - alpha)*vec_ctc[1], - (1 - alpha)*vec_ctc[2]};

    P_L[0] += psi_L[0]*(grad_P_L[0][0]*dx_L[0] + grad_P_L[0][1]*dx_L[1] + grad_P_L[0][2]*dx_L[2]);
    P_R[0] += psi_R[0]*(grad_P_R[0][0]*dx_R[0] + grad_P_R[0][1]*dx_R[1] + grad_P_R[0][2]*dx_R[2]);

    P_L[1] += psi_L[1]*(grad_P_L[1][0]*dx_L[0] + grad_P_L[1][1]*dx_L[1] + grad_P_L[1][2]*dx_L[2]);
    P_R[1] += psi_R[1]*(grad_P_R[1][0]*dx_R[0] + grad_P_R[1][1]*dx_R[1] + grad_P_R[1][2]*dx_R[2]);

    P_L[2] += psi_L[2]*(grad_P_L[2][0]*dx_L[0] + grad_P_L[2][1]*dx_L[1] + grad_P_L[2][2]*dx_L[2]);
    P_R[2] += psi_R[2]*(grad_P_R[2][0]*dx_R[0] + grad_P_R[2][1]*dx_R[1] + grad_P_R[2][2]*dx_R[2]);

    P_L[3] += psi_L[3]*(grad_P_L[3][0]*dx_L[0] + grad_P_L[3][1]*dx_L[1] + grad_P_L[3][2]*dx_L[2]);
    P_R[3] += psi_R[3]*(grad_P_R[3][0]*dx_R[0] + grad_P_R[3][1]*dx_R[1] + grad_P_R[3][2]*dx_R[2]);

    P_L[4] += psi_L[4]*(grad_P_L[4][0]*dx_L[0] + grad_P_L[4][1]*dx_L[1] + grad_P_L[4][2]*dx_L[2]);
    P_R[4] += psi_R[4]*(grad_P_R[4][0]*dx_R[0] + grad_P_R[4][1]*dx_R[1] + grad_P_R[4][2]*dx_R[2]);
} 
