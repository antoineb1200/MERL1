#pragma once

#include "Def_struct.h"

inline State calcul_flux(const State &P, const Constant &gaz_p, const Vect &n_front)
{
    double u_n = P[1]*n_front[0] + P[2]*n_front[1] + P[3]*n_front[2];
    double E = *gaz_p.cv*P[4] + (P[1]*P[1] + P[2]*P[2] + P[3]*P[3])/2;
    double p = *gaz_p.R_gaz*P[0]*P[4];

    double f1 = P[0] * u_n;
    double f2 = P[0] * u_n * P[1] + p * n_front[0];
    double f3 = P[0] * u_n * P[2] + p * n_front[1];
    double f4 = P[0] * u_n * P[3] + p * n_front[2];
    double f5 = (P[0] * E + p)*u_n;

    return {f1, f2, f3, f4, f5};
}

inline Flux Roe(State &P_L, State &P_R, const Constant& gaz_p, const Vect &n_front)
{
    double rho_lim = 1.E-12;
    double T_lim = 1.E-10;

    if (P_L[0] < rho_lim) P_L[0] = rho_lim;
    if (P_R[0] < rho_lim) P_R[0] = rho_lim;
    if (P_L[4] < T_lim) P_L[4] = T_lim;
    if (P_R[4] < T_lim) P_R[4] = T_lim;

    State f_L = calcul_flux(P_L, gaz_p, n_front);
    State f_R = calcul_flux(P_R, gaz_p, n_front);

    double r = std::sqrt(P_R[0]/P_L[0]);
    double den = 1/(1 + r);
    double rr = std::sqrt(P_R[0]*P_L[0]);

    double uu = (P_R[1]*r + P_L[1])*den;
    double vv = (P_R[2]*r + P_L[2])*den;
    double ww = (P_R[3]*r + P_L[3])*den;

    double p_L = *gaz_p.R_gaz*P_L[0]*P_L[4];
    double p_R = *gaz_p.R_gaz*P_R[0]*P_R[4];

    double E_L = *gaz_p.cv * P_L[4] + (P_L[1]*P_L[1] + P_L[2]*P_L[2] + P_L[3]*P_L[3])/2;
    double E_R = *gaz_p.cv * P_R[4] + (P_R[1]*P_R[1] + P_R[2]*P_R[2] + P_R[3]*P_R[3])/2;

    double H_L = E_L + p_L/P_L[0];
    double H_R = E_R + p_R/P_R[0];

    double hh = (H_R * r + H_L)*den;
    double u_n = uu * n_front[0] + vv * n_front[1] + ww * n_front[2];

    double a2 = (*gaz_p.gamma - 1)*(hh - (uu*uu + vv*vv + ww*ww)/2);

    double c = std::sqrt(std::max(a2, 1.E-30));
    double den2 = 1/(c*c);

    double lambda1 = u_n - c;
    double lambda2 = std::abs(u_n);
    double lambda5 = u_n + c;

    // Correction d'entropie Harten-Hyman
    double c_L = std::sqrt((*gaz_p.gamma) * (*gaz_p.R_gaz) * P_L[4]);
    double c_R = std::sqrt((*gaz_p.gamma) * (*gaz_p.R_gaz) * P_R[4]);

    double u_n_L = P_L[1]*n_front[0] + P_L[2]*n_front[1] + P_L[3]*n_front[2];
    double u_n_R = P_R[1]*n_front[0] + P_R[2]*n_front[1] + P_R[3]*n_front[2];

    double lambda1_L = u_n_L - c_L;
    double lambda5_L = u_n_L + c_L;

    double lambda1_R = u_n_R - c_R;
    double lambda5_R = u_n_R + c_R;

    double comp_1 = std::max({0., lambda1 - lambda1_L, lambda1_R - lambda1});
    double comp_5 = std::max({0., lambda5 - lambda5_L, lambda5_R - lambda5});

    if(std::abs(lambda1) < comp_1) lambda1 = (lambda1*lambda1 + comp_1*comp_1)/(2*comp_1);
    else lambda1 = std::abs(lambda1);

    if(std::abs(lambda5) < comp_5) lambda5 = (lambda5*lambda5 + comp_5*comp_5)/(2*comp_5);
    else lambda5 = std::abs(lambda5);

    Vect t1 = vec_tang1(n_front);
    Vect t2 = vec_tang2(n_front);

    double u_t1 = uu * t1[0] + vv * t1[1] + ww * t1[2];
    double u_t2 = uu * t2[0] + vv * t2[1] + ww * t2[2];

    double drho = P_R[0] - P_L[0];
    double dp = p_R - p_L;
    double du = P_R[1] - P_L[1];
    double dv = P_R[2] - P_L[2];
    double dw = P_R[3] - P_L[3];

    double du_n = du * n_front[0] + dv * n_front[1] + dw * n_front[2];
    double du_t1 = du * t1[0] + dv * t1[1] + dw * t1[2];
    double du_t2 = du * t2[0] + dv * t2[1] + dw * t2[2];

    State r1 = {1, uu - c*n_front[0], vv - c*n_front[1], ww - c*n_front[2], hh - u_n*c};
    State r2 = {1, uu, vv, ww, (uu*uu + vv*vv + ww*ww)/2};
    State r3 = {0, t1[0], t1[1], t1[2], u_t1};
    State r4 = {0, t2[0], t2[1], t2[2], u_t2};
    State r5 = {1, uu + c*n_front[0], vv + c*n_front[1], ww + c*n_front[2], hh + u_n*c};

    double alpha1 = den2*(dp-rr*c*du_n)/2;
    double alpha2 = drho - dp*den2;
    double alpha3 = rr*du_t1;
    double alpha4 = rr*du_t2;
    double alpha5 = den2*(dp+rr*c*du_n)/2;

    double D1 = lambda1 * r1[0] *alpha1 + lambda2 * r2[0] *alpha2 + lambda2 * r3[0] *alpha3 + lambda2 * r4[0] *alpha4 + lambda5 * r5[0] *alpha5;
    double D2 = lambda1 * r1[1] *alpha1 + lambda2 * r2[1] *alpha2 + lambda2 * r3[1] *alpha3 + lambda2 * r4[1] *alpha4 + lambda5 * r5[1] *alpha5;
    double D3 = lambda1 * r1[2] *alpha1 + lambda2 * r2[2] *alpha2 + lambda2 * r3[2] *alpha3 + lambda2 * r4[2] *alpha4 + lambda5 * r5[2] *alpha5;
    double D4 = lambda1 * r1[3] *alpha1 + lambda2 * r2[3] *alpha2 + lambda2 * r3[3] *alpha3 + lambda2 * r4[3] *alpha4 + lambda5 * r5[3] *alpha5;
    double D5 = lambda1 * r1[4] *alpha1 + lambda2 * r2[4] *alpha2 + lambda2 * r3[4] *alpha3 + lambda2 * r4[4] *alpha4 + lambda5 * r5[4] *alpha5;

    return {(f_L[0]+f_R[0] - D1)/2,
            (f_L[1]+f_R[1] - D2)/2,
            (f_L[2]+f_R[2] - D3)/2,
            (f_L[3]+f_R[3] - D4)/2,
            (f_L[4]+f_R[4] - D5)/2, 
            std::abs(u_n)+c};
}

inline Flux HLLC(State &P_L, State &P_R, const Constant& gaz_p, const Vect &n_front)
{
    double rho_lim = 1.E-12;
    double T_lim = 1.E-10;

    if (P_L[0] < rho_lim) P_L[0] = rho_lim;
    if (P_R[0] < rho_lim) P_R[0] = rho_lim;
    if (P_L[4] < T_lim) P_L[4] = T_lim;
    if (P_R[4] < T_lim) P_R[4] = T_lim;

    double a_L = std::sqrt((*gaz_p.gamma)*(*gaz_p.R_gaz)*P_L[4]);
    double a_R = std::sqrt((*gaz_p.gamma)*(*gaz_p.R_gaz)*P_R[4]);

    double u_n_L = P_L[1]*n_front[0] + P_L[2]*n_front[1] + P_L[3]*n_front[2];
    double u_n_R = P_R[1]*n_front[0] + P_R[2]*n_front[1] + P_R[3]*n_front[2];

    double p_L = *gaz_p.R_gaz*P_L[0]*P_L[4];
    double p_R = *gaz_p.R_gaz*P_R[0]*P_R[4];

    double E_L = *gaz_p.cv * P_L[4] + (P_L[1]*P_L[1] + P_L[2]*P_L[2] + P_L[3]*P_L[3])/2;
    double E_R = *gaz_p.cv * P_R[4] + (P_R[1]*P_R[1] + P_R[2]*P_R[2] + P_R[3]*P_R[3])/2;

    // Partie Einfeld (Roe)
    double r = std::sqrt(P_R[0]/P_L[0]);
    double den = 1/(1 + r);

    double H_L = E_L + p_L/P_L[0];
    double H_R = E_R + p_R/P_R[0];

    double uu = (P_R[1] * r + P_L[1])*den;
    double vv = (P_R[2] * r + P_L[2])*den;
    double ww = (P_R[3] * r + P_L[3])*den;
    double hh = (H_R * r + H_L)*den;

    double u_n = uu*n_front[0] + vv*n_front[1] + ww*n_front[2];

    double a = std::sqrt(std::max((*gaz_p.gamma - 1)*(hh - (uu*uu + vv*vv + ww*ww)/2),1.E-30));

    double S_L = std::min(u_n_L - a_L, u_n - a);
    double S_R = std::max(u_n + a, u_n_R + a_R);

    double C = std::max(std::abs(S_L), std::abs(S_R));

    State f_L = calcul_flux(P_L, gaz_p, n_front);
    State f_R = calcul_flux(P_R, gaz_p, n_front);

    if(S_L >= 0) return {f_L[0], f_L[1], f_L[2], f_L[3], f_L[4], C};

    if(S_R <= 0) return {f_R[0], f_R[1], f_R[2], f_R[3], f_R[4], C};

    // Etat intermédiaire
    double S_M = (p_R - p_L + P_L[0]*u_n_L*(S_L - u_n_L) - P_R[0]*u_n_R*(S_R - u_n_R))/(P_L[0]*(S_L - u_n_L) - P_R[0]*(S_R - u_n_R));

    if(S_M >= 0)
    {
        double rr = P_L[0]*(S_L - u_n_L)/(S_L - S_M);
        State W = {P_L[0], P_L[0]*P_L[1], P_L[0]*P_L[2], P_L[0]*P_L[3], P_L[0]*E_L};
        double du = S_M - u_n_L;
        State W_star = {rr,
            rr*(P_L[1] + (du)*n_front[0]),
            rr*(P_L[2] + (du)*n_front[1]),
            rr*(P_L[3] + (du)*n_front[2]),
            rr*(E_L + du*(S_M + p_L/(P_L[0]*(S_L - u_n_L))))};
        
        return {f_L[0] + S_L*(W_star[0] - W[0]), f_L[1] + S_L*(W_star[1] - W[1]), f_L[2] + S_L*(W_star[2] - W[2]), f_L[3] + S_L*(W_star[3] - W[3]), f_L[4] + S_L*(W_star[4] - W[4]), C};
    }
    else
    {
        double rr = P_R[0]*(S_R - u_n_R)/(S_R - S_M);
        State W = {P_R[0], P_R[0]*P_R[1], P_R[0]*P_R[2], P_R[0]*P_R[3], P_R[0]*E_R};
        double du = S_M - u_n_R;
        State W_star = {rr,
            rr*(P_R[1] + (du)*n_front[0]),
            rr*(P_R[2] + (du)*n_front[1]),
            rr*(P_R[3] + (du)*n_front[2]),
            rr*(E_R + du*(S_M + p_R/(P_R[0]*(S_R - u_n_R))))};
        
        return {f_R[0] + S_R*(W_star[0] - W[0]), 
                f_R[1] + S_R*(W_star[1] - W[1]), 
                f_R[2] + S_R*(W_star[2] - W[2]), 
                f_R[3] + S_R*(W_star[3] - W[3]), 
                f_R[4] + S_R*(W_star[4] - W[4]), 
                C};
    }
}

inline Flux HLLE(State &P_L, State &P_R, const Constant& gaz_p, const Vect &n_front)
{
    double rho_lim = 1.E-12;
    double T_lim = 1.E-10;

    if (P_L[0] < rho_lim) P_L[0] = rho_lim;
    if (P_R[0] < rho_lim) P_R[0] = rho_lim;
    if (P_L[4] < T_lim) P_L[4] = T_lim;
    if (P_R[4] < T_lim) P_R[4] = T_lim;

    double a_L = std::sqrt((*gaz_p.gamma)*(*gaz_p.R_gaz)*P_L[4]);
    double a_R = std::sqrt((*gaz_p.gamma)*(*gaz_p.R_gaz)*P_R[4]);

    double u_n_L = P_L[1]*n_front[0] + P_L[2]*n_front[1] + P_L[3]*n_front[2];
    double u_n_R = P_R[1]*n_front[0] + P_R[2]*n_front[1] + P_R[3]*n_front[2];

    double p_L = *gaz_p.R_gaz*P_L[0]*P_L[4];
    double p_R = *gaz_p.R_gaz*P_R[0]*P_R[4];

    double E_L = *gaz_p.cv * P_L[4] + (P_L[1]*P_L[1] + P_L[2]*P_L[2] + P_L[3]*P_L[3])/2;
    double E_R = *gaz_p.cv * P_R[4] + (P_R[1]*P_R[1] + P_R[2]*P_R[2] + P_R[3]*P_R[3])/2;

    // Partie Einfeld (Roe)
    double r = std::sqrt(P_R[0]/P_L[0]);
    double den = 1/(1 + r);

    double H_L = E_L + p_L/P_L[0];
    double H_R = E_R + p_R/P_R[0];

    double uu = (P_R[1] * r + P_L[1])*den;
    double vv = (P_R[2] * r + P_L[2])*den;
    double ww = (P_R[3] * r + P_L[3])*den;
    double hh = (H_R * r + H_L)*den;

    double u_n = uu*n_front[0] + vv*n_front[1] + ww*n_front[2];

    double a = std::sqrt(std::max((*gaz_p.gamma - 1)*(hh - (uu*uu + vv*vv + ww*ww)/2),1.E-30));

    double S_L = std::min(u_n_L - a_L, u_n - a);
    double S_R = std::max(u_n + a, u_n_R + a_R);

    double C = std::max(std::abs(S_L), std::abs(S_R));

    State f_L = calcul_flux(P_L, gaz_p, n_front);
    State f_R = calcul_flux(P_R, gaz_p, n_front);

    if(S_L >= 0)
    {
        return {f_L[0], f_L[1], f_L[2], f_L[3], f_L[4], C};
    }
    if(S_R <= 0)
    {
        return {f_R[0], f_R[1], f_R[2], f_R[3], f_R[4], C};
    }
    
    return {(S_R*f_L[0] - S_L*f_R[0] + S_L*S_R*(P_R[0] - P_L[0]))/(S_R - S_L),
                (S_R*f_L[1] - S_L*f_R[1] + S_L*S_R*(P_R[0]*P_R[1] - P_L[0]*P_L[1]))/(S_R - S_L),
                (S_R*f_L[2] - S_L*f_R[2] + S_L*S_R*(P_R[0]*P_R[2] - P_L[0]*P_L[2]))/(S_R - S_L),
                (S_R*f_L[3] - S_L*f_R[3] + S_L*S_R*(P_R[0]*P_R[3] - P_L[0]*P_L[3]))/(S_R - S_L),
                (S_R*f_L[4] - S_L*f_R[4] + S_L*S_R*(P_R[0]*E_R - P_L[0]*E_L))/(S_R - S_L),
                 C};
}

inline Flux AUSM_up(State &P_L, State &P_R, const Constant& gaz_p, const Vect &n_front, const double M_inf = 0.3, const double K_p = 0.25, const double K_u = 0.75, const double sigma = 1.0)
{
    double rho_lim = 1.E-12;
    double T_lim = 1.E-10;

    if (P_L[0] < rho_lim) P_L[0] = rho_lim;
    if (P_R[0] < rho_lim) P_R[0] = rho_lim;
    if (P_L[4] < T_lim) P_L[4] = T_lim;
    if (P_R[4] < T_lim) P_R[4] = T_lim;

    double a_L = std::sqrt((*gaz_p.gamma)*(*gaz_p.R_gaz)*P_L[4]);
    double a_R = std::sqrt((*gaz_p.gamma)*(*gaz_p.R_gaz)*P_R[4]);

    double u_n_L = P_L[1]*n_front[0] + P_L[2]*n_front[1] + P_L[3]*n_front[2];
    double u_n_R = P_R[1]*n_front[0] + P_R[2]*n_front[1] + P_R[3]*n_front[2];

    double p_L = *gaz_p.R_gaz*P_L[0]*P_L[4];
    double p_R = *gaz_p.R_gaz*P_R[0]*P_R[4];

    double E_L = *gaz_p.cv * P_L[4] + (P_L[1]*P_L[1] + P_L[2]*P_L[2] + P_L[3]*P_L[3])/2;
    double E_R = *gaz_p.cv * P_R[4] + (P_R[1]*P_R[1] + P_R[2]*P_R[2] + P_R[3]*P_R[3])/2;

    double H_L = E_L + p_L/P_L[0];
    double H_R = E_R + p_R/P_R[0];

    double as2_L = 2 *(*gaz_p.gamma - 1) / (*gaz_p.gamma + 1) * H_L;
    double as2_R = 2 *(*gaz_p.gamma - 1) / (*gaz_p.gamma + 1) * H_R;

    double as_L = std::sqrt(as2_L);
    double as_R = std::sqrt(as2_R);

    double at_L = as2_L / std::max(as_L, u_n_L);
    double at_R = as2_R / std::max(as_R, - u_n_R);

    double a_f = std::min(at_L, at_R);

    double M_L = u_n_L / a_f;
    double M_R = u_n_R / a_f;

    double M_f2 = (u_n_L*u_n_L + u_n_R*u_n_R)/(2 * a_f*a_f);
    double M_c2 = std::min(1.0, std::max(M_f2, M_inf*M_inf));
    double M_c = std::sqrt(M_c2);
    double f_a = M_c*(2 - M_c);

    double alpha = 3./16.*(-4. + 5*f_a*f_a);
    double beta = 1./8.;

    double rho_f = (P_L[0] + P_R[0])/2;

    // Partie calcul M_f
    double M_p;
    double M_m;
    if(std::abs(M_L) >= 1.) M_p = 0.5*(M_L + std::abs(M_L));
    else M_p = 0.25*(M_L + 1)*(M_L + 1)*(1 - 16*beta*(-0.25*(1 - M_L)*(1 - M_L)));
    if(std::abs(M_R) >= 1.) M_m = 0.5*(M_R - std::abs(M_R));
    else M_m = - 0.25*(M_R - 1)*(M_R - 1)*(1 + 16*beta*(0.25*(1 + M_R)*(1 + M_R)));
    double M_f = M_p + M_m - K_p/f_a*std::max(1. - sigma * M_f2,0.)*(p_R - p_L)/(rho_f*a_f*a_f);

    double Q = a_f*M_f;
    if(M_f > 0.) Q *= P_L[0];
    else Q *= P_R[0];

    // Partie calcul p_f
    double P_p;
    if(std::abs(M_L) >= 1.) 
    {
        if(M_L > 0.) P_p = 1.;
        else P_p = 0.;
    }
    else P_p = 0.25*(1 + M_L)*(1 + M_L)*((2. - M_L) - 16*alpha*M_L*(-0.25*(1 - M_L)*(1 - M_L)));
    double P_m;
    if(std::abs(M_R) >= 1.) 
    {
        if(M_R > 0.) P_m = 0.;
        else P_m = 1.;
    }
    else P_m = -0.25*(1 - M_R)*(1 - M_R)*((- 2. - M_R) + 16*alpha*M_R*(0.25*(1 + M_R)*(1 + M_R)));

    double p_f = P_p*p_L + P_m*p_R - K_u*P_p*P_m*(P_L[0] + P_R[0])*f_a*a_f*(u_n_R - u_n_L);

    double C = std::max(std::abs(u_n_L) + a_L, std::abs(u_n_R) + a_R);

    State P_up;
    double H_up;
    if(M_f > 0.) 
    {
        P_up = {P_L[0], P_L[1], P_L[2], P_L[3], P_L[4]}; 
        H_up = H_L;
    }
    else 
    {   
        P_up = {P_R[0], P_R[1], P_R[2], P_R[3], P_R[4]}; 
        H_up = H_R;
    }

    return {Q, 
            Q*P_up[1] + p_f*n_front[0], 
            Q*P_up[2] + p_f*n_front[1], 
            Q*P_up[3] + p_f*n_front[2], 
            Q*H_up, 
            C};
}

inline Flux F_5pcor(const Grad &grad_P_L, const Grad &grad_P_R, const Vect &n_front, const Vect &vec_ctc, const State &delta_P, const double &alpha, const double &rho_f, const Vect &U_f, const double &mu, const double &k, const Constant &gaz_p)
{
    Grad grad_P_f;
    double scal;
    double vec_squared = vec_ctc[0]*vec_ctc[0] + vec_ctc[1]*vec_ctc[1] + vec_ctc[2]*vec_ctc[2];

    // Correction 5pcor
    for(int i = 0; i < 5; i ++)
    {   
        for(int j = 0; j < 3; j ++)
        {
            grad_P_f[i][j] = grad_P_L[i][j] * (1 - alpha) + grad_P_R[i][j] * alpha;
        }
        scal = (grad_P_f[i][0]*vec_ctc[0] + grad_P_f[i][1]*vec_ctc[1] + grad_P_f[i][2]*vec_ctc[2]);
        grad_P_f[i][0] += (delta_P[i] - scal) * vec_ctc[0] / vec_squared;
        grad_P_f[i][1] += (delta_P[i] - scal) * vec_ctc[1] / vec_squared;
        grad_P_f[i][2] += (delta_P[i] - scal) * vec_ctc[2] / vec_squared;
    }

    double div_u_over_3 = (grad_P_f[1][0] + grad_P_f[2][1] + grad_P_f[3][2])/3;

    double Txx = 2*mu*(grad_P_f[1][0] - div_u_over_3);
    double Tyy = 2*mu*(grad_P_f[2][1] - div_u_over_3);
    double Tzz = 2*mu*(grad_P_f[3][2] - div_u_over_3);

    double Txy = mu*(grad_P_f[1][1] + grad_P_f[2][0]);
    double Txz = mu*(grad_P_f[1][2] + grad_P_f[3][0]);
    double Tyz = mu*(grad_P_f[2][2] + grad_P_f[3][1]);

    double q = k * (grad_P_f[4][0]*n_front[0] + grad_P_f[4][1]*n_front[1] + grad_P_f[4][2]*n_front[2]);

    Vect T_n = {Txx * n_front[0] + Txy * n_front[1] + Txz * n_front[2],Txy * n_front[0] + Tyy * n_front[1] + Tyz * n_front[2],Txz * n_front[0] + Tyz * n_front[1] + Tzz * n_front[2]};

    double nu = mu/rho_f;
    double coeff_alpha = *gaz_p.gamma * nu /(*gaz_p.Pr);

    double D = (std::max(4*nu/3,coeff_alpha))/std::sqrt(vec_squared);

    double T_n_u = (Txx * U_f[0] + Txy * U_f[1] + Txz * U_f[2])*n_front[0] + (Txy * U_f[0] + Tyy * U_f[1] + Tyz * U_f[2])*n_front[1] + (Txz * U_f[0] + Tyz * U_f[1] + Tzz * U_f[2])*n_front[2];

    return {0,T_n[0],T_n[1],T_n[2],T_n_u + q,D};
}

inline Flux F_5pcor_lim(const Grad &grad_P_f, const Vect &n_front, const double &rho_f, const Vect &U_f, const double &mu, const double &k, const double &d_lim,  const Constant &gaz_p)
{
    double div_u_over_3 = (grad_P_f[1][0] + grad_P_f[2][1] + grad_P_f[3][2])/3;

    double Txx = 2*mu*(grad_P_f[1][0] - div_u_over_3);
    double Tyy = 2*mu*(grad_P_f[2][1] - div_u_over_3);
    double Tzz = 2*mu*(grad_P_f[3][2] - div_u_over_3);

    double Txy = mu*(grad_P_f[1][1] + grad_P_f[2][0]);
    double Txz = mu*(grad_P_f[1][2] + grad_P_f[3][0]);
    double Tyz = mu*(grad_P_f[2][2] + grad_P_f[3][1]);

    double q = k * (grad_P_f[4][0]*n_front[0] + grad_P_f[4][1]*n_front[1] + grad_P_f[4][2]*n_front[2]);

    Vect T_n = {Txx * n_front[0] + Txy * n_front[1] + Txz * n_front[2],Txy * n_front[0] + Tyy * n_front[1] + Tyz * n_front[2],Txz * n_front[0] + Tyz * n_front[1] + Tzz * n_front[2]};

    double nu = mu/rho_f;
    double coeff_alpha = *gaz_p.gamma * nu /(*gaz_p.Pr);

    double D = (std::max(4*nu/3,coeff_alpha))/d_lim;

    double T_n_u = (Txx * U_f[0] + Txy * U_f[1] + Txz * U_f[2])*n_front[0] + (Txy * U_f[0] + Tyy * U_f[1] + Tyz * U_f[2])*n_front[1] + (Txz * U_f[0] + Tyz * U_f[1] + Tzz * U_f[2])*n_front[2];

    return {0,T_n[0],T_n[1],T_n[2],T_n_u + q,D};
}
