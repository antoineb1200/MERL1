#include "Def_struct.h"
#include "Calcul_grad.h"
#include "Calcul_flux.h"
#include "Calcul_matrice.h"
#include "Limiteur.h"
#include "Turbulence.h"
#include "Integration_temporelle.h"

#include <cstdio>

// Commande pour compiler : g++ -O3 -march=native -shared -std=c++17 -static-libgcc -static-libstdc++ main_MERL1_compressible.cpp -o solver_comp.dll
// Dans le powershell

extern "C" {

__declspec(dllexport) int size_MeshData()        { return (int)sizeof(MeshData); }
__declspec(dllexport) int size_Fields()          { return (int)sizeof(Fields); }
__declspec(dllexport) int size_DataSimulation()  { return (int)sizeof(Data_Simulation); }

__declspec(dllexport)
void solve(const MeshData* mesh, Fields* f, Data_Simulation* dS)
{
    const MeshData& m = *mesh;
    Fields& F = *f;
    Data_Simulation& S = *dS;

    const int nc = *m.n_cell;
    const int nf = *m.n_front;
    const int nf_lim = *m.n_front_limite;
    const int max_ite = *S.max_ite;
    double t = *S.t;

    const double gamma = *S.Gaz_p.gamma;
    const double R_gaz = *S.Gaz_p.R_gaz;
    const double cv = *S.Gaz_p.cv;

    double mu_ref = 1.716e-5;
    double T_ref = 273.15;
    double S_ref = 110.4;
    double cv1_cube = 357.911;

    double K = 10;

    const int32_t equation = *S.equation;
    const int32_t schem_conv = *S.schem_conv;
    const int32_t limiteur = *S.limiteur;
    const int32_t turbulence = *S.turbulence;
    const int32_t int_temp = *S.int_temp;

    double rho0 = m.front_lim.dict_limite.P_inf[0];
    double u0 = m.front_lim.dict_limite.P_inf[1];
    double v0 = m.front_lim.dict_limite.P_inf[2];
    double w0 = m.front_lim.dict_limite.P_inf[3];
    double T0 = m.front_lim.dict_limite.P_inf[4];
    double U0 = std::sqrt(u0*u0 + v0*v0 + w0*w0);
    double V_inf = std::max(U0,std::sqrt(gamma * R_gaz * T0));
    State P_ref = {rho0, V_inf, V_inf, V_inf, T0};

    double Cd_val = 0;
    double Cl_val = 0;

    double p_dyn = rho0*U0*U0/2;
    double alpha = std::atan(v0/u0);

    double p_inf = rho0 * R_gaz * T0;

    int freq_ite = *S.freq_ite;

    Res_vect res_v = {0,0,0,0,0,0};

    bool calcul_res = false;
    Flux Flux_f = {0,0,0,0,0,0};

    for(int ite = 0; ite < max_ite; ite ++)
    {
        for(int i = 0; i < nc; i ++)
        {
            F.CFL.conv_tab[i] = 0.0;
            F.CFL.diff_tab[i] = 0.0;

            F.dW_dt.rho[i] = 0.0;
            F.dW_dt.rhoU[i] = 0.0;
            F.dW_dt.rhoV[i] = 0.0;
            F.dW_dt.rhoW[i] = 0.0;
            F.dW_dt.rhoE[i] = 0.0;
        }

        calcul_gradient(&F.grad_P, &F.P, &m, S.Gaz_p);

        if(limiteur == 3)
        {
            init_vankatakrishnan(F.lim_array.psi, F.lim_array.phi_min, F.lim_array.phi_max, F.grad_P, F.P, m, S.Gaz_p, K);
        }

        if(turbulence == 1)
        {
            calcul_grad_nu_t(F.Turb.grad_nut, F.Turb.rhoNut, F.P.rho, &m);
            Calcul_SA_source_term(F.P, F.grad_P, S.Gaz_p, F.Turb.rhoNut_dt, F.Turb.lambda_impl, m.A_cell, nc, F.Turb.rhoNut, m.d_wall, F.Turb.grad_nut);
        }

        for(int i = 0; i < nf; i ++)
        {
            int iL = m.front_CGNS.index_L[i];
            int iR = m.front_CGNS.index_R[i];

            double L = m.front_CGNS.front_tab[5*i];
            double alpha = m.front_CGNS.front_tab[5*i + 4];

            State P_L = {F.P.rho[iL], F.P.u[iL], F.P.v[iL], F.P.w[iL], F.P.T[iL]};
            State P_R = {F.P.rho[iR], F.P.u[iR], F.P.v[iR], F.P.w[iR], F.P.T[iR]};

            Vect n_front = {m.front_CGNS.front_tab[5*i + 1], m.front_CGNS.front_tab[5*i + 2], m.front_CGNS.front_tab[5*i + 3]};
            Vect cell_to_cell = {m.Coo_cell.x_Coo[iR]-m.Coo_cell.x_Coo[iL], m.Coo_cell.y_Coo[iR]-m.Coo_cell.y_Coo[iL], m.Coo_cell.z_Coo[iR]-m.Coo_cell.z_Coo[iL]};

            Grad grad_P_L = {{
                {F.grad_P.rho[3*iL],F.grad_P.rho[3*iL+1],F.grad_P.rho[3*iL+2]},
                {F.grad_P.u[3*iL],F.grad_P.u[3*iL+1],F.grad_P.u[3*iL+2]},
                {F.grad_P.v[3*iL],F.grad_P.v[3*iL+1],F.grad_P.v[3*iL+2]},
                {F.grad_P.w[3*iL],F.grad_P.w[3*iL+1],F.grad_P.w[3*iL+2]},
                {F.grad_P.T[3*iL],F.grad_P.T[3*iL+1],F.grad_P.T[3*iL+2]},
            }};
            Grad grad_P_R = {{
                {F.grad_P.rho[3*iR],F.grad_P.rho[3*iR+1],F.grad_P.rho[3*iR+2]},
                {F.grad_P.u[3*iR],F.grad_P.u[3*iR+1],F.grad_P.u[3*iR+2]},
                {F.grad_P.v[3*iR],F.grad_P.v[3*iR+1],F.grad_P.v[3*iR+2]},
                {F.grad_P.w[3*iR],F.grad_P.w[3*iR+1],F.grad_P.w[3*iR+2]},
                {F.grad_P.T[3*iR],F.grad_P.T[3*iR+1],F.grad_P.T[3*iR+2]},
            }};

            if(limiteur == 1)
            {
                van_Albada_lisse(P_L, P_R, grad_P_L, grad_P_R,cell_to_cell,alpha,1.E-2,P_ref);
            }
            if(limiteur == 2)
            {
                van_Leer_lisse(P_L, P_R, grad_P_L, grad_P_R,cell_to_cell,alpha,1.E-8,P_ref);
            }
            if(limiteur == 3)
            {
                State psi_L = {F.lim_array.psi[5*iL],F.lim_array.psi[5*iL+1],F.lim_array.psi[5*iL+2],F.lim_array.psi[5*iL+3],F.lim_array.psi[5*iL+4]};
                State psi_R = {F.lim_array.psi[5*iR],F.lim_array.psi[5*iR+1],F.lim_array.psi[5*iR+2],F.lim_array.psi[5*iR+3],F.lim_array.psi[5*iR+4]};

                MUSCL_vankatakrishnan(P_L, P_R, psi_L, psi_R, grad_P_L, grad_P_R,cell_to_cell,alpha);
            }

            if(schem_conv == 0)
            {
                Flux_f = Roe(P_L, P_R, S.Gaz_p, n_front);
            }
            if(schem_conv == 1)
            {
                Flux_f = HLLC(P_L, P_R, S.Gaz_p, n_front);
            }

            if(turbulence == 1)
            {
                double F_conv_turb = conv_SA(Flux_f[0], F.Turb.rhoNut[iL]/F.P.rho[iL], F.Turb.rhoNut[iR]/F.P.rho[iR]);

                F.Turb.rhoNut_dt[iR] += F_conv_turb * L;
                F.Turb.rhoNut_dt[iL] -= F_conv_turb * L;
            }

            F.CFL.conv_tab[iL] += Flux_f[5] * L;
            F.CFL.conv_tab[iR] += Flux_f[5] * L;

            if(equation == 1)
            {
                double rho_f = P_L[0] * (1 - alpha) + P_R[0] * alpha;
                Vect u_f = {P_L[1] * (1 - alpha) + P_R[1] * alpha, P_L[2] * (1 - alpha) + P_R[2] * alpha, P_L[3] * (1 - alpha) + P_R[3] * alpha};
                double T_f = P_L[4] * (1 - alpha) + P_R[4] * alpha;

                double mu = mu_ref * std::sqrt(T_f/T_ref)*(T_f/T_ref) * (T_ref + S_ref)/(T_f + S_ref);
                double k = *S.Gaz_p.cp * (mu) / (*S.Gaz_p.Pr);

                if(turbulence == 1)
                {
                    double rhoNu_t = F.Turb.rhoNut[iL] * (1 - alpha) + F.Turb.rhoNut[iR] * alpha;
                    double chi = rhoNu_t/mu;
                    double chi3 = chi*chi*chi;
                    double fv1 = chi3/(chi3 + cv1_cube);
                    double mu_t = rhoNu_t*fv1;

                    Vect grad_nut_f = {F.Turb.grad_nut[3*iL]*(1-alpha)+F.Turb.grad_nut[3*iR]*alpha, F.Turb.grad_nut[3*iL+1]*(1-alpha)+F.Turb.grad_nut[3*iR+1]*alpha, F.Turb.grad_nut[3*iL+2]*(1-alpha)+F.Turb.grad_nut[3*iR+2]*alpha};

                    double diff_nut = F.Turb.rhoNut[iR]/F.P.rho[iR] - F.Turb.rhoNut[iL]/F.P.rho[iL];

                    double nut = F.Turb.rhoNut[iL]/F.P.rho[iL] * (1 - alpha) + F.Turb.rhoNut[iR]/F.P.rho[iR] * alpha;

                    double F_diff_turb = diff_SA(grad_nut_f, n_front, diff_nut, cell_to_cell, rho_f, mu/rho_f, nut);

                    mu += mu_t;
                    k += (*S.Gaz_p.cp) * (mu_t)/(*S.Gaz_p.Pr_t);

                    F.Turb.rhoNut_dt[iL] += F_diff_turb * L;
                    F.Turb.rhoNut_dt[iR] -= F_diff_turb * L;

                }

                State delta_P = {F.P.rho[iR] - F.P.rho[iL], F.P.u[iR] - F.P.u[iL], F.P.v[iR] - F.P.v[iL], F.P.w[iR] - F.P.w[iL], F.P.T[iR] - F.P.T[iL]};

                Flux F_diff = F_5pcor(grad_P_L, grad_P_R, n_front, cell_to_cell, delta_P, alpha, rho_f, u_f, mu, k, S.Gaz_p);

                F.CFL.diff_tab[iL] += F_diff[5] * L;
                F.CFL.diff_tab[iR] += F_diff[5] * L;

                Flux_f[0] -= F_diff[0];
                Flux_f[1] -= F_diff[1];
                Flux_f[2] -= F_diff[2];
                Flux_f[3] -= F_diff[3];
                Flux_f[4] -= F_diff[4];
            }

            F.dW_dt.rho[iR] += (Flux_f[0]) * L;
            F.dW_dt.rhoU[iR] += (Flux_f[1]) * L;
            F.dW_dt.rhoV[iR] += (Flux_f[2]) * L;
            F.dW_dt.rhoW[iR] += (Flux_f[3]) * L;
            F.dW_dt.rhoE[iR] += (Flux_f[4]) * L;

            F.dW_dt.rho[iL] -= (Flux_f[0]) * L;
            F.dW_dt.rhoU[iL] -= (Flux_f[1]) * L;
            F.dW_dt.rhoV[iL] -= (Flux_f[2]) * L;
            F.dW_dt.rhoW[iL] -= (Flux_f[3]) * L;
            F.dW_dt.rhoE[iL] -= (Flux_f[4]) * L;

        }

        double Fx = 0;
        double Fy = 0;

        for(int i = 0; i < nf_lim; i ++)
        {
            int i_lim = m.front_lim.index_limite[i];

            double L = m.front_lim.front_limite[4*i];

            State P_lim = {F.P.rho[i_lim], F.P.u[i_lim], F.P.v[i_lim], F.P.w[i_lim], F.P.T[i_lim]};

            Vect n_front = {m.front_lim.front_limite[4*i + 1], m.front_lim.front_limite[4*i + 2], m.front_lim.front_limite[4*i + 3]};

            Grad grad_P = {{
                {F.grad_P.rho[3*i_lim], F.grad_P.rho[3*i_lim+1], F.grad_P.rho[3*i_lim+2]},
                {F.grad_P.u[3*i_lim], F.grad_P.u[3*i_lim+1], F.grad_P.u[3*i_lim+2]},
                {F.grad_P.v[3*i_lim], F.grad_P.v[3*i_lim+1], F.grad_P.v[3*i_lim+2]},
                {F.grad_P.w[3*i_lim], F.grad_P.w[3*i_lim+1], F.grad_P.w[3*i_lim+2]},
                {F.grad_P.T[3*i_lim], F.grad_P.T[3*i_lim+1], F.grad_P.T[3*i_lim+2]},
            }};

            double d_lim = m.front_lim.d_limite[i];

            State P_e = etat_extrap(P_lim, n_front, grad_P, d_lim);
            State P_g = etat_ghost(P_lim,n_front, grad_P, d_lim, m.front_lim.type_front[i], &m.front_lim.dict_limite, &S.Gaz_p);
            State P_f = {(P_g[0] + P_e[0])/2,(P_g[1] + P_e[1])/2,(P_g[2] + P_e[2])/2,(P_g[3] + P_e[3])/2,(P_g[4] + P_e[4])/2};

            int t = m.front_lim.type_front[i];

            if(schem_conv == 0)
            {
                Flux_f = Roe(P_e, P_g, S.Gaz_p, n_front);
            }
            if(schem_conv == 1)
            {
                Flux_f = HLLC(P_e, P_g, S.Gaz_p, n_front);
            }

            if(t == 2 || t == 3 || t == 4)
            {
                Fx += (Flux_f[1] - p_inf*n_front[0])*L;
                Fy += (Flux_f[2] - p_inf*n_front[1])*L;
            }

            if(turbulence == 1)
            {
                double F_conv_turb = conv_SA_lim(Flux_f[0], F.Turb.rhoNut[i_lim]/P_lim[0], m.front_lim.type_front[i], &m.front_lim.dict_limite);

                F.Turb.rhoNut_dt[i_lim] -= (F_conv_turb) * L;
            }

            F.CFL.conv_tab[i_lim] += Flux_f[5] * L;

            if(equation == 1)
            {
                Grad grad_P_f = {{
                {(P_f[0] - P_lim[0])/d_lim*n_front[0],(P_f[0] - P_lim[0])/d_lim*n_front[1],(P_f[0] - P_lim[0])/d_lim*n_front[2]},
                {(P_f[1] - P_lim[1])/d_lim*n_front[0],(P_f[1] - P_lim[1])/d_lim*n_front[1],(P_f[1] - P_lim[1])/d_lim*n_front[2]},
                {(P_f[2] - P_lim[2])/d_lim*n_front[0],(P_f[2] - P_lim[2])/d_lim*n_front[1],(P_f[2] - P_lim[2])/d_lim*n_front[2]},
                {(P_f[3] - P_lim[3])/d_lim*n_front[0],(P_f[3] - P_lim[3])/d_lim*n_front[1],(P_f[3] - P_lim[3])/d_lim*n_front[2]},
                {(P_f[4] - P_lim[4])/d_lim*n_front[0],(P_f[4] - P_lim[4])/d_lim*n_front[1],(P_f[4] - P_lim[4])/d_lim*n_front[2]},
                }};

                double rho_f = P_f[0];
                Vect u_f = {P_f[1],P_f[2],P_f[3]};
                double T_f = P_f[4];

                double mu = mu_ref * std::sqrt(T_f/T_ref)*(T_f/T_ref) * (T_ref + S_ref)/(T_f + S_ref);
                double k = mu * (*S.Gaz_p.cp) / (*S.Gaz_p.Pr);

                if(turbulence == 1)
                {
                    double rhoNu_t = rho_f*etat_frontiere_nu_tilde(F.Turb.rhoNut[i_lim]/F.P.rho[i_lim], m.front_lim.type_front[i], &m.front_lim.dict_limite);
                    double chi = rhoNu_t/mu;
                    double chi3 = chi*chi*chi;
                    double fv1 = chi3/(chi3 + cv1_cube);
                    double mu_t = rhoNu_t*fv1;

                    double F_diff_turb = diff_SA_lim(mu, m.front_lim.d_limite[i], F.Turb.rhoNut[i_lim]/F.P.rho[i_lim], m.front_lim.type_front[i]);

                    mu += mu_t;
                    k += (*S.Gaz_p.cp) * (mu_t)/(*S.Gaz_p.Pr_t);

                    F.Turb.rhoNut_dt[i_lim] -= F_diff_turb * L;
                }

                Flux F_diff = F_5pcor_lim(grad_P_f, n_front, rho_f, u_f, mu, k, m.front_lim.d_limite[i], S.Gaz_p);
            
                F.CFL.diff_tab[i_lim] += F_diff[5] * L;

                Flux_f[0] -= F_diff[0];
                Flux_f[1] -= F_diff[1];
                Flux_f[2] -= F_diff[2];
                Flux_f[3] -= F_diff[3];
                Flux_f[4] -= F_diff[4];
            }

            F.dW_dt.rho[i_lim] -= (Flux_f[0]) * L;
            F.dW_dt.rhoU[i_lim] -= (Flux_f[1]) * L;
            F.dW_dt.rhoV[i_lim] -= (Flux_f[2]) * L;
            F.dW_dt.rhoW[i_lim] -= (Flux_f[3]) * L;
            F.dW_dt.rhoE[i_lim] -= (Flux_f[4]) * L;
        }

        for(int i = 0; i < nc; i ++)
        {
            F.dW_dt.rho[i] /= m.A_cell[i];
            F.dW_dt.rhoU[i] /= m.A_cell[i];
            F.dW_dt.rhoV[i] /= m.A_cell[i];
            F.dW_dt.rhoW[i] /= m.A_cell[i];
            F.dW_dt.rhoE[i] /= m.A_cell[i];

            if(turbulence == 1)
            {
                F.Turb.rhoNut_dt[i] /= m.A_cell[i];
            }

            F.CFL.conv_tab[i] = *F.CFL.CFL_conv * m.A_cell[i] / F.CFL.conv_tab[i];

            if(equation == 1)
            {
                F.CFL.diff_tab[i] = *F.CFL.CFL_diff * m.A_cell[i] / F.CFL.diff_tab[i];
            }

        }

        if((ite + 1) % freq_ite == 0)
        {
            calcul_res = true;
        }

        if(int_temp == 0)
        {
            Euler_explicite_global(F.dW_dt, F.W, F.P, F.p, nc, F.CFL.conv_tab, F.CFL.diff_tab, S.Gaz_p, equation, turbulence, F.Turb.rhoNut, F.Turb.rhoNut_dt, F.Turb.lambda_impl, calcul_res, res_v);
        } 
        if(int_temp == 1)
        {
            Euler_explicite_local(F.dW_dt, F.W, F.P, F.p, nc, F.CFL.conv_tab, F.CFL.diff_tab, S.Gaz_p, equation, turbulence, F.Turb.rhoNut, F.Turb.rhoNut_dt, F.Turb.lambda_impl, calcul_res, res_v);
        } 
        if(calcul_res)
        {
            // calcul_Coeff_aero(Cl_val, Cd_val, &m.front_lim, nf_lim, F.p, p_dyn, alpha, p_inf, R_gaz, F.P.rho, F.grad_P.rho, F.P.T, F.grad_P.T);

            F.R.rho[(ite + 1)/freq_ite - 1] = res_v[0];
            F.R.rhoU[(ite + 1)/freq_ite - 1] = res_v[1];
            F.R.rhoV[(ite + 1)/freq_ite - 1] = res_v[2];
            F.R.rhoW[(ite + 1)/freq_ite - 1] = res_v[3];
            F.R.rhoE[(ite + 1)/freq_ite - 1] = res_v[4];

            if(turbulence == 1)
            {
                F.Turb.res_rhoNut[(ite + 1)/freq_ite - 1] = res_v[5];
            }

            Cd_val = (Fx*std::cos(alpha) + Fy*std::sin(alpha))/p_dyn;
            Cl_val = ( - Fx*std::sin(alpha) + Fy*std::cos(alpha))/p_dyn;

            F.Cl[(ite + 1)/freq_ite - 1] = Cl_val;
            F.Cd[(ite + 1)/freq_ite - 1] = Cd_val;

            printf("%d / %d iterations\n",ite + 1,max_ite);

            printf("Residu density = %.4E \n",F.R.rho[ite/freq_ite]);
            printf("Residu momentum X = %.4E \n",F.R.rhoU[ite/freq_ite]);
            printf("Residu momentum Y = %.4E \n",F.R.rhoV[ite/freq_ite]);
            printf("Residu momentum Z = %.4E \n",F.R.rhoW[ite/freq_ite]);
            printf("Residu energy = %.4E \n",F.R.rhoE[ite/freq_ite]);

            if(turbulence == 1)
            {
                printf("Residu turb = %.4E \n\n",F.Turb.res_rhoNut[ite/freq_ite]);
            }
            else
            {
                printf("\n");
            }

            printf("Cd = %lf | Cl = %lf \n\n",Cd_val,Cl_val);

            calcul_res = false;
        }
          
    }

    printf("Parametres utilises : \n\n");
    if(equation == 0)
    {
        printf("Equations d'Euler \n");
    }
    if(equation == 1)
    {
        printf("Equations de Navier-Stokes \n");
    }
    if(schem_conv == 0)
    {
        printf("Schema de Roe \n");
    }
    if(schem_conv == 1)
    {
        printf("Schema HLLC \n");
    }
    if(limiteur == 0)
    {
        printf("Aucun limiteur \n");
    }
    if(limiteur == 1)
    {
        printf("Limiteur van Albada \n");
    }
    if(limiteur == 2)
    {
        printf("Limiteur van Leer \n");
    }
    if(limiteur == 3)
    {
        printf("Limiteur Vankatakrishnan \n");
    }
    if(turbulence == 0)
    {
        printf("Aucun modele de turbulence \n\n");
    }
    if(turbulence == 1)
    {
        printf("Spalart-Allmaras \n\n");
    }

}

}



