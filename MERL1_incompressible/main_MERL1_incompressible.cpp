#include "Def_struct.h"
#include "Calcul_grad.h"
#include "Calcul_flux.h"
#include "Calcul_matrice.h"
#include "Turbulence.h"
#include "Limiteur.h"
#include "Integration_temporelle.h"

#include <cstdio>

// Commande pour compiler : g++ -O3 -march=native -shared -std=c++17 -static-libgcc -static-libstdc++ main_MERL1_incompressible.cpp -o solver_inc.dll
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

    const int32_t equation = *S.equation;
    const int32_t schem_conv = *S.schem_conv;
    const int32_t limiteur = *S.limiteur;
    const int32_t turbulence = *S.turbulence;
    const int32_t int_temp = *S.int_temp;
    const int32_t pression = *S.pression;

    const double incidence = std::atan(m.front_lim.dict_limite.U_in[1]/m.front_lim.dict_limite.U_in[0]);
    const double rho = 1;
    const double nu = *S.cons.nu;
    double nu_eff = nu;

    int freq_ite = *S.freq_ite;

    Res_vect res_v = {0,0,0,0,0};
    double u_inf = m.front_lim.dict_limite.U_in[0];
    double v_inf = m.front_lim.dict_limite.U_in[1];
    double w_inf = m.front_lim.dict_limite.U_in[2];
    double V_inf = std::sqrt(u_inf*u_inf + v_inf*v_inf + w_inf*w_inf);
    Vect U_ref = {V_inf, V_inf, V_inf};

    bool calcul_res = false;
    Vect Flux_f = {0,0,0};

    double sigma = 2./3.;
    double cv1_cube = 357.911;

    for(int ite = 0; ite < max_ite; ite ++)
    {
        for(int i = 0; i < nc; i ++)
        {
            F.CFL.conv_tab[i] = 0.0;
            F.CFL.diff_tab[i] = 0.0;

            F.dU_dt.u[i] = 0.0;
            F.dU_dt.v[i] = 0.0;
            F.dU_dt.w[i] = 0.0;
            F.Turb.nut_dt[i] = 0.0;
        }
        calcul_gradient(&F.grad_P, &F.P, &m);
        if(turbulence == 1)
        {
            calcul_gradient_nut(F.Turb.grad_nut, F.Turb.nut, &m);
            Calcul_SA_source_term(F.grad_P, F.Turb.nut_dt, F.Turb.lambda_impl, m.A_cell, nc, nu, F.Turb.nut, m.d_wall, F.Turb.grad_nut);
        }
        for(int i = 0; i < nf; i ++)
        {
            int iL = m.front_CGNS.index_L[i];
            int iR = m.front_CGNS.index_R[i];

            double L = m.front_CGNS.front_tab[5*i];

            Vect U_L = {F.P.u[iL], F.P.v[iL], F.P.w[iL]};
            Vect U_R = {F.P.u[iR], F.P.v[iR], F.P.w[iR]};

            Vect n_front = {m.front_CGNS.front_tab[5*i + 1], m.front_CGNS.front_tab[5*i + 2], m.front_CGNS.front_tab[5*i + 3]};

            double un_L = U_L[0]*n_front[0] + U_L[1]*n_front[1] + U_L[2]*n_front[2];
            double un_R = U_R[0]*n_front[0] + U_R[1]*n_front[1] + U_R[2]*n_front[2];

            if(limiteur == 1) 
            {
                Grad grad_P_L = {{{F.grad_P.u[3*iL], F.grad_P.u[3*iL + 1], F.grad_P.u[3*iL + 2]},
                                 {F.grad_P.v[3*iL], F.grad_P.v[3*iL + 1], F.grad_P.v[3*iL + 2]},
                                 {F.grad_P.w[3*iL], F.grad_P.w[3*iL + 1], F.grad_P.w[3*iL + 2]},
                                 {0,0,0}}};

                Grad grad_P_R = {{{F.grad_P.u[3*iR], F.grad_P.u[3*iR + 1], F.grad_P.u[3*iR + 2]},
                                 {F.grad_P.v[3*iR], F.grad_P.v[3*iR + 1], F.grad_P.v[3*iR + 2]},
                                 {F.grad_P.w[3*iR], F.grad_P.w[3*iR + 1], F.grad_P.w[3*iR + 2]},
                                 {0,0,0}}};

                Vect ctc = {m.front_CGNS.d_ctc[3*i], m.front_CGNS.d_ctc[3*i + 1], m.front_CGNS.d_ctc[3*i + 2]};
                double alpha = m.front_CGNS.front_tab[5*i + 4];

                van_Albada_lisse(U_L, U_R, grad_P_L, grad_P_R, ctc, alpha, 1.E-3, U_ref);
            }
            if(limiteur == 2) 
            {
                Grad grad_P_L = {{{F.grad_P.u[3*iL], F.grad_P.u[3*iL + 1], F.grad_P.u[3*iL + 2]},
                                 {F.grad_P.v[3*iL], F.grad_P.v[3*iL + 1], F.grad_P.v[3*iL + 2]},
                                 {F.grad_P.w[3*iL], F.grad_P.w[3*iL + 1], F.grad_P.w[3*iL + 2]},
                                 {0,0,0}}};

                Grad grad_P_R = {{{F.grad_P.u[3*iR], F.grad_P.u[3*iR + 1], F.grad_P.u[3*iR + 2]},
                                 {F.grad_P.v[3*iR], F.grad_P.v[3*iR + 1], F.grad_P.v[3*iR + 2]},
                                 {F.grad_P.w[3*iR], F.grad_P.w[3*iR + 1], F.grad_P.w[3*iR + 2]},
                                 {0,0,0}}};

                Vect ctc = {m.front_CGNS.d_ctc[3*i], m.front_CGNS.d_ctc[3*i + 1], m.front_CGNS.d_ctc[3*i + 2]};
                double alpha = m.front_CGNS.front_tab[5*i + 4];

                van_Leer_lisse(U_L, U_R, grad_P_L, grad_P_R, ctc, alpha, 1.E-8, U_ref);
            }

            if(schem_conv == 0) Flux_f = Upwind(U_L, U_R, n_front);
            if(schem_conv == 1) Flux_f = Rhusanov(U_L, U_R, n_front);
            if(schem_conv == 2) Flux_f = Roe(U_L, U_R, n_front);
            if(schem_conv == 3) Flux_f = Godunov(U_L, U_R, n_front);

            F.CFL.conv_tab[iL] += std::abs(un_L) * L;
            F.CFL.conv_tab[iR] += std::abs(un_R) * L;

            if(equation == 1)
            {
                Vect U_L = {F.P.u[iL], F.P.v[iL], F.P.w[iL]};
                Vect U_R = {F.P.u[iR], F.P.v[iR], F.P.w[iR]};
                
                double dx = m.front_CGNS.d_ctc[3*i];
                double dy = m.front_CGNS.d_ctc[3*i + 1];
                double dz = m.front_CGNS.d_ctc[3*i + 2];

                double d = std::sqrt(dx*dx + dy*dy + dz*dz);

                if(turbulence == 1)
                {
                    double alpha = m.front_CGNS.front_tab[5*i+4];
                    double nut_f = F.Turb.nut[iL] * (1 - alpha) + F.Turb.nut[iR] * alpha;

                    double chi = nut_f/nu;
                    double chi3 = chi*chi*chi;
                    double fv1 = chi3/(chi3 + cv1_cube);

                    double nu_t = nut_f * fv1;
                    nu_eff = nu + nu_t;
                }

                Vect F_diff = Diff(nu_eff, U_L, U_R, d);

                F.CFL.diff_tab[iL] += nu_eff / d * L;
                F.CFL.diff_tab[iR] += nu_eff / d * L;

                Flux_f[0] += F_diff[0];
                Flux_f[1] += F_diff[1];
                Flux_f[2] += F_diff[2];
            }

            F.dU_dt.u[iR] += (Flux_f[0]) * L;
            F.dU_dt.v[iR] += (Flux_f[1]) * L;
            F.dU_dt.w[iR] += (Flux_f[2]) * L;

            F.dU_dt.u[iL] -= (Flux_f[0]) * L;
            F.dU_dt.v[iL] -= (Flux_f[1]) * L;
            F.dU_dt.w[iL] -= (Flux_f[2]) * L;

        }
        for(int i = 0; i < nf_lim; i ++)
        {
            int i_lim = m.front_lim.index_limite[i];

            double L = m.front_lim.front_limite[4*i];

            Vect U_lim = {F.P.u[i_lim], F.P.v[i_lim], F.P.w[i_lim]};

            Vect n_front = {m.front_lim.front_limite[4*i + 1], m.front_lim.front_limite[4*i + 2], m.front_lim.front_limite[4*i + 3]};

            double un_lim = U_lim[0]*n_front[0] + U_lim[1]*n_front[1] + U_lim[2]*n_front[2];
            
            Vect U_g = etat_ghost(U_lim,n_front,m.front_lim.type_front[i], m.front_lim.dict_limite);
            // State P_f = {(P_g[0] + P_lim[0])/2,(P_g[1] + P_lim[1])/2,(P_g[2] + P_lim[2])/2,(P_g[3] + P_lim[3])/2,(P_g[4] + P_lim[4])/2};

            double d_lim = m.front_lim.d_limite[i];

            if(schem_conv == 0) Flux_f = Upwind(U_lim, U_g, n_front);
            if(schem_conv == 1) Flux_f = Rhusanov(U_lim, U_g, n_front);
            if(schem_conv == 2) Flux_f = Roe(U_lim, U_g, n_front);
            if(schem_conv == 3) Flux_f = Godunov(U_lim, U_g, n_front);

            F.CFL.conv_tab[i_lim] += std::abs(un_lim) * L;

            if(equation == 1)
            {

                if(turbulence == 1)
                {
                    double nut_f = etat_frontiere_nut(F.Turb.nut[i_lim], m.front_lim.type_front[i], &m.front_lim.dict_limite);

                    double chi = nut_f/nu;
                    double chi3 = chi*chi*chi;
                    double fv1 = chi3/(chi3 + cv1_cube);

                    double nu_t = nut_f * fv1;

                    nu_eff = nu + nu_t;
                }

                Vect F_diff = Diff(nu_eff, U_lim, U_g, 2*d_lim);
            
                F.CFL.diff_tab[i_lim] += nu_eff / (2*d_lim) * L;

                Flux_f[0] += F_diff[0];
                Flux_f[1] += F_diff[1];
                Flux_f[2] += F_diff[2];
            }

            F.dU_dt.u[i_lim] -= (Flux_f[0]) * L;
            F.dU_dt.v[i_lim] -= (Flux_f[1]) * L;
            F.dU_dt.w[i_lim] -= (Flux_f[2]) * L;
        }
        for(int i = 0; i < nc; i ++)
        {
            F.dU_dt.u[i] /= m.A_cell[i];
            F.dU_dt.v[i] /= m.A_cell[i];
            F.dU_dt.w[i] /= m.A_cell[i];

            F.CFL.conv_tab[i] = std::max(F.CFL.conv_tab[i], 1.E-10);
            F.CFL.conv_tab[i] = *F.CFL.CFL_conv * m.A_cell[i] / F.CFL.conv_tab[i];

            if(equation == 1)
            {
                F.CFL.diff_tab[i] = std::max(F.CFL.diff_tab[i], 1.E-10);
                F.CFL.diff_tab[i] = *F.CFL.CFL_diff * m.A_cell[i] / F.CFL.diff_tab[i];
            }
        }

        if((ite + 1) % freq_ite == 0)
        {
            calcul_res = true;
        }

        if(int_temp == 0) Euler_explicite_global(F.dU_dt, F.P_star, F.P, nc, F.CFL.conv_tab, F.CFL.diff_tab, F.CFL.dt, equation);
        if(int_temp == 1) Euler_explicite_local(F.dU_dt, F.P_star, F.P, nc, F.CFL.conv_tab, F.CFL.diff_tab, F.CFL.dt, equation);

        calcul_rhs(F.mat_RHS, F.P_star, &m);
        for(int i = 0; i < nc; i ++)
        {
            F.mat_RHS[i] /= F.CFL.dt[i];
        }

        if(pression == 0) res_v[3] = Jacobi(F.P.p, F.P_star.p, F.mat_RHS, &m, dS->cons);
        if(pression == 1) res_v[3] = SOR(F.P.p, F.P_star.p, F.mat_RHS, &m, dS->cons);

        calcul_gradient_pression(F.grad_P.p, F.P.p, &m);
        if(calcul_res)
        {
            res_v[0] = 0;
            res_v[1] = 0;
            res_v[2] = 0;
        }

        for(int i = 0; i < nc; i ++)
        {
            double new_u = F.P_star.u[i] - F.CFL.dt[i] * F.grad_P.p[3*i];
            double new_v = F.P_star.v[i] - F.CFL.dt[i] * F.grad_P.p[3*i+1];
            double new_w = F.P_star.w[i] - F.CFL.dt[i] * F.grad_P.p[3*i+2];
            if(calcul_res)
            {
                res_v[0] += (new_u - F.P.u[i])*(new_u - F.P.u[i]);
                res_v[1] += (new_v - F.P.v[i])*(new_v - F.P.v[i]);
                res_v[2] += (new_w - F.P.w[i])*(new_w - F.P.w[i]);
            }

            F.P.u[i] = F.P_star.u[i] - F.CFL.dt[i] * F.grad_P.p[3*i];
            F.P.v[i] = F.P_star.v[i] - F.CFL.dt[i] * F.grad_P.p[3*i+1];
            F.P.w[i] = F.P_star.w[i] - F.CFL.dt[i] * F.grad_P.p[3*i+2];

        }
        if(turbulence == 1)
        {
            for(int i = 0; i < nf; i ++)
            {
                int iL = m.front_CGNS.index_L[i];
                int iR = m.front_CGNS.index_R[i];

                double L = m.front_CGNS.front_tab[5*i];
                double alpha = m.front_CGNS.front_tab[5*i+4];

                double nut_L = F.Turb.nut[iL];
                double nut_R = F.Turb.nut[iR]; 

                Vect u_f = {F.P.u[iL]*(1 - alpha) + F.P.u[iR]*alpha,F.P.v[iL]*(1 - alpha) + F.P.v[iR]*alpha,F.P.w[iL]*(1 - alpha) + F.P.w[iR]*alpha};

                Vect n_front = {m.front_CGNS.front_tab[5*i+1], m.front_CGNS.front_tab[5*i+2], m.front_CGNS.front_tab[5*i+3]};

                double f_conv = u_f[0]*n_front[0] + u_f[1]*n_front[1] + u_f[2]*n_front[2];

                double F_conv = conv_SA(f_conv, nut_L, nut_R);

                if(equation == 1)
                {
                    double dx = m.front_CGNS.d_ctc[3*i];
                    double dy = m.front_CGNS.d_ctc[3*i + 1];
                    double dz = m.front_CGNS.d_ctc[3*i + 2];

                    double d = std::sqrt(dx*dx + dy*dy + dz*dz);

                    double nut_f = nut_L*(1 - alpha) + nut_R*alpha;

                    double F_diff = diff_SA(nu, nut_f, nut_L, nut_R, d);

                    F_conv += F_diff;
                }

                F.Turb.nut_dt[iL] -= F_conv*L;
                F.Turb.nut_dt[iR] += F_conv*L;
            }
            for(int i = 0; i < nf_lim; i ++)
            {
                int i_lim = m.front_lim.index_limite[i];

                double L = m.front_lim.front_limite[4*i];

                double nut_lim = F.Turb.nut[i_lim];

                Vect n_front = {m.front_lim.front_limite[4*i+1], m.front_lim.front_limite[4*i+2], m.front_lim.front_limite[4*i+3]};

                Vect U_lim = {F.P.u[i_lim],F.P.v[i_lim],F.P.w[i_lim]};

                Vect u_f = etat_frontiere(U_lim, n_front, m.front_lim.type_front[i], m.front_lim.dict_limite);

                double f_conv = u_f[0]*n_front[0] + u_f[1]*n_front[1] + u_f[2]*n_front[2];

                double F_conv = conv_SA_CL(f_conv, nut_lim, m.front_lim.type_front[i], &m.front_lim.dict_limite);

                if(equation == 1)
                {
                    double d = m.front_lim.d_limite[i];

                    double nut_lim = F.Turb.nut[i_lim];

                    double F_diff = diff_SA_CL(nu, d, nut_lim, m.front_lim.type_front[i], m.front_lim.dict_limite);

                    F_conv += F_diff;
                }

                F.Turb.nut_dt[i_lim] -= F_conv*L;
            }
            if(int_temp == 0) res_v[4] = Euler_explicite_global_SA(F.CFL.dt, F.Turb.nut, F.Turb.nut_dt, F.Turb.lambda_impl, nc, m.A_cell, calcul_res);
            if(int_temp == 1) res_v[4] = Euler_explicite_local_SA(F.CFL.dt, F.Turb.nut, F.Turb.nut_dt, F.Turb.lambda_impl, nc, m.A_cell, calcul_res);
        }

        if(calcul_res)
        {
            printf("%d / %d iterations\n",ite + 1,max_ite);

            Vect Coeff_aero = calcul_coeff_aero(F.P, F.grad_P, &m, rho, nu, incidence);

            F.R.u[(ite + 1)/freq_ite - 1] = std::sqrt(res_v[0]/nc);
            F.R.v[(ite + 1)/freq_ite - 1] = std::sqrt(res_v[1]/nc);
            F.R.w[(ite + 1)/freq_ite - 1] = std::sqrt(res_v[2]/nc);
            F.R.p[(ite + 1)/freq_ite - 1] = res_v[3];

            printf("Residu momentum X = %.4E \n",F.R.u[ite/freq_ite]);
            printf("Residu momentum Y = %.4E \n",F.R.v[ite/freq_ite]);
            printf("Residu momentum Z = %.4E \n",F.R.w[ite/freq_ite]);
            printf("Residu Pression = %.4E \n",F.R.p[ite/freq_ite]);

            if(turbulence == 1)
            {
                F.Turb.res_nut[(ite + 1)/freq_ite - 1] = res_v[4];
                printf("Residu Turbulence = %.4E \n\n",F.Turb.res_nut[ite/freq_ite]);
            }
            else printf("\n");

            printf("Cd = %.4E \n",Coeff_aero[0]);
            printf("Cl = %.4E \n",Coeff_aero[1]);
            printf("Cz = %.4E \n",Coeff_aero[2]);

            calcul_res = false;
        }
          
    }

    calcul_gradient(&F.grad_P, &F.P, &m);

    for(int i = 0; i < nc; i ++) F.vort_z[i] = F.grad_P.v[3*i] - F.grad_P.u[3*i+1];

    printf("Parametres utilises : \n\n");
    if(equation == 0) printf("Equations d'Euler \n");
    if(equation == 1) printf("Equations de Navier-Stokes \n");
    
    if(schem_conv == 0) printf("Schema de Upwind \n");
    if(schem_conv == 1) printf("Schema de Rhusanov \n");
    if(schem_conv == 2) printf("Schema de Roe \n");
    if(schem_conv == 3) printf("Schema de Godunov \n");

    if(limiteur == 0) printf("Aucun limiteur \n");
    if(limiteur == 1) printf("Limiteur de van Albada \n");
    if(limiteur == 2) printf("Limiteur de van Leer \n");

    if(pression == 0) printf("Calcul pression : Jacobi \n");
    if(pression == 1) printf("Calcul pression : SOR \n");

    if(turbulence == 0) printf("Aucun modele de turbulence \n");
    if(turbulence == 1) printf("Spalart-Allmaras \n");

    if(int_temp == 0) printf("Euler explicite global \n\n");
    if(int_temp == 1) printf("Euler explicit local \n\n");
}

}



