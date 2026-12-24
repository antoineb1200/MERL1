import numpy as np
import math

def algo_traitement_distance(d0, d1, d2, d3, x_center, y_center, L_front, eps):
    elem = np.array([d0,
                     d1,
                     d2,
                     d3])

    index = np.array([0,
                      1,
                      2,
                      3])
    i=0

    while i<3:
        if elem[i]>elem[i + 1] + eps:
            stock1 = elem[i]
            elem[i] = elem[i+1]
            elem[i+1] = stock1

            stock2 = index[i]
            index[i] = index[i+1]
            index[i+1] = stock2

            i = 0

        else:
            i += 1

    L_comp = math.sqrt((x_center[int(index[0])] - x_center[int(index[1])])**2 + (y_center[int(index[0])] - y_center[int(index[1])])**2)
    
    if L_comp > 0.75*L_front:
        return np.array([index[0]])
    else:
        return np.array([index[0],
                         index[1]])

def Modif_mesh_AMR(grad_rho, limite_AMR, limite_raf, x_vertex, y_vertex, z_vertex , x_cell, y_cell, z_cell, A_cell, connectivite, distance_wall,
                   front_tab, index_L, index_R, d_ctc, front_limite, index_limite, type_front, d_limite, nc, nf, nf_lim,
                   CFL_conv_tab, CFL_diff_tab, rho, rhoU, rhoV, rhoW, rhoE, rho_dt, rhoU_dt, rhoV_dt, rhoW_dt, rhoE_dt, 
                   grad_u, grad_v, grad_w, grad_T, u_field, v_field, w_field, p_field, T_field, rhoNut, rhoNut_dt, grad_nut, lambda_impl,
                   psi, phi_max, phi_min, niv_raffinement):
    cmpt = 0
        
    for i in range(nc[0]):
        if (math.sqrt((grad_rho[i,0])**2 + (grad_rho[i,1])**2 + (grad_rho[i,2])**2) > limite_AMR[0]) and niv_raffinement[i] < limite_raf[0]:
            cmpt += 1

            ind_v0 = connectivite[i, 0]
            x_v0 = x_vertex[int(ind_v0)]
            y_v0 = y_vertex[int(ind_v0)]

            ind_v1 = connectivite[i, 1]
            x_v1 = x_vertex[int(ind_v1)]
            y_v1 = y_vertex[int(ind_v1)]
                
            ind_v2 = connectivite[i, 2]
            x_v2 = x_vertex[int(ind_v2)]
            y_v2 = y_vertex[int(ind_v2)]
                
            ind_v3 = connectivite[i, 3]
            x_v3 = x_vertex[int(ind_v3)]
            y_v3 = y_vertex[int(ind_v3)]

            x_c = x_cell[i]
            y_c = y_cell[i]
            index_vc = len(x_vertex) + 4

            x_c0 = (x_c + x_v0)/2
            y_c0 = (y_c + y_v0)/2

            x_c1 = (x_c + x_v1)/2
            y_c1 = (y_c + y_v1)/2

            x_c2 = (x_c + x_v2)/2
            y_c2 = (y_c + y_v2)/2

            x_c3 = (x_c + x_v3)/2
            y_c3 = (y_c + y_v3)/2

            index0 = i
            index1 = len(x_cell)
            index2 = len(x_cell) + 1
            index3 = len(x_cell) + 2

            index_array = np.array([index0,
                                    index1,
                                    index2,
                                    index3])

            new_A = A_cell[i]/4

            A_cell = np.append(A_cell,[new_A,new_A,new_A])
            x_cell = np.append(x_cell,[x_c1,x_c2,x_c3])
            y_cell = np.append(y_cell,[y_c1,y_c2,y_c3])
            z_cell = np.append(z_cell,[0,0,0])

            for j in np.flatnonzero((index_L == i)|(index_R == i)):
                if index_L[j] == i or index_R[j] == i:
                    if index_L[j] == i:
                        ind_voisin = index_R[j]
                        bool_voisin_R = True
                    if index_R[j] == i:
                        ind_voisin = index_L[j]
                        bool_voisin_R = False
                    
                    x_voisin = x_cell[int(ind_voisin)]
                    y_voisin = y_cell[int(ind_voisin)]

                    dist_0 = math.sqrt((x_voisin - x_c0)**2 + (y_voisin - y_c0)**2)
                    dist_1 = math.sqrt((x_voisin - x_c1)**2 + (y_voisin - y_c1)**2)
                    dist_2 = math.sqrt((x_voisin - x_c2)**2 + (y_voisin - y_c2)**2)
                    dist_3 = math.sqrt((x_voisin - x_c3)**2 + (y_voisin - y_c3)**2)

                    x_cent = np.array([x_c0,x_c1,x_c2,x_c3])
                    y_cent = np.array([y_c0,y_c1,y_c2,y_c3])

                    voisin_array = algo_traitement_distance(dist_0, dist_1, dist_2, dist_3, x_cent, y_cent, front_tab[j,0], 1e-8)

                    A_cell[i] = new_A
                    x_cell[i] = x_c0
                    y_cell[i] = y_c0
                    z_cell[i] = 0

                    if bool_voisin_R == True:
                        index_L[j] = index_array[int(voisin_array[0])]
                        index_R[j] = ind_voisin
                        # plt.plot([x_cell[int(index_L[j])],x_cell[int(index_R[j])]],[y_cell[int(index_L[j])],y_cell[int(index_R[j])]],color = 'red')
                    else:
                        index_R[j] = index_array[int(voisin_array[0])]
                        index_L[j] = ind_voisin
                        # plt.plot([x_cell[int(index_L[j])],x_cell[int(index_R[j])]],[y_cell[int(index_L[j])],y_cell[int(index_R[j])]],color = 'red')

                    if len(voisin_array) == 2:
                        front_tab[j,0] /= 2
                        nouvelle_ligne_front = np.array([front_tab[j,0],front_tab[j,1],front_tab[j,2],front_tab[j,3],front_tab[j,4]])
                        front_tab = np.vstack([front_tab, nouvelle_ligne_front])
                        if bool_voisin_R == True:
                            index_L = np.append(index_L,index_array[int(voisin_array[1])])
                            index_R = np.append(index_R,int(ind_voisin))
                            # plt.plot([x_cell[int(ind_voisin)],x_cell[int(index_array[int(voisin_array[1])])]],[y_cell[int(ind_voisin)],y_cell[int(index_array[int(voisin_array[1])])]],color = 'red')
                        else:
                            index_R = np.append(index_R,index_array[int(voisin_array[1])])
                            index_L = np.append(index_L,int(ind_voisin))
                            # plt.plot([x_cell[int(ind_voisin)],x_cell[int(index_array[int(voisin_array[1])])]],[y_cell[int(ind_voisin)],y_cell[int(index_array[int(voisin_array[1])])]],color = 'red')

            for j in np.flatnonzero(index_limite == i):
                if index_limite[j] == i:
                    compt = 0
                    bool_partie_limite = False

                    nx_sortant = front_limite[j,1]
                    ny_sortant = front_limite[j,2]

                    dx_0 = x_c0 - x_c
                    dy_0 = y_c0 - y_c

                    dx_1 = x_c1 - x_c
                    dy_1 = y_c1 - y_c

                    dx_2 = x_c2 - x_c
                    dy_2 = y_c2 - y_c

                    dx_3 = x_c3 - x_c
                    dy_3 = y_c3 - y_c

                    if dx_0*nx_sortant + dy_0*ny_sortant > 0:
                        if bool_partie_limite == False:
                            bool_partie_limite = True
                            index_limite[j] = index_array[0]
                            front_limite[j,0] /= 2
                            d_limite[j] /= 2

                        else:
                            index_limite = np.append(index_limite,index_array[0])
                            d_limite = np.append(d_limite,d_limite[j])
                            nouvelle_ligne_front_lim = np.array([front_limite[j,0],front_limite[j,1],front_limite[j,2],front_limite[j,3]])
                            front_limite = np.vstack([front_limite, nouvelle_ligne_front_lim])
                            type_front = np.append(type_front, type_front[j])

                    if dx_1*nx_sortant + dy_1*ny_sortant > 0:
                        if bool_partie_limite == False:
                            bool_partie_limite = True
                            index_limite[j] = index_array[1]
                            front_limite[j,0] /= 2
                            d_limite[j] /= 2

                        else:
                            index_limite = np.append(index_limite,index_array[1])
                            d_limite = np.append(d_limite,d_limite[j])
                            nouvelle_ligne_front_lim = np.array([front_limite[j,0],front_limite[j,1],front_limite[j,2],front_limite[j,3]])
                            front_limite = np.vstack([front_limite, nouvelle_ligne_front_lim])
                            type_front = np.append(type_front, type_front[j])

                    if dx_2*nx_sortant + dy_2*ny_sortant > 0:
                        if bool_partie_limite == False:
                            bool_partie_limite = True
                            index_limite[j] = index_array[2]
                            front_limite[j,0] /= 2
                            d_limite[j] /= 2

                        else:
                            index_limite = np.append(index_limite,index_array[2])
                            d_limite = np.append(d_limite,d_limite[j])
                            nouvelle_ligne_front_lim = np.array([front_limite[j,0],front_limite[j,1],front_limite[j,2],front_limite[j,3]])
                            front_limite = np.vstack([front_limite, nouvelle_ligne_front_lim])
                            type_front = np.append(type_front, type_front[j])

                    if dx_3*nx_sortant + dy_3*ny_sortant > 0:
                        if bool_partie_limite == False:
                            bool_partie_limite = True
                            index_limite[j] = index_array[3]
                            front_limite[j,0] /= 2
                            d_limite[j] /= 2

                        else:
                            index_limite = np.append(index_limite,index_array[3])
                            d_limite = np.append(d_limite,d_limite[j])
                            nouvelle_ligne_front_lim = np.array([front_limite[j,0],front_limite[j,1],front_limite[j,2],front_limite[j,3]])
                            front_limite = np.vstack([front_limite, nouvelle_ligne_front_lim])
                            type_front = np.append(type_front, type_front[j])

            # Ajout des frontière interne à la cellule 
            xf_01 = (x_v0 + x_v1)/2
            yf_01 = (y_v0 + y_v1)/2
            index_v01 = len(x_vertex)

            xf_12 = (x_v2 + x_v1)/2
            yf_12 = (y_v2 + y_v1)/2
            index_v12 = len(x_vertex) + 1

            xf_23 = (x_v2 + x_v3)/2
            yf_23 = (y_v2 + y_v3)/2
            index_v23 = len(x_vertex) + 2

            xf_30 = (x_v3 + x_v0)/2
            yf_30 = (y_v3 + y_v0)/2
            index_v30 = len(x_vertex) + 3

            dx_front_01 = xf_01 - x_c
            dy_front_01 = yf_01 - y_c

            dx_front_12 = xf_12 - x_c
            dy_front_12 = yf_12 - y_c

            dx_front_23 = xf_23 - x_c
            dy_front_23 = yf_23 - y_c

            dx_front_30 = xf_30 - x_c
            dy_front_30 = yf_30 - y_c

            L_01 = math.sqrt((dx_front_01)**2 + (dy_front_01)**2)
            L_12 = math.sqrt((dx_front_12)**2 + (dy_front_12)**2)
            L_23 = math.sqrt((dx_front_23)**2 + (dy_front_23)**2)
            L_30 = math.sqrt((dx_front_30)**2 + (dy_front_30)**2)

            nx_01 = - dy_front_01/L_01
            ny_01 = dx_front_01/L_01

            nx_12 = - dy_front_12/L_12
            ny_12 = dx_front_12/L_12

            nx_23 = - dy_front_23/L_23
            ny_23 = dx_front_23/L_23

            nx_30 = - dy_front_30/L_30
            ny_30 = dx_front_30/L_30

            if (x_cell[int(index_array[1])] - x_cell[int(index_array[0])])*nx_01 + (y_cell[int(index_array[1])] - y_cell[int(index_array[0])])*ny_01 < 0:
                nx_01 *= -1
                ny_01 *= -1

            if (x_cell[int(index_array[2])] - x_cell[int(index_array[1])])*nx_12 + (y_cell[int(index_array[2])] - y_cell[int(index_array[1])])*ny_12 < 0:
                nx_12 *= -1
                ny_12 *= -1

            if (x_cell[int(index_array[3])] - x_cell[int(index_array[2])])*nx_23 + (y_cell[int(index_array[3])] - y_cell[int(index_array[2])])*ny_23 < 0:
                nx_23 *= -1
                ny_23 *= -1

            if (x_cell[int(index_array[0])] - x_cell[int(index_array[3])])*nx_30 + (y_cell[int(index_array[0])] - y_cell[int(index_array[3])])*ny_30 < 0:
                nx_30 *= -1
                ny_30 *= -1

            # Partie restructuration des données
            # A calculer alpha propremment
            nouvelle_ligne_front = np.array([L_01,nx_01,ny_01,0,1/2])
            front_tab = np.vstack([front_tab, nouvelle_ligne_front])

            nouvelle_ligne_front = np.array([L_12,nx_12,ny_12,0,1/2])
            front_tab = np.vstack([front_tab, nouvelle_ligne_front])

            nouvelle_ligne_front = np.array([L_23,nx_23,ny_23,0,1/2])
            front_tab = np.vstack([front_tab, nouvelle_ligne_front])

            nouvelle_ligne_front = np.array([L_30,nx_30,ny_30,0,1/2])
            front_tab = np.vstack([front_tab, nouvelle_ligne_front])

            index_L = np.append(index_L, [index_array[0], index_array[1], index_array[2], index_array[3]])
            index_R = np.append(index_R, [index_array[1], index_array[2], index_array[3], index_array[0]])

            distance_wall = np.append(distance_wall, [distance_wall[i], distance_wall[i], distance_wall[i]])

            # ax2.plot([(x_v0 + x_v1)/2,(x_v2 + x_v3)/2],[(y_v0 + y_v1)/2,(y_v2 + y_v3)/2],color = 'black')
            # ax2.plot([(x_v2 + x_v1)/2,(x_v0 + x_v3)/2],[(y_v2 + y_v1)/2,(y_v0 + y_v3)/2],color = 'black')

            CFL_conv_tab = np.append(CFL_conv_tab, [CFL_conv_tab[i], CFL_conv_tab[i], CFL_conv_tab[i]])
            CFL_diff_tab = np.append(CFL_diff_tab, [CFL_diff_tab[i], CFL_diff_tab[i], CFL_diff_tab[i]])

            rho = np.append(rho, [rho[i], rho[i], rho[i]])
            rhoU = np.append(rhoU, [rhoU[i], rhoU[i], rhoU[i]])
            rhoV = np.append(rhoV, [rhoV[i], rhoV[i], rhoV[i]])
            rhoW = np.append(rhoW, [rhoW[i], rhoW[i], rhoW[i]])
            rhoE = np.append(rhoE, [rhoE[i], rhoE[i], rhoE[i]])

            rho_dt = np.append(rho_dt, [rho_dt[i], rho_dt[i], rho_dt[i]])
            rhoU_dt = np.append(rhoU_dt, [rhoU_dt[i], rhoU_dt[i], rhoU_dt[i]])
            rhoV_dt = np.append(rhoV_dt, [rhoV_dt[i], rhoV_dt[i], rhoV_dt[i]])
            rhoW_dt = np.append(rhoW_dt, [rhoW_dt[i], rhoW_dt[i], rhoW_dt[i]])
            rhoE_dt = np.append(rhoE_dt, [rhoE_dt[i], rhoE_dt[i], rhoE_dt[i]])

            u_field = np.append(u_field, [u_field[i], u_field[i], u_field[i]])
            v_field = np.append(v_field, [v_field[i], v_field[i], v_field[i]])
            w_field = np.append(w_field, [w_field[i], w_field[i], w_field[i]])
            p_field = np.append(p_field, [p_field[i], p_field[i], p_field[i]])
            T_field = np.append(T_field, [T_field[i], T_field[i], T_field[i]])

            nouvelle_ligne_grad_rho = np.array([grad_rho[i,0], grad_rho[i,1], grad_rho[i,2]])
            grad_rho = np.vstack([grad_rho, nouvelle_ligne_grad_rho])
            grad_rho = np.vstack([grad_rho, nouvelle_ligne_grad_rho])
            grad_rho = np.vstack([grad_rho, nouvelle_ligne_grad_rho])

            nouvelle_ligne_grad_u = np.array([grad_u[i,0], grad_u[i,1], grad_u[i,2]])
            grad_u = np.vstack([grad_u, nouvelle_ligne_grad_u])
            grad_u = np.vstack([grad_u, nouvelle_ligne_grad_u])
            grad_u = np.vstack([grad_u, nouvelle_ligne_grad_u])

            nouvelle_ligne_grad_v = np.array([grad_v[i,0], grad_v[i,1], grad_v[i,2]])
            grad_v = np.vstack([grad_v, nouvelle_ligne_grad_v])
            grad_v = np.vstack([grad_v, nouvelle_ligne_grad_v])
            grad_v = np.vstack([grad_v, nouvelle_ligne_grad_v])

            nouvelle_ligne_grad_w = np.array([grad_w[i,0], grad_w[i,1], grad_w[i,2]])
            grad_w = np.vstack([grad_w, nouvelle_ligne_grad_w])
            grad_w = np.vstack([grad_w, nouvelle_ligne_grad_w])
            grad_w = np.vstack([grad_w, nouvelle_ligne_grad_w])

            nouvelle_ligne_grad_T = np.array([grad_T[i,0], grad_T[i,1], grad_T[i,2]])
            grad_T = np.vstack([grad_T, nouvelle_ligne_grad_T])
            grad_T = np.vstack([grad_T, nouvelle_ligne_grad_T])
            grad_T = np.vstack([grad_T, nouvelle_ligne_grad_T])

            rhoNut = np.append(rhoNut, [rhoNut[i], rhoNut[i], rhoNut[i]])
            rhoNut_dt = np.append(rhoNut_dt, [rhoNut_dt[i], rhoNut_dt[i], rhoNut_dt[i]])
            lambda_impl = np.append(lambda_impl, [lambda_impl[i], lambda_impl[i], lambda_impl[i]])

            nouvelle_ligne_grad_nut = np.array([grad_nut[i,0], grad_nut[i,1], grad_nut[i,2]])
            grad_nut = np.vstack([grad_nut, nouvelle_ligne_grad_nut])
            grad_nut = np.vstack([grad_nut, nouvelle_ligne_grad_nut])
            grad_nut = np.vstack([grad_nut, nouvelle_ligne_grad_nut])

            nouvelle_ligne_psi = np.array([psi[i,0], psi[i,1], psi[i,2], psi[i,3], psi[i,4]])
            psi = np.vstack([psi, nouvelle_ligne_psi])
            psi = np.vstack([psi, nouvelle_ligne_psi])
            psi = np.vstack([psi, nouvelle_ligne_psi])

            nouvelle_ligne_phi_max = np.array([phi_max[i,0], phi_max[i,1], phi_max[i,2], phi_max[i,3], phi_max[i,4]])
            phi_max = np.vstack([phi_max, nouvelle_ligne_phi_max])
            phi_max = np.vstack([phi_max, nouvelle_ligne_phi_max])
            phi_max = np.vstack([phi_max, nouvelle_ligne_phi_max])

            nouvelle_ligne_phi_min = np.array([phi_min[i,0], phi_min[i,1], phi_min[i,2], phi_min[i,3], phi_min[i,4]])
            phi_min = np.vstack([phi_min, nouvelle_ligne_phi_min])
            phi_min = np.vstack([phi_min, nouvelle_ligne_phi_min])
            phi_min = np.vstack([phi_min, nouvelle_ligne_phi_min])

            niv_raffinement[i] += 1
            niv_raffinement = np.append(niv_raffinement, [niv_raffinement[i], niv_raffinement[i], niv_raffinement[i]])

            # Remplacement connectivité
            connectivite[i, 0] = ind_v0
            connectivite[i, 1] = index_v01
            connectivite[i, 2] = index_vc
            connectivite[i, 3] = index_v30

            nouvelle_ligne_conn = np.array([index_v01, ind_v1, index_v12, index_vc])
            connectivite = np.vstack([connectivite, nouvelle_ligne_conn])
            nouvelle_ligne_conn = np.array([index_vc, index_v12, ind_v2, index_v23])
            connectivite = np.vstack([connectivite, nouvelle_ligne_conn])
            nouvelle_ligne_conn = np.array([index_v30, index_vc, index_v23, ind_v3])
            connectivite = np.vstack([connectivite, nouvelle_ligne_conn])

            x_vertex = np.append(x_vertex, [xf_01, xf_12, xf_23, xf_30, x_c])
            y_vertex = np.append(y_vertex, [yf_01, yf_12, yf_23, yf_30, y_c])
            z_vertex = np.append(z_vertex, [0, 0, 0, 0, 0])

    nc[0] = len(rho)
    nf[0] = len(index_L)
    nf_lim[0] = len(index_limite)

    index_L = index_L.astype(np.int32)
    index_R = index_R.astype(np.int32)
    index_limite = index_limite.astype(np.int32)
    type_front = type_front.astype(np.int32)
    connectivite = connectivite.astype(np.int32)

    d_ctc = np.zeros((nf[0], 3))
    for i in range(nf[0]):
        d_ctc[i, 0] = x_cell[index_R[i]] - x_cell[index_L[i]]
        d_ctc[i, 1] = y_cell[index_R[i]] - y_cell[index_L[i]]
        d_ctc[i, 2] = z_cell[index_R[i]] - z_cell[index_L[i]]

    print("Analyse AMR : ")
    print("Cellule divisé = ", cmpt)

    return (grad_rho, limite_AMR, limite_raf, x_vertex, y_vertex, z_vertex , x_cell, y_cell, z_cell, A_cell, connectivite, distance_wall,
            front_tab, index_L, index_R, d_ctc, front_limite, index_limite, type_front, d_limite, nc, nf, nf_lim,
            CFL_conv_tab, CFL_diff_tab, rho, rhoU, rhoV, rhoW, rhoE, rho_dt, rhoU_dt, rhoV_dt, rhoW_dt, rhoE_dt, 
            grad_u, grad_v, grad_w, grad_T, u_field, v_field, w_field, p_field, T_field, rhoNut, rhoNut_dt, grad_nut, lambda_impl, 
            psi, phi_max, phi_min, niv_raffinement)


