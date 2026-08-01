module modeloB4inc_dir2
    implicit none

contains

    subroutine calcular_modeloB4_inc_dir2(t, dt, t0, tc, de_flu, de_ret)
        ! t      = Idade atual (dias)
        ! dt     = Passo de tempo (dias)
        ! t0     = Idade de carregamento (tl)
        ! tc     = Idade de início da secagem (ts)
        ! de_flu = Incremento de deformação de fluência (dot_J * sigma * dt)
        ! de_ret = Incremento de deformação de retração (dot_esh * dt)

        real(8), intent(in)  :: t, dt, t0, tc
        real(8), intent(out) :: de_flu, de_ret

        ! --- Variáveis Locais ---
        real(8) :: fcm28, Ecm28, ac, wc, c, rho, sigma, h, VS, ks, kh
        real(8) :: t0til, tchap, tchapl, taucem, ptaua, ptauw, ptauc, ecem, pea, pew, pec, kea, ktaua
        real(8) :: tau0, taush, eshinf, Stl, dot_esh
        real(8) :: q1, q2, q3, q4, q5, m, n
        real(8) :: dot_C0, dot_Cd, Ht, Ht0, Staux, Enum, Eden, tnum, tden, e0
        real(8) :: t0au, eau_cem, tauau_cem, r_ew, r_tauw, r_alfa, r_ea, r_t
        real(8) :: p1, p2, p3, p4, p5, p2w, p3a, p3w, p4a, p4w, p5e, p5a, p5w, p5H
        real(8) :: eauinf, tauau, alfa_au, dot_eau!, de_ret_eau

        ! --- 1. Dados de Entrada (Configuração Balabuch/RS) ---
        ! fcm28 = 40.0d0 
        ! Ecm28 = 29940.0d0
        ! ac    = 3.146d0  
        ! wc    = 0.49d0  
        ! c     = 350.0d0 
        ! rho   = 2350.0d0
        ! VS    = 40.0d0
        ! ks    = 1.0d0   
        ! h     = 0.5d0   ! Umidade relativa
        ! sigma = -12.0d0 ! Tensão de compressão aplicada

        ! --- 1. Dados de Entrada (Configuração Biaxial/RS) ---
        fcm28 = 46.3d0 
        Ecm28 = 33050.0d0
        ac    = 3.146d0  
        wc    = 0.49d0  
        c     = 350.0d0 
        rho   = 2350.0d0
        VS    = 75.0d0
        ks    = 1.0d0   
        h     = 0.5d0   ! Umidade relativa
        sigma = -12.0d0 ! Tensão de compressão aplicada


        ! ! --- 2. Parâmetros Tipo R (RILEM B4) ---
        ! taucem = 0.016d0; ptaua = -0.33d0; ptauw = -0.06d0; ptauc = -0.10d0
        ! ecem = 360.0d-6; pea = -0.80d0; pew = 1.10d0; pec = 0.11d0
        ! kea = 0.95d0; ktaua = 1.8d0 
        ! tauau_cem = 1.0d0; r_tauw = 3.0d0; r_alfa = 1.0d0; r_t = -4.5d0
        ! eau_cem = 210.0d-6; r_ea = -0.75d0; r_ew = -3.5d0
        ! p1 = 0.70d0; p2 = 58.6d-3; p3 = 39.3d-3; p4 = 3.4d-3; p5 = 777.0d-6
        ! p2w = 3.0d0; p3a = -1.1d0; p3w = 0.4d0; p4a = -0.9d0; p4w = 2.45d0
        ! p5e = -0.85d0; p5a = -1.0d0; p5w = 0.78d0; p5H = 8.0d0

        ! ! Parâmetros Tipo RS (Cimento de endurecimento rápido)
        taucem = 0.08d0; ptaua = -0.33d0; ptauw = -2.4d0; ptauc = -2.7d0
        ecem = 860.0d-6; pea = -0.80d0; pew = -0.27d0; pec = 0.11d0
        kea = 0.95d0; ktaua = 1.8d0 
        tauau_cem = 41.0d0; r_tauw = 3.0d0; r_alfa = 1.4d0; r_t = -4.5d0
        eau_cem = -84.0d-6; r_ea = -0.75d0; r_ew = -3.5d0
        p1 = 0.60d0; p2 = 17.4d-3; p3 = 39.3d-3; p4 = 3.4d-3; p5 = 94.60d-6
        p2w = 3.0d0; p3a = -1.1d0; p3w = 0.4d0; p4a = -0.9d0; p4w = 2.45d0
        p5e = -0.85d0; p5a = -1.0d0; p5w = 0.78d0; p5H = 1.0d0

        ! --- 3. Parâmetros Tipo SL (RILEM B4) ---
        ! taucem = 0.01d0; ptaua = -0.33d0; ptauw = 3.55d0; ptauc = 3.8d0
        ! ecem = 410.0d-6; pea = -0.80d0; pew = 1.0d0; pec = 0.11d0
        ! kea = 0.95d0; ktaua = 1.8d0 
        ! tauau_cem = 1.0d0; r_tauw = 3.0d0; r_alfa = 1.0d0; r_t = -4.5d0
        ! eau_cem = 0.0d-6; r_ea = -0.75d0; r_ew = -3.5d0
        ! p1 = 0.80d0; p2 = 40.5d-3; p3 = 39.3d-3; p4 = 3.4d-3; p5 = 496.0d-6
        ! p2w = 3.0d0; p3a = -1.1d0; p3w = 0.4d0; p4a = -0.9d0; p4w = 2.45d0
        ! p5e = -0.85d0; p5a = -1.0d0; p5w = 0.78d0; p5H = 8.0d0

        ! --- 2. Tempos Equivalentes (Considerando Temperatura Padrão 20°C) ---
        t0til  = tc 
        tchapl = t0til + (t0 - tc)
        tchap  = max(tchapl + 1.d-10, tchapl + (t - t0)) 

        ! --- 3. Parâmetros Base ---
        tau0  = taucem * (ac/6.0d0)**ptaua * (wc/0.38d0)**ptauw * (6.5d0*c/rho)**ptauc 
        taush = tau0 * ktaua * (ks * 2.0d0 * VS)**2.0d0 
        
        tnum  = 7.0d0 + 600.0d0
        tden  = t0til + taush
        Enum  = Ecm28 * sqrt(tnum/(4.0d0 + (6.0d0/7.0d0)*tnum)) 
        Eden  = Ecm28 * sqrt(tden/(4.0d0 + (6.0d0/7.0d0)*tden))
        e0     = ecem * (ac/6.0d0)**pea * (wc/0.38d0)**pew * (6.5d0*c/rho)**pec 
        !eshinf = -e0 * kea * (Enum/Eden) 
        eshinf = -e0 * kea * (Enum/Eden) 
        kh     = 1.0d0 - h**3.0d0

        ! --- 4. Incremento de Retração ---
        ! Derivada temporal da função tanh(sqrt(t/tau))
        Stl = 0.5d0 / ((cosh(sqrt(max(1.d-10, t - tc)/taush))**2) * sqrt(max(1.d-10, t - tc)/taush) * taush)
        dot_esh = eshinf * kh * Stl
        ! de_ret = dot_esh * dt

        kh = 1.0d0 - h**3
        q1 = p1 / Ecm28 
        q2 = (p2 / 1000.0d0) * (wc/0.38d0)**p2w  ! Corrected units
        q3 = p3 * q2 * (ac/6.0d0)**p3a * (wc/0.38d0)**p3w 
        q4 = (p4 / 1000.0d0) * (ac/6.0d0)**p4a * (wc/0.38d0)**p4w  ! Corrected units
        q5 = (p5 / 1000.0d0) * (ac/6.0d0)**p5a * (wc/0.38d0)**p5w * abs(kh*eshinf)**p5e 

        ! --- 5. Retração Autógena ---
        eauinf = -eau_cem * (ac/6.0d0)**r_ea * (wc/0.38d0)**r_ew 
        tauau  = tauau_cem * (wc/0.38d0)**r_tauw 
        alfa_au = r_alfa * (wc/0.38d0) 
        ! eau    = eauinf * (1.0d0 + (tauau / (t + tc))**alfa_au)**r_t 

        dot_eau = -2.63157894736842d0*eauinf*r_alfa*r_t*wc*(tauau/(t + t0 &
            ))**(2.63157894736842d0*r_alfa*wc)*((tauau/(t + t0))**(&
            2.63157894736842d0*r_alfa*wc) + 1)**(r_t - 1)/(t + t0)
        
        de_ret = dot_esh * dt + dot_eau * dt

        if (t > t0) then
            ! --- TAXA DE FLUÊNCIA BÁSICA (C0) ---
            dot_C0 = (0.1d0 * (q2 * tchap**(-0.5d0) + q3)) / &
                     ((tchap - tchapl) + (tchap - tchapl)**(1.0d0 - 0.1d0)) + (q4 / tchap)
            
            ! --- TAXA DE FLUÊNCIA POR SECAGEM (Cd) ---
            Ht    = 1.0d0 - (1.0d0 - h) * tanh(sqrt(max(0.0d0, tchap - t0til) / taush))
            Ht0   = 1.0d0 - (1.0d0 - h) * tanh(sqrt(max(0.0d0, tchapl - t0til) / taush))
            Staux = sqrt(max(1.d-10, tchap - tchapl) / taush)
            
            dot_Cd = 0.25d0 * p5H * q5 * exp(-p5H * Ht) * (1.0d0 - h) * (1.0d0 / (cosh(Staux)**2.0d0)) / &
                     ( sqrt(max(1.d-15, abs(-exp(-p5H * Ht0) + exp(-p5H * Ht)))) * Staux * taush )
            
            ! Proteção para umidade de 100% (sem fluência por secagem)
            if (h >= 0.999d0) dot_Cd = 0.0d0
            !print*, dot_C0, dot_Cd, dot_esh
            de_flu = (dot_C0 + dot_Cd) * sigma * dt
        else
            de_flu = 0.0d0
        end if

    end subroutine calcular_modeloB4_inc_dir2
end module modeloB4inc_dir2