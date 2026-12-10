!  SABRES.f90 
!
!  FUNCTIONS:
!  SABRES - Entry point of console application.
!

!****************************************************************************
!
!  PROGRAM: SABRES
!
!  PURPOSE:  Entry point for the console application.
!
!****************************************************************************

    program SABRES

  use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
    
    implicit none
    
    real(kind=4):: Sp0
    integer:: i, j, k, n, m, nt, ni, ii, iii, jj, kk, nl, nr, np, istart, iRe
    integer:: n_data1, n_data2, n_data3, counttot
    integer:: mode, nsmall, modecaco3, datamode
    integer:: flagtot, flag4, flagRe, im, lr, tflag
    integer:: dminint, dmaxint, nRelim, nf
    integer, allocatable:: counti(:), vartime(:), flag(:)
    
    real(kind=4):: aj, bj, Re, nu, g, Cd, Recur, Sp_measur, Fd_measur
    real(kind=4):: fluxtot, romid, k1i, k2i, k3i, k4i, gammai, timez
    real(kind=4), allocatable:: fluxi(:), k1(:), k2(:), k3(:), k4(:)
    real(kind=4), allocatable:: pM(:), pV(:), masspi(:), mai(:)
    real(kind=4), allocatable:: mlimi(:), roi(:), Vi(:)
    real(kind=4), allocatable:: ai(:), bi(:), Cri(:),  Trefi(:), Q10i(:), K_O2i(:)
    real(kind=4), allocatable:: gamma1(:), gamma2(:), gamma3(:), gamma4(:)
    real(kind=4):: M0xCm, masscur, massnext, dcur, dnext
    real(kind=4):: m1, m2, m3, m4
    real(kind=4):: lll, ma, massp, teta
    real(kind=4):: x, y, dp, dlim, dmin, dmax, Cm, ratio, dstart, dend
    real(kind=4):: droa, da, row, rop, V, pi
    real(kind=4):: CO3z1, CO3z2, CO3z3, CO3z4
    real (kind=4):: time, dt, null, T1, O1,  T2, O2,  T3, O3, T4, O4, Tz
    real (kind=4):: Cw, sigma, eta, M0, gamma0, epsilon  
    real (kind=4)::CO3sat1, CO3sat2, CO3sat3, CO3sat4,  SIG
    real(kind=4)::  wp2, dwp2,  H, dz, temp, dd0, Z_measur, totflux, totconc
    real (kind=4), allocatable:: O2_conc(:), T(:), d2Tdt(:), d2O2dt(:), d2wpdt(:), d3wpdt(:)
    real (kind=4), allocatable::  T_data(:), O2_data(:)
    real (kind=4), allocatable:: Sp_norm(:), Fd_norm(:), wp(:), dwp(:)
    real (kind=4), allocatable:: wp_interp(:), dwp_interp(:), Total_Sp(:), Total_Fd(:)
    real (kind=4), allocatable:: Total_Spi(:, :), Total_Fdi(:, :)
    real (kind = 4), allocatable::  gamma_zi(:), massicur(:), massinext(:)
    real (kind = 4), allocatable:: wpsmoothed(:), cn(:)
    real (kind=4), allocatable:: Spi_norm(:, :), Fdi_norm(:, :), flux(:), conc(:) 
    integer, allocatable::  indexRe(:)
    real (kind = 4), allocatable::  Spi(:), time_z(:), d2timedt(:)
    real (kind = 4), allocatable::  d2CO3dt(:), d2CO3satdt(:)
    real (kind = 4), allocatable::  wp0(:),  SIGz(:), CO3z(:), CO3sat(:), CO3_data(:), CO3sat_data(:)
    real (kind = 4), allocatable:: d0(:), z(:), Zgrid(:), Zgrid1(:), Z_data1(:), Z_data2(:), Z_data3(:)
    character(len = 1000):: fileepc100, fileepcalc100, fileepsi100, filethetao, fileo2, fileco3, fileco3satcalc
    character(len = 1000):: path, root
    character(len = 5):: nmonth, nfrac
    character(len = 100), allocatable:: frac(:)


    common /cm1/Cw, sigma, eta, n_data1, n_data2

    namelist /Inp1D/ nf, n_data1, n_data2, n_data3, filethetao, fileo2, fileco3satcalc, fileco3, root
    namelist /Inp2D/ H, n, ni, frac, vartime, roi, ai, bi,  &
                    Cri, Q10i, Cw, K_O2i, sigma, eta, teta, epsilon, &
                    nu, dstart, dend, dp, Trefi, mode, modecaco3, datamode, pM, &
                    Z_measur, Sp_measur, Fd_measur, flux, conc
    
    open(1111,file='Input1.nml',form='formatted')
    read(1111,Inp1D)

    allocate(fluxi(nf), k1(nf), k2(nf), k3(nf), k4(nf))
    allocate(pM(nf), pV(nf), masspi(nf), mai(nf))
    allocate(mlimi(nf), roi(nf), Vi(nf))
    allocate(ai(nf), bi(nf), Cri(nf),  Trefi(nf), Q10i(nf), K_O2i(nf))
    allocate(gamma1(nf), gamma2(nf), gamma3(nf), gamma4(nf), frac(nf))
    allocate(counti(nf), vartime(nf), flag(nf), flux(nf), conc(nf))
    
    open(1111,file='Input2.nml',form='formatted')
    read(1111,Inp2D)

    allocate(indexRe(n+1))
    allocate(gamma_zi(nf))
    allocate(massicur(nf), massinext(nf))
    allocate(Spi(n+1), SIGz(n+1))
    allocate(CO3z(n+1), CO3sat(n+1), CO3_data(n_data3), CO3sat_data(n_data3))
    
    allocate(Zgrid(n+1), Zgrid1(n+1), wp_interp(n+1), dwp_interp(n+1))
    allocate(Total_Sp(n+1), Total_Fd(n+1))
    allocate(Total_Spi(nf, n+1), Total_Fdi(nf, n+1))
    allocate(O2_conc(n+1), T(n+1), d2Tdt(n_data1), O2_data(n_data2))
    allocate(d2O2dt(n_data2), d2wpdt(int(40*n)))
    allocate(d2CO3dt(n_data3), d2CO3satdt(n_data3))
    allocate(d3wpdt(n+1), T_data(n_data1))   
    allocate(z(int(40*n)),wp(int(40*n)), wp0(ni+1), dwp(int(40*n)), Sp_norm(n+1))
    allocate(Spi_norm(nf, n+1), Fdi_norm(nf, n+1), time_z(int(40*n)), d2timedt(int(40*n)))
    allocate(Fd_norm(n+1), Z_data1(n_data1), Z_data2(n_data2), Z_data3(n_data3))    
    allocate(d0(ni+1))
    
    
pi = 3.14159265358979323846

do i = 1, nf, 1
flag(i) = 1.
enddo
flagtot = 1.

Cm=0.
time = 0.

path = trim(root) !output path

    
    dz = (H-Z_measur)/n
    dd0 = (dend-dstart)/ni
    
    d0 = 0.     !particle size spectrum from d_min to d_max
    
    do i = 1, ni+1
        d0(i) = dstart + dd0*(i-1)
    enddo
        
    do i = 1, nf, 1
        Vi(i) = 0.
    enddo
    if (datamode.eq.3) then
            totflux = 0.
            do i = 1, nf, 1
                totflux = totflux + flux(i)
            enddo
            
            do i = 1, nf, 1
                pM(i) = flux(i)/totflux !component mass fraction
            enddo
     elseif (datamode.eq.2) then
     
            totconc = 0.
            do i = 1, nf, 1
                totconc = totconc + conc(i)
            enddo
            
            do i = 1, nf, 1
                pM(i) = conc(i)/totconc
            enddo
     endif
     
    romid = 0.
    do jj = 1, nf, 1
        romid = romid + pM(jj)/roi(jj)
    enddo
    romid = 1./romid
    
    do jj = 1, nf, 1
        pV(jj) = pM(jj)*romid/roi(jj) !component volume fraction
    enddo
    rop = 0.
    do i = 1, nf, 1
       masspi(i) = pi*roi(i)*dp**3/6. !mass of the primary particle
       rop = rop + pV(i)*roi(i)
    enddo
                
    dlim = (0.01*dstart) !diameter limit
    if (dlim.lt.dp) then
        dlim = dp  !diameter limit cannot be less then diameter of primary particle
    endif
    
    do i = 1, nf, 1
        mlimi(i) = pV(i)*masspi(i)*(dlim/dp)**sigma !component mass limit 
    enddo
    
    null = 0
    row = 1027.
    g = 9.8
    Zgrid = 0. !regular Z coordinate, m
    dcur = 0.     !diameter d_i of some size class i, m
    dnext = 0.     !diameter d_i of some size class i, m
    
    do i = 1, nf, 1
        massicur(i) = 0.  !mass of the aggregate component
        massinext(i) = 0.       
    enddo
    masscur = 0.
    massnext = 0.
    z = 0.     !irregular z-coordinate z*, m
    wp = 0.    !particle settling velocity, wp, m/s
    
    Spi = 0.    !Particulate organic matter concentration of some size class i, Sp_i, kg/m^3

    
    do i = 1, nf, 1
        gamma_zi(i) = 0. !degradation rate gamma, 1/s
    enddo
    
    Sp_norm = 0.
    Fd_norm = 0.
    
    O2_conc = 0. !Oxygen concentration, kg/m^3 
    T = 0.       !Temperature, C
    !Measurements data
    O2_data = 0.
    T_data = 0.
    !Derivatives
    d2Tdt = 0. 
    d2O2dt = 0.
    dwp = 0.
    d2wpdt = 0.
    d3wpdt = 0.
    time_z = 0. !age of the aggregate
    d2timedt = 0.
    
    !interpolated over regular Z-grid values
    wp_interp = 0. 
    dwp_interp = 0.
    
    !Total POM concentration and flux (calculated using numerical integration)
    Total_Sp = 0. !Total POM concentration Sp, kg/m^3
    Total_Fd = 0. !Total POM flux Fd, kg/(m^2*s)
    
    do i = 1, nf, 1
        Total_Spi(i, :) = 0. !Total POM concentration Sp, kg/m^3
        Total_Fdi(i, :) = 0. !Total POM flux Fd, kg/(m^2*s)
    enddo
    
    open(1, file = filethetao, status='old', form='formatted', action='read')

    do i = 1, n_data1
        read(1, *) Z_data1(i), T_data(i)
    enddo
    close(1)

    open(1, file = fileo2, status='old', form='formatted', action='read')
    do i = 1, n_data2
        read(1, *) Z_data2(i), O2_data(i)
    enddo
    close(1)

!
    if (modecaco3.eq.1) then   
        open(1, file = fileco3satcalc, status='old', form='formatted', action='read')
        
        do i = 1, n_data3
            read(1, *) Z_data3(i), CO3sat_data(i)
        enddo
        close(1)  
        
        open(1, file = fileco3, status='old', form='formatted', action='read')
        do i = 1, n_data3
            read(1, *) Z_data3(i), CO3_data(i)
        enddo
        close(1)
    else
        CO3_data  = 2.
        CO3sat_data = 1.
        
    endif
    
    call spline(Z_data1, T_data, n_data1, null, null,d2Tdt)
    call spline(Z_data2, O2_data, n_data2, null, null,d2O2dt)
    call spline(Z_data3, CO3_data, n_data3, null, null,d2CO3dt)
    call spline(Z_data3, CO3sat_data, n_data3, null, null,d2CO3satdt)
    
    do i = 1, n+1
        Zgrid(i) = Z_measur+(i-1)*dz
        call splint(Z_data1, T_data, d2Tdt, n_data1, Zgrid(i), T(i))
        call splint(Z_data2, O2_data, d2O2dt, n_data2, Zgrid(i), O2_conc(i))
        
        if (modecaco3.eq.1) then                 
            call splint(Z_data3, CO3_data, d2CO3dt, n_data3, Zgrid(i), CO3z(i))
            call splint(Z_data3, CO3sat_data, d2CO3satdt, n_data3, Zgrid(i), CO3sat(i))
        else
            CO3z = 2.
            CO3sat = 1.
            SIG = 2.
            
        endif
    enddo
    do i = 1, n+1
        Zgrid1(i) = (i-1)*dz
    enddo
    Total_Sp = 0.
    Total_Fd = 0.
    
    rop = 0.
    do i = 1, nf, 1
       masspi(i) = pi*roi(i)*dp**3/6. !mass of the primary particle
       rop = rop + pV(i)*roi(i) !average density of the primary particle
    enddo
    massp = pi*rop*dp**3/6.
    
    do j = 1, ni+1, 1
    
    do ii = 1,nf, 1
        mai(ii) = 0.
    enddo
    ma = 0.
    
    wp(:) = 0.
    wp_interp = 0.
    dwp = 0.
    dwp_interp = 0.
    
    do ii = 1,nf, 1
        gamma_zi(ii) = 0.
        massicur(ii) = 0. 
        massinext(ii) = 0. 
    enddo
    
    z = 0.
    dcur = 0. 
    z(1) = Zgrid(1)
    dcur = d0(j)
    dnext = 0. 
    masscur = 0.
    massnext = 0.
    rop = 0.
    
    do ii = 1,nf, 1
        massicur(ii) = pV(ii)*masspi(ii)*(dcur/dp)**sigma
        masscur = masscur + massicur(ii)
        rop =  rop + pV(ii)*roi(ii)
    enddo
    
    droa = (rop - row)*(dp/dcur)**(3.-sigma)
    if (Q10i(1).gt.1) then
        nu = 5.*10**(-10.)*exp(2250./(T(1)+273.15)) !viscosity
    endif
    if (mode.eq.0) then
        if (j.eq.1) then
            wp(1) = (rop - row)*g*(dp**(3.-sigma))*(dcur**(sigma-1.))/18./row/nu
            wp0(1) = wp(1)
        Recur = 0.
        else 
            Re = wp0(j-1)*d0(j-1)/nu
            Recur = Re
            Cd = 24./Re + 6./(1+Re**0.5) + 0.4
            wp(1) = ((4*droa*g*dcur)/(3.*row*Cd))**0.5
            wp0(j) = wp(1)
        endif    
        Re =  wp(1)*dcur/nu 
        iRe = 0
        
        do while (abs(Recur - Re)/Recur.gt.0.0)   
            Recur = Re
            Cd = 24./Re + 6./(1+Re**0.5) + 0.4
            wp(1) = ((4*droa*g*dcur)/(3.*row*Cd))**0.5
            Re = wp(1)*dcur/nu
            iRe = iRe+1
        enddo
  
        Cd = 24./Re + 6./(1+Re**0.5) + 0.4
        
    elseif (mode.eq.1) then
        Cw = (rop - row)*g*(dp**(3.-sigma))/18./row/nu
        eta = (sigma-1.)
        wp(1) =Cw*dcur**eta 
    else
        wp(1) =Cw*dcur**eta 
    endif
    
        wp0(j) = wp(1)
    Spi(:) = 0.    

    i = 0
    call splint(Z_data1, T_data, d2Tdt, n_data1,z(1), T1)
    call splint(Z_data2, O2_data, d2O2dt, n_data2, z(1), O1)
    
    if (modecaco3.eq.1) then       
        call splint(Z_data3, CO3_data, d2CO3dt, n_data3, z(1), CO3z1)
        call splint(Z_data3, CO3sat_data, d2CO3satdt, n_data3, z(1), CO3sat1)
        SIG = CO3z1/CO3sat1
    else
        SIG = 2.
    endif
    
    do ii = 1, nf, 1
        call gamma_func(frac(ii), vartime(ii), ai(ii), bi(ii), Cri(ii),  Trefi(ii), Q10i(ii), K_O2i(ii), &
         SIG, teta, time, T1, O1, gamma_zi(ii))
        
        if ((massicur(ii)-dz*gamma_zi(ii)*massicur(ii)/wp(1)).gt.0) then
            dt = dz/wp(1)
        else
            dt = int(massicur(ii)/gamma_zi(ii)/massicur(ii)/10.)
        endif
    enddo
    
do ii = 1, nf, 1 
    counti(ii) = n+1
enddo
counttot = n+1

do ii = 1, nf, 1 
    flag(ii) = 1.
enddo
flagtot = 1.
flag4 = 0
tflag = 1
indexRe = 0
ii = 1

time_z(1) = time
do while ((z(i+1).le.H))
    i = i+1

    call splint(Z_data1, T_data, d2Tdt, n_data1,z(i), T1)
    call splint(Z_data2, O2_data, d2O2dt, n_data2, z(i), O1)
    
    
    if (modecaco3.eq.1) then       
        call splint(Z_data3, CO3_data, d2CO3dt, n_data3, z(i), CO3z1)
        call splint(Z_data3, CO3sat_data, d2CO3satdt, n_data3, z(i), CO3sat1)

        SIG = CO3z1/CO3sat1
    else
        SIG = 2.
    endif
    V = 0.
    rop = 0.
    do jj = 1, nf, 1
        call gamma_func(frac(jj), vartime(jj), ai(jj), bi(jj), Cri(jj),  Trefi(jj), Q10i(jj), K_O2i(jj), & 
         SIG, teta, time, T1, O1, gamma_zi(jj))
       
        k1(jj) = -gamma_zi(jj)*massicur(jj)
        Vi(jj) = massicur(jj)/roi(jj)
        V = V + Vi(jj)
        rop = rop + roi(jj)*Vi(jj)
    enddo
    rop = rop/V
    da = dcur
    m1 = wp(i) 
    
    call splint(Z_data1, T_data, d2Tdt, n_data1, z(i)+dt*m1*0.5, T2)
    call splint(Z_data2, O2_data, d2O2dt, n_data2, z(i)+dt*m1*0.5, O2)
    
    if (modecaco3.eq.1) then               
        call splint(Z_data3, CO3_data, d2CO3dt, n_data3, z(i)+dt*m1*0.5, CO3z2)
        call splint(Z_data3, CO3sat_data, d2CO3satdt, n_data3, z(i)+dt*m1*0.5, CO3sat2)
        SIG = CO3z2/CO3sat2
        
    else
        SIG = 2.
    endif

    V = 0.
    rop = 0.
    ma = 0.
    do jj = 1, nf, 1
        call gamma_func(frac(jj), vartime(jj), ai(jj), bi(jj), Cri(jj), Trefi(jj), Q10i(jj), K_O2i(jj), SIG, & 
        teta, time+dt*0.5, T2, O2, gamma2(jj))
        
        k2(jj) = -gamma2(jj)*(massicur(jj)+dt*k1(jj)*0.5)
        
        if (flag(jj).gt.0) then            
            mai(jj) = (massicur(jj)+dt*k1(jj)*0.5)
            Vi(jj) = (massicur(jj)+dt*k1(jj)*0.5)/roi(jj)
        else
            Vi(jj) = 0.
        endif
       
        V = V + Vi(jj)
        rop = rop + roi(jj)*Vi(jj)
        ma = ma + mai(jj)
    enddo
    
    rop = rop/V
    da =  (ma/massp)**(1/sigma)*dp 
    droa = (rop - row)*(dp/da)**(3.-sigma)
    if (da.eq.0) then
        m2 = 0.
    else
        if (mode.eq.0) then
            m2 = ((4*droa*g*da)/(3.*row*Cd))**0.5  
        else
            m2 = Cw*da**eta
        endif
    endif
    call splint(Z_data1, T_data, d2Tdt, n_data1, z(i)+dt*m2*0.5, T3)
    call splint(Z_data2, O2_data, d2O2dt, n_data2, z(i)+dt*m2*0.5, O3)
      
    if (modecaco3.eq.1) then   
        call splint(Z_data3, CO3_data, d2CO3dt, n_data3, z(i)+dt*m2*0.5, CO3z3)
        call splint(Z_data3, CO3sat_data, d2CO3satdt, n_data3, z(i)+dt*m2*0.5, CO3sat3)

        SIG = CO3z3/CO3sat3
        
    else
        SIG = 2.
    endif
!            
    V = 0.
    rop = 0.
    ma = 0.
    do jj = 1, nf, 1
        call gamma_func(frac(jj), vartime(jj), ai(jj), bi(jj), Cri(jj),  Trefi(jj), Q10i(jj), K_O2i(jj), SIG, &
        teta, time+dt*0.5, T3, O3, gamma3(jj))      
        
        k3(jj) = -gamma3(jj)*(massicur(jj)+dt*k2(jj)*0.5)
    
        if (flag(jj).gt.0) then
            mai(jj) = (massicur(jj)+dt*k2(jj)*0.5)
            Vi(jj) = (massicur(jj)+dt*k2(jj)*0.5)/roi(jj)
        else
            Vi(jj) = 0.
        endif
        
        V = V + Vi(jj)
        rop = rop + roi(jj)*Vi(jj)
        ma = ma + mai(jj)
    enddo
    
    rop = rop/V
    da =  (ma/massp)**(1/sigma)*dp 
    droa = (rop - row)*(dp/da)**(3.-sigma)
    
    if (da.eq.0) then
        m3 = 0.
    else
        if (mode.eq.0) then
            m3 = ((4*droa*g*da)/(3.*row*Cd))**0.5  
        else
            m3 = Cw*da**eta
        endif 
    endif
    
    call splint(Z_data1, T_data, d2Tdt, n_data1, z(i)+dt*m3, T4)
    call splint(Z_data2, O2_data, d2O2dt, n_data2, z(i)+dt*m3, O4)
    
     
    if (modecaco3.eq.1) then 
        call splint(Z_data3, CO3_data, d2CO3dt, n_data3, z(i)+dt*m3, CO3z4)
        call splint(Z_data3, CO3sat_data, d2CO3satdt, n_data3, z(i)+dt*m3, CO3sat4)
        SIG = CO3z4/CO3sat4
    else
        SIG = 2.
    endif
  
    
    V = 0.
    rop = 0.
    ma = 0.
    do jj = 1, nf, 1
        call gamma_func(frac(jj), vartime(jj), ai(jj), bi(jj), Cri(jj),  Trefi(jj), Q10i(jj), K_O2i(jj), SIG, & 
        teta, time+dt, T4, O4, gamma4(jj))      
     
        k4(jj) = -gamma4(jj)*(massicur(jj)+dt*k3(jj))
        if (flag(jj).gt.0) then
            mai(jj) = (massicur(jj)+dt*k3(jj))
            Vi(jj) = (massicur(jj)+dt*k3(jj))/roi(jj)
        else
            Vi(jj) = 0.
        endif
        
        V = V + Vi(jj)
        rop = rop + roi(jj)*Vi(jj)
        ma = ma + mai(jj)
    enddo
    
    rop = rop/V
    da =  (ma/massp)**(1/sigma)*dp 
    droa = (rop - row)*(dp/da)**(3.-sigma)

    if (da.eq.0) then
        m4 = 0.
    else
        if (mode.eq.0) then
            m4 = ((4*droa*g*da)/(3.*row*Cd))**0.5  
        else
            m4 = Cw*da**eta
        endif 
    endif
    
    V = 0. 
    rop = 0.
    massnext = 0. 
    do jj = 1, nf, 1
        if (flag(jj).gt.0) then
            massinext(jj) = massicur(jj) + dt*(k1(jj) + 2.*k2(jj) + 2.*k3(jj) + k4(jj))/6.
        else
            massinext(jj) = 0.
        endif
    
        if (massinext(jj).lt.mlimi(jj).and.flag(jj).ne.0.) then
            flag(jj) = 0.
            massinext(jj) = 0.
            counti(jj) = i
        endif
        Vi(jj) = massinext(jj)/roi(jj)
        V = V + Vi(jj)
        rop = rop + roi(jj)*Vi(jj)
        massnext = massnext + massinext(jj)
    enddo
  
    rop = rop/V
    dnext = (massnext/massp)**(1/sigma)*dp
    droa = (rop - row)*(dp/dnext)**(3.-sigma)
    time = time + dt
    time_z(i+1) = time
    
    if (dnext.lt.dlim) then
        flagtot = 0.
        dnext = 0.
        counttot = i+1
        exit
    endif

    z(i+1) = z(i) + dt*(m1 + 2.*m2 + 2.*m3 + m4)/6.
    

    call splint(Z_data1, T_data, d2Tdt, n_data1,z(i+1), T1)
    call splint(Z_data2, O2_data, d2O2dt, n_data2, z(i+1), O1)
    
     
    if (modecaco3.eq.1) then
        call splint(Z_data3, CO3_data, d2CO3dt, n_data3, z(i+1), CO3z1)
        call splint(Z_data3, CO3sat_data, d2CO3satdt, n_data3, z(i+1), CO3sat1)
        SIG = CO3z1/CO3sat1
    else
        SIG = 2.
    endif
    

    do jj = 1, nf, 1
        call gamma_func(frac(jj), vartime(jj), ai(jj), bi(jj), Cri(jj),  Trefi(jj), Q10i(jj), K_O2i(jj), SIG, & 
        teta, time, T4, O4, gamma_zi(jj))   
         
    enddo
    
        
    if (mode.eq.0) then
        Recur = Re
          wp(i+1) =((4*droa*g*dnext)/(3.*row*Cd))**0.5 

        call splint(Z_data1, T_data, d2Tdt, n_data1, z(i+1), Tz)
        
        if (Q10i(1).gt.1) then
            nu = 5.*10**(-10.)*exp(2250./(Tz+273.15))
        endif
        Re = wp(i+1)*dnext/nu
        iRe = 0
        
        do while (abs(Recur - Re)/Recur.gt.0.0)   
            Recur = Re
            Cd = 24./Re + 6./(1+Re**0.5) + 0.4
            wp(i+1) = ((4*droa*g*dnext)/(3.*row*Cd))**0.5
            Re = wp(i+1)*dnext/nu
            iRe = iRe+1
        enddo
            
        Cd = 24./Re + 6./(1+Re**0.5) + 0.4  
    else
        wp(i+1) = Cw*dnext**eta
    endif
      
    
    dwp(i+1) = (wp(i+1)-wp(i))/(z(i+1)-z(i))
    if (ABS(z(i+1)-z(i)).lt.0.01*dz) then
        flagtot = 0.
        z(i+1) = 0. 
        wp(i+1) = 0. 
        dnext = 0.
        counttot = i
        exit
    endif

    do jj = 1, nf, 1
        if ((massinext(jj)-dz*gamma_zi(jj)*massinext(jj)/wp(i+1)).le.0) then
            tflag = 0
        endif
    enddo
    
    if (tflag.ne.0) then
        dt = dz/wp(i+1)
    endif
    
    do jj = 1, nf, 1
        massicur(jj) = massinext(jj)
    enddo
    
    masscur = massnext
    dcur = dnext
enddo    

if (ieee_is_nan(z(i+1)).or.z(i+1).eq.0) then
    m = i
else
    m = i+1
endif

dwp(1) =(wp(2)-wp(1))/(z(2)-z(1))
time = 0 

if (z(m).gt.Zgrid(n+1)) then
    counttot = n+1
else
    do ii = 1, n+1, 1
        if (Zgrid(ii).gt.z(m)) then
            counttot  = ii-1
            exit
        endif
    enddo 
endif

do jj = 1, nf, 1
    if (flag(jj).eq.1) then
        counti(jj) = counttot
    else
        if (counti(jj).gt.m) then
            counti(jj) = counttot
        else
            do ii = 1, n+1, 1
                if (Zgrid(ii).gt.z(counti(jj))) then
                    counti(jj)  = ii-1
                    exit
                endif
            enddo 
        endif 
    endif
enddo

if (m.gt.1) then 
    call spline(z(:), wp(:), m, null, null,d2wpdt(:))
    call spline(z(:), time_z(:), m, null, null, d2timedt(:))
endif


do i = 1, counttot, 1

    if (m.eq.1) then
        wp_interp(1) = wp(i)
    else
        call splint(z(:), wp(:), d2wpdt(:), m, Zgrid(i), wp_interp(i))
    endif
    
    if (Zgrid(i).gt.z(m)) then
        exit
    endif
enddo

do k = 2, counttot
    dwp_interp(k) = (wp_interp(k) - wp_interp(k-1))/dz
enddo
    dwp_interp(1) = (wp_interp(2) - wp_interp(1))/dz

if (counttot.gt.1) then
    call spline(Zgrid(:), dwp_interp(:), counttot, null, null,d3wpdt(:))
else
    d3wpdt = 0.
endif


    
do jj = 1,nf, 1

   
    Spi = 0.
    Spi(1) = (pi/6.)*roi(jj)*pV(jj)*dp**(3.-sigma)*d0(j)**(sigma-epsilon)
    
    if (j.eq.1.or.j.eq.ni+1) then
        Total_Spi(jj, 1) = Total_Spi(jj, 1) + Spi(1)
        Total_Fdi(jj, 1) = Total_Fdi(jj, 1) + Spi(1)*wp_interp(1)
    else 
        if (mod(j,2).eq.0) then
            Total_Spi(jj, 1) = Total_Spi(jj, 1) + 4*Spi(1)
            Total_Fdi(jj, 1) = Total_Fdi(jj, 1) + 4*Spi(1)*wp_interp(1)
        else
            Total_Spi(jj, 1) = Total_Spi(jj, 1) + 2*Spi(1)
            Total_Fdi(jj, 1) = Total_Fdi(jj, 1) + 2*Spi(1)*wp_interp(1)
        endif
    endif
    
    
 do i = 1, counttot-1, 1

    call splint(z, wp(:), d2wpdt, m, Zgrid(i) + dz/2., wp2)
    call splint(Zgrid, dwp_interp, d3wpdt, counttot, Zgrid(i) + dz/2., dwp2)
    call splint(z(:), time_z(:), d2timedt(:), m, Zgrid(i), timez)
    
    if (modecaco3.eq.1) then
        SIG = CO3z(i)/CO3sat(i)
    else
        SIG = 2.
    endif
    
    call gamma_func(frac(jj), vartime(jj), ai(jj), bi(jj), Cri(jj),  Trefi(jj), Q10i(jj), K_O2i(jj), SIG, &
    teta, timez, T(i), O2_conc(i), gammai)

  
    k1i = -(dwp_interp(i)+gammai)*Spi(i)/wp_interp(i)
    
    
    call splint(Z_data1, T_data, d2Tdt, n_data1,Zgrid(i) + dz/2., T3)
    call splint(Z_data2, O2_data, d2O2dt, n_data2, Zgrid(i) + dz/2., O3)
    
    
    if (modecaco3.eq.1) then
        call splint(Z_data3, CO3_data, d2CO3dt, n_data3, Zgrid(i) + dz/2., CO3z3)
        call splint(Z_data3, CO3sat_data, d2CO3satdt, n_data3, Zgrid(i) + dz/2., CO3sat3)
        SIG = CO3z3/CO3sat3
    else
        SIG = 2.
    endif
!                
    
    call splint(z(:), time_z(:), d2timedt(:), m, Zgrid(i)+ dz/2., timez)
    call gamma_func(frac(jj), vartime(jj), ai(jj), bi(jj), Cri(jj),  Trefi(jj), Q10i(jj), K_O2i(jj), SIG, &
     teta, timez, T3, O3, gammai)
    

    k2i = -(dwp2+gammai)*(Spi(i) + dz*k1i/2.)/wp2
    k3i = -(dwp2+gammai)*(Spi(i) + dz*k2i/2.)/wp2
    
    
    call splint(z(:), time_z(:), d2timedt(:), m, Zgrid(i)+dz, timez)
    
    if (modecaco3.eq.1) then
        SIG = CO3z(i+1)/CO3sat(i+1)
    else
        SIG = 2.
    endif
    
    call gamma_func(frac(jj), vartime(jj), ai(jj), bi(jj), Cri(jj),  Trefi(jj), Q10i(jj), K_O2i(jj), SIG, teta, & 
    timez, T(i+1), O2_conc(i+1), gammai)
    k4i = -(dwp_interp(i+1)+gammai)*(Spi(i) + dz*k3i)/wp_interp(i+1)
    
    if (i.le.counti(jj)) then
        Spi(i+1)= Spi(i)+dz*(k1i+2.*k2i+2.*k3i+k4i)/6.
        if (Spi(i+1).lt.0.) then
            Spi(i+1)= 0
            counti(jj) = i
        endif
    else
        Spi(i+1)= 0
    endif
!            

    if (j.eq.1.or.j.eq.ni+1) then
            Total_Spi(jj, i+1) = Total_Spi(jj, i+1) + Spi(i+1)
            Total_Fdi(jj, i+1) = Total_Fdi(jj, i+1) + Spi(i+1)*wp_interp(i+1)
    else 
        if (mod(j,2).eq.0) then
            Total_Spi(jj, i+1) = Total_Spi(jj, i+1) + 4*Spi(i+1)
            Total_Fdi(jj, i+1) = Total_Fdi(jj, i+1) + 4*Spi(i+1)*wp_interp(i+1)
        else
            Total_Spi(jj, i+1) = Total_Spi(jj, i+1) + 2*Spi(i+1)
            Total_Fdi(jj, i+1) = Total_Fdi(jj, i+1) + 2*Spi(i+1)*wp_interp(i+1)
        endif 
    endif

enddo
             
enddo     
 
enddo

do jj = 1, nf, 1     
    do i = 1, n+1, 1  
        Total_Spi(jj, i) = Total_Spi(jj, i)*dd0/3.
        Total_Fdi(jj, i) = Total_Fdi(jj, i)*dd0/3.
    enddo
enddo
            
    do i = 1, n+1, 1 
        Total_Sp(i) = 0.
        Total_Fd(i) = 0.
        
        do jj = 1, nf, 1  
            Total_Sp(i) = Total_Sp(i) + Total_Spi(jj, i)
            Total_Fd(i) = Total_Fd(i) + Total_Fdi(jj, i)
        enddo
    enddo
    

 if (datamode.eq.3) then
    M0xCm = totflux/Total_Fd(1) 
 elseif (datamode.eq.2) then
    M0xCm = totconc/Total_Sp(1)
 elseif (datamode.eq.0.) then
     M0xCm = Sp_measur/Total_Sp(1)
 elseif (datamode.eq.1) then
     M0xCm = Fd_measur/Total_Fd(1)
 endif
        
do i = 1, n+1, 1 
    Total_Sp(i) = Total_Sp(i)*M0xCm
    Total_Fd(i) = Total_Fd(i)*M0xCm
enddo
    
do jj = 1, nf, 1   
    do i = 1, n+1, 1  
        Total_Spi(jj, i) = Total_Spi(jj, i)*M0xCm
        Total_Fdi(jj, i) = Total_Fdi(jj, i)*M0xCm
    enddo
enddo

    do i = 1, n+1, 1
        Sp_norm(i) = Total_Sp(i)/Total_Sp(1)
        Fd_norm(i) = Total_Fd(i)/Total_Fd(1)
        
        do jj = 1, nf, 1  
        Spi_norm(jj, i) = Total_Spi(jj, i)/Total_Spi(jj, 1)
        Fdi_norm(jj, i) = Total_Fdi(jj, i)/Total_Fdi(jj, 1)
        enddo
    enddo   
   
    
    do i = 1, n+1, 1
        Zgrid(i) = Zgrid(i)-Z_measur
    enddo   
     
    if (vartime(1).eq.1) then
        
        do jj = 1, nf, 1
            write(nfrac, '(I0)') jj
            call write_arr(Zgrid(:),Total_Spi(jj, :),n+1,path,'Sp'//trim(nfrac)//'(z)_',7,1)
            call write_arr(Zgrid(:),Total_Fdi(jj, :),n+1,path,'Fd'//trim(nfrac)//'(z)_',7,1)
            call write_arr(Zgrid(:),Spi_norm(jj,:),n+1,path,'Sp'//trim(nfrac)//'(z)_norm_',12,1)
            call write_arr(Zgrid(:),Fdi_norm(jj, :),n+1,path,'Fd'//trim(nfrac)//'(z)_norm_',12,1)
        enddo    
            call write_arr(Zgrid(:),Total_Sp(:),n+1,path,'Sp(z)_',6,1)
            call write_arr(Zgrid(:),Total_Fd(:),n+1,path,'Fd(z)_',6,1)
            call write_arr(Zgrid(:),Sp_norm(:),n+1,path,'Sp(z)_norm_',11,1)
            call write_arr(Zgrid(:),Fd_norm(:),n+1,path,'Fd(z)_norm_',11,1)
            
    else
!               
        do jj = 1, nf, 1
            write(nfrac, '(I0)') jj
            call write_arr(Zgrid(:),Total_Spi(jj, :),n+1,path,'Sp'//trim(nfrac)//'(z)_',7,0)
            call write_arr(Zgrid(:),Total_Fdi(jj, :),n+1,path,'Fd'//trim(nfrac)//'(z)_',7,0)
            call write_arr(Zgrid(:),Spi_norm(jj, :),n+1,path,'Sp'//trim(nfrac)//'(z)_norm_',12,0)
            call write_arr(Zgrid(:),Fdi_norm(jj, :),n+1,path,'Fd'//trim(nfrac)//'(z)_norm_',12,0)
        enddo     
        
        call write_arr(Zgrid(:),Total_Sp(:),n+1,path,'Sp(z)_',6,0)
        call write_arr(Zgrid(:),Total_Fd(:),n+1,path,'Fd(z)_',6,0)
        call write_arr(Zgrid(:),Sp_norm(:),n+1,path,'Sp(z)_norm_',11,0)
        call write_arr(Zgrid(:),Fd_norm(:),n+1,path,'Fd(z)_norm_',11,0)
    endif

    print *, "files written, algorithm complete"
    
    
    deallocate(indexRe)
    deallocate(gamma_zi)
    deallocate(Spi, SIGz)
    deallocate(CO3z, CO3sat, CO3_data, CO3sat_data)
    
    deallocate(Zgrid, Zgrid1, wp_interp, dwp_interp)
    deallocate(Total_Sp, Total_Fd)
    deallocate(Total_Spi, Total_Fdi)
    deallocate(O2_conc, T, d2Tdt, O2_data)
    deallocate(d2O2dt, d2wpdt)
    deallocate(d2CO3dt, d2CO3satdt)
    deallocate(d3wpdt, T_data)   
    deallocate(z,wp, wp0, dwp, Sp_norm)
    deallocate(Fd_norm, Z_data1, Z_data2, Z_data3)    
    deallocate(d0)
    
    deallocate(fluxi, k1, k2, k3, k4)
    deallocate(pM, pV, masspi, mai)
    deallocate(mlimi, roi, Vi)
    deallocate(ai, bi, Cri,  Trefi, Q10i, K_O2i)
    deallocate(gamma1, gamma2, gamma3, gamma4)
    deallocate(counti, vartime, flag, flux, conc)
    deallocate(massicur, massinext)
      



    end program SABRES



    subroutine gamma_func(frac, vartime, a, b, Cr, Tref, Q10, K_O2, SIG, teta, time, T, O2_conc, gamma_z)
        real (kind = 4):: time, gamma_z, T, O2_conc 
        real (kind = 4):: a, b, Cr, Tref, Q10, Cw, K_O2, sigma, eta, teta, SIG 
        character(len = 100):: frac
        
        integer n_data1,n_data2, vartime
        common /cm1/ Cw, sigma, eta, n_data1, n_data2
        
        if (vartime.eq.0) then
            gamma_z = Cr
        else
            gamma_z = b/(a + time)
        endif
               
        gamma_z = gamma_z * (Q10**((T-Tref)/10.))
        if ((O2_conc.eq.0.).or.(K_O2.eq.0.)) then
            gamma_z = gamma_z
        else
            gamma_z = gamma_z * O2_conc/(K_O2 + O2_conc)
        endif
        
        if (trim(frac).eq."caco3") then
        if (SIG.lt.1.) then
            gamma_z = gamma_z*(1.-SIG)**teta
        else
            gamma_z = 0.
        endif
        endif
   
        
    end subroutine
    
    subroutine spline(x,y,n,yp1,ypn,y2)
        integer n,NMAX
        real(kind = 4)::x(n), yp1,ypn,y(n),y2(n)
        integer i,k
        real(kind = 4):: p,qn,sig,un,u(n)
        if (yp1.gt..99e30) then 
            y2(1)=0.
            u(1)=0.
        else 
            y2(1)=-0.5
            u(1)=(3./(x(2)-x(1)))*((y(2)-y(1))/(x(2)-x(1))-yp1)
        endif
        
        do i=2,n-1 
            sig=(x(i)-x(i-1))/(x(i+1)-x(i-1))
            p=sig*y2(i-1)+2.
            y2(i)=(sig-1.)/p
            u(i)=(6.*((y(i+1)-y(i))/(x(i+1)-x(i))-(y(i)-y(i-1))/(x(i)-x(i-1)))/(x(i+1)-x(i-1))-sig*u(i-1))/p
        enddo 
    
        if (ypn.gt..99e30) then
            qn=0.
            un=0.
        else 
            qn=0.5
            un=(3./(x(n)-x(n-1)))*(ypn-(y(n)-y(n-1))/(x(n)-x(n-1)))
        endif
        
        y2(n)=(un-qn*u(n-1))/(qn*y2(n-1)+1.)
        do k=n-1,1,-1 
            y2(k)=y2(k)*y2(k+1)+u(k)
        enddo 
    end

   SUBROUTINE splint(xa,ya,y2a,n,x,y)
    INTEGER n
    REAL(kind = 4):: x,y,xa(n),y2a(n),ya(n)
    INTEGER k,khi,klo
    REAL(kind = 4)::  a,b,h
    klo=1 
    khi=n
    1 if (khi-klo.gt.1)then
    k=(khi+klo)/2
    if(xa(k).gt.x)then
    khi=k
    else
    klo=k
    endif
    goto 1
    endif 
    h=xa(khi)-xa(klo)
    if (h.eq.0.) pause 
    a=(xa(khi)-x)/h 
    b=(x-xa(klo))/h
    y=a*ya(klo)+b*ya(khi)+((a**3-a)*y2a(klo)+(b**3-b)*y2a(khi))*(h**2)/6.

    return
    END
   
       
    subroutine write_arr(arr1,arr2,N,path,fname1,len,tlev)
    implicit none
    ! writes arr1 and arr2 as columns in file
    integer N,tlev,len
    real(kind = 4) arr1(N)
    real(kind = 4) arr2(N)
    character(len) fname1
    integer len1,curlen,i
    character*1000 fname, fname2, path
    character*10 str1,tstr
    
    str1= ''
    tstr = ''
    fname = ''
    len1=len_trim(fname1)
    fname(1:len1)=fname1(1:len1)
    curlen=len1
    write(str1,'(I10)')tlev
    tstr=ADJUSTL(str1)
    len1=len_trim(tstr)
    fname(curlen+1:curlen+len1)=tstr(1:len1)
    curlen=curlen+len1
    fname(curlen+1:curlen+4)='.dat'
    fname2 = trim(path)//trim(fname)    
    OPEN(2024,FILE=fname2)
    do i=1,N
    write(2024,*)arr1(i),arr2(i)
    end do
    !print *, "file is written ", fname2
    CLOSE(2024)
    end subroutine