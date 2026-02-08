clear all;
close all;
clc;

% Thermophysical properties of the solid phase (Al)
p.cp_s = 910;  %(J/kg.K)
p.k_s  = 211;  % (W/m.K)
p.rho_s  = 2698.72; %(kg/m^3)
p.alpha_s = p.k_s/(p.rho_s*p.cp_s);

% Thermophysical properties of the liquid phase (Al)
p.cp_l = 1042.4;  %(J/kg.K)
p.k_l  = 91;  % (W/m.K)
p.rho_l  = 2368; %(kg/m^3)
p.alpha_l = p.k_l/(p.rho_l*p.cp_l);

p.alpha_sl = p.alpha_s/p.alpha_l;
p.sigma_sl = 0.121; % (N/m) surface energy between solid and liquid
p.L_m = 383840; % (J/Kg) Latent heat of melting

% Thermophysical properties of the vapor phase (Al)
p.cp_v = 770.69;  %(J/kg.K)
p.k_v  = 115.739;  % (W/m.K)
p.rho_v  = 500; %(kg/m^3)
p.alpha_v = p.k_v/(p.rho_v*p.cp_v);

p.alpha_vl = p.alpha_v/p.alpha_l;
p.sigma_vl = 0.0; % (N/m) surface energy between vapor and liquid
p.L_v = 9462849.518; % (J/Kg) Latent heat of vaporization

p.R0 = 100e-9; %(m) Intial radius of the frozen sphere 

% Melting and vaporization temperatures
p.T_m  = 933.6; % (K)                  
p.T_v = 2767; % (K)
p.T_inf = 4000; % (K)
p.T_ref = p.T_m; % (K)
p.DeltaT = p.T_inf - p.T_ref; % (K)


% Non dimensional parameters for S-L Stefan condition
p.tau = p.R0^2/p.alpha_l; % time scale
p.rho_sl = p.rho_s/p.rho_l; % Density ratio SL
p.k_sl = p.k_s/p.k_l; % Conductivity ratio SL
p.beta_m = p.L_m/(p.cp_l*p.DeltaT); % Stefan number for melting 
p.gamma_m = (p.cp_l - p.cp_s)*p.DeltaT/p.L_m;
p.Gamma_m = 2*p.T_m*p.sigma_sl/(p.rho_s * p.L_m * p.R0 * p.DeltaT);
p.delta_m = p.R0^2/(p.L_m*p.tau^2); % K.E. melting


% Non dimensional parameters for V-L Stefan condition
p.rho_lv = p.rho_l/p.rho_v; % Density ratio LV
p.rho_sv = p.rho_s/p.rho_v; % Density ratio SV
p.k_vl = p.k_v/p.k_l; % Conductivity ratio VL
p.beta_v = p.L_v/(p.cp_l*p.DeltaT); % Stefan number for boiling 
p.gamma_v = (p.cp_v - p.cp_l)*p.DeltaT/p.L_v;
p.Gamma_v = 2*p.T_v*p.sigma_vl/(p.rho_l * p.L_v * p.R0 * p.DeltaT);
p.delta_v = p.R0^2/(p.L_v*p.tau^2); % K.E. boiling


% For finding outer radius
p.a = p.rho_lv - p.rho_sv;
p.b = p.rho_lv;

%Leading order interface temperature in non dimensional form
p.TI_m = (p.T_m - p.T_ref)/p.DeltaT - p.Gamma_m;
p.TI_v = (p.T_v - p.T_ref)/p.DeltaT - p.Gamma_v;

% Non dimensional ambient temperature
p.T_a =  (p.T_inf - p.T_ref)/p.DeltaT; % (= 1) by definition

% Initialize the simulation with non dimensional values
p.start_time = 1e-3;
C = small_time_solution_three_phase(p,p.start_time);
R10 = 1 - C(1)*p.start_time;  % Initial SL interface
P = C(1);
V10 = -C(1); % Initial SL interface speed
R20 = 1 - C(2)*p.start_time; % Initial LV interface
Q = C(2);
V20 = -C(2); % Initial LV interface speed
Rb0_small = 1.0 - (p.a*C(1) + (1-p.b)*C(2))*p.start_time
Rb0 = (p.a*(R10^3 - 1) - p.b*(R20^3 - 1) + R20^3)^(1/3)
init_vap_thickness = Rb0 - R20;
init_liq_thickness = R20 - R10;
N_cells = 20; % Number of cells in the initial interface thickness
p.dr = min(abs(init_vap_thickness),init_liq_thickness)/N_cells;

%Simulation settings for dt and dr
p.R_max = (p.rho_sv)^(1/3); % Maximum expansion radius if all of the solid is evaporated
p.Nr = ceil(p.R_max/p.dr)+1;
p.end_time = 5;


% Coordinates of cell center
p.r = [];
for i = 1:p.Nr
      p.r = [p.r,(i - 0.5)*p.dr];
end

Umax_liquid = -1e30;
Umax_vapor = -1e30;
% Define velocity field and initialize it analytically 
u = zeros(p.Nr, 3);
for i = 1:p.Nr
    if (p.r(i) < R10)
        u(i,2) = 0.0; 
        u(i,1) = u(i,2);
    elseif (p.r(i) > R10 && p.r(i) < R20)  
        u(i,2) = (1-p.rho_sl)*(R10/p.r(i))^2*V10; % correct
        u(i,1) = u(i,2);
        Umax_liquid = max(Umax_liquid,u(i,2));
    elseif (p.r(i) > R20)
        u(i,2) = (p.rho_lv - p.rho_sv)*(R10/p.r(i))^2*V10 - (p.rho_lv - 1)*(R20/p.r(i))^2*V20; 
        u(i,1) = u(i,2); 
        Umax_vapor = max(Umax_vapor,u(i,2));
    elseif (p.r(i) == R10)  
        u(i,2) = V10;
        u(i,1) = u(i,2);
    else
        u(i,2) = V20;
        u(i,1) = u(i,2);

    end
end

p.cfl = 0.1;
p.dt = ((p.cfl * p.dr)/(max(Umax_vapor,Umax_liquid)));
time = p.start_time:p.dt:p.end_time;
nt = length(time);

% Define melt and outer front positions and initialize it 
% via small length and time scale analysis 
R1_pos = zeros(nt, 1);
R1_vel = zeros(nt, 1);
R2_pos = zeros(nt, 1);
R2_vel = zeros(nt, 1);
Rb_pos = zeros(nt, 1);
R1_pos(1) = R10;
R1_vel(1) = V10;
R2_pos(1) = R20;
R2_vel(1) = V20;
Rb_pos(1) = Rb0;

% Define temperature vector and initialize it analytically
% via small length and time scale analysis. 
T = zeros(p.Nr, 3);
for i = 1:p.Nr
    if (p.r(i) < R10)
        T(i,2) = p.TI_m; 
        T(i,1) = T(i,2);
    elseif (p.r(i) >= R10 && p.r(i) < R20)  
        T(i,2) = (p.TI_v - p.TI_m)*(p.r(i) - R20)/(R20 - R10) +  p.TI_v;
        T(i,1) = T(i,2);
    elseif (p.r(i) >= R20 && p.r(i) <= Rb0)
        T(i,2) = (p.T_a - p.TI_v)*(R20 - p.r(i))/(p.a - p.b + p.b*R20 -p.a*R10) + p.TI_v;
         T(i,1) = T(i,2);
    else    
        T(i,2) = p.T_a;
        T(i,1) = T(i,2);
    end
end


%Temperature and velocity at n+1/2. These vectors are only used 
% for calculating CUI limiter.
T_star = zeros(p.Nr+2,1);
u_star = zeros(p.Nr+2,1);

Tu = [];
Tc = [];
Td = [];

dofs = zeros(nt,1);
dofs(1) = p.Nr;

% Set save interval. 
save_stride = round(20 * N_cells / 10); 
k = 0;
    
% Save initial data
k = k + 1;
T_save.nd_time(k) = time(1);
T_save.d_time(k) = time(1)*p.tau;
T_save.dofs(k) = dofs(1);
T_save.nd_Temp(:,k) = T(:,2);
T_save.d_Temp(:,k) = p.T_ref + p.DeltaT*T(:,2);
T_save.R1_vel(k) = R1_vel(1);
T_save.R2_vel(k) = R2_vel(1);
T_save.R1(k) = R1_pos(1);
T_save.R2(k) = R2_pos(1);
T_save.Rb(k) = Rb_pos(1);


mass(1) = 4/3*pi*(R10^3*p.rho_s + p.rho_l*(R20^3 - R10^3) + p.rho_v*(Rb0^3 - R20^3));
T_save.mass(k) = mass(1);

next_save_idx = 1 + save_stride; 

for t = 2:nt
    
    sim_time = time(t)

    %
    % ------|---------|--------|--------- 
    %    S  R1   L    R2   V   Rb  p.Ta
    
    % Estimate the melt and boiling front and outer boundary positions at new time.
    R1 = R1_pos(t-1) + R1_vel(t-1) * p.dt;
    R2 = R2_pos(t-1) + R2_vel(t-1) * p.dt;
    Rb = (p.a*(R1^3 - 1) - p.b*(R2^3 - 1) + R2^3)^(1/3);
    
    R1_pos(t) = R1;
    R2_pos(t) = R2;
    Rb_pos(t) = Rb;

    % Index of the exterior point outside Rb(t)
    idx_ext = find(p.r >= Rb, 1);

    % Forcing point boundary (in vapor phase)
    idx_vap_bdry = idx_ext - 1; 

    % Index of the forcing point in the vapor side near R2(t)
    idx_vap_boil = find(p.r >= R2, 1);

    % Index of the forcing point in the liquid side near R2(t)
    idx_liq_boil = idx_vap_boil - 1; 

    % Index of the forcing point in the liquid side near R1(t)
    idx_liq_melt = find(p.r >= R1, 1);

    % Index of the forcing point in the solid side near R1(t)
    idx_sol_melt = idx_liq_melt - 1; 

    % Total number of unknows
    Np = idx_vap_bdry;
    dofs(t) = Np;
 
    %A = zeros(Np, Np);
    b = zeros(Np,1);
    
    iA = zeros(3*Np,1); 
    jA = zeros(3*Np,1); 
    vA = zeros(3*Np,1); 
    nnz = 0;

 
    % Extrapolate temperature and velocity to midpoint level n+1/2
    T_star(1:p.Nr,1) = 1.5*T(:,2) - 0.5*T(:,1); 
    u_star(1:p.Nr,1) = 1.5*u(:,2) - 0.5*u(:,1); 
    T_star(p.Nr+1,1) = p.T_a;
    T_star(p.Nr+2,1) = p.T_a;
    u_star(p.Nr+1,1) = u_star(p.Nr,1); 
    u_star(p.Nr+2,1) = u_star(p.Nr,1); 

    % Phase A: solid 
    for i = 1:idx_sol_melt
        
        if (i > 1 && i < idx_sol_melt)
            r = (i - 0.5)*p.dr;
            rplus = i*p.dr;
            rminus = (i-1)*p.dr;

            %A(i,i) 
            Aii = 1/p.dt + 0.5*(p.alpha_sl/(r^2*p.dr^2))*(rplus^2 + rminus^2);
            %A(i,i-1) 
            Aiim1 = -0.5*(p.alpha_sl/(r^2*p.dr^2))*rminus^2;
            %A(i,i+1) 
            Aiip1 = -0.5*(p.alpha_sl/(r^2*p.dr^2))*rplus^2;
            b(i,1) = T(i,2)/p.dt + 0.5*(p.alpha_sl/(r^2*p.dr^2))*(rplus^2*(T(i+1,2)-T(i,2)) - rminus^2*(T(i,2)-T(i-1,2)));
            
            nnz = nnz+1;
            iA(nnz) = i; jA(nnz) = i; vA(nnz) = Aii;
            
            nnz = nnz+1;
            iA(nnz) = i; jA(nnz) = i-1; vA(nnz) = Aiim1;

            nnz = nnz+1;
            iA(nnz) = i; jA(nnz) = i+1; vA(nnz) = Aiip1;

        elseif (i == 1)

            r = (i - 0.5)*p.dr;
            rplus = i*p.dr;
            %A(i,i) 
            Aii = 1/p.dt + 0.5*(p.alpha_sl/(r^2*p.dr^2))*(rplus^2);
            %A(i,i+1) 
            Aiip1 = -0.5*(p.alpha_sl/(r^2*p.dr^2))*rplus^2;
            b(i,1) = T(i,2)/p.dt + 0.5*(p.alpha_sl/(r^2*p.dr^2))*(rplus^2*(T(i+1,2) - T(i,2)));
       
            nnz = nnz+1;
            iA(nnz) = i; jA(nnz) = i; vA(nnz) = Aii;
            
            nnz = nnz+1;
            iA(nnz) = i; jA(nnz) = i+1; vA(nnz) = Aiip1;

        elseif (i == idx_sol_melt)
              
            % Set saturation temp at the forcing point 
            s = R1;
            a1 = ((s - p.r(i-1))*(s - p.r(i-2)))/((p.r(i)-p.r(i-1))*(p.r(i)-p.r(i-2)));
            a2 = ((s - p.r(i))*(s - p.r(i-2)))/((p.r(i-1)-p.r(i))*(p.r(i-1)-p.r(i-2)));
            a3 = ((s - p.r(i))*(s - p.r(i-1)))/((p.r(i-2)-p.r(i))*(p.r(i-2)-p.r(i-1)));     
          
           %A(i, i)   
            Aii = a1;
            %A(i, i-1)
            Aiim1 = a2;
            %A(i, i-2) 
            Aiim2 = a3;
            
            b(i) =   (p.T_m - p.T_ref)/p.DeltaT - p.Gamma_m/s;

            nnz = nnz+1;
            iA(nnz) = i; jA(nnz) = i; vA(nnz) = Aii;
            
            nnz = nnz+1;
            iA(nnz) = i; jA(nnz) = i-1; vA(nnz) = Aiim1;

            nnz = nnz+1;
            iA(nnz) = i; jA(nnz) = i-2; vA(nnz) = Aiim2;

        end

    end

    % Phase B : Liquid 
    for i = idx_liq_melt:idx_liq_boil

        if (i > idx_liq_melt && i < idx_liq_boil)

            ur_face = 0.5*(u_star(i+1,1) + u_star(i,1));
            if (ur_face >= 0.0)
                Tu = T_star(i-1,1);
                Tc = T_star(i,1);
                Td = T_star(i+1,1);
            else
                Tu = T_star(i+2,1);
                Tc = T_star(i+1,1);
                Td = T_star(i,1);
            end    
            Tr = cui_scheme(Tc,Tu,Td);

            ul_face = 0.5*(u_star(i-1,1) + u_star(i,1));
            if (ul_face >= 0.0)
                Tu = T_star(i-2,1);
                Tc = T_star(i-1,1);
                Td = T_star(i,1);
            else
                Tu = T_star(i+1,1);
                Tc = T_star(i,1);
                Td = T_star(i-1,1);
            end    
            Tl = cui_scheme(Tc,Tu,Td);

            r = (i - 0.5)*p.dr;
            rplus = i*p.dr;
            rminus = (i-1)*p.dr;

            %A(i,i) 
            Aii = 1/p.dt + 0.5*(1.0/(r^2*p.dr^2))*(rplus^2 + rminus^2);
            %A(i,i-1) 
            Aiim1 = -0.5*(1.0/(r^2*p.dr^2))*rminus^2;
            %A(i,i+1) 
            Aiip1 = -0.5*(1.0/(r^2*p.dr^2))*rplus^2;
            b(i,1) = T(i,2)/p.dt + 0.5*(1.0/(r^2*p.dr^2))*(rplus^2*(T(i+1,2)-T(i,2)) - rminus^2*(T(i,2)-T(i-1,2))) ...
                - u_star(i,1)*(Tr - Tl)/p.dr;
            
            nnz = nnz+1;
            iA(nnz) = i; jA(nnz) = i; vA(nnz) = Aii;
            
            nnz = nnz+1;
            iA(nnz) = i; jA(nnz) = i-1; vA(nnz) = Aiim1;

            nnz = nnz+1;
            iA(nnz) = i; jA(nnz) = i+1; vA(nnz) = Aiip1;
        
        elseif (i == idx_liq_melt)

            % Set saturation temp at the forcing point 
            s = R1;
            b1 = ((s - p.r(i+1))*(s - p.r(i+2)))/((p.r(i)-p.r(i+1))*(p.r(i)-p.r(i+2)));
            b2 = ((s - p.r(i))*(s - p.r(i+2)))/((p.r(i+1)-p.r(i))*(p.r(i+1)-p.r(i+2)));
            b3 = ((s - p.r(i))*(s - p.r(i+1)))/((p.r(i+2)-p.r(i))*(p.r(i+2)-p.r(i+1)));
            
            %A(i, i)   
            Aii = b1;
            %A(i, i+1)
            Aiip1 = b2;
            %A(i, i+2)
            Aiip2 = b3;
    
            b(i) =  (p.T_m - p.T_ref)/p.DeltaT - p.Gamma_m/s;

            nnz = nnz+1;
            iA(nnz) = i; jA(nnz) = i; vA(nnz) = Aii;
            
            nnz = nnz+1;
            iA(nnz) = i; jA(nnz) = i+1; vA(nnz) = Aiip1;

            nnz = nnz+1;
            iA(nnz) = i; jA(nnz) = i+2; vA(nnz) = Aiip2;

        elseif (i == idx_liq_boil)
              
            % Set boiling temp at the forcing point near R2(t)
            
            s = R2;
            a1 = ((s - p.r(i-1))*(s - p.r(i-2)))/((p.r(i)-p.r(i-1))*(p.r(i)-p.r(i-2)));
            a2 = ((s - p.r(i))*(s - p.r(i-2)))/((p.r(i-1)-p.r(i))*(p.r(i-1)-p.r(i-2)));
            a3 = ((s - p.r(i))*(s - p.r(i-1)))/((p.r(i-2)-p.r(i))*(p.r(i-2)-p.r(i-1)));            
          
            %A(i, i)
            Aii = a1;
            %A(i, i-1)
            Aiim1 = a2;
            %A(i, i-2)
            Aiim2 = a3;
            
            b(i) = (p.T_v - p.T_ref)/p.DeltaT - p.Gamma_v/s;

            nnz = nnz+1;
            iA(nnz) = i; jA(nnz) = i; vA(nnz) = Aii;
            
            nnz = nnz+1;
            iA(nnz) = i; jA(nnz) = i-1; vA(nnz) = Aiim1;

            nnz = nnz+1;
            iA(nnz) = i; jA(nnz) = i-2; vA(nnz) = Aiim2;

        end    

    end

    % Phase C : Vapor 
    for i = idx_vap_boil:idx_vap_bdry

        if (i > idx_vap_boil && i < idx_vap_bdry)

            ur_face = 0.5*(u_star(i+1,1) + u_star(i,1));
            if (ur_face >= 0.0)
                Tu = T_star(i-1,1);
                Tc = T_star(i,1);
                Td = T_star(i+1,1);
            else
                Tu = T_star(i+2,1);
                Tc = T_star(i+1,1);
                Td = T_star(i,1);
            end    
            Tr = cui_scheme(Tc,Tu,Td);

            ul_face = 0.5*(u_star(i-1,1) + u_star(i,1));
            if (ul_face >= 0.0)
                Tu = T_star(i-2,1);
                Tc = T_star(i-1,1);
                Td = T_star(i,1);
            else
                Tu = T_star(i+1,1);
                Tc = T_star(i,1);
                Td = T_star(i-1,1);
            end    
            Tl = cui_scheme(Tc,Tu,Td);

            r = (i - 0.5)*p.dr;
            rplus = i*p.dr;
            rminus = (i-1)*p.dr;

            %A(i,i) 
            Aii = 1/p.dt + 0.5*(p.alpha_vl/(r^2*p.dr^2))*(rplus^2 + rminus^2);
            %A(i,i-1) 
            Aiim1 = -0.5*(p.alpha_vl/(r^2*p.dr^2))*rminus^2;
            %A(i,i+1) 
            Aiip1 = -0.5*(p.alpha_vl/(r^2*p.dr^2))*rplus^2;
            b(i,1) = T(i,2)/p.dt + 0.5*(p.alpha_vl/(r^2*p.dr^2))*(rplus^2*(T(i+1,2)-T(i,2)) - rminus^2*(T(i,2)-T(i-1,2))) ...
                - u_star(i,1)*(Tr - Tl)/p.dr;
            
            nnz = nnz+1;
            iA(nnz) = i; jA(nnz) = i; vA(nnz) = Aii;
            
            nnz = nnz+1;
            iA(nnz) = i; jA(nnz) = i-1; vA(nnz) = Aiim1;

            nnz = nnz+1;
            iA(nnz) = i; jA(nnz) = i+1; vA(nnz) = Aiip1;
        
        elseif (i == idx_vap_boil)

            % Set saturation temp at the forcing point 
            s = R2;
            b1 = ((s - p.r(i+1))*(s - p.r(i+2)))/((p.r(i)-p.r(i+1))*(p.r(i)-p.r(i+2)));
            b2 = ((s - p.r(i))*(s - p.r(i+2)))/((p.r(i+1)-p.r(i))*(p.r(i+1)-p.r(i+2)));
            b3 = ((s - p.r(i))*(s - p.r(i+1)))/((p.r(i+2)-p.r(i))*(p.r(i+2)-p.r(i+1)));
            
            %A(i, i)   
            Aii = b1;
            %A(i, i+1)
            Aiip1 = b2;
            %A(i, i+2)
            Aiip2 = b3;
    
            b(i) =  (p.T_v - p.T_ref)/p.DeltaT - p.Gamma_v/s;

            nnz = nnz+1;
            iA(nnz) = i; jA(nnz) = i; vA(nnz) = Aii;
            
            nnz = nnz+1;
            iA(nnz) = i; jA(nnz) = i+1; vA(nnz) = Aiip1;

            nnz = nnz+1;
            iA(nnz) = i; jA(nnz) = i+2; vA(nnz) = Aiip2;

        elseif (i == idx_vap_bdry)
              
            % Set ambient temp at the forcing point near Rb(t)
            
            s = Rb;
            a1 = ((s - p.r(i-1))*(s - p.r(i-2)))/((p.r(i)-p.r(i-1))*(p.r(i)-p.r(i-2)));
            a2 = ((s - p.r(i))*(s - p.r(i-2)))/((p.r(i-1)-p.r(i))*(p.r(i-1)-p.r(i-2)));
            a3 = ((s - p.r(i))*(s - p.r(i-1)))/((p.r(i-2)-p.r(i))*(p.r(i-2)-p.r(i-1)));
            
          
            %A(i, i)
            Aii = a1;
            %A(i, i-1)
            Aiim1 = a2;
            %A(i, i-2)
            Aiim2 = a3;
            
            b(i) = p.T_a;

            nnz = nnz+1;
            iA(nnz) = i; jA(nnz) = i; vA(nnz) = Aii;
            
            nnz = nnz+1;
            iA(nnz) = i; jA(nnz) = i-1; vA(nnz) = Aiim1;

            nnz = nnz+1;
            iA(nnz) = i; jA(nnz) = i-2; vA(nnz) = Aiim2;

        end    

    end

    % trim and assemble the sparse A matrix
    As = sparse(iA(1:nnz), jA(1:nnz), vA(1:nnz), Np, Np);

    % Solve the linear system. 
    x = As \ b; 
    T(1:Np,3) = x;  % n+1
    T(Np+1:end,3) = p.T_a;

   % % Compute dTdr at the melt front in the solid phase
   s = R1;
   r1 = p.r(idx_sol_melt)   - s;
   r2 = p.r(idx_sol_melt-1) - s;
   r3 = p.r(idx_sol_melt-2) - s;

   c = compute_c_coefs(r1, r2, r3); 
   dTdr_melt_sol = c(1)*T(idx_sol_melt,3) + c(2)*T(idx_sol_melt-1,3) + c(3)*T(idx_sol_melt-2,3);
   
   % Compute dTdr at the melt front in the liquid phase
   r1 = p.r(idx_liq_melt)     - s;
   r2 = p.r(idx_liq_melt + 1) - s;
   r3 = p.r(idx_liq_melt + 2) - s;

   c = compute_c_coefs(r1, r2, r3);
   dTdr_melt_liq = c(1)*T(idx_liq_melt,3) + c(2)*T(idx_liq_melt+1,3) + c(3)*T(idx_liq_melt+2,3);

   % Compute dTdr at the boiling front in the liquid phase
   s = R2;
   r1 = p.r(idx_liq_boil)   - s;
   r2 = p.r(idx_liq_boil-1) - s;
   r3 = p.r(idx_liq_boil-2) - s;

   c = compute_c_coefs(r1, r2, r3); 
   dTdr_boil_liq = c(1)*T(idx_liq_boil,3) + c(2)*T(idx_liq_boil-1,3) + c(3)*T(idx_liq_boil-2,3);

   % Compute dTdr at the boiling front in the vapor phase
   r1 = p.r(idx_vap_boil)     - s;
   r2 = p.r(idx_vap_boil + 1) - s;
   r3 = p.r(idx_vap_boil + 2) - s;

   c = compute_c_coefs(r1, r2, r3);
   dTdr_boil_vap = c(1)*T(idx_vap_boil,3) + c(2)*T(idx_vap_boil+1,3) + c(3)*T(idx_vap_boil+2,3);

   % Solve interface velocity by considering kinetic energy
   func = @(x) Full3PSphericalStefan(x,p,R1,R2, dTdr_melt_sol,dTdr_melt_liq,dTdr_boil_liq,dTdr_boil_vap);
   initialGuess = [R1_vel(t-1); R2_vel(t-1)]; 
 
   options = optimoptions('fsolve','Display','off');
   [C, fval] = fsolve(func,initialGuess, options);   

   V1 = C(1);
   V2 = C(2);
   R1_vel(t) = V1;
   R2_vel(t) = V2;

   %Update melt and boiling front and outer radius positions
   R1 = R1_pos(t-1) + R1_vel(t)*p.dt
   R2 = R2_pos(t-1) + R2_vel(t)*p.dt
   Rb = (p.a*(R1^3 - 1) - p.b*(R2^3 - 1) + R2^3)^(1/3)
   R1_pos(t) = R1;
   R2_pos(t) = R2;
   Rb_pos(t) = Rb;

  
   % Update velocity field
    for i = 1:p.Nr
        if (p.r(i) < R1)
            u(i,3) = 0.0; 
        elseif (p.r(i) > R1 && p.r(i) < R2)  
            u(i,3) = (1-p.rho_sl)*(R1/p.r(i))^2*V1; 
        elseif (p.r(i) > R2)
            u(i,3) = (p.rho_lv - p.rho_sv)*(R1/p.r(i))^2*V1 - (p.rho_lv - 1)*(R2/p.r(i))^2*V2; 
        elseif (p.r(i) == R1)  
            u(i,3) = V1;
        else
            u(i,3) = V2;
        end
    end

    % Shift temperatures for the next time level
    T(:,1) = T(:,2); %time at n-1
    T(:,2) = T(:,3); %time at n
    u(:,1) = u(:,2);
    u(:,2) = u(:,3);

    if t >= next_save_idx
        k = k + 1;
        T_save.nd_time(k) = time(t);
        T_save.d_time(k) = time(t)*p.tau;
        T_save.dofs(k) = dofs(t);
        T_save.nd_Temp(:,k) = T(:,3);
        T_save.d_Temp(:,k) = p.T_ref + p.DeltaT*T(:,3);
        T_save.R1_vel(k) = R1_vel(t);
        T_save.R2_vel(k) = R2_vel(t);
        T_save.R1(k) = R1_pos(t);
        T_save.R2(k) = R2_pos(t);
        T_save.Rb(k) = Rb_pos(t);
        T_save.mass(k) =  4/3*pi*(R1^3*p.rho_s + p.rho_l*(R2^3 - R1^3) + p.rho_v*(Rb^3 - R2^3));
        next_save_idx = next_save_idx + save_stride;
    end

   if (R1_pos(t) < 5*p.dr) % Break if liquid-solid interface gets too close to the solid 
       break
   end

end

%% saving the end timestep;
k = k + 1;
T_save.nd_time(k) = time(t);
T_save.d_time(k) = time(t)*p.tau;
T_save.dofs(k) = dofs(t);
T_save.nd_Temp(:,k) = T(:,3);
T_save.d_Temp(:,k) = p.T_ref + p.DeltaT*T(:,3);
T_save.R1_vel(k) = R1_vel(t);
T_save.R2_vel(k) = R2_vel(t);
T_save.R1(k) = R1_pos(t);
T_save.R2(k) = R2_pos(t);
T_save.Rb(k) = Rb_pos(t);
T_save.mass(k) =  4/3*pi*(R1^3*p.rho_s + p.rho_l*(R2^3 - R1^3) + p.rho_v*(Rb^3 - R2^3));

% Plot solid-liquid interface
figure(1); 
plot(T_save.nd_time,T_save.R1, 'LineWidth', 2);
xlabel("$\widehat{t}$", 'Interpreter', 'latex', 'FontSize', 24)
ylabel("$\widehat{R}_1$", 'Interpreter', 'latex', 'FontSize', 24)
title("Non-dimensional solid-liquid interface position", 'FontSize', 16)

% Plot liquid-vapor interface
figure(2);
plot(T_save.nd_time,T_save.R2, 'LineWidth', 2);
xlabel("$\widehat{t}$", 'Interpreter', 'latex', 'FontSize', 24)
ylabel("$\widehat{R}_2$", 'Interpreter', 'latex', 'FontSize', 24)
title("Non-dimensional liquid-vapor interface position", 'FontSize', 16)


% Plot outer free boundary
figure(3);
plot(T_save.nd_time,T_save.Rb, 'LineWidth', 2);
xlabel("$\widehat{t}$", 'Interpreter', 'latex', 'FontSize', 24)
ylabel("$\widehat{R}_b$", 'Interpreter', 'latex', 'FontSize', 24)
title("Non-dimensional boundary position", 'FontSize', 16)
 
% Plot interfaces
figure(4);
plot(T_save.nd_time,T_save.R1,'r');
hold on;
plot(T_save.nd_time,T_save.R2,'g');
hold on;
plot(T_save.nd_time,T_save.Rb,'b');
legend("$\widehat{R}_1$","$\widehat{R}_2$","$\widehat{R}_b$", 'Interpreter', 'latex', 'FontSize', 24)
xlabel("$\widehat{t}$", 'Interpreter', 'latex', 'FontSize', 24)
ylabel("$\widehat{R}$", 'Interpreter', 'latex', 'FontSize', 24)
title("Interface position", 'FontSize', 16)

% Plot interface velocities
figure(5);
plot(T_save.nd_time,T_save.R1_vel,'r');
hold on;
plot(T_save.nd_time,T_save.R2_vel,'g');
hold off;
legend("$\widehat{u}_1$","$\widehat{u}_2$", 'Interpreter', 'latex', 'FontSize', 24)
xlabel("$\widehat{t}$", 'Interpreter', 'latex', 'FontSize', 24)
ylabel("$\widehat{u}$", 'Interpreter', 'latex', 'FontSize', 24)
title("Non-dimensional front velocity position", 'FontSize', 16)

% Plot temperature distribution
figure(6);
plot(p.r,T(:,3),'r');
xlabel("$\widehat{r}$", 'Interpreter', 'latex', 'FontSize', 24)
ylabel("$\widehat{T}$", 'Interpreter', 'latex', 'FontSize', 24)
title("Non-dimensional temperature distribution", 'FontSize', 16)

% Save data
save(sprintf('3P_Stefan.mat'), ...
    'T_save', 'p', 'time','N_cells','-v7.3');

 %%
function [c] = compute_c_coefs(r1,r2,r3)

   coef_mat = [1     1     1;
               r1    r2    r3;
               r1^2  r2^2  r3^2];
   d = [0; 1; 0];
   c = coef_mat \ d;
end



