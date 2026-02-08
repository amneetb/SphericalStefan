close all; 
clear all; 
clc;

% Thermophysical properties of the solid
p.cp_s = 129;  %(J/kg.K)
p.k_s  = 317;  % (W/m.K)
p.rho_s  = 1.93e4; %(kg/m^3)
p.alpha_s = p.k_s/(p.rho_s*p.cp_s);


% Thermophysical properties of the liquid
p.cp_l = 163;  %(J/kg.K)
p.k_l  = 106;  % (W/m.K)
p.rho_l  = 1.73e3; %(kg/m^3)
p.alpha_l = p.k_l/(p.rho_l*p.cp_l);

p.alpha_r = p.alpha_s/p.alpha_l;
p.sigma = 0.27; % (N/m) surface energy between solid and liquid
p.L_m = 6.37e4; % Latent heat of melting

p.R0 = 100e-9; %(m) Intial radius of the frozen sphere 

% Initial, melting and end boundary temperatures
p.T_m  = 1337; % (K)                        

% Non dimensional parameters
p.R_rho = p.rho_s/ p.rho_l; % Density ratio
p.R_k = p.k_s/p.k_l; % Conductivity ratio
p.tau = p.R0^2/p.alpha_l; % time scale
p.beta = 100;  %Stefan number
p.DeltaT = p.L_m/(p.cp_l * p.beta);
p.T_inf  = p.T_m + p.DeltaT; %(K)
p.gamma = (p.cp_l - p.cp_s)*p.DeltaT/p.L_m;
p.Gamma = 2*p.T_m*p.sigma/(p.rho_s * p.L_m * p.R0 * p.DeltaT);
p.delta = p.R0^2/(p.L_m*p.tau^2); 

% Initialize the simulation with non dimensional values
p.start_time = 0.001;
c = small_time_solution(p,p.start_time);
s0 = 1 - c*p.start_time;
V0 = - c;
Rb0_small = 1.0 + (p.R_rho - 1)*c*p.start_time
Rb0 = (p.R_rho + (1-p.R_rho)*s0^3)^(1/3)
N_cells = 10; %Number of cells in the initial interface thickness
init_thickness = Rb0 - s0;
p.dr = init_thickness/N_cells;

   %---L ---- |

%Simulation settings for dt and dr
p.R_max = (p.R_rho)^(1/3); % maximum expansion radius if all of the solid is melted
p.Nr = ceil(p.R_max/p.dr)+1;
p.end_time = 5;

% Coordinates of cell center
p.r = [];
for i = 1:p.Nr
      p.r = [p.r,(i - 0.5)*p.dr];
end

Umax_liquid = 1e-30; 
% Define velocity field and initialize it analytically 
u = zeros(p.Nr, 3);
for i = 1:p.Nr
    if (p.r(i) < s0)
        u(i,2) = 0.0; 
        u(i,1) = u(i,2);
    elseif (p.r(i) > s0)  
        u(i,2) = (1-p.R_rho)*(s0/p.r(i))^2*V0; 
        u(i,1) = u(i,2);
        Umax_liquid = max(Umax_liquid,u(i,2));
    else 
        u(i,2) = V0;
        u(i,1) = u(i,2);
    end
end

% dt convection
p.cfl = 0.1;
p.dt = (p.cfl * p.dr)/Umax_liquid;
time = p.start_time:p.dt:p.end_time;
nt = length(time);

% Define melt and outer front positions and initialize it 
% via small length and time scale analysis 
melt_pos = zeros(nt, 1);
melt_vel = zeros(nt, 1);
Rb_pos = zeros(nt, 1);
melt_pos(1) = s0;
melt_vel(1) = V0;
Rb_pos(1) = Rb0;


% Define temperature vector and initialize it analytically
% via small length and time scale analysis. 
T = zeros(p.Nr, 3);
for i = 1:p.Nr
    if (p.r(i) < s0)
        T(i,2) = -p.Gamma; 
        T(i,1) = T(i,2);
    elseif (p.r(i) >= s0 && p.r(i) <= Rb0)  
        T(i,2) = ((1.0 +p.Gamma)/p.R_rho)*(1 - (1.0 - p.r(i))/(1.0 - s0))...
                 - p.Gamma;  
        T(i,1) = T(i,2);
    else 
        T(i,2) = 1.0;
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


save_stride = round(10 * N_cells / 5);
k = 0;

% Saving initial small time data
k = k + 1;
T_save.nd_time(k) = time(1);
T_save.d_time(k)  = time(1) * p.tau;
T_save.dofs(k)    = dofs(1);
T_save.s(k)       = melt_pos(1);
T_save.Rb(k)      = Rb_pos(1);
T_save.nd_Temp(:,k) = T(:,2);                    
T_save.d_Temp(:,k)  = p.T_m + p.DeltaT*T(:,2);
T_save.melt_vel (:,k) = melt_vel(1);
next_save_idx = 1 + save_stride;

for t = 2:nt
    
    sim_time = time(t) % Print simulation time
    
    % Estimate the melt front and outer boundary position at new time.
    melt_pos(t) = melt_pos(t-1) + melt_vel(t-1) * p.dt;
    Rb_pos(t) = (p.R_rho + (1-p.R_rho)*melt_pos(t)^3)^(1/3);

    % Index of the exterior point outside Rb(t)
    idx_ext = find(p.r >= Rb_pos(t), 1);

    % Forcing point boundary (in liquid phase)
    idx_liq_bdry = idx_ext - 1; 

    % Index of the forcing point in the liquid side near s(t)
    idx_liq_melt = find(p.r >= melt_pos(t), 1);

    % Index of the forcing point in the solid side near s(t)
    idx_sol_melt = idx_liq_melt - 1; 

    % Total number of unknows
    dofs(t) = idx_liq_bdry;
    Np = dofs(t);
    %A = zeros(Np, Np);
    b = zeros(Np,1);
    
    iA = zeros(3*Np,1); 
    jA = zeros(3*Np,1); 
    vA = zeros(3*Np,1); 
    nnz = 0;

 
    % Extrapolate temperature and velocity to midpoint level n+1/2
    T_star(1:p.Nr,1) = 1.5*T(:,2) - 0.5*T(:,1); 
    u_star(1:p.Nr,1) = 1.5*u(:,2) - 0.5*u(:,1); 
    T_star(p.Nr+1,1) = 1.0;
    T_star(p.Nr+2,1) = 1.0;
    u_star(p.Nr+1,1) = u_star(p.Nr,1); 
    u_star(p.Nr+2,1) = u_star(p.Nr,1); 

    % Phase A: solid 
    for i = 1:idx_sol_melt
        
        if (i > 1 && i < idx_sol_melt)
            r = (i - 0.5)*p.dr;
            rplus = i*p.dr;
            rminus = (i-1)*p.dr;

            %A(i,i) 
            Aii = 1/p.dt + 0.5*(p.alpha_r/(r^2*p.dr^2))*(rplus^2 + rminus^2);
            %A(i,i-1) 
            Aiim1 = -0.5*(p.alpha_r/(r^2*p.dr^2))*rminus^2;
            %A(i,i+1) 
            Aiip1 = -0.5*(p.alpha_r/(r^2*p.dr^2))*rplus^2;
            b(i,1) = T(i,2)/p.dt + 0.5*(p.alpha_r/(r^2*p.dr^2))*(rplus^2*(T(i+1,2)-T(i,2)) - rminus^2*(T(i,2)-T(i-1,2)));
            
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
            Aii = 1/p.dt + 0.5*(p.alpha_r/(r^2*p.dr^2))*(rplus^2);
            %A(i,i+1) 
            Aiip1 = -0.5*(p.alpha_r/(r^2*p.dr^2))*rplus^2;
            b(i,1) = T(i,2)/p.dt + 0.5*(p.alpha_r/(r^2*p.dr^2))*(rplus^2*(T(i+1,2) - T(i,2)));
       
            nnz = nnz+1;
            iA(nnz) = i; jA(nnz) = i; vA(nnz) = Aii;
            
            nnz = nnz+1;
            iA(nnz) = i; jA(nnz) = i+1; vA(nnz) = Aiip1;

        elseif (i == idx_sol_melt)
              
            % Set saturation temp at the forcing point 
            
            s = melt_pos(t);
            a1 = ((s - p.r(i-1))*(s - p.r(i-2)))/((p.r(i)-p.r(i-1))*(p.r(i)-p.r(i-2)));
            a2 = ((s - p.r(i))*(s - p.r(i-2)))/((p.r(i-1)-p.r(i))*(p.r(i-1)-p.r(i-2)));
            a3 = ((s - p.r(i))*(s - p.r(i-1)))/((p.r(i-2)-p.r(i))*(p.r(i-2)-p.r(i-1)));
            
          
           %A(i, i)   
            Aii = a1;
            %A(i, i-1)
            Aiim1 = a2;
            %A(i, i-2) 
            Aiim2 = a3;
            
            b(i) =   -p.Gamma/s;

            nnz = nnz+1;
            iA(nnz) = i; jA(nnz) = i; vA(nnz) = Aii;
            
            nnz = nnz+1;
            iA(nnz) = i; jA(nnz) = i-1; vA(nnz) = Aiim1;

            nnz = nnz+1;
            iA(nnz) = i; jA(nnz) = i-2; vA(nnz) = Aiim2;

        end

    end

    % Phase B : Liquid 
    for i = idx_liq_melt:idx_liq_bdry

        if (i > idx_liq_melt && i < idx_liq_bdry)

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

            s = melt_pos(t);
            b1 = ((s - p.r(i+1))*(s - p.r(i+2)))/((p.r(i)-p.r(i+1))*(p.r(i)-p.r(i+2)));
            b2 = ((s - p.r(i))*(s - p.r(i+2)))/((p.r(i+1)-p.r(i))*(p.r(i+1)-p.r(i+2)));
            b3 = ((s - p.r(i))*(s - p.r(i+1)))/((p.r(i+2)-p.r(i))*(p.r(i+2)-p.r(i+1)));
            
            %A(i, i)   
            Aii = b1;
            %A(i, i+1)
            Aiip1 = b2;
            %A(i, i+2)
            Aiip2 = b3;
    
            b(i) =  -p.Gamma/s;

            nnz = nnz+1;
            iA(nnz) = i; jA(nnz) = i; vA(nnz) = Aii;
            
            nnz = nnz+1;
            iA(nnz) = i; jA(nnz) = i+1; vA(nnz) = Aiip1;

            nnz = nnz+1;
            iA(nnz) = i; jA(nnz) = i+2; vA(nnz) = Aiip2;

        elseif (i == idx_liq_bdry)
              
            % Set exterior temp at the forcing point near Rb(t)
            
            s = Rb_pos(t);
            a1 = ((s - p.r(i-1))*(s - p.r(i-2)))/((p.r(i)-p.r(i-1))*(p.r(i)-p.r(i-2)));
            a2 = ((s - p.r(i))*(s - p.r(i-2)))/((p.r(i-1)-p.r(i))*(p.r(i-1)-p.r(i-2)));
            a3 = ((s - p.r(i))*(s - p.r(i-1)))/((p.r(i-2)-p.r(i))*(p.r(i-2)-p.r(i-1)));
            
          
            %A(i, i)
            Aii = a1;
            %A(i, i-1)
            Aiim1 = a2;
            %A(i, i-2)
            Aiim2 = a3;
            
            b(i) = 1.0;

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
    T(Np+1:end,3) = 1.0;


   % Compute dTdr at the melt front in the solid phase
   s = melt_pos(t);
   r1 = p.r(idx_sol_melt) - s;
   r2 = p.r(idx_sol_melt-1) - s;
   r3 = p.r(idx_sol_melt-2) - s;
   
   c = compute_c_coefs(r1, r2, r3); 
   dTdr_sol = c(1)*T(idx_sol_melt,3) + c(2)*T(idx_sol_melt-1,3) + c(3)*T(idx_sol_melt-2,3);
   
   % Compute dTdr at the melt front in the liquid phase
   r1 = p.r(idx_liq_melt) - s;
   r2 = p.r(idx_liq_melt + 1) - s;
   r3 = p.r(idx_liq_melt + 2) - s;
   
   c = compute_c_coefs(r1, r2, r3);
   dTdr_liq = c(1)*T(idx_liq_melt,3) + c(2)*T(idx_liq_melt+1,3) + c(3)*T(idx_liq_melt+2,3);

   % Solve interface velocity by considering kinetic energy
   func = @(V) p.R_rho*p.beta*(1 - p.gamma*p.Gamma/s - 0.5*p.delta*(1 - p.R_rho^2)*V^2)*V ...
       - (p.R_k*dTdr_sol - dTdr_liq);

   initial_guess = melt_vel(t-1); 
 
   %options = optimoptions('fsolve', 'Display', 'iter'); % Display iteration details (optional)
   [dRdt, feval] = fzero(func, initial_guess);
   melt_vel(t) = dRdt;

   %Update melt front and outer radius positions
   melt_pos(t) = melt_pos(t-1) + dRdt*p.dt;
   Rb_pos(t) = (p.R_rho + (1-p.R_rho)*melt_pos(t)^3)^(1/3);

   s = melt_pos(t)
   Rb = Rb_pos(t)

   % Update velocity field
   for i = 1:p.Nr
        if (p.r(i) < melt_pos(t))
            u(i,3) = 0.0; 
        elseif (p.r(i) > melt_pos(t))  
            u(i,3) = (1-p.R_rho)*(melt_pos(t)/p.r(i))^2*melt_vel(t); 
        else 
            u(i,3) = melt_vel(t);
        end
   end 


    % Shift temperatures for the next time level
    T(:,1) = T(:,2); %time at n-1
    T(:,2) = T(:,3); %time at n
    u(:,1) = u(:,2);
    u(:,2) = u(:,3);

   if t >= next_save_idx
        k = k + 1;
        T_save.nd_time(k) = sim_time;
        T_save.d_time(k)  = sim_time * p.tau;
        T_save.dofs(k)    = dofs(t);
        T_save.s(k)       = melt_pos(t);
        T_save.Rb(k)      = Rb_pos(t);
        T_save.nd_Temp(:,k) = T(:,3);
        T_save.d_Temp(:,k)  = p.T_m + p.DeltaT*T(:,3);
        T_save.melt_vel (:,k) = melt_vel(t);

        next_save_idx = next_save_idx + save_stride;
    end

    % Break if interface gets too close to the center
    if (melt_pos(t) <4*p.dr || melt_pos(t)<0)
        break
    end
end

%% Save the end timestepd
k = k + 1;
T_save.nd_time(k) = sim_time;
T_save.d_time(k) = sim_time * p.tau;
T_save.dofs(k) = dofs(t);
T_save.s(k) = melt_pos(t);
T_save.Rb(k) = Rb_pos(t);
T_save.nd_Temp(:,k) = T(:,3);
T_save.d_Temp(:,k) = p.T_m + p.DeltaT*T(:,3);
T_save.melt_vel (:,k) = melt_vel(t);

% Plot solid-liquid interface position vs time
figure(1);
plot(T_save.nd_time, T_save.s, 'LineWidth', 2); 
xlabel("$\widehat{t}$", 'Interpreter', 'latex', 'FontSize', 24)
ylabel("$\widehat{R}_1$", 'Interpreter', 'latex', 'FontSize', 24)
title("Non-dimensional interface position", 'FontSize', 16)

% Plot temperature variation in the PCM
figure(2);
m = numel(T_save.d_time)-10; % Observation time for temperature variation
plot_time = T_save.d_time(m);
plot(1e9*p.R0*p.r(1:T_save.dofs(m)), T_save.d_Temp(1:T_save.dofs(m),m), 'LineWidth', 2)
xlabel("$r$ [nm]", 'Interpreter', 'latex', 'FontSize', 24)
ylabel("$T$ [K]", 'Interpreter', 'latex', 'FontSize', 24)
title(sprintf('Temperature variation at time = %g', plot_time), 'FontSize', 16);

% Save data
% save(sprintf('Beta10_N10_CubicStefan.mat'), ...
%     'T_save', 'p', 'time', 'melt_pos', 'Rb_pos', 'melt_vel', 'N_cells');

 
 %%
function c = compute_c_coefs(r1,r2,r3)

   coef_mat = [1     1     1;
               r1    r2    r3;
               r1^2  r2^2  r3^2];
   d = [0; 1; 0];
   c = coef_mat \ d;

end