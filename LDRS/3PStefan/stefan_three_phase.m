function S = stefan_three_phase(x, p, time)

P = x(1); 
U1 = -P;
Q = x(2); 
U2 = -Q; 

S(1) = p.rho_sl* p.beta_m *(1 + p.gamma_m * p.TI_m - 0.5*p.delta_m*(1- p.rho_sl^2)*U1^2)*U1 ...
    -(p.TI_v - p.TI_m)/((Q - P)*time); 


 S(2) = p.beta_v * (U2 - (1 - p.rho_sl)*U1)*(1 + p.gamma_v * p.TI_v ...
        - 0.5*(1-p.rho_sl)^2*U1^2*p.delta_v...
        + 0.5*((p.rho_lv - p.rho_sv)*U1 + (1 - p.rho_lv)*U2)^2*p.delta_v ...
        - ((p.rho_lv - p.rho_sv)*U1 + (1 - p.rho_lv)*U2 - (1 - p.rho_sl)*U1)*U2*p.delta_v)  ...
        +(p.TI_v - p.TI_m)/((Q - P)*time) - p.k_vl*(p.T_a - p.TI_v)/((p.a*P - p.b*Q)*time);

end
