function S = stefan_three_phase(x, p, time)

P = x(1); 
U1 = -P;
Q = x(2); 
U2 = -Q; 

S(1) = p.rho_sl* p.beta_m *(1 + p.gamma_m * p.TI_m - 0.5*p.delta_m*(1- p.rho_sl^2)*U1^2)*U1 ...
    +2*(((p.TI_v - p.TI_m)/((P^2 - Q^2)*time)))*P^1;  



 S(2) = p.beta_v * (U2 - (1 - p.rho_sl)*U1)*(1 + p.gamma_v * p.TI_v ...
        - 0.5*(1-p.rho_sl)^2*U1^2*p.delta_v...
        + 0.5*((p.rho_lv - p.rho_sv)*U1 + (1 - p.rho_lv)*U2)^2*p.delta_v ...
        - ((p.rho_lv - p.rho_sv)*U1 + (1 - p.rho_lv)*U2 - (1 - p.rho_sl)*U1)*U2*p.delta_v)  ...
        -2*(((p.TI_v - p.TI_m)/((P^2 - Q^2)*time)))*Q^1 +2*(p.k_vl*(p.T_a - p.TI_v)/((Q^2-(p.a*P + (1-p.b)*Q)^2 )*time))*Q^1;

end
