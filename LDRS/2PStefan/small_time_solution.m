function C = small_time_solution(p, time)


func = @(c) p.R_rho* p.beta *(1 - p.gamma*p.Gamma - 0.5*p.delta*(1 - p.R_rho^2)*c^2)*c -...
    (1 + p.Gamma)/(p.R_rho*c*time);

Nmr = (1 + p.Gamma)/(p.R_rho*time);
Dnr = p.R_rho* p.beta *(1 - p.gamma*p.Gamma);
initialGuess = sqrt(Nmr/Dnr);
[C, fval] = fzero(func,initialGuess);
fval
end