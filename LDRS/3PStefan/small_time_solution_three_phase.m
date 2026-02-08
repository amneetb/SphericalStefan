function C = small_time_solution_three_phase(p, time)


func = @(x) stefan_three_phase(x, p, time);


Nmr = (p.TI_v - p.TI_m);
Dnr = p.rho_sl* p.beta_m *(1 + p.gamma_m * p.TI_m)*time;
initialGuess(1) =  sqrt(Nmr/Dnr); % Guess for P that moves faster
initialGuess(2) = 0.1*initialGuess(1); % Guess for Q that moves slower

options = optimoptions('fsolve','Display','off');
[C, fval] = fsolve(func,initialGuess,options);
C
fval

end