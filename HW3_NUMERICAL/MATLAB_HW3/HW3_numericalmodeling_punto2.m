%% Verifica numerica del Punto 2 (consistenza, HLL->Rusanov, bilancio, positività)
clear; clc;

gamma = 1.4;
cfl   = 0.8;

%% 1) Test algebrici diretti: consistenza e riduzione HLL(-a, a) -> Rusanov
rhoL = 1.2; uL =  0.7; pL = 1.5;
rhoR = 0.8; uR = -0.3; pR = 0.9;

UL = [rhoL; rhoL * uL; pL / (gamma - 1) + 0.5 * rhoL * uL^2];
UR = [rhoR; rhoR * uR; pR / (gamma - 1) + 0.5 * rhoR * uR^2];

cL = sqrt(gamma * pL / rhoL);
cR = sqrt(gamma * pR / rhoR);
FL = [UL(2); UL(2) * uL + pL; uL * (UL(3) + pL)];
FR = [UR(2); UR(2) * uR + pR; uR * (UR(3) + pR)];

a = max(abs(uL) + cL, abs(uR) + cR);

% Consistenza con UL = UR
F_rus_same = 0.5 * (FL + FL) - 0.5 * (abs(uL) + cL) * (UL - UL);
sm_same    = min(0, uL - cL);
sp_same    = max(0, uL + cL);
F_hll_same = (sp_same * FL - sm_same * FL + sm_same * sp_same * (UL - UL)) / (sp_same - sm_same);

% Riduzione HLL con s- = -a e s+ = a
F_rus      = 0.5 * (FL + FR) - 0.5 * a * (UR - UL);
F_hll_sym  = (a * FL - (-a) * FR + (-a * a) * (UR - UL)) / (a - (-a));

fprintf('=== Test algebrici sui flussi ===\n');
fprintf('Errore consistenza Rusanov : %.2e\n', max(abs(F_rus_same - FL)));
fprintf('Errore consistenza HLL     : %.2e\n', max(abs(F_hll_same - FL)));
fprintf('Errore HLL(-a, a) - Rusanov: %.2e\n\n', max(abs(F_hll_sym - F_rus)));

%% 2) Verifica su solve_euler_fvm: stato costante, bilancio discreto e positività
N  = 100;
h  = 1 / N;
x  = ((0:N-1) + 0.5) * h;
T  = 0.2;

% Stato costante (deve restare invariato per consistenza)
rho_c = 1.3; u_c = 0.4; p_c = 0.9;
U_const = repmat([rho_c; rho_c * u_c; p_c / (gamma - 1) + 0.5 * rho_c * u_c^2], 1, N);

fprintf('=== Conservazione stato costante ===\n');
for f = {'rusanov', 'hll'}
    [~, U_out, ~] = solve_euler_fvm(U_const, T, f{1}, gamma, cfl, 'periodic');
    fprintf('%-7s: max |U_end - U_const| = %.2e\n', f{1}, max(abs(U_out(:) - U_const(:))));
end
fprintf('\n');

% Profilo variabile per testare bilancio (periodic e transmissive) e positività
rho0 = 1.0 + 0.2 * sin(2 * pi * x);
u0   = ones(1, N);
p0   = ones(1, N);
U0   = [rho0; rho0 .* u0; p0 / (gamma - 1) + 0.5 * rho0 .* u0.^2];

fprintf('=== Bilancio discreto e positivita (N=%d, T=%.2f, CFL=%.1f) ===\n', N, T, cfl);
for f = {'rusanov', 'hll'}
    for bc = {'periodic', 'transmissive'}
        [~, ~, info] = solve_euler_fvm(U0, T, f{1}, gamma, cfl, bc{1});
        fprintf('%-7s | %-12s | passi=%3d | max_bal_err=%.2e | min_rho=%.4f | min_p=%.4f\n', ...
            f{1}, bc{1}, info.steps, info.max_balance_err, info.min_rho, info.min_p);
    end
end