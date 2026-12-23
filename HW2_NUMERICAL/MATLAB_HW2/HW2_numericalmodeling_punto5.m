%% Homework 2 - Point 5 (Optional): Moving Outlet & Acoustic Doppler Effect
clear; clc; close all;

%% 1. Parametri fisici e dell'impulso in ingresso
L    = 1.0;
c    = 2.0;
rho0 = 1.0;
Q0   = 1.0;
tau  = 0.1;             % Durata impulso in ingresso [s]
xr   = 0.8 * L;         % Posizione del ricevitore fisso
v_mov = 0.05 * c;       % Velocità del bordo mobile (v = 0.1)
T    = 0.95;            % Tempo finale sufficiente a catturare tutta la 1a riflessione

q_in_fun = @(t) (t >= 0 & t <= tau) .* (Q0 * sin(pi * t / tau).^2);

%% 2. Previsioni analitiche tramite relazioni caratteristiche
% t_r(s, v) = (2*L + (c + v)*s)/(c - v) - xr/c
t_r_fun = @(s, v) (2 * L + (c + v) * s) ./ (c - v) - xr / c;

t_start_ex = t_r_fun(0,       v_mov);   % Arrivo fronte iniziale (s = 0)
t_peak_ex  = t_r_fun(0.5*tau, v_mov);   % Arrivo picco riflesso (s = tau/2)
t_end_ex   = t_r_fun(tau,     v_mov);   % Arrivo coda finale (s = tau)
tau_refl_ex = ((c + v_mov) / (c - v_mov)) * tau;

%% 3. Discretizzazione Spettrale (SE) e assemblaggio matrici ALE di riferimento
K     = 60;             % Numero di elementi sulla griglia di riferimento [0, L]
N     = 4;              % Grado polinomiale GLL
dt    = 2.5e-4;         % Passo temporale (CFL ~ 0.18 per RK4)
Nt    = round(T / dt);
t_vec = (0:Nt)' * dt;

[xi, w, D] = gll_nodes_weights_diff(N);
x_edges = linspace(0, L, K + 1);

Np = K * N;             % DOF pressione (C^0 con p(L,t) = 0)
Nq = K * (N + 1);       % DOF portata (discontinua L^2)

Mp0_diag = zeros(Np, 1);
Mq0_diag = zeros(Nq, 1);
B        = sparse(Np, Nq);
Cp       = sparse(Np, Np);  % Termine convettivo ALE per p: int x_hat * d_xhat(phi_j) * phi_i
Cq       = sparse(Nq, Nq);  % Termine convettivo ALE per q + flusso upwind alle interfacce
B_loc    = D' * diag(w);

for e = 1:K
    xL = x_edges(e);
    xR = x_edges(e + 1);
    Je = 0.5 * (xR - xL);
    x_loc = 0.5 * (xL + xR) + Je * xi;
    
    Mp_loc = Je * w * (1.0 / (rho0 * c^2));
    Mq_loc = Je * w * rho0;
    
    idx_p = (e - 1) * N + (1:N + 1);
    idx_q = (e - 1) * (N + 1) + (1:N + 1);
    
    Mq0_diag(idx_q) = Mq_loc;
    
    % Integrale di volume: int_{Omega_e} x_hat * (d_xhat u) * v dx_hat
    C_loc = diag(w .* x_loc) * D;
    Cq(idx_q, idx_q) = Cq(idx_q, idx_q) + C_loc;
    
    % Flusso upwind per avvezione verso sinistra (-w_hat * d_xhat q, con w_hat > 0):
    % -w_hat(xR) * (q_{e+1, 1} - q_{e, N+1}) sul nodo destro dell'elemento e
    if e < K
        row_q   = idx_q(N + 1);
        col_q_R = e * (N + 1) + 1;
        Cq(row_q, col_q_R) = Cq(row_q, col_q_R) + xR;
        Cq(row_q, row_q)   = Cq(row_q, row_q)   - xR;
    end
    
    act = 1:(N + 1 - (e == K));
    Mp0_diag(idx_p(act))  = Mp0_diag(idx_p(act)) + Mp_loc(act);
    B(idx_p(act), idx_q)  = B(idx_p(act), idx_q) + B_loc(act, :);
    Cp(idx_p(act), idx_p(act)) = Cp(idx_p(act), idx_p(act)) + C_loc(act, act);
end

%% 4. Simulazione: Bordo fisso (v = 0) vs Bordo mobile (v = 0.05c)
v_cases = [0.0, v_mov];
p_rec   = zeros(Nt + 1, 2);
q_rec   = zeros(Nt + 1, 2);

for c_idx = 1:2
    v = v_cases(c_idx);
    ell_fun = @(t) L + v * t;
    
    P = zeros(Np, 1);
    Q = zeros(Nq, 1);
    
    % Integrazione temporale esplicita RK4 (4o ordine)
    for n = 1:Nt
        t = t_vec(n);
        [k1p, k1q] = rhs_ale(t,          P,              Q,              L, v, rho0, c, Mp0_diag, Mq0_diag, B, Cp, Cq, q_in_fun);
        [k2p, k2q] = rhs_ale(t + 0.5*dt, P + 0.5*dt*k1p, Q + 0.5*dt*k1q, L, v, rho0, c, Mp0_diag, Mq0_diag, B, Cp, Cq, q_in_fun);
        [k3p, k3q] = rhs_ale(t + 0.5*dt, P + 0.5*dt*k2p, Q + 0.5*dt*k2q, L, v, rho0, c, Mp0_diag, Mq0_diag, B, Cp, Cq, q_in_fun);
        [k4p, k4q] = rhs_ale(t + dt,     P + dt*k3p,     Q + dt*k3q,     L, v, rho0, c, Mp0_diag, Mq0_diag, B, Cp, Cq, q_in_fun);
        
        P = P + (dt / 6.0) * (k1p + 2*k2p + 2*k3p + k4p);
        Q = Q + (dt / 6.0) * (k1q + 2*k2q + 2*k3q + k4q);
        
        % Posizione del ricevitore fisso xr = 0.8L nelle coordinate di riferimento x_hat
        xhat_r = xr * L / ell_fun(t + dt);
        [p_rec(n + 1, c_idx), q_rec(n + 1, c_idx)] = eval_at_xhat(xhat_r, P, Q, x_edges, xi, N);
    end
end

%% 5. Estrazione numerica di picco e durata dell'impulso riflesso (v = 0.05c)
mask_ref = (t_vec > 0.60);
t_sub    = t_vec(mask_ref);
p_sub    = p_rec(mask_ref, 2);

[p_peak_num, idx_min] = min(p_sub);
t_peak_num = t_sub(idx_min);

% Durata esatta misurata tramite 2 * FWHM (Full Width at Half Maximum)
half_val  = 0.5 * abs(p_peak_num);
idx_above = find(abs(p_sub) >= half_val);
i1 = idx_above(1);
i2 = idx_above(end);
t_half_L = interp1(abs(p_sub(i1-1:i1)), t_sub(i1-1:i1), half_val);
t_half_R = interp1(abs(p_sub(i2:i2+1)), t_sub(i2:i2+1), half_val);
tau_refl_num = 2.0 * (t_half_R - t_half_L);

fprintf('=== POINT 5 VERIFICATION: MOVING OUTLET (v = 0.05c = %.2f) ===\n', v_mov);
fprintf('Reflected peak arrival time : Analytical = %.5f s | Numerical = %.5f s\n', t_peak_ex, t_peak_num);
fprintf('Reflected pulse duration    : Analytical = %.5f s | Numerical = %.5f s\n', tau_refl_ex, tau_refl_num);
fprintf('Reflected pressure peak     : Analytical = -2.00000  | Numerical = %.5f\n', p_peak_num);

%% 6. Figura 1: Confronto completo (v = 0 vs v = 0.05c) a xr = 0.8L
figure('Name', 'Point 5 - Moving Boundary Comparison', 'Color', 'w', 'Position', [100, 100, 1050, 560]);

subplot(2, 1, 1); hold on; grid on;
plot(t_vec, p_rec(:, 1), 'k--', 'LineWidth', 1.6, 'DisplayName', 'Stationary outlet (v = 0)');
plot(t_vec, p_rec(:, 2), 'r-',  'LineWidth', 1.8, 'DisplayName', 'Moving outlet (v = 0.05c)');
xline(0.65,      ':k', 'Fixed peak (0.6500 s)',       'HandleVisibility', 'off', 'LabelVerticalAlignment', 'bottom');
xline(t_peak_ex, ':r', 'Doppler peak (0.7079 s)',     'HandleVisibility', 'off', 'LabelVerticalAlignment', 'top');
xlim([0, T]); ylim([-2.3, 2.3]);
ylabel('Pressure p(0.8L, t)');
title('Receiver Pressure at x_r = 0.8L: Stationary vs. Moving Pressure-Release Outlet');
legend('Location', 'northeast');

subplot(2, 1, 2); hold on; grid on;
plot(t_vec, q_rec(:, 1), 'k--', 'LineWidth', 1.6, 'DisplayName', 'Stationary outlet (v = 0)');
plot(t_vec, q_rec(:, 2), 'b-',  'LineWidth', 1.8, 'DisplayName', 'Moving outlet (v = 0.05c)');
xlim([0, T]); ylim([-0.2, 1.2]);
xlabel('Time t [s]');
ylabel('Flow Rate q(0.8L, t)');
title('Receiver Volume Flow Rate at x_r = 0.8L');
legend('Location', 'northeast');

%% 7. Figura 2: Zoom sull'impulso riflesso vs soluzione analitica Doppler
s_of_t = ((c - v_mov) * (t_vec + xr / c) - 2 * L) / (c + v_mov);
p_ref_exact = -2.0 * (s_of_t >= 0 & s_of_t <= tau) .* sin(pi * s_of_t / tau).^2;

figure('Name', 'Point 5 - Doppler Reflection Zoom', 'Color', 'w', 'Position', [140, 140, 950, 420]);
hold on; grid on;
plot(t_vec, p_rec(:, 2), 'r-',  'LineWidth', 2.2, 'DisplayName', 'SE-ALE Numerical Solution (v = 0.05c)');
plot(t_vec, p_ref_exact, 'k--', 'LineWidth', 1.6, 'DisplayName', 'Exact Characteristic Doppler Solution');
xline(t_start_ex, ':b', sprintf('Start: %.4f s', t_start_ex), 'HandleVisibility', 'off', 'LabelVerticalAlignment', 'bottom');
xline(t_peak_ex,  ':r', sprintf('Peak: %.4f s',  t_peak_ex),  'HandleVisibility', 'off', 'LabelVerticalAlignment', 'bottom');
xline(t_end_ex,   ':b', sprintf('End: %.4f s',   t_end_ex),   'HandleVisibility', 'off', 'LabelVerticalAlignment', 'bottom');
xlim([0.58, 0.82]); ylim([-2.25, 0.25]);
xlabel('Time t [s]');
ylabel('Reflected Pressure p_{refl}(0.8L, t)');
title(sprintf('First Reflection Zoom — Stretched Duration \\tau_{refl} = %.4f s (+10.53%%)', tau_refl_ex));
legend('Location', 'southeast');

%% ==================== FUNZIONI AUSILIARIE ====================
function [dP, dQ] = rhs_ale(t, P, Q, L, v, rho0, c, Mp0_diag, Mq0_diag, B, Cp, Cq, q_in_fun)
    alpha = (L + v * t) / L;
    adot  = v / L;
    
    rhs_P    = (adot / (rho0 * c^2)) * (Cp * P) + (B * Q);
    rhs_P(1) = rhs_P(1) + q_in_fun(t);
    dP       = rhs_P ./ (alpha * Mp0_diag);
    
    rhs_Q = (adot * rho0) * (Cq * Q) - (B' * P);
    dQ    = rhs_Q ./ (alpha * Mq0_diag);
end

function [xi, w, D] = gll_nodes_weights_diff(N)
    if N == 1
        xi = [-1; 1]; w = [1; 1]; D = [-0.5, 0.5; -0.5, 0.5]; return;
    end
    xi = -cos(pi * (0:N)' / N);
    P  = zeros(N + 1, N + 1);
    xi_old = 2 * ones(size(xi));
    while max(abs(xi - xi_old)) > 1e-15
        xi_old   = xi;
        P(:, 1)  = 1;
        P(:, 2)  = xi;
        for k = 2:N
            P(:, k + 1) = ((2*k - 1) * xi .* P(:, k) - (k - 1) * P(:, k - 1)) / k;
        end
        xi = xi_old - (xi .* P(:, N + 1) - P(:, N)) ./ (N * P(:, N + 1));
    end
    w = 2 ./ (N * (N + 1) * P(:, N + 1).^2);
    D = zeros(N + 1, N + 1);
    for i = 1:N + 1
        for j = 1:N + 1
            if i ~= j
                D(i, j) = P(i, N + 1) / (P(j, N + 1) * (xi(i) - xi(j)));
            end
        end
    end
    D(1, 1)         = -N * (N + 1) / 4;
    D(N + 1, N + 1) =  N * (N + 1) / 4;
end

function [p_val, q_val] = eval_at_xhat(xhat_obs, P, Q, x_edges, xi, N)
    K     = numel(x_edges) - 1;
    P_ext = [P; 0];     % Impone p(l(t), t) = 0
    
    e = find(x_edges(1:end-1) <= xhat_obs & xhat_obs <= x_edges(2:end), 1, 'first');
    xL = x_edges(e);
    xR = x_edges(e + 1);
    xi_obs = 2 * (xhat_obs - xL) / (xR - xL) - 1;
    
    ell = ones(N + 1, 1);
    for r = 1:N + 1
        for s = 1:N + 1
            if s ~= r
                ell(r) = ell(r) * (xi_obs - xi(s)) / (xi(r) - xi(s));
            end
        end
    end
    
    idx_p = (e - 1) * N + (1:N + 1);
    idx_q = (e - 1) * (N + 1) + (1:N + 1);
    
    p_val = ell' * P_ext(idx_p);
    q_val = ell' * Q(idx_q);
    
    if abs(xi_obs - 1) < 1e-12 && e < K
        idx_q_right = e * (N + 1) + 1;
        q_val = 0.5 * (q_val + Q(idx_q_right));
    end
end