%% Homework 2 - Point 4(b): Discrete Acoustic Energy & Comparison with Point 1
clear; clc; close all;

%% 1. Caricamento profili da Sections.m
Sections;       % Carica S1 (/E/) e S2 (/A/) nel workspace
close(100);     % Chiude la figura ausiliaria dei profili

geometries = {
    'Cylindrical Duct: S(x) = 1', @(x) ones(size(x));
    'Vocal Tract /E/ (S1)',       @(x) interp1(S1(:,1), S1(:,2), x, 'linear');
    'Vocal Tract /A/ (S2)',       @(x) interp1(S2(:,1), S2(:,2), x, 'linear')
};

%% 2. Parametri fisici ed eccitazione al contorno
L    = 1.0;
c    = 2.0;
rho0 = 1.0;
T    = 2 * L / c;   % T = 1.0 s
Q0   = 1.0;
tau  = 0.1;         % Fine eccitazione a t = tau = 0.1 s

q_in_fun = @(t) (t >= 0 & t <= tau) .* (Q0 * sin(pi * t / tau).^2);

%% 3. Discretizzazione Spettrale (SE) e Crank-Nicolson
K     = 40;
N     = 4;
dt    = 5e-4;
Nt    = round(T / dt);
t_vec = (0:Nt)' * dt;
t_mid = 0.5 * (t_vec(1:end-1) + t_vec(2:end));   % Istanti intermedi t^{n+1/2}

[xi, w, D] = gll_nodes_weights_diff(N);
x_edges = linspace(0, L, K + 1);

Np = K * N;
Nq = K * (N + 1);

% Preallocazione grandezze energetiche
E_tot   = zeros(Nt + 1, 3);   % Energia totale discreta E_h^n
E_pot   = zeros(Nt + 1, 3);   % Energia potenziale (pressione)
E_kin   = zeros(Nt + 1, 3);   % Energia cinetica (portata)
W_in    = zeros(Nt + 1, 3);   % Lavoro cumulativo iniettato dal bordo x = 0
dEdt_num = zeros(Nt, 3);      % Derivata numerica (E_h^{n+1} - E_h^n) / dt
Power_in = zeros(Nt, 3);      % Flusso di potenza teorico p(0,t) * q_in(t)

%% 4. Simulazione e calcolo del bilancio energetico per le 3 geometrie
for g_idx = 1:3
    S_fun = geometries{g_idx, 2};
    
    Mp_diag = zeros(Np, 1);
    Mq_diag = zeros(Nq, 1);
    B       = sparse(Np, Nq);
    B_loc   = D' * diag(w);
    
    for e = 1:K
        xL = x_edges(e);
        xR = x_edges(e + 1);
        Je = 0.5 * (xR - xL);
        x_loc = 0.5 * (xL + xR) + Je * xi;
        S_loc = S_fun(x_loc);
        
        Mp_loc = Je * w .* (S_loc / (rho0 * c^2));
        Mq_loc = Je * w .* (rho0 ./ S_loc);
        
        idx_p = (e - 1) * N + (1:N + 1);
        idx_q = (e - 1) * (N + 1) + (1:N + 1);
        
        Mq_diag(idx_q) = Mq_loc;
        
        act = 1:(N + 1 - (e == K));
        Mp_diag(idx_p(act))  = Mp_diag(idx_p(act)) + Mp_loc(act);
        B(idx_p(act), idx_q) = B(idx_p(act), idx_q) + B_loc(act, :);
    end
    
    Mp     = spdiags(Mp_diag, 0, Np, Np);
    Mq     = spdiags(Mq_diag, 0, Nq, Nq);
    Mq_inv = spdiags(1 ./ Mq_diag, 0, Nq, Nq);
    Keff   = B * Mq_inv * B';
    
    A_lhs = Mp + 0.25 * dt^2 * Keff;
    A_rhs = Mp - 0.25 * dt^2 * Keff;
    dA    = decomposition(A_lhs);
    
    P = zeros(Np, 1);
    Q = zeros(Nq, 1);
    
    for n = 1:Nt
        tn   = t_vec(n);
        tnp1 = t_vec(n + 1);
        
        qin_bar  = 0.5 * (q_in_fun(tn) + q_in_fun(tnp1));
        F_bar    = zeros(Np, 1);
        F_bar(1) = qin_bar;
        
        rhs    = A_rhs * P + dt * (B * Q) + dt * F_bar;
        P_next = dA \ rhs;
        Q_next = Q - 0.5 * dt * (Mq_inv * (B' * (P_next + P)));
        
        % Energia potenziale, cinetica e totale al passo n+1
        Ep_next = 0.5 * (P_next' * (Mp * P_next));
        Eq_next = 0.5 * (Q_next' * (Mq * Q_next));
        
        E_pot(n + 1, g_idx) = Ep_next;
        E_kin(n + 1, g_idx) = Eq_next;
        E_tot(n + 1, g_idx) = Ep_next + Eq_next;
        
        % Confronto diretto con il Punto 1: dE/dt = p(0,t) * q_in(t)
        p0_bar = 0.5 * (P(1) + P_next(1));     % P(1) = p_h(0, t)
        Power_in(n, g_idx) = p0_bar * qin_bar;
        dEdt_num(n, g_idx) = (E_tot(n + 1, g_idx) - E_tot(n, g_idx)) / dt;
        W_in(n + 1, g_idx) = W_in(n, g_idx) + dt * Power_in(n, g_idx);
        
        P = P_next;
        Q = Q_next;
    end
end

%% 5. Figura 1: Energia Totale E_h(t) vs Lavoro in Ingresso W_in(t) (Punto 1 vs Punto 4b)
colors = {'k', 'b', 'r'};
figure('Color', 'w', 'Position', [100, 100, 1100, 680]);

% Pannello superiore: E_h(t) e integrale del flusso di potenza al bordo x=0
subplot(2, 1, 1); hold on; grid on;
for g_idx = 1:3
    plot(t_vec, E_tot(:, g_idx), colors{g_idx}, 'LineWidth', 2.0, ...
        'DisplayName', [geometries{g_idx, 1}, ' — Discrete E_h(t)']);
    plot(t_vec(1:25:end), W_in(1:25:end, g_idx), [colors{g_idx}, 'o'], ...
        'MarkerSize', 4.5, 'DisplayName', [geometries{g_idx, 1}, ' — \int_0^t p(0,s)q_{in}(s)ds']);
end
xline(tau, '--k', 'End of excitation (t = \tau = 0.1 s)', ...
    'LineWidth', 1.2, 'LabelVerticalAlignment', 'bottom');
xlim([0, T]);
ylabel('Acoustic Energy E_h(t)');
title('Discrete Acoustic Energy E_h(t) vs. Point 1 Boundary Work Integral');
legend('Location', 'eastoutside');

% Pannello inferiore: Verifica della conservazione per t > tau (errore relativo su scala log)
subplot(2, 1, 2); hold on; grid on;
idx_tau = find(t_vec >= tau, 1, 'first');
for g_idx = 1:3
    E_ref = E_tot(idx_tau, g_idx);
    rel_drift = abs(E_tot(idx_tau:end, g_idx) - E_ref) / E_ref;
    semilogy(t_vec(idx_tau:end), max(rel_drift, 1e-16), colors{g_idx}, 'LineWidth', 1.8, ...
        'DisplayName', geometries{g_idx, 1});
end
set(gca, 'YScale', 'log');
ylim([1e-16, 1e-11]);
xlim([tau, T]);
xlabel('Time t [s]');
ylabel('|E_h(t) - E_h(\tau)| / E_h(\tau)');
title('Energy Conservation Check for t > \tau (Machine-Precision Plateau)');
legend('Location', 'northeast');

%% 6. Figura 2: Verifica puntuale di dE/dt = p(0,t) * q_in(t) (Legge del Punto 1)
figure('Color', 'w', 'Position', [140, 140, 1100, 440]);
hold on; grid on;
for g_idx = 1:3
    plot(t_mid, dEdt_num(:, g_idx), colors{g_idx}, 'LineWidth', 2.0, ...
        'DisplayName', [geometries{g_idx, 1}, ' — (E_h^{n+1} - E_h^n)/\Delta t']);
    plot(t_mid(1:8:end), Power_in(1:8:end, g_idx), [colors{g_idx}, 'x'], ...
        'MarkerSize', 6, 'LineWidth', 1.2, ...
        'DisplayName', [geometries{g_idx, 1}, ' — p_h(0,t) q_{in}(t)']);
end
xline(tau, '--k', 't = \tau (q_{in} = 0 \Rightarrow dE/dt = 0)', ...
    'LineWidth', 1.2, 'LabelVerticalAlignment', 'top');
xlim([0, 0.3]);   % Zoom sui primi 0.3 s per evidenziare transitorio e spegnimento
xlabel('Time t [s]');
ylabel('Power Rate dE/dt');
title('Point 1 Balance Verification: dE_h/dt = p_h(0,t) q_{in}(t)');
legend('Location', 'northeast');

%% 7. Figura 3: Scambio continuo tra Energia Potenziale (p) e Cinetica (q)
figure('Color', 'w', 'Position', [180, 180, 1100, 720]);
for g_idx = 1:3
    subplot(3, 1, g_idx); hold on; grid on;
    plot(t_vec, E_tot(:, g_idx), 'k-',  'LineWidth', 2.0, 'DisplayName', 'Total E_h(t)');
    plot(t_vec, E_pot(:, g_idx), 'b--', 'LineWidth', 1.5, 'DisplayName', 'Potential E_{p,h}(t)');
    plot(t_vec, E_kin(:, g_idx), 'r:',  'LineWidth', 1.7, 'DisplayName', 'Kinetic E_{q,h}(t)');
    xline(tau, '--k', 't = \tau', 'LabelVerticalAlignment', 'bottom');
    xlim([0, T]);
    ylabel('Energy');
    title(['Energy Partitioning — ', geometries{g_idx, 1}]);
    legend('Location', 'northeast');
    if g_idx == 3
        xlabel('Time t [s]');
    end
end

%% ==================== FUNZIONI AUSILIARIE ====================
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