%% Homework 2 - Point 4(a): Pulse Propagation at x = 0.8L
clear; clc; close all;

%% 1. Caricamento profili del tratto vocale da Sections.m
% Assicurati che Sections.m sia nella stessa cartella di questo script
Sections;   % Definisce S1 (/E/) e S2 (/A/) nel workspace (e apre Figure 100)

geometries = {
    'Cylindrical Duct: S(x) = 1', @(x) ones(size(x));
    'Vocal Tract /E/ (S1)',       @(x) interp1(S1(:,1), S1(:,2), x, 'linear');
    'Vocal Tract /A/ (S2)',       @(x) interp1(S2(:,1), S2(:,2), x, 'linear')
};

%% 2. Parametri fisici e dell'impulso in ingresso
L    = 1.0;
c    = 2.0;
rho0 = 1.0;
T    = 2 * L / c;   % T = 1.0 s (tempo di andata e ritorno completo)
Q0   = 1.0;
tau  = 0.1;         % Durata dell'impulso [s]

q_in_fun = @(t) (t >= 0 & t <= tau) .* (Q0 * sin(pi * t / tau).^2);

%% 3. Discretizzazione Spettrale (SE) e Temporale (Crank-Nicolson)
K     = 40;             % Numero di elementi (h = 0.025)
N     = 4;              % Grado polinomiale GLL
dt    = 5e-4;           % Passo temporale [s]
Nt    = round(T / dt);
t_vec = (0:Nt)' * dt;
x_obs = 0.8 * L;        % Posizione del sensore

[xi, w, D] = gll_nodes_weights_diff(N);
x_edges = linspace(0, L, K + 1);

Np = K * N;             % DOF pressione p_h (C^0 con p(L,t) = 0)
Nq = K * (N + 1);       % DOF portata q_h (discontinua L^2)

% Preallocazione tracce a x = 0.8L
p_traces = zeros(Nt + 1, 3);
q_traces = zeros(Nt + 1, 3);

%% 4. Ciclo sulle 3 geometrie
for g_idx = 1:3
    S_fun = geometries{g_idx, 2};
    
    % Assemblaggio matrici Mp, Mq (diagonali) e B
    Mp_diag = zeros(Np, 1);
    Mq_diag = zeros(Nq, 1);
    B       = sparse(Np, Nq);
    B_loc   = D' * diag(w);     % B_loc(a,b) = w(b) * D(b,a)
    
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
        
        % Rimozione nodo Dirichlet x = L nell'ultimo elemento
        act = 1:(N + 1 - (e == K));
        Mp_diag(idx_p(act))  = Mp_diag(idx_p(act)) + Mp_loc(act);
        B(idx_p(act), idx_q) = B(idx_p(act), idx_q) + B_loc(act, :);
    end
    
    Mp     = spdiags(Mp_diag, 0, Np, Np);
    Mq_inv = spdiags(1 ./ Mq_diag, 0, Nq, Nq);
    Keff   = B * Mq_inv * B';
    
    A_lhs = Mp + 0.25 * dt^2 * Keff;
    A_rhs = Mp - 0.25 * dt^2 * Keff;
    dA    = decomposition(A_lhs);   % Pre-fattorizzazione
    
    % Condizioni iniziali nulle
    P = zeros(Np, 1);
    Q = zeros(Nq, 1);
    
    % Integrazione nel tempo con Crank-Nicolson
    for n = 1:Nt
        tn   = t_vec(n);
        tnp1 = t_vec(n + 1);
        
        F_bar    = zeros(Np, 1);
        F_bar(1) = 0.5 * (q_in_fun(tn) + q_in_fun(tnp1));
        
        rhs    = A_rhs * P + dt * (B * Q) + dt * F_bar;
        P_next = dA \ rhs;
        Q_next = Q - 0.5 * dt * (Mq_inv * (B' * (P_next + P)));
        
        P = P_next;
        Q = Q_next;
        
        % Campionamento di p e q al sensore x = 0.8L
        [p_traces(n + 1, g_idx), q_traces(n + 1, g_idx)] = ...
            eval_at_x(x_obs, P, Q, x_edges, xi, N);
    end
end

%% 5. Figura 1: Tracce di p e q sovrapposte per ciascuna geometria
figure('Color', 'w', 'Position', [100, 100, 1100, 720]);
for g_idx = 1:3
    subplot(3, 1, g_idx);
    plot(t_vec, p_traces(:, g_idx), 'b-',  'LineWidth', 1.8, 'DisplayName', 'p(0.8L, t)');
    hold on;
    plot(t_vec, q_traces(:, g_idx), 'r--', 'LineWidth', 1.8, 'DisplayName', 'q(0.8L, t)');
    xline(0.4, ':k', 'Direct arrival (0.4 s)',    'LabelVerticalAlignment', 'bottom');
    xline(0.6, ':k', 'Reflected arrival (0.6 s)', 'LabelVerticalAlignment', 'bottom');
    grid on;
    xlim([0, T]);
    ylabel('Amplitude');
    title(geometries{g_idx, 1});
    legend('Location', 'northeast');
    if g_idx == 3
        xlabel('Time t [s]');
    end
end

%% 6. Figura 2: Confronto diretto tra le 3 geometrie (p sopra, q sotto)
figure('Color', 'w', 'Position', [140, 140, 1100, 560]);
colors = {'k', 'b', 'r'};

subplot(2, 1, 1); hold on; grid on;
for g_idx = 1:3
    plot(t_vec, p_traces(:, g_idx), colors{g_idx}, 'LineWidth', 1.7, ...
        'DisplayName', geometries{g_idx, 1});
end
ylabel('Pressure p(0.8L, t)');
title('Comparison of Pressure Traces at x = 0.8L');
legend('Location', 'northeast');

subplot(2, 1, 2); hold on; grid on;
for g_idx = 1:3
    plot(t_vec, q_traces(:, g_idx), colors{g_idx}, 'LineWidth', 1.7, ...
        'DisplayName', geometries{g_idx, 1});
end
xlabel('Time t [s]');
ylabel('Flow Rate q(0.8L, t)');
title('Comparison of Volume Flow Rate Traces at x = 0.8L');
legend('Location', 'northeast');

%% ==================== FUNZIONI AUSILIARIE ====================
function [xi, w, D] = gll_nodes_weights_diff(N)
    if N == 1
        xi = [-1; 1];
        w  = [1; 1];
        D  = [-0.5, 0.5; -0.5, 0.5];
        return;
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

function [p_val, q_val] = eval_at_x(x_obs, P, Q, x_edges, xi, N)
    K     = numel(x_edges) - 1;
    P_ext = [P; 0];     % Aggiunge p(L,t) = 0
    
    e = find(x_edges(1:end-1) <= x_obs & x_obs <= x_edges(2:end), 1, 'first');
    xL = x_edges(e);
    xR = x_edges(e + 1);
    xi_obs = 2 * (x_obs - xL) / (xR - xL) - 1;
    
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