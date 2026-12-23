%% Homework 2 - Point 3: Spectral Element Method + Leap-Frog Verification
clear; clc;

% Parametri fisici del problema
L    = 1.0;
c    = 1.0;
rho0 = 1.0;
k    = pi / 2;
T    = 0.5;

% I due profili di sezione richiesti
cases = {
    struct('name', 'S(x) = 1',         'S', @(x) ones(size(x)),    'dS', @(x) zeros(size(x))), ...
    struct('name', 'S(x) = (1 + 2x)^2','S', @(x) (1 + 2*x).^2,     'dS', @(x) 4*(1 + 2*x))
};

for ic = 1:numel(cases)
    S_fun  = cases{ic}.S;
    dS_fun = cases{ic}.dS;

    % Soluzioni esatte, sorgenti e dati al contorno/iniziali
    p_ex   = @(x,t) cos(k*x) .* cos(k*t);
    q_ex   = @(x,t) S_fun(x) .* sin(k*x) .* sin(k*t);
    f_fun  = @(x,t) dS_fun(x) .* sin(k*x) .* sin(k*t);
    g_fun  = @(x,t) zeros(size(x));
    p0_fun = @(x)   cos(k*x);
    q0_fun = @(x)   zeros(size(x));
    qin    = @(t)   0.0;

    fprintf('\n========================================================================\n');
    fprintf('  VERIFICATION TESTS FOR %s\n', cases{ic}.name);
    fprintf('========================================================================\n');

    %% TEST 1: Variazione della mesh h = L/K (grado N fisso, dt molto piccolo)
    N_fix  = 2;
    K_list = [4, 8, 16, 32];
    dt_h   = 2.5e-4;   % errore temporale ~1e-8 << errore spaziale

    h_vals = L ./ K_list;
    ep_h   = zeros(size(K_list));
    eq_h   = zeros(size(K_list));
    rp_h   = nan(size(K_list));
    rq_h   = nan(size(K_list));

    for i = 1:numel(K_list)
        [ep_h(i), eq_h(i)] = solve_SE_leapfrog(L, c, rho0, T, K_list(i), N_fix, dt_h, ...
                                               S_fun, f_fun, g_fun, p0_fun, q0_fun, qin, p_ex, q_ex);
        if i > 1
            rp_h(i) = log(ep_h(i-1)/ep_h(i)) / log(h_vals(i-1)/h_vals(i));
            rq_h(i) = log(eq_h(i-1)/eq_h(i)) / log(h_vals(i-1)/h_vals(i));
        end
    end

    fprintf('\n--- Test 1: Mesh refinement (N = %d, dt = %.1e) ---\n', N_fix, dt_h);
    T1 = table(K_list', h_vals', ep_h', rp_h', eq_h', rq_h', ...
        'VariableNames', {'K', 'h', 'Err_p_L2', 'Rate_p', 'Err_q_L2', 'Rate_q'});
    disp(T1);

    %% TEST 2: Variazione del grado polinomiale N (K fisso, dt molto piccolo)
    K_fix  = 4;
    N_list = [1, 2, 3, 4, 5, 6];
    dt_p   = 5e-5;     % dt molto piccolo per evidenziare la convergenza spettrale

    ep_N = zeros(size(N_list));
    eq_N = zeros(size(N_list));
    dt_cfl = zeros(size(N_list));

    for i = 1:numel(N_list)
        [ep_N(i), eq_N(i), dt_cfl(i)] = solve_SE_leapfrog(L, c, rho0, T, K_fix, N_list(i), dt_p, ...
                                                          S_fun, f_fun, g_fun, p0_fun, q0_fun, qin, p_ex, q_ex);
    end

    fprintf('--- Test 2: Polynomial degree refinement (K = %d, h = %.2f, dt = %.1e) ---\n', ...
            K_fix, L/K_fix, dt_p);
    T2 = table(N_list', dt_cfl', ep_N', eq_N', ...
        'VariableNames', {'N', 'dt_max_CFL', 'Err_p_L2', 'Err_q_L2'});
    disp(T2);

    %% TEST 3: Variazione del passo temporale dt (spazio molto accurato: K=4, N=6)
    K_t     = 4;
    N_t_deg = 6;
    Nt_list = [100, 200, 400, 800];
    dt_list = T ./ Nt_list;

    ep_t = zeros(size(dt_list));
    eq_t = zeros(size(dt_list));
    rp_t = nan(size(dt_list));
    rq_t = nan(size(dt_list));

    for i = 1:numel(dt_list)
        [ep_t(i), eq_t(i)] = solve_SE_leapfrog(L, c, rho0, T, K_t, N_t_deg, dt_list(i), ...
                                               S_fun, f_fun, g_fun, p0_fun, q0_fun, qin, p_ex, q_ex);
        if i > 1
            rp_t(i) = log(ep_t(i-1)/ep_t(i)) / log(dt_list(i-1)/dt_list(i));
            rq_t(i) = log(eq_t(i-1)/eq_t(i)) / log(dt_list(i-1)/dt_list(i));
        end
    end

    fprintf('--- Test 3: Time step refinement (K = %d, N = %d) ---\n', K_t, N_t_deg);
    T3 = table(Nt_list', dt_list', ep_t', rp_t', eq_t', rq_t', ...
        'VariableNames', {'Nt', 'dt', 'Err_p_L2', 'Rate_p', 'Err_q_L2', 'Rate_q'});
    disp(T3);
end

%% ========================================================================
%  SOLVER: 1D Spectral Element (C0 for p, L2 for q) + Leap-Frog
% =========================================================================
function [err_p, err_q, dt_max] = solve_SE_leapfrog(L, c, rho0, T, K, N, dt, ...
                                                    S_fun, f_fun, g_fun, p0_fun, q0_fun, qin_fun, p_ex, q_ex)
    % 1. Nodi GLL, pesi di quadratura e matrice di differenziazione su [-1, 1]
    [xi, w, D] = gll_nodes_weights_diff(N);

    % 2. Assemblaggio delle griglie, dei pesi lumped e della matrice B
    he = L / K;
    Je = he / 2;

    Np_full = K * N + 1;
    Nq      = K * (N + 1);

    x_p_full = zeros(Np_full, 1);
    wp_full  = zeros(Np_full, 1);
    x_q      = zeros(Nq, 1);
    wq       = zeros(Nq, 1);

    % Matrice locale B_e(r, s) = int_{-1}^1 ell_s(xi) * ell_r'(xi) dxi = w_s * D(s, r)
    Be = D' * diag(w);

    nnz_est = K * (N + 1)^2;
    I_idx = zeros(nnz_est, 1);
    J_idx = zeros(nnz_est, 1);
    V_val = zeros(nnz_est, 1);
    ptr   = 0;

    for e = 1:K
        xL = (e - 1) * he;
        xR = e * he;
        xe = 0.5 * (xL + xR) + Je * xi;

        idx_p = (e - 1) * N + (1:(N + 1));
        idx_q = (e - 1) * (N + 1) + (1:(N + 1));

        x_p_full(idx_p) = xe;
        wp_full(idx_p)  = wp_full(idx_p) + Je * w;

        x_q(idx_q) = xe;
        wq(idx_q)  = Je * w;

        [RR, CC] = ndgrid(idx_p, idx_q);
        m = numel(Be);
        I_idx(ptr + (1:m)) = RR(:);
        J_idx(ptr + (1:m)) = CC(:);
        V_val(ptr + (1:m)) = Be(:);
        ptr = ptr + m;
    end

    B_full = sparse(I_idx, J_idx, V_val, Np_full, Nq);

    % Condizione essenziale p(L, t) = 0 -> rimozione dell'ultimo nodo
    x_p = x_p_full(1:end-1);
    wp  = wp_full(1:end-1);
    B   = B_full(1:end-1, :);

    % 3. Matrici di massa diagonali (salvate come vettori)
    Mp_diag = (S_fun(x_p) / (rho0 * c^2)) .* wp;
    Mq_diag = (rho0 ./ S_fun(x_q)) .* wq;

    invMp = 1 ./ Mp_diag;
    invMq = 1 ./ Mq_diag;

    % Verifica esatta della stabilità CFL del Leap-Frog
    C_op   = spdiags(sqrt(invMp), 0, numel(x_p), numel(x_p)) * B * ...
             spdiags(sqrt(invMq), 0, Nq, Nq);
    s_max  = svds(C_op, 1);
    dt_max = 2.0 / s_max;
    if dt > dt_max
        warning('CFL violata! dt = %.2e > dt_max = %.2e (K=%d, N=%d)', dt, dt_max, K, N);
    end

    % 4. Integrazione temporale Leap-Frog (Kick-Drift-Kick)
    Nt = round(T / dt);
    dt = T / Nt;

    P = p0_fun(x_p);
    Q = q0_fun(x_q);
    G_curr = wq .* g_fun(x_q, 0.0);

    for n = 1:Nt
        t_mid  = (n - 0.5) * dt;
        t_next = n * dt;

        % Mezzo passo per Q (t^n -> t^{n+1/2})
        Q_half = Q + 0.5 * dt * (invMq .* (-B' * P + G_curr));

        % Passo intero per P (t^n -> t^{n+1})
        F_mid    = wp .* f_fun(x_p, t_mid);
        F_mid(1) = F_mid(1) + qin_fun(t_mid);
        P        = P + dt * (invMp .* (B * Q_half + F_mid));

        % Mezzo passo per Q (t^{n+1/2} -> t^{n+1})
        G_next = wq .* g_fun(x_q, t_next);
        Q      = Q_half + 0.5 * dt * (invMq .* (-B' * P + G_next));

        G_curr = G_next;
    end

    % 5. Errori in norma L2 discreta (quadratura GLL) al tempo finale T
    err_p = sqrt(sum(wp .* (p_ex(x_p, T) - P).^2));
    err_q = sqrt(sum(wq .* (q_ex(x_q, T) - Q).^2));
end

%% ========================================================================
%  HELPER: Nodi GLL, pesi e matrice di differenziazione su [-1, 1]
% =========================================================================
function [xi, w, D] = gll_nodes_weights_diff(N)
    if N == 1
        xi = [-1; 1];
        w  = [1; 1];
        D  = [-0.5, 0.5; -0.5, 0.5];
        return;
    end

    % Stima iniziale: nodi di Chebyshev-Gauss-Lobatto ordinati in [-1, 1]
    xi = -cos(pi * (0:N)' / N);
    P  = zeros(N + 1, N + 1);
    xi_old = 2 * ones(N + 1, 1);

    % Newton-Raphson sulle radici di (1 - xi^2) * L_N'(xi) = 0
    while max(abs(xi - xi_old)) > 1e-15
        xi_old  = xi;
        P(:, 1) = 1;
        P(:, 2) = xi;
        for m = 2:N
            P(:, m+1) = ((2*m - 1) * xi .* P(:, m) - (m - 1) * P(:, m-1)) / m;
        end
        xi = xi_old - (xi .* P(:, N+1) - P(:, N)) ./ ((N + 1) * P(:, N+1));
    end
    xi(1)   = -1;
    xi(end) =  1;

    % Valutazione finale di L_N(xi) per massima precisione
    P(:, 1) = 1;
    P(:, 2) = xi;
    for m = 2:N
        P(:, m+1) = ((2*m - 1) * xi .* P(:, m) - (m - 1) * P(:, m-1)) / m;
    end
    LN = P(:, N + 1);

    % Pesi GLL
    w = 2 ./ (N * (N + 1) * (LN.^2));

    % Matrice di differenziazione D(i,j) = ell_j'(xi_i)
    D = zeros(N + 1, N + 1);
    for i = 1:(N + 1)
        for j = 1:(N + 1)
            if i ~= j
                D(i, j) = (LN(i) / LN(j)) / (xi(i) - xi(j));
            end
        end
    end
    D(1, 1)     = -N * (N + 1) / 4;
    D(end, end) =  N * (N + 1) / 4;
end