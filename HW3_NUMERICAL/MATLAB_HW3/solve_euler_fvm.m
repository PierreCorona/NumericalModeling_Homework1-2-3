function [x, U, info] = solve_euler_fvm(U0, T, flux_type, gamma, cfl, bc_type)
% SOLVE_EULER_FVM Schema ai Volumi Finiti (costante a tratti + Eulero in avanti)
% per le equazioni di Eulero 1D su (0,1).
%
% Input:
%   U0        : matrice 3 x N delle medie iniziali [rho; m; E]
%   T         : tempo finale (>= 0)
%   flux_type : 'rusanov' oppure 'hll'
%   gamma     : rapporto dei calori specifici (default: 1.4)
%   cfl       : numero CFL (default: 0.8)
%   bc_type   : 'periodic' (default) oppure 'transmissive'
%
% Output:
%   x         : centri delle N celle (1 x N), x_i = (i - 0.5) * h
%   U         : stato finale 3 x N al tempo T
%   info      : struct con diagnostica (passi, dt_hist, min_rho, min_p,
%               max_balance_err, initial_integral, final_integral)

    if nargin < 4 || isempty(gamma),   gamma   = 1.4;        end
    if nargin < 5 || isempty(cfl),     cfl     = 0.8;        end
    if nargin < 6 || isempty(bc_type), bc_type = 'periodic'; end

    if size(U0, 1) ~= 3 || isempty(U0)
        error('solve_euler_fvm:InvalidInput', 'U0 deve avere dimensione 3 x N.');
    end
    if T < 0 || gamma <= 1 || cfl <= 0
        error('solve_euler_fvm:InvalidInput', ...
              'Richiesti T >= 0, gamma > 1 e cfl > 0.');
    end

    N = size(U0, 2);
    h = 1 / N;
    x = ((0:N-1) + 0.5) * h;
    U = U0;

    % Verifica iniziale di positività (rho > 0, p > 0)
    [rho0, ~, p0, ~] = cons2prim(U, gamma);
    min_rho = min(rho0);
    min_p   = min(p0);

    t               = 0;
    steps           = 0;
    dt_hist         = [];
    max_balance_err = 0;
    initial_int     = h * sum(U, 2);

    while t < T - 1e-14 * max(1, T)
        % 1. Variabili primitive e velocità del suono
        [~, u, ~, c] = cons2prim(U, gamma);

        % 2. Passo temporale adattivo (condizione CFL + atterraggio esatto su T)
        max_speed = max(abs(u) + c);
        dt_cfl    = cfl * h / max_speed;
        if t + dt_cfl >= T
            dt     = T - t;
            t_next = T;
        else
            dt     = dt_cfl;
            t_next = t + dt;
        end

        % 3. Celle ghost per le condizioni al contorno
        U_ext = apply_bc(U, bc_type);

        % 4. Flussi numerici su tutte le N + 1 interfacce (calcolati una sola volta)
        UL   = U_ext(:, 1:end-1);
        UR   = U_ext(:, 2:end);
        Fhat = numerical_flux(UL, UR, flux_type, gamma);

        % 5. Aggiornamento Eulero in avanti
        sum_old = h * sum(U, 2);
        U_new   = U - (dt / h) * (Fhat(:, 2:end) - Fhat(:, 1:end-1));
        sum_new = h * sum(U_new, 2);

        % 6. Residuo del bilancio discreto:
        %    h*sum(U^{n+1}) - h*sum(U^n) + dt*(F_{N+1/2} - F_{1/2}) == 0
        bal_res = max(abs((sum_new - sum_old) + dt * (Fhat(:, end) - Fhat(:, 1))));
        max_balance_err = max(max_balance_err, bal_res);

        % 7. Controllo positività di densità e pressione dopo l'aggiornamento
        [rho_new, ~, p_new, ~] = cons2prim(U_new, gamma);
        min_rho = min(min_rho, min(rho_new));
        min_p   = min(min_p,   min(p_new));

        % Avanza al passo successivo
        U = U_new;
        t = t_next;
        steps = steps + 1;
        dt_hist(end + 1) = dt; %#ok<AGROW>
    end

    info = struct( ...
        'steps',            steps, ...
        't',                t, ...
        'dt_hist',          dt_hist, ...
        'min_rho',          min_rho, ...
        'min_p',            min_p, ...
        'max_balance_err',  max_balance_err, ...
        'initial_integral', initial_int, ...
        'final_integral',   h * sum(U, 2));
end

%% ==================== FUNZIONI LOCALI ====================

function [rho, u, p, c] = cons2prim(U, gamma)
    rho = U(1, :);
    if any(~isfinite(rho)) || any(rho <= 0)
        error('solve_euler_fvm:NonPositiveDensity', ...
              'Densita non positiva o non finita (min rho = %.3e).', min(rho));
    end

    u = U(2, :) ./ rho;
    p = (gamma - 1) * (U(3, :) - 0.5 * (U(2, :).^2) ./ rho);
    if any(~isfinite(p)) || any(p <= 0)
        error('solve_euler_fvm:NonPositivePressure', ...
              'Pressione non positiva o non finita (min p = %.3e).', min(p));
    end

    c = sqrt(gamma * p ./ rho);
end

function F = euler_flux(U, u, p)
    F = [U(2, :);
         U(2, :) .* u + p;
         u .* (U(3, :) + p)];
end

function Fhat = numerical_flux(UL, UR, flux_type, gamma)
    [~, uL, pL, cL] = cons2prim(UL, gamma);
    [~, uR, pR, cR] = cons2prim(UR, gamma);
    FL = euler_flux(UL, uL, pL);
    FR = euler_flux(UR, uR, pR);

    switch lower(flux_type)
        case 'rusanov'
            a    = max(abs(uL) + cL, abs(uR) + cR);
            Fhat = 0.5 * (FL + FR) - 0.5 * a .* (UR - UL);

        case 'hll'
            s_minus = min(0, min(uL - cL, uR - cR));
            s_plus  = max(0, max(uL + cL, uR + cR));
            Fhat    = (s_plus .* FL - s_minus .* FR ...
                       + (s_minus .* s_plus) .* (UR - UL)) ./ (s_plus - s_minus);

        otherwise
            error('solve_euler_fvm:UnknownFlux', ...
                  'Flusso non riconosciuto: %s (usa ''rusanov'' o ''hll'').', flux_type);
    end
end

function U_ext = apply_bc(U, bc_type)
    switch lower(bc_type)
        case 'periodic'
            U_ext = [U(:, end), U, U(:, 1)];
        case 'transmissive'
            U_ext = [U(:, 1), U, U(:, end)];
        otherwise
            error('solve_euler_fvm:UnknownBC', ...
                  'BC non riconosciuta: %s (usa ''periodic'' o ''transmissive'').', bc_type);
    end
end