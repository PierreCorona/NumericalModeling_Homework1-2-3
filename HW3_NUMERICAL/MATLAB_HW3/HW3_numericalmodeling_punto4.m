%% HW3 - Punto 4: Onda acustica non lineare (Equazioni di Eulero 1D)
% Numerical Modeling and Simulation for Acoustics - AY 2026/2027
% Salva questo file come hw3_punto4.m ed eseguilo direttamente.

clear; clc; close all;

%% 1. Parametri fisici e numerici
gamma = 1.4;
rho0  = 1.0;
p0    = 1.0 / gamma;
c0    = sqrt(gamma * p0 / rho0);   % = 1.0
cfl   = 0.8;

amplitudes = [0.1, 0.2];
grids      = [200, 800];
flux_list  = {'RUS', 'HLL'};
t_outs     = [0.5, 0.85];          % ordinati in senso crescente

% Imposta true per esportare i grafici in PDF vettoriale (comodo per LaTeX)
save_figs = false;

%% 2. Esecuzione delle 8 simulazioni e controllo positività/conservazione
nA = numel(amplitudes);
nG = numel(grids);
nF = numel(flux_list);
nT = numel(t_outs);

results = cell(nA, nG, nF);

fprintf('=============================================================================================\n');
fprintf('  RIEPILOGO SIMULAZIONI (CFL = %.1f, BC periodiche, check positività e conservazione)\n', cfl);
fprintf('=============================================================================================\n');
fprintf('%-6s %-7s %-6s %-7s %-12s %-12s %-14s\n', ...
    'A', 'Flusso', 'N', 'Passi', 'min(rho)', 'min(p)', 'max |dU_tot|');
fprintf('---------------------------------------------------------------------------------------------\n');

for ia = 1:nA
    A = amplitudes(ia);
    for ifl = 1:nF
        flux_type = flux_list{ifl};
        for ig = 1:nG
            N = grids(ig);
            res = run_euler_periodic(N, A, flux_type, t_outs, rho0, p0, c0, gamma, cfl);
            results{ia, ig, ifl} = res;

            fprintf('%-6.1f %-7s %-6d %-7d %-12.6f %-12.6f %-14.3e\n', ...
                A, flux_type, N, res.steps, res.min_rho, res.min_p, res.max_cons_err);
        end
    end
end
fprintf('=============================================================================================\n\n');

%% 3. Diagnostica formazione shock (teoria vs pendenza discreta N=200 vs N=800)
fprintf('============================================================================================================\n');
fprintf('  IDENTIFICAZIONE SHOCK (pendenza lineare max |d(sin(2*pi*x))/dx| = %.3f)\n', 2*pi);
fprintf('============================================================================================================\n');
fprintf('%-5s %-6s %-7s %-7s %-14s %-14s %-12s %-10s %-16s\n', ...
    'A', 't', 't_s', 'Flusso', 'slope N=200', 'slope N=800', 'Ratio 800/200', 'x_fronte', 'Stato');
fprintf('------------------------------------------------------------------------------------------------------------\n');

for ia = 1:nA
    A  = amplitudes(ia);
    ts = 1 / (pi * (gamma + 1) * A);   % tempo teorico di shock (onda semplice)
    for it = 1:nT
        t_val = t_outs(it);
        if t_val < ts
            stato = 'PRIMA shock';
        else
            stato = 'DOPO shock';
        end

        for ifl = 1:nF
            flux_type = flux_list{ifl};
            r200 = results{ia, 1, ifl};
            r800 = results{ia, 2, ifl};

            % Derivata discreta normalizzata |du/dx|/A (con wrap periodico)
            u200 = r200.u_snaps(it, :) / A;
            u800 = r800.u_snaps(it, :) / A;

            s200 = max(abs(circshift(u200, -1) - u200) / r200.h);
            [s800, idx_front] = max(abs(circshift(u800, -1) - u800) / r800.h);
            x_front = r800.x(idx_front);

            fprintf('%-5.1f %-6.2f %-7.3f %-7s %-14.2f %-14.2f %-12.2f %-10.3f %-16s\n', ...
                A, t_val, ts, flux_type, s200, s800, s800 / s200, x_front, stato);
        end
    end
end
fprintf('============================================================================================================\n');
fprintf('Nota: prima dello shock il rapporto 800/200 resta vicino a 1 (pendenza finita).\n');
fprintf('      Dopo lo shock la discontinuità si comprime sulla griglia e il rapporto sale verso ~3-4.\n\n');

%% 4. Figura 1: Confronto completo u(x,t)/A vs acustica lineare (4 pannelli)
x_ref = linspace(0, 1, 2000);

% Stili distinti: RUS (blu), HLL (arancio/rosso); N=200 (tratteggiato), N=800 (continuo)
colors = {
    [0.15, 0.55, 0.90], [0.00, 0.22, 0.62];   % RUS: N=200, N=800
    [0.95, 0.45, 0.12], [0.75, 0.06, 0.14]    % HLL: N=200, N=800
};
lstyles = {'--', '-'};
lwidths = [1.3, 1.6];

fig1 = figure('Name', 'HW3 Punto 4 - Profili u(x,t)/A', ...
              'Color', 'w', 'Position', [100, 80, 1200, 760]);
tl1 = tiledlayout(2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

leg_handles = gobjects(1, 5);
leg_labels  = {'Rusanov (N=200)', 'Rusanov (N=800)', ...
               'HLL (N=200)', 'HLL (N=800)', 'Acustica lineare'};

tile_idx = 0;
for ia = 1:nA
    A  = amplitudes(ia);
    ts = 1 / (pi * (gamma + 1) * A);
    for it = 1:nT
        t_val = t_outs(it);
        tile_idx = tile_idx + 1;

        nexttile;
        hold on; grid on; box on;

        % Soluzioni numeriche
        h_counter = 0;
        for ifl = 1:nF
            for ig = 1:nG
                h_counter = h_counter + 1;
                r = results{ia, ig, ifl};
                h_line = plot(r.x, r.u_snaps(it, :) / A, ...
                    'Color', colors{ifl, ig}, ...
                    'LineStyle', lstyles{ig}, ...
                    'LineWidth', lwidths(ig));
                if tile_idx == 1
                    leg_handles(h_counter) = h_line;
                end
            end
        end

        % Predizione acustica lineare: sin(2*pi*(x - c0*t))
        u_lin = sin(2 * pi * (x_ref - c0 * t_val));
        h_lin = plot(x_ref, u_lin, 'k:', 'LineWidth', 1.7);
        if tile_idx == 1
            leg_handles(5) = h_lin;
        end

        if t_val < ts
            tag = 'PRIMA dello shock';
        else
            tag = 'DOPO lo shock';
        end

        title(sprintf('A = %.1f, t = %.2f  (t_s \\approx %.2f \\rightarrow %s)', ...
            A, t_val, ts, tag), 'FontSize', 11, 'FontWeight', 'bold');
        xlabel('x', 'FontSize', 10);
        ylabel('u(x, t) / A', 'FontSize', 10);
        xlim([0, 1]);
        ylim([-1.15, 1.15]);
        hold off;
    end
end

title(tl1, 'Equazioni di Eulero 1D: evoluzione onda destra u(x,t)/A vs acustica lineare', ...
    'FontSize', 13, 'FontWeight', 'bold');

lgd1 = legend(leg_handles, leg_labels, 'Orientation', 'horizontal', 'FontSize', 10);
lgd1.Layout.Tile = 'south';

%% 5. Figura 2: Zoom di verifica (A = 0.2) — fronte liscio vs shock vero
fig2 = figure('Name', 'HW3 Punto 4 - Zoom formazione shock (A = 0.2)', ...
              'Color', 'w', 'Position', [140, 120, 1150, 440]);
tl2 = tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

% --- Pannello sinistro: t = 0.50 (centrato sul bordo periodico x = 0 ≡ 1) ---
nexttile;
hold on; grid on; box on;
leg_h2 = gobjects(1, 5);
h_counter = 0;
for ifl = 1:nF
    for ig = 1:nG
        h_counter = h_counter + 1;
        r = results{2, ig, ifl};  % A = 0.2
        x_shift = mod(r.x + 0.5, 1) - 0.5;
        [x_s, ord] = sort(x_shift);
        u_s = r.u_snaps(1, ord) / amplitudes(2);
        leg_h2(h_counter) = plot(x_s, u_s, ...
            'Color', colors{ifl, ig}, ...
            'LineStyle', lstyles{ig}, ...
            'LineWidth', lwidths(ig));
    end
end
x_z1 = linspace(-0.15, 0.15, 600);
leg_h2(5) = plot(x_z1, sin(2 * pi * (x_z1 - c0 * t_outs(1))), 'k:', 'LineWidth', 1.7);
xlim([-0.15, 0.15]);
ylim([-1.15, 1.15]);
xlabel('x_{per} = mod(x + 0.5, 1) - 0.5   (bordo x=0 \equiv 1)', 'FontSize', 10);
ylabel('u(x, t) / A', 'FontSize', 10);
title('Zoom A = 0.2, t = 0.50 (PRIMA dello shock: pendenza finita)', ...
    'FontSize', 11, 'FontWeight', 'bold');
hold off;

% --- Pannello destro: t = 0.85 (intorno a x ≈ 0.35) ---
nexttile;
hold on; grid on; box on;
for ifl = 1:nF
    for ig = 1:nG
        r = results{2, ig, ifl};  % A = 0.2
        plot(r.x, r.u_snaps(2, :) / amplitudes(2), ...
            'Color', colors{ifl, ig}, ...
            'LineStyle', lstyles{ig}, ...
            'LineWidth', lwidths(ig));
    end
end
x_z2 = linspace(0.25, 0.45, 600);
plot(x_z2, sin(2 * pi * (x_z2 - c0 * t_outs(2))), 'k:', 'LineWidth', 1.7);
xlim([0.25, 0.45]);
ylim([-1.15, 1.15]);
xlabel('x', 'FontSize', 10);
ylabel('u(x, t) / A', 'FontSize', 10);
title('Zoom A = 0.2, t = 0.85 (DOPO lo shock: fronte che si verticalizza)', ...
    'FontSize', 11, 'FontWeight', 'bold');
hold off;

title(tl2, 'Confronto ravvicinato della convergenza in griglia (A = 0.2)', ...
    'FontSize', 13, 'FontWeight', 'bold');
lgd2 = legend(leg_h2, leg_labels, 'Orientation', 'horizontal', 'FontSize', 10);
lgd2.Layout.Tile = 'south';

if save_figs
    exportgraphics(fig1, 'hw3_punto4_profili.pdf', 'ContentType', 'vector');
    exportgraphics(fig2, 'hw3_punto4_zoom_shock.pdf', 'ContentType', 'vector');
    fprintf('Grafici salvati in formato PDF vettoriale.\n');
end

%% ========================================================================
%  FUNZIONI LOCALI
% =========================================================================

function res = run_euler_periodic(N, A, flux_type, t_outs, rho0, p0, c0, gamma, cfl)
    h = 1 / N;
    x = ((1:N) - 0.5) * h;   % centri cella in (0, 1)

    % Inizializzazione variabili conservative nei centri cella
    U = init_right_wave(x, A, rho0, p0, c0, gamma);
    total0 = h * sum(U, 2);

    [rho, u, p, c] = cons_to_prim(U, gamma);
    if any(rho <= 0) || any(p <= 0) || any(~isfinite(rho)) || any(~isfinite(p))
        error('Dato iniziale non fisico (A=%.2f, N=%d).', A, N);
    end

    min_rho      = min(rho);
    min_p        = min(p);
    max_cons_err = 0;
    steps        = 0;
    t            = 0;

    n_out   = numel(t_outs);
    u_snaps = zeros(n_out, N);
    t_snaps = zeros(1, n_out);

    for k = 1:n_out
        t_target = t_outs(k);

        while t < t_target
            max_speed = max(abs(u) + c);
            dt_cfl    = cfl * h / max_speed;

            % Accorcia dt se serve per colpire t_target esattamente
            if t + dt_cfl >= t_target
                dt = t_target - t;
                hit_target = true;
            else
                dt = dt_cfl;
                hit_target = false;
            end

            % Condizioni al contorno periodiche:
            % interfaccia i+1/2 tra cella i (UL) e cella i+1 mod N (UR)
            UL = U;
            UR = circshift(U, -1, 2);

            F_right = numerical_flux(UL, UR, gamma, flux_type);
            F_left  = circshift(F_right, 1, 2);

            % Update ai volumi finiti (Eulero esplicito in tempo)
            U = U - (dt / h) * (F_right - F_left);

            if hit_target
                t = t_target;
            else
                t = t + dt;
            end
            steps = steps + 1;

            % Controllo positività densità e pressione
            [rho, u, p, c] = cons_to_prim(U, gamma);
            if any(rho <= 0) || any(p <= 0) || any(~isfinite(rho)) || any(~isfinite(p))
                error('Positività violata (A=%.2f, %s, N=%d, t=%.6f): min(rho)=%.3e, min(p)=%.3e', ...
                      A, flux_type, N, t, min(rho), min(p));
            end
            min_rho = min(min_rho, min(rho));
            min_p   = min(min_p, min(p));

            % Bilancio discreto globale (con BC periodiche la somma resta costante)
            cons_err     = max(abs(h * sum(U, 2) - total0));
            max_cons_err = max(max_cons_err, cons_err);
        end

        u_snaps(k, :) = u;
        t_snaps(k)    = t;
    end

    res.x            = x;
    res.h            = h;
    res.u_snaps      = u_snaps;
    res.t_snaps      = t_snaps;
    res.steps        = steps;
    res.min_rho      = min_rho;
    res.min_p        = min_p;
    res.max_cons_err = max_cons_err;
end

function U0 = init_right_wave(x, A, rho0, p0, c0, gamma)
    u_in   = A * sin(2 * pi * x);
    C      = c0 + 0.5 * (gamma - 1) * u_in;
    rho_in = rho0 * (C / c0).^(2 / (gamma - 1));
    p_in   = p0 * (rho_in / rho0).^gamma;

    m_in = rho_in .* u_in;
    E_in = p_in / (gamma - 1) + 0.5 * rho_in .* u_in.^2;

    U0 = [rho_in; m_in; E_in];
end

function [rho, u, p, c] = cons_to_prim(U, gamma)
    rho = U(1, :);
    m   = U(2, :);
    E   = U(3, :);

    u = m ./ rho;
    p = (gamma - 1) * (E - 0.5 * m.^2 ./ rho);

    if any(rho <= 0) || any(p <= 0) || any(~isfinite(rho)) || any(~isfinite(p))
        c = nan(size(rho));
    else
        c = sqrt(gamma * p ./ rho);
    end
end

function F = physical_flux(U, u, p)
    m = U(2, :);
    E = U(3, :);
    F = [m; m .* u + p; u .* (E + p)];
end

function Fhat = numerical_flux(UL, UR, gamma, flux_type)
    [rhoL, uL, pL, cL] = cons_to_prim(UL, gamma);
    [rhoR, uR, pR, cR] = cons_to_prim(UR, gamma);

    if any(rhoL <= 0) || any(pL <= 0) || any(rhoR <= 0) || any(pR <= 0)
        error('Stato non positivo rilevato nel calcolo del flusso numerico.');
    end

    FL = physical_flux(UL, uL, pL);
    FR = physical_flux(UR, uR, pR);

    switch upper(flux_type)
        case 'RUS'
            a    = max(abs(uL) + cL, abs(uR) + cR);
            Fhat = 0.5 * (FL + FR) - 0.5 * a .* (UR - UL);

        case 'HLL'
            s_minus = min(0, min(uL - cL, uR - cR));
            s_plus  = max(0, max(uL + cL, uR + cR));
            denom   = s_plus - s_minus;
            Fhat    = (s_plus .* FL - s_minus .* FR + (s_minus .* s_plus) .* (UR - UL)) ./ denom;

        otherwise
            error('Flusso numerico non supportato: %s', flux_type);
    end
end