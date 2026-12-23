%% Homework 3 - Punto 3: Onda di entropia, convergenza L^1 e conservazione
% Richiede solve_euler_fvm.m nella stessa cartella.
clear; clc; close all;

%% Parametri del problema (fissati dalla traccia)
gamma   = 1.4;
cfl     = 0.8;
T       = 1.0;
bc_type = 'periodic';
N_list  = [50, 100, 200, 400];
fluxes  = {'rusanov', 'hll'};

nN = numel(N_list);
nF = numel(fluxes);
h_vals = 1 ./ N_list;

% Contenitori dei risultati
err_L1      = zeros(nF, nN);
rates       = nan(nF, nN);
steps_all   = zeros(nF, nN);
min_rho_all = zeros(nF, nN);
min_p_all   = zeros(nF, nN);
max_bal_all = zeros(nF, nN);
drift_all   = zeros(nF, nN, 3);   % |integrale(T) - integrale(0)| per [rho, m, E]
max_u_err   = zeros(nF, nN);
max_p_err   = zeros(nF, nN);

% Salviamo i profili finali per il grafico diagnostico opzionale (N = 50 e 400)
profiles = struct();

%% Ciclo sui due flussi e sulle quattro griglie
for f = 1:nF
    flux_name = fluxes{f};
    for k = 1:nN
        N = N_list(k);
        h = h_vals(k);
        x = ((0:N-1) + 0.5) * h;

        % Inizializzazione con medie di cella esatte (u = 1 e p = 1 costanti)
        rho0_avg = exact_avg_rho(x, 0.0, h);
        m0_avg   = rho0_avg;
        E0_avg   = 1.0 / (gamma - 1.0) + 0.5 * rho0_avg;
        U0       = [rho0_avg; m0_avg; E0_avg];

        % Risoluzione con lo schema del Punto 2
        [~, U_end, info] = solve_euler_fvm(U0, T, flux_name, gamma, cfl, bc_type);

        % Media esatta a t = T (per T = 1 coincide con t = 0)
        rho_ex_T = exact_avg_rho(x, T, h);

        % Errore in norma L^1 discreta sulla densita
        err_L1(f, k) = h * sum(abs(U_end(1, :) - rho_ex_T));
        if k > 1
            rates(f, k) = log2(err_L1(f, k-1) / err_L1(f, k));
        end

        % Diagnostica: passi, positivita, bilancio e conservazione globale
        steps_all(f, k)   = info.steps;
        min_rho_all(f, k) = info.min_rho;
        min_p_all(f, k)   = info.min_p;
        max_bal_all(f, k) = info.max_balance_err;
        drift_all(f, k, :) = abs(info.final_integral - info.initial_integral);

        % Controllo aggiuntivo: invarianza di u = 1 e p = 1 a tempo finale
        rho_end = U_end(1, :);
        u_end   = U_end(2, :) ./ rho_end;
        p_end   = (gamma - 1.0) * (U_end(3, :) - 0.5 * (U_end(2, :).^2) ./ rho_end);
        max_u_err(f, k) = max(abs(u_end - 1.0));
        max_p_err(f, k) = max(abs(p_end - 1.0));

        if N == 50 || N == 400
            key = sprintf('%s_%d', flux_name, N);
            profiles.(key).x      = x;
            profiles.(key).rhoT   = rho_end;
            profiles.(key).rho_ex = rho_ex_T;
        end
    end
end

%% Stampa tabella 1: errori L^1 e ordini sperimentali
fprintf('=== Tabella convergenza densita (T = %.1f, CFL = %.1f, BC = %s) ===\n', ...
        T, cfl, bc_type);
fprintf('%-4s  %-8s  |  %-11s  %-7s  |  %-11s  %-7s  |  %-7s\n', ...
        'N', 'h', 'e_N (RUS)', 'rate', 'e_N (HLL)', 'rate', 'RUS/HLL');
fprintf('%s\n', repmat('-', 1, 74));
for k = 1:nN
    if k == 1
        r_rus = '   -   ';
        r_hll = '   -   ';
    else
        r_rus = sprintf('%7.4f', rates(1, k));
        r_hll = sprintf('%7.4f', rates(2, k));
    end
    fprintf('%4d  %8.5f  |  %11.4e  %s  |  %11.4e  %s  |  %7.3f\n', ...
            N_list(k), h_vals(k), ...
            err_L1(1, k), r_rus, ...
            err_L1(2, k), r_hll, ...
            err_L1(1, k) / err_L1(2, k));
end
fprintf('\n');

%% Stampa tabella 2: conservazione globale (bilancio del Punto 2) e positivita
fprintf('=== Conservazione globale e positivita (integrale iniziale esatto = [1, 1, 3]) ===\n');
fprintf('%-7s  %4s  %5s  |  %-8s  %-8s  %-8s  %-8s  |  %-7s  %-7s\n', ...
        'Flusso', 'N', 'passi', 'max_bal', '|dMass|', '|dMom|', '|dEnergy|', 'min_rho', 'min_p');
fprintf('%s\n', repmat('-', 1, 86));
for f = 1:nF
    for k = 1:nN
        fprintf('%-7s  %4d  %5d  |  %8.2e  %8.2e  %8.2e  %8.2e  |  %7.4f  %7.4f\n', ...
                fluxes{f}, N_list(k), steps_all(f, k), max_bal_all(f, k), ...
                drift_all(f, k, 1), drift_all(f, k, 2), drift_all(f, k, 3), ...
                min_rho_all(f, k), min_p_all(f, k));
    end
end
fprintf('\n');

%% Controllo aggiuntivo: mantenimento di u = 1 e p = 1
fprintf('=== Diagnostica extra: scostamento da u=1 e p=1 a t=T ===\n');
for f = 1:nF
    for k = 1:nN
        fprintf('%-7s  N=%3d  |  max|u-1| = %.2e  |  max|p-1| = %.2e\n', ...
                fluxes{f}, N_list(k), max_u_err(f, k), max_p_err(f, k));
    end
end

%% Figura 1 (richiesta): curve di errore in scala log-log
fig1 = figure('Color', 'w');
loglog(h_vals, err_L1(1, :), 'o-', 'LineWidth', 1.6, 'MarkerSize', 7, ...
       'DisplayName', 'Rusanov');
hold on;
loglog(h_vals, err_L1(2, :), 's-', 'LineWidth', 1.6, 'MarkerSize', 7, ...
       'DisplayName', 'HLL');

% Retta di riferimento di pendenza 1 (C scelta solo per non sovrapporsi alle curve)
C_ref = 5.5;
loglog(h_vals, C_ref * h_vals, 'k--', 'LineWidth', 1.2, ...
       'DisplayName', 'Riferimento O(h)');

grid on;
box on;
xticks(fliplr(h_vals));
xticklabels(arrayfun(@(v) sprintf('%.4f', v), fliplr(h_vals), 'UniformOutput', false));
xlabel('Ampiezza di cella h = 1/N');
ylabel('Errore L^1 discreto  e_N');
title('Convergenza sull''onda di entropia (T = 1, CFL = 0.8)');
legend('Location', 'northwest');
print(fig1, 'HW3_punto3_convergenza.png', '-dpng', '-r200');

%% Figura 2 (diagnostica extra, utile per il report): profili di densita a T = 1
fig2 = figure('Color', 'w', 'Position', [100, 100, 900, 380]);
show_N = [50, 400];
for idx = 1:2
    N = show_N(idx);
    subplot(1, 2, idx);
    pr = profiles.(sprintf('rusanov_%d', N));
    ph = profiles.(sprintf('hll_%d', N));
    plot(pr.x, pr.rho_ex, 'k--', 'LineWidth', 1.4, 'DisplayName', 'Media esatta');
    hold on;
    plot(pr.x, pr.rhoT, '-', 'LineWidth', 1.5, 'DisplayName', 'Rusanov');
    plot(ph.x, ph.rhoT, '-', 'LineWidth', 1.5, 'DisplayName', 'HLL');
    grid on; box on;
    ylim([0.75, 1.25]);
    xlabel('x');
    ylabel('\rho(x, T)');
    title(sprintf('Profilo densita a T = 1 (N = %d)', N));
    legend('Location', 'southwest');
end
print(fig2, 'HW3_punto3_profili.png', '-dpng', '-r200');

%% ==================== FUNZIONE LOCALE ====================

function rho_bar = exact_avg_rho(x, t, h)
    rho_bar = 1.0 + 0.2 * (sin(pi * h) / (pi * h)) * sin(2.0 * pi * (x - t));
end