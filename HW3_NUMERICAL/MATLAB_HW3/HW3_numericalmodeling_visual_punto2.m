%% Confronto Rusanov vs HLL nei 3 regimi di flusso (Eulero 1D)
clear; clc; close all;

gamma = 1.4;
N     = 150;
h     = 1 / N;
x     = ((0:N-1) + 0.5) * h;

rho0  = 1.0;
p0    = 1.0 / gamma;       % cosi c0 = sqrt(gamma*p0/rho0) = 1.0 esatto
c0    = sqrt(gamma * p0 / rho0);

T     = 0.35;              % tempo finale (nessun wrap periodico)
cfl   = 0.8;
amp   = 0.01;              % ampiezza piccola -> regime quasi lineare
sigma = 0.04;

% Prova anche [-0.8, -2.0] al posto di [0.8, 2.0]: risultati speculari!
u_list = [0.0, 0.8, 2.0];
titles = { ...
    'Subsonico simmetrico (u = 0, M = 0)', ...
    'Subsonico sbilanciato (u = +0.8, M = 0.8)', ...
    'Supersonico (u = +2.0, M = 2.0)'};

figure('Color', 'w', 'Position', [80 80 1320 680]);
fprintf('=== Confronto su onda acustica lenta (N=%d, T=%.2f, CFL=%.1f) ===\n', N, T, cfl);

for k = 1:3
    u0 = u_list(k);
    a  = abs(u0) + c0;
    sm = min(0, u0 - c0);
    sp = max(0, u0 + c0);
    lams = [u0 - c0, u0, u0 + c0];

    %% --- RIGA 1: Ventagli d'onda nello spazio-tempo (x, t) ---
    subplot(2, 3, k); hold on; box on; grid on;
    tf = 1.0;

    % Regione coperta da Rusanov [-a, +a]
    p_rus = fill([-a, a, 0], [tf, tf, 0], [0.88 0.25 0.25], ...
        'FaceAlpha', 0.16, 'EdgeColor', [0.80 0.12 0.12], 'LineWidth', 1.3);

    % Regione coperta da HLL [s-, s+]
    p_hll = fill([sm, sp, 0], [tf, tf, 0], [0.12 0.45 0.85], ...
        'FaceAlpha', 0.28, 'EdgeColor', [0.05 0.30 0.78], ...
        'LineWidth', 1.6, 'LineStyle', '--');

    % Interfaccia x = 0
    plot([0 0], [0 tf], 'k:', 'LineWidth', 1.1);

    % Tre rette caratteristiche reali: x = lambda * t
    p_w1 = plot([0 lams(1)*tf], [0 tf], 'Color', [0.10 0.65 0.25], 'LineWidth', 2.0);
    p_w2 = plot([0 lams(2)*tf], [0 tf], 'Color', [0.90 0.55 0.00], 'LineWidth', 2.0, 'LineStyle', '-.');
    p_w3 = plot([0 lams(3)*tf], [0 tf], 'Color', [0.50 0.15 0.70], 'LineWidth', 2.0);

    xlim([-3.3 3.3]); ylim([0 tf]);
    xlabel('Velocita x / t');
    ylabel('Tempo t');
    title(titles{k}, 'FontWeight', 'bold');

    if k == 1
        legend([p_rus, p_hll, p_w1, p_w2, p_w3], ...
            {'Rusanov [-a, +a]', 'HLL [s_-, s_+]', ...
             '\lambda_1 = u - c', '\lambda_2 = u', '\lambda_3 = u + c'}, ...
            'Location', 'north', 'NumColumns', 2, 'FontSize', 7.5);
    end

    %% --- RIGA 2: Simulazione Eulero 1D sull'onda acustica lenta ---
    [y_rus, y_ex, st] = run_euler_1d(x, h, N, rho0, u0, p0, c0, gamma, T, cfl, amp, sigma, 'RUS');
    [y_hll, ~,    ~ ] = run_euler_1d(x, h, N, rho0, u0, p0, c0, gamma, T, cfl, amp, sigma, 'HLL');

    l1_rus = mean(abs(y_rus - y_ex));
    l1_hll = mean(abs(y_hll - y_ex));
    fprintf('u0=%+.1f (passi=%3d): picco RUS=%.3f, HLL=%.3f | L1 RUS=%.4f, HLL=%.4f (RUS/HLL = %.2fx)\n', ...
        u0, st, max(y_rus), max(y_hll), l1_rus, l1_hll, l1_rus / l1_hll);

    subplot(2, 3, k + 3); hold on; box on; grid on;
    h_ex  = plot(x, y_ex,  'k-',  'LineWidth', 1.8);
    h_hll = plot(x, y_hll, 'b--', 'LineWidth', 1.8);
    h_rus = plot(x, y_rus, 'r-',  'LineWidth', 1.6);

    xlim([0 1]); ylim([-0.05 1.15]);
    xlabel('Posizione x');
    ylabel('(\rho - \rho_0) / A');
    title(sprintf('Onda acustica lenta (L^1 RUS/HLL = %.2fx)', l1_rus / l1_hll));

    if k == 1
        legend([h_ex, h_hll, h_rus], {'Esatta (lin.)', 'HLL', 'Rusanov'}, ...
            'Location', 'northeast', 'FontSize', 8);
    end
end

sgtitle('Confronto tra Rusanov e HLL nei tre regimi di flusso (c_0 = 1.0)', ...
    'FontSize', 14, 'FontWeight', 'bold');

%% ==================== FUNZIONI LOCALI ====================
function [y_num, y_ex, steps] = run_euler_1d(x, h, N, rho0, u0, p0, c0, gamma, T, cfl, amp, sigma, scheme)
    eps_wave = amp * exp(-((x - 0.5).^2) / (2 * sigma^2));

    % Seleziona l'onda acustica piu lenta (r1 se u0 >= 0, r3 se u0 < 0)
    if u0 >= 0
        rho   = rho0 + eps_wave;
        u     = u0   - (c0 / rho0) * eps_wave;
        p     = p0   + c0^2 * eps_wave;
        speed = u0 - c0;
    else
        rho   = rho0 + eps_wave;
        u     = u0   + (c0 / rho0) * eps_wave;
        p     = p0   + c0^2 * eps_wave;
        speed = u0 + c0;
    end

    U = [rho; rho .* u; p / (gamma - 1) + 0.5 * rho .* u.^2];

    t = 0.0;
    steps = 0;
    while t < T - 1e-14
        [~, v, pr, c] = cons2prim(U, gamma);
        dt = min(cfl * h / max(abs(v) + c), T - t);

        % Celle ghost periodiche
        U_ext = [U(:, end), U, U(:, 1)];
        [~, ve, pe, ce] = cons2prim(U_ext, gamma);
        Fe = euler_flux(U_ext, ve, pe);

        UL = U_ext(:, 1:end-1);  UR = U_ext(:, 2:end);
        FL = Fe(:, 1:end-1);     FR = Fe(:, 2:end);
        vL = ve(1:end-1);        vR = ve(2:end);
        cL = ce(1:end-1);        cR = ce(2:end);

        if strcmp(scheme, 'RUS')
            a = max(abs(vL) + cL, abs(vR) + cR);
            Fhat = 0.5 * (FL + FR) - 0.5 * (repmat(a, 3, 1) .* (UR - UL));
        else
            sm = min(0, min(vL - cL, vR - cR));
            sp = max(0, max(vL + cL, vR + cR));
            Fhat = (repmat(sp, 3, 1) .* FL - repmat(sm, 3, 1) .* FR ...
                  + repmat(sm .* sp, 3, 1) .* (UR - UL)) ./ repmat(sp - sm, 3, 1);
        end

        U = U - (dt / h) * (Fhat(:, 2:end) - Fhat(:, 1:end-1));
        t = t + dt;
        steps = steps + 1;

        % Verifica positività di densità e pressione
        [r_chk, ~, p_chk, ~] = cons2prim(U, gamma);
        if any(r_chk <= 0) || any(p_chk <= 0)
            error('Densita o pressione non positiva al passo %d.', steps);
        end
    end

    [r_end, ~, ~, ~] = cons2prim(U, gamma);
    y_num = (r_end - rho0) / amp;
    x_shift = mod(x - speed * T, 1);
    y_ex  = exp(-((x_shift - 0.5).^2) / (2 * sigma^2));
end

function [rho, u, p, c] = cons2prim(U, gamma)
    rho = U(1, :);
    u   = U(2, :) ./ rho;
    p   = (gamma - 1) * (U(3, :) - 0.5 * U(2, :).^2 ./ rho);
    c   = sqrt(gamma * p ./ rho);
end

function F = euler_flux(U, u, p)
    F = [U(2, :);
         U(2, :) .* u + p;
         u .* (U(3, :) + p)];
end