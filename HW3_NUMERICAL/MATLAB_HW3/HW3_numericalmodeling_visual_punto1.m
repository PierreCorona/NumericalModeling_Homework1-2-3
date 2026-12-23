%% 
%% Animazione: moto delle zone calde e fredde (onda di entropia) in Eulero 1D
%  Solver FVM con flusso numerico HLL e passi adattivi CFL (HW3, Punto 2).
clear; clc; close all;

%% 1. Scegli lo scenario (1, 2 oppure 3)
%   1 -> HW3 Punto 3: corrente costante u = 1 (strisce trascinate a v = 1)
%   2 -> Gas fermo u = 0 (nessuna spinta -> strisce congelate sul posto)
%   3 -> Onda sonora che attraversa una bolla calda (la sposta solo mentre passa)
scenario = 3;

%% 2. Parametri fisici e griglia
gamma = 1.4;
N     = 400;                 % numero di celle
h     = 1 / N;
x     = ((1:N) - 0.5) * h;   % centri delle celle (1 x N)
CFL   = 0.8;
idxR  = [2:N, 1];            % cella a destra (condizioni periodiche)
idxL  = [N, 1:N-1];          % cella a sinistra (condizioni periodiche)

% Particelle traccianti: seguono passivamente la velocità locale u(x,t)
nPart = 16;
xp    = linspace(0.03, 0.97, nPart);
yp    = 0.5 * ones(1, nPart);

switch scenario
    case 1
        % HW3 Punto 3: onda di entropia pura con u = 1 e p = 1
        T_end  = 1.5;
        rho0   = 1.0;
        p0     = 1.0;
        rho_in = 1.0 + 0.2 * sin(2*pi*x);
        u_in   = ones(1, N);
        p_in   = p0 * ones(1, N);
        cLimT  = [0.80, 1.20];
        uLim   = [-0.2, 1.3];
        xRef   = [];
        titolo = 'Scenario 1 (HW3 Punto 3): u = 1, p = 1 — strisce trasportate a v = 1';

    case 2
        % Stesse strisce calde/fredde ma con gas fermo (u = 0, p = 1)
        T_end  = 1.0;
        rho0   = 1.0;
        p0     = 1.0;
        rho_in = 1.0 + 0.2 * sin(2*pi*x);
        u_in   = zeros(1, N);
        p_in   = p0 * ones(1, N);
        cLimT  = [0.80, 1.20];
        uLim   = [-0.5, 0.5];
        xRef   = [];
        titolo = 'Scenario 2: Gas in quiete (u = 0, p = 1) — strisce ferme sul posto';

    case 3
        % Bolla calda in aria ferma colpita da un impulso acustico destrorso
        T_end  = 0.90;
        rho0   = 1.0;
        p0     = 1.0 / gamma;
        c0     = sqrt(gamma * p0 / rho0);      % c0 = 1
        xHot   = 0.55;                         % centro iniziale della bolla calda
        % Densità dimezzata al centro (pressione uniforme -> aria 2 volte più calda)
        rho_bg = 1.0 - 0.5 * exp(-((x - xHot) / 0.065).^2);
        % Impulso sonoro liscio sin^2 che parte da sinistra verso destra
        u_in   = zeros(1, N);
        mask   = (x >= 0.02) & (x <= 0.32);
        A      = 0.30;
        u_in(mask) = A * sin(pi * (x(mask) - 0.02) / 0.30).^2;
        % Onda semplice destrorsa (stesse relazioni di HW3 Punto 4)
        C      = c0 + 0.5 * (gamma - 1) * u_in;
        rho_in = rho_bg .* (C / c0).^(2 / (gamma - 1));
        p_in   = p0 * (C / c0).^(2 * gamma / (gamma - 1));
        cLimT  = [0.50, 1.50];
        uLim   = [-0.10, 0.40];
        xRef   = xHot;
        titolo = 'Scenario 3: Onda sonora che attraversa una bolla calda (Eulero 1D + HLL)';
        % Ultima particella = tracciante giallo fissato al centro iniziale della bolla
        xp     = [xp, xHot];
        yp     = [yp, 0.5];

    otherwise
        error('Imposta scenario = 1, 2 oppure 3.');
end

% Stato conservativo iniziale U = [rho; m; E] (matrice 3 x N)
U = [rho_in;
     rho_in .* u_in;
     p_in / (gamma - 1) + 0.5 * rho_in .* u_in.^2];

%% 3. Preparazione figura e animazione
% Colormap Blu (freddo/denso) -> Bianco (neutro) -> Rosso (caldo/leggero)
mHalf = 128;
cmap  = [linspace(0.15, 1, mHalf)', linspace(0.35, 1, mHalf)', linspace(0.90, 1, mHalf)';
         linspace(1, 0.88, mHalf)', linspace(1, 0.18, mHalf)', linspace(1, 0.18, mHalf)'];

figure('Color', 'w', 'Position', [120, 80, 980, 690]);

% --- Pannello 1: Vista "tubo 1D" + particelle del gas ---
ax1    = subplot(3, 1, 1);
T_pot0 = compute_Tpot(U, gamma, p0, rho0);
hImg   = imagesc(ax1, x, [0, 1], repmat(T_pot0, 2, 1));
set(ax1, 'YDir', 'normal', 'YTick', [], 'CLim', cLimT);
colormap(ax1, cmap);
cb = colorbar(ax1);
ylabel(cb, 'T_{pot} / T_0');
hold(ax1, 'on');
if ~isempty(xRef)
    plot(ax1, [xRef, xRef], [0, 1], 'k--', 'LineWidth', 1.3);
    hPts = plot(ax1, xp(1:end-1), yp(1:end-1), 'ko', ...
                'MarkerFaceColor', 'k', 'MarkerSize', 4.5);
    hHot = plot(ax1, xp(end), 0.5, 'yd', ...
                'MarkerFaceColor', 'y', 'MarkerEdgeColor', 'k', 'MarkerSize', 9);
    legend(ax1, [hPts, hHot], {'Particelle del gas', 'Centro della bolla'}, ...
           'Location', 'northeast', 'FontSize', 8);
else
    hPts = plot(ax1, xp, yp, 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 4.5);
end
xlim(ax1, [0, 1]); ylim(ax1, [0, 1]);
hTitle = title(ax1, sprintf('%s   |   t = %.3f s', titolo, 0));

% --- Pannello 2: Densità rho(x,t) e Pressione p(x,t) ---
ax2 = subplot(3, 1, 2);
[u0, p_cur0] = get_prim(U, gamma);
hRho = plot(ax2, x, U(1, :), 'b-', 'LineWidth', 1.8); hold(ax2, 'on');
hPre = plot(ax2, x, p_cur0, 'r--', 'LineWidth', 1.6);
if ~isempty(xRef)
    plot(ax2, [xRef, xRef], [0, 2], 'k--', 'LineWidth', 1.1);
end
grid(ax2, 'on'); xlim(ax2, [0, 1]);
if scenario == 3
    ylim(ax2, [0.45, 1.35]);
else
    ylim(ax2, [0.70, 1.30]);
end
ylabel(ax2, '\rho,  p');
legend(ax2, [hRho, hPre], {'Densità \rho(x,t)', 'Pressione p(x,t)'}, ...
       'Location', 'northeast', 'FontSize', 8);

% --- Pannello 3: Velocità del gas u(x,t) ---
ax3 = subplot(3, 1, 3);
hVel = plot(ax3, x, u0, 'Color', [0.10, 0.58, 0.22], 'LineWidth', 1.8); hold(ax3, 'on');
if ~isempty(xRef)
    plot(ax3, [xRef, xRef], [-1, 2], 'k--', 'LineWidth', 1.1);
end
grid(ax3, 'on'); xlim(ax3, [0, 1]); ylim(ax3, uLim);
xlabel(ax3, 'Posizione x'); ylabel(ax3, 'u(x,t)');
legend(ax3, hVel, {'Velocità del gas u(x,t)'}, 'Location', 'northeast', 'FontSize', 8);

drawnow;

%% 4. Ciclo temporale (Forward Euler + flusso HLL)
t        = 0;
frameDt  = 0.01;          % aggiorna grafica ogni 0.01 s di tempo simulato
nextPlot = frameDt;

while t < T_end
    [u, p] = get_prim(U, gamma);
    rho    = U(1, :);

    if any(rho <= 0) || any(p <= 0)
        error('Densità o pressione non positiva a t = %.5f s!', t);
    end

    c  = sqrt(gamma * p ./ rho);
    dt = min(CFL * h / max(abs(u) + c), T_end - t);

    % Flussi numerici HLL sulle interfacce periodiche i+1/2 e i-1/2
    F_half = hll_flux(U, U(:, idxR), gamma);
    U      = U - (dt / h) * (F_half - F_half(:, idxL));

    % Avanzamento delle particelle traccianti con interpolazione periodica
    x_pad = [x(end) - 1, x, x(1) + 1];
    u_pad = [u(end), u, u(1)];
    xp    = mod(xp + dt * interp1(x_pad, u_pad, xp, 'linear'), 1);

    t = t + dt;

    if t >= nextPlot || t >= T_end
        [u_new, p_new] = get_prim(U, gamma);
        T_pot = compute_Tpot(U, gamma, p0, rho0);

        set(hImg,   'CData', repmat(T_pot, 2, 1));
        set(hRho,   'YData', U(1, :));
        set(hPre,   'YData', p_new);
        set(hVel,   'YData', u_new);
        set(hTitle, 'String', sprintf('%s   |   t = %.3f s', titolo, t));

        if ~isempty(xRef)
            set(hPts, 'XData', xp(1:end-1));
            set(hHot, 'XData', xp(end));
        else
            set(hPts, 'XData', xp);
        end

        drawnow;
        pause(0.025);
        nextPlot = nextPlot + frameDt;
    end
end

%% --- Funzioni ausiliarie ---
function [u, p] = get_prim(U, gamma)
    rho = U(1, :);
    m   = U(2, :);
    E   = U(3, :);
    u   = m ./ rho;
    p   = (gamma - 1) * (E - 0.5 * m .* u);
end

function Fhat = hll_flux(UL, UR, gamma)
    [uL, pL] = get_prim(UL, gamma);
    [uR, pR] = get_prim(UR, gamma);
    cL = sqrt(gamma * pL ./ UL(1, :));
    cR = sqrt(gamma * pR ./ UR(1, :));

    FL = [UL(2, :); UL(2, :) .* uL + pL; uL .* (UL(3, :) + pL)];
    FR = [UR(2, :); UR(2, :) .* uR + pR; uR .* (UR(3, :) + pR)];

    sM = min(0, min(uL - cL, uR - cR));
    sP = max(0, max(uL + cL, uR + cR));

    Fhat = (sP .* FL - sM .* FR + (sM .* sP) .* (UR - UL)) ./ (sP - sM);
end

function Tpot = compute_Tpot(U, gamma, p0, rho0)
    % Temperatura potenziale normalizzata (p/p0)^(1/gamma) / (rho/rho0):
    % vale esattamente T/T0 quando p = p0 e ignora il riscaldamento
    % isoentropico temporaneo dovuto alla compressione dell'onda sonora.
    [~, p] = get_prim(U, gamma);
    rho = U(1, :);
    Tpot = ((p / p0).^(1 / gamma)) ./ (rho / rho0);
end