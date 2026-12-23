%% Visualizzazione della variazione di energia acustica (Sorgente ON vs OFF)
clear; clc; close all;

% 1. Parametri fisici del condotto (da Homework 2, Punto 4)
L    = 1.0;        % Lunghezza del tubo
c    = 2.0;        % Velocità del suono
rho0 = 1.0;        % Densità a riposo
S    = 1.0;        % Sezione costante (tubo cilindrico)

% Parametri dell'impulso in ingresso q_in(t)
Q0   = 1.0;        % Ampiezza impulso
tau  = 0.1;        % Durata eccitazione (sorgente attiva per 0 <= t <= tau)
T    = 1.25;       % Orizzonte temporale (include riflessioni a x=L e x=0)

% 2. Discretizzazione spazio-temporale (griglia sfalsata P1-P0 + Crank-Nicolson)
N  = 400;          % Numero di elementi spaziali
h  = L / N;
dt = 0.001;        % Passo temporale
Nt = round(T / dt);
t  = (0:Nt) * dt;
t_mid = 0.5 * (t(1:end-1) + t(2:end));

% Matrici di massa diagonali (Mp per la pressione p, Mq per la portata q)
Mp_diag    = (S / (rho0 * c^2)) * h * ones(N, 1);
Mp_diag(1) = Mp_diag(1) / 2;   % Nodo di ingresso x = 0 (mezzo elemento)
Mp         = spdiags(Mp_diag, 0, N, N);

Mq_diag = (rho0 / S) * h * ones(N, 1);
Mq      = spdiags(Mq_diag, 0, N, N);
Mq_inv  = spdiags(1 ./ Mq_diag, 0, N, N);

% Matrice di accoppiamento spaziale B (include p(L,t) = 0 in modo essenziale)
e = ones(N, 1);
B = spdiags([e, -e], [-1, 0], N, N);

% Operatori pre-calcolati per lo schema di Crank-Nicolson
K_eff = B * Mq_inv * B';
A_lhs = Mp + (dt^2 / 4) * K_eff;
A_rhs = Mp - (dt^2 / 4) * K_eff;

% 3. Impulso in ingresso q_in(t) e condizioni iniziali nulle
qin = (t >= 0 & t <= tau) .* (Q0 * sin(pi * t / tau).^2);

P = zeros(N, 1);   % Pressione iniziale nulla
Q = zeros(N, 1);   % Portata iniziale nulla

% Vettori per salvare energie e potenza al bordo
Ep        = zeros(1, Nt + 1);   % Energia potenziale (pressione)
Ek        = zeros(1, Nt + 1);   % Energia cinetica (portata)
Etot      = zeros(1, Nt + 1);   % Energia totale E(t)
dEdt_num  = zeros(1, Nt);       % Derivata numerica (E^{n+1} - E^n) / dt
Pin_theo  = zeros(1, Nt);       % Potenza teorica p(0,t) * q_in(t)

% 4. Ciclo di integrazione temporale
for n = 1:Nt
    % Termine forzante al bordo x = 0 valutato al punto medio del passo
    F_mid    = zeros(N, 1);
    F_mid(1) = 0.5 * (qin(n) + qin(n+1));
    
    % Aggiornamento pressione P e portata Q (Crank-Nicolson)
    rhs    = A_rhs * P + dt * (B * Q) + dt * F_mid;
    P_next = A_lhs \ rhs;
    Q_next = Q - (dt / 2) * (Mq_inv * (B' * (P_next + P)));
    
    % Calcolo delle energie al passo n+1
    Ep(n+1)   = 0.5 * (P_next' * (Mp * P_next));
    Ek(n+1)   = 0.5 * (Q_next' * (Mq * Q_next));
    Etot(n+1) = Ep(n+1) + Ek(n+1);
    
    % Verifica bilancio energetico: dE/dt vs p(0,t) * q_in(t)
    dEdt_num(n) = (Etot(n+1) - Etot(n)) / dt;
    Pin_theo(n) = (0.5 * (P(1) + P_next(1))) * (0.5 * (qin(n) + qin(n+1)));
    
    P = P_next;
    Q = Q_next;
end

% Controllo numerico a schermo
idx_off = t > tau;
fprintf('Energia totale raggiunta a fine eccitazione: %.6f J\n', Etot(find(t >= tau, 1)));
fprintf('Errore max bilancio |dE/dt - p(0,t)*q_in(t)|: %.2e\n', max(abs(dEdt_num - Pin_theo)));
fprintf('Oscillazione max di E(t) per t > tau:         %.2e\n', max(Etot(idx_off)) - min(Etot(idx_off)));

% 5. Grafici comparativi
figure('Color', 'w', 'Position', [100, 60, 950, 760]);

% --- SUBPLOT 1: Eccitazione in ingresso q_in(t) ---
subplot(3, 1, 1);
plot(t, qin, 'Color', [0.0, 0.55, 0.25], 'LineWidth', 2.2); hold on; grid on;
yl = [-0.1, 1.15]; ylim(yl); xlim([0, T]);
h1 = patch([0 tau tau 0], [yl(1) yl(1) yl(2) yl(2)], [0.85 0.96 0.85], ...
           'EdgeColor', 'none', 'FaceAlpha', 0.7);
uistack(h1, 'bottom');
xline(tau, '--k', 'LineWidth', 1.2);
text(tau + 0.02, 0.85, 'Sorgente spenta (q_{in} = 0)', 'FontSize', 10);
text(0.01, 0.15, 'ON', 'FontWeight', 'bold', 'Color', [0.0, 0.45, 0.2]);
ylabel('q_{in}(t)');
title('1. Eccitazione all''ingresso x = 0');

% --- SUBPLOT 2: Variazione di energia dE/dt vs Potenza p(0,t)*q_in(t) ---
subplot(3, 1, 2);
plot(t_mid, dEdt_num, 'b-', 'LineWidth', 2.5, 'DisplayName', 'dE/dt (numerica)'); hold on;
plot(t_mid, Pin_theo, 'r--', 'LineWidth', 1.8, 'DisplayName', 'p(0,t) \cdot q_{in}(t) (teorica)');
grid on;
yl = [-0.2, 2.3]; ylim(yl); xlim([0, T]);
h2 = patch([0 tau tau 0], [yl(1) yl(1) yl(2) yl(2)], [0.85 0.96 0.85], ...
           'EdgeColor', 'none', 'FaceAlpha', 0.7, 'HandleVisibility', 'off');
uistack(h2, 'bottom');
xline(tau, '--k', 'LineWidth', 1.2, 'HandleVisibility', 'off');
text(0.35, 0.35, 'dE/dt = 0  (nessuno scambio di energia con l''esterno)', ...
     'FontSize', 10, 'FontWeight', 'bold');
ylabel('dE/dt');
title('2. Tasso di variazione dell''energia: verifica di dE/dt = p(0,t) q_{in}(t)');
legend('Location', 'northeast');

% --- SUBPLOT 3: Energia totale E(t) e scambio Potenziale <-> Cinetica ---
subplot(3, 1, 3);
plot(t, Etot, 'k-', 'LineWidth', 2.5, 'DisplayName', 'Energia Totale E(t)'); hold on;
plot(t, Ep,   'b--', 'LineWidth', 1.4, 'DisplayName', 'Energia Potenziale (pressione)');
plot(t, Ek,   'r:', 'LineWidth', 1.8, 'DisplayName', 'Energia Cinetica (portata)');
grid on;
yl = [-0.005, 0.09]; ylim(yl); xlim([0, T]);
h3 = patch([0 tau tau 0], [yl(1) yl(1) yl(2) yl(2)], [0.85 0.96 0.85], ...
           'EdgeColor', 'none', 'FaceAlpha', 0.7, 'HandleVisibility', 'off');
uistack(h3, 'bottom');
xline(tau, '--k', 'LineWidth', 1.2, 'HandleVisibility', 'off');
text(0.55, 0.082, 'Riflessione a x=L (p=0)', 'HorizontalAlignment', 'center', 'FontSize', 9);
text(1.05, 0.082, 'Riflessione a x=0 (q=0)', 'HorizontalAlignment', 'center', 'FontSize', 9);
xlabel('Tempo t [s]');
ylabel('Energia');
title('3. Evoluzione dell''energia: crescita per t \leq \tau, conservazione perfetta per t > \tau');legend('Location', 'east');