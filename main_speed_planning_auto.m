%% SPEED PLANNING - Progetto PATJ (Versione Automatica)

clear all; close all; clc;

fprintf('=== SPEED PLANNING PROJECT ===\n\n');

%% 1. Genera il percorso
fprintf('1. Generazione del percorso...\n');
[s, gamma, gamma_prime, gamma_second, kappa] = generate_path();
sf = s(end);
fprintf('   Lunghezza totale percorso: %.2f m\n', sf);
fprintf('   Numero di punti: %d\n', length(s));

%% 2. Parametri del problema
fprintf('\n2. Parametri del problema:\n');
params.v_max = 40;      % velocità massima [m/s]
params.A = 3;           % accelerazione tangenziale massima [m/s^2]
params.A_N = 5;         % accelerazione normale massima [m/s^2]
params.v_in = 0.1;      % velocità iniziale [m/s]
params.v_fin = 25;      % velocità finale [m/s]

% Parametri ottimizzazione carburante
params.alpha = 0.3;     % peso: 0=solo tempo, 1=solo carburante, 0.3=bilanciato
params.fuel_coeff = [0.1, 0.01, 0.05];  % [c0, c1, c2] per c0 + c1*v + c2*a^2

fprintf('   v_max = %.1f m/s\n', params.v_max);
fprintf('   A = %.1f m/s^2\n', params.A);
fprintf('   A_N = %.1f m/s^2\n', params.A_N);
fprintf('   v_in = %.1f m/s\n', params.v_in);
fprintf('   v_fin = %.1f m/s\n', params.v_fin);
fprintf('   alpha (peso tempo) = %.2f\n', params.alpha);
fprintf('   Coefficienti carburante = [%.2f, %.3f, %.3f]\n', params.fuel_coeff);

%% 3. Seleziona solver
fprintf('\n3. Selezione solver...\n');
if exist('ipopt', 'file') == 3
    solver_name = 'IPOPT';
    solver_func = @speed_planning_ipopt;
    fprintf('   Usando: IPOPT (solver ottimale)\n');
elseif exist('fmincon', 'file') == 2
    solver_name = 'fmincon';
    solver_func = @speed_planning_fmincon;
    fprintf('   Usando: fmincon (Optimization Toolbox)\n');

end

%% 4. Risolvi il problema di ottimizzazione
fprintf('\n4. Risoluzione con %s...\n', solver_name);
tic;
[w_opt, v_opt, t_total, fuel_total, exitflag] = solver_func(s, kappa, params);
elapsed_time = toc;
fprintf('   Tempo di calcolo: %.3f s\n', elapsed_time);

%% 5. Calcola quantità derivate
fprintf('\n5. Calcolo quantità derivate...\n');
h = s(2) - s(1);
n = length(s);

% Accelerazione tangenziale
a_T = zeros(n, 1);
for i = 1:n-1
    a_T(i) = (w_opt(i+1) - w_opt(i)) / (2*h);
end
a_T(n) = a_T(n-1);

% Accelerazione normale
a_N = kappa .* w_opt;

% Accelerazione totale
a_tot = sqrt(a_T.^2 + a_N.^2);

% Tempo vs posizione (integrazione)
t = zeros(n, 1);
for i = 2:n
    if v_opt(i-1) > 0.01
        t(i) = t(i-1) + h / v_opt(i-1);
    else
        t(i) = t(i-1) + h / 0.01;
    end
end

fprintf('   Accelerazione tangenziale max: %.3f m/s^2\n', max(abs(a_T)));
fprintf('   Accelerazione normale max: %.3f m/s^2\n', max(abs(a_N)));
fprintf('   Accelerazione totale max: %.3f m/s^2\n', max(a_tot));

%% 6. Verifica vincoli
fprintf('\n6. Verifica vincoli:\n');
tol = 0.1;  % tolleranza per verifica vincoli

% Velocità
v_max_reached = max(v_opt);
fprintf('   Velocità massima: %.2f / %.2f m/s', v_max_reached, params.v_max);
if v_max_reached <= params.v_max + tol
    fprintf(' [OK]\n');
else
    fprintf(' [VIOLATO]\n');
end

% Accelerazione tangenziale
a_T_max = max(abs(a_T));
fprintf('   Acc. tangenziale: %.3f / %.3f m/s^2', a_T_max, params.A);
if a_T_max <= params.A + tol
    fprintf(' [OK]\n');
else
    fprintf(' [VIOLATO]\n');
end

% Accelerazione normale
a_N_max = max(abs(a_N));
fprintf('   Acc. normale: %.3f / %.3f m/s^2', a_N_max, params.A_N);
if a_N_max <= params.A_N + tol
    fprintf(' [OK]\n');
else
    fprintf(' [VIOLATO]\n');
end

% Condizioni al contorno
fprintf('   Velocità iniziale: %.2f / %.2f m/s', v_opt(1), params.v_in);
if abs(v_opt(1) - params.v_in) < 0.1
    fprintf(' [OK]\n');
else
    fprintf(' [ERRORE]\n');
end

fprintf('   Velocità finale: %.2f / %.2f m/s', v_opt(end), params.v_fin);
if abs(v_opt(end) - params.v_fin) < 0.1
    fprintf(' [OK]\n');
else
    fprintf(' [ERRORE]\n');
end

%% 7. Visualizza risultati
fprintf('\n7. Creazione grafici...\n');

% Figura 1: Percorso
figure('Name', 'Percorso', 'Position', [100 100 800 600]);
plot(gamma(:,1), gamma(:,2), 'b-', 'LineWidth', 2);
hold on;
plot(gamma(1,1), gamma(1,2), 'go', 'MarkerSize', 12, 'MarkerFaceColor', 'g', 'LineWidth', 2);
plot(gamma(end,1), gamma(end,2), 'ro', 'MarkerSize', 12, 'MarkerFaceColor', 'r', 'LineWidth', 2);
grid on;
xlabel('x [m]', 'FontSize', 12);
ylabel('y [m]', 'FontSize', 12);
title('Percorso del Veicolo', 'FontSize', 14, 'FontWeight', 'bold');
legend('Traiettoria', 'Inizio', 'Fine', 'Location', 'best', 'FontSize', 10);
axis equal;
set(gca, 'FontSize', 11);

% Figura 2: Curvatura
figure('Name', 'Curvatura', 'Position', [150 150 800 600]);
plot(s, kappa, 'b-', 'LineWidth', 2);
grid on;
xlabel('s [m]', 'FontSize', 12);
ylabel('\kappa(s) [1/m]', 'FontSize', 12);
title('Curvatura del Percorso', 'FontSize', 14, 'FontWeight', 'bold');
set(gca, 'FontSize', 11);

% Figura 3: Profilo di velocità e accelerazioni
figure('Name', 'Profilo velocità e accelerazioni', 'Position', [200 200 1400 900]);

subplot(2,3,1);
plot(s, v_opt, 'b-', 'LineWidth', 2.5);
hold on;
yline(params.v_max, 'r--', 'LineWidth', 2);
grid on;
xlabel('s [m]', 'FontSize', 11);
ylabel('v(s) [m/s]', 'FontSize', 11);
title('Velocità Ottimale', 'FontSize', 12, 'FontWeight', 'bold');
legend('v(s)', 'v_{max}', 'Location', 'best');

subplot(2,3,2);
plot(s, w_opt, 'b-', 'LineWidth', 2);
grid on;
xlabel('s [m]', 'FontSize', 11);
ylabel('w(s) = v^2 [m^2/s^2]', 'FontSize', 11);
title('Velocità al Quadrato', 'FontSize', 12, 'FontWeight', 'bold');

subplot(2,3,3);
plot(t, v_opt, 'b-', 'LineWidth', 2.5);
hold on;
yline(params.v_max, 'r--', 'LineWidth', 2);
grid on;
xlabel('t [s]', 'FontSize', 11);
ylabel('v(t) [m/s]', 'FontSize', 11);
title(sprintf('Velocità vs Tempo (T_{tot}=%.2fs)', t_total), 'FontSize', 12, 'FontWeight', 'bold');
legend('v(t)', 'v_{max}', 'Location', 'best');

subplot(2,3,4);
plot(s, a_T, 'b-', 'LineWidth', 2);
hold on;
yline(params.A, 'r--', 'LineWidth', 1.5);
yline(-params.A, 'r--', 'LineWidth', 1.5);
grid on;
xlabel('s [m]', 'FontSize', 11);
ylabel('a_T [m/s^2]', 'FontSize', 11);
title('Accelerazione Tangenziale', 'FontSize', 12, 'FontWeight', 'bold');
legend('a_T', '\pm A_{max}', 'Location', 'best');

subplot(2,3,5);
plot(s, a_N, 'b-', 'LineWidth', 2);
hold on;
yline(params.A_N, 'r--', 'LineWidth', 1.5);
yline(0, 'k-', 'LineWidth', 0.5);
grid on;
xlabel('s [m]', 'FontSize', 11);
ylabel('a_N [m/s^2]', 'FontSize', 11);
title('Accelerazione Normale', 'FontSize', 12, 'FontWeight', 'bold');
legend('a_N', 'A_{N,max}', 'Location', 'best');

subplot(2,3,6);
plot(s, a_tot, 'k-', 'LineWidth', 2.5);
hold on;
plot(s, abs(a_T), 'b-', 'LineWidth', 1.5);
plot(s, abs(a_N), 'r-', 'LineWidth', 1.5);
grid on;
xlabel('s [m]', 'FontSize', 11);
ylabel('|a| [m/s^2]', 'FontSize', 11);
title('Modulo Accelerazioni', 'FontSize', 12, 'FontWeight', 'bold');
legend('|a_{tot}|', '|a_T|', '|a_N|', 'Location', 'best');

%% 8. Confronto ottimizzazione
% Calcola anche soluzione solo tempo e solo carburante per confronto
if params.alpha > 0 && params.alpha < 1
    fprintf('\n8. Confronto strategie di ottimizzazione...\n');

    % Solo tempo
    params_time = params;
    params_time.alpha = 0.0;
    fprintf('   Calcolo soluzione ottimizzata per tempo...\n');
    [~, v_time, t_time, fuel_time, ~] = solver_func(s, kappa, params_time);

    % Solo carburante
    params_fuel = params;
    params_fuel.alpha = 1.0;
    fprintf('   Calcolo soluzione ottimizzata per carburante...\n');
    [~, v_fuel, t_fuel, fuel_fuel, ~] = solver_func(s, kappa, params_fuel);

    % Grafico confronto
    figure('Name', 'Confronto strategie', 'Position', [250 250 1200 500]);

    subplot(1,2,1);
    plot(s, v_time, 'r-', 'LineWidth', 2);
    hold on;
    plot(s, v_opt, 'g-', 'LineWidth', 2);
    plot(s, v_fuel, 'b-', 'LineWidth', 2);
    grid on;
    xlabel('s [m]', 'FontSize', 11);
    ylabel('v(s) [m/s]', 'FontSize', 11);
    title('Confronto Velocità', 'FontSize', 12, 'FontWeight', 'bold');
    legend(sprintf('Min Tempo (t=%.1fs, f=%.3f)', t_time, fuel_time), ...
           sprintf('Bilanciata (t=%.1fs, f=%.3f)', t_total, fuel_total), ...
           sprintf('Min Carburante (t=%.1fs, f=%.3f)', t_fuel, fuel_fuel), ...
           'Location', 'best');

    subplot(1,2,2);
    bar([t_time, t_total, t_fuel; fuel_time*100, fuel_total*100, fuel_fuel*100]');
    set(gca, 'XTickLabel', {'Min Tempo', 'Bilanciata', 'Min Carburante'});
    ylabel('Valore', 'FontSize', 11);
    title('Confronto Obiettivi', 'FontSize', 12, 'FontWeight', 'bold');
    legend('Tempo [s]', 'Carburante ×100', 'Location', 'best');
    grid on;
end

%% 9. Salva risultati
fprintf('\n9. Salvataggio risultati...\n');
results.s = s;
results.gamma = gamma;
results.kappa = kappa;
results.v_opt = v_opt;
results.w_opt = w_opt;
results.a_T = a_T;
results.a_N = a_N;
results.a_tot = a_tot;
results.t = t;
results.t_total = t_total;
results.fuel_total = fuel_total;
results.params = params;
results.exitflag = exitflag;
results.solver = solver_name;
results.computation_time = elapsed_time;

save('speed_planning_results.mat', 'results');
fprintf('   Risultati salvati in: speed_planning_results.mat\n');

%% 10. Report finale
fprintf('\n');
fprintf('╔════════════════════════════════════════════════════════╗\n');
fprintf('║           REPORT FINALE - SPEED PLANNING               ║\n');
fprintf('╠════════════════════════════════════════════════════════╣\n');
fprintf('║ RISULTATI OTTIMIZZAZIONE:                              ║\n');
fprintf('║   • Tempo totale percorrenza:  %8.2f s            ║\n', t_total);
fprintf('║   • Consumo carburante totale: %8.4f              ║\n', fuel_total);
fprintf('║   • Velocità massima:          %8.2f m/s          ║\n', max(v_opt));
fprintf('║   • Acc. tangenziale max:      %8.3f m/s²        ║\n', max(abs(a_T)));
fprintf('║   • Acc. normale max:          %8.3f m/s²        ║\n', max(abs(a_N)));
fprintf('║   • Acc. totale max:           %8.3f m/s²        ║\n', max(a_tot));
fprintf('╠════════════════════════════════════════════════════════╣\n');
fprintf('║ PARAMETRI:                                             ║\n');
fprintf('║   • Solver usato:              %-20s    ║\n', solver_name);
fprintf('║   • Alpha (peso tempo):        %8.2f              ║\n', params.alpha);
fprintf('║   • Exit flag:                 %8d              ║\n', exitflag);
fprintf('║   • Tempo di calcolo:          %8.3f s            ║\n', elapsed_time);
fprintf('║   • Punti discretizzazione:    %8d              ║\n', n);
fprintf('╚════════════════════════════════════════════════════════╝\n');
fprintf('\nEsecuzione completata con successo!\n');
