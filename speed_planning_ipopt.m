function [w_opt, v_opt, t_total, fuel_total, exitflag] = speed_planning_ipopt(s, kappa, params)
% Risolve il problema di speed planning usando IPOPT
%
% Input:
%   s: vettore delle posizioni lungo il percorso
%   kappa: curvatura del percorso
%   params: struttura con parametri del problema
%     - v_max: velocità massima [m/s]
%     - A: accelerazione tangenziale massima [m/s^2]
%     - A_N: accelerazione normale massima [m/s^2]
%     - v_in: velocità iniziale [m/s]
%     - v_fin: velocità finale [m/s]
%     - alpha: peso per l'ottimizzazione (0=solo tempo, 1=solo carburante)
%     - fuel_coeff: coefficienti consumo carburante [c0, c1, c2] per c0 + c1*v + c2*a^2
%
% Output:
%   w_opt: velocità al quadrato ottimale
%   v_opt: velocità ottimale
%   t_total: tempo totale
%   fuel_total: carburante totale consumato
%   exitflag: stato uscita del solver

n = length(s);
h = s(2) - s(1);  % passo di discretizzazione

% Parametri di default
if ~isfield(params, 'v_max'), params.v_max = 40; end
if ~isfield(params, 'A'), params.A = 3; end
if ~isfield(params, 'A_N'), params.A_N = 5; end
if ~isfield(params, 'v_in'), params.v_in = 0.1; end
if ~isfield(params, 'v_fin'), params.v_fin = 25; end
if ~isfield(params, 'alpha'), params.alpha = 0.5; end  % peso tempo vs carburante
if ~isfield(params, 'fuel_coeff'), params.fuel_coeff = [0.1, 0.01, 0.05]; end

% Condizioni al contorno
w_in = params.v_in^2;
w_fin = params.v_fin^2;

% Upper bound dipendente dalla curvatura
mu_plus = zeros(n, 1);
for i = 1:n
    if abs(kappa(i)) < 1e-6
        mu_plus(i) = params.v_max^2;
    else
        mu_plus(i) = min(params.v_max^2, params.A_N / abs(kappa(i)));
    end
end

% Bounds sulle variabili
lb = zeros(n, 1);
ub = mu_plus;
lb(1) = w_in;
ub(1) = w_in;
lb(n) = w_fin;
ub(n) = w_fin;

% Punto iniziale (profilo semplice forward-backward)
w0 = compute_forward_backward(w_in, w_fin, mu_plus, params.A, h, n);

% Funzione obiettivo: minimizza tempo + consumo carburante
funcs.objective = @(w) objective_function(w, h, params);

% Gradienti
funcs.gradient = @(w) objective_gradient(w, h, params);

% Vincoli (accelerazione tangenziale)
funcs.constraints = @(w) constraint_function(w, h, params.A, n);

% Jacobiano dei vincoli
funcs.jacobian = @(w) constraint_jacobian(w, h, n);
funcs.jacobianstructure = @() constraint_jacobian_structure(n);

% Bounds sui vincoli (tutti <= 0)
cl = -inf(2*(n-1), 1);
cu = zeros(2*(n-1), 1);

% Opzioni IPOPT 
options.lb = lb;
options.ub = ub;
options.cl = cl;
options.cu = cu;
options.ipopt.print_level = 3;
options.ipopt.max_iter = 500;
options.ipopt.tol = 1e-4;
options.ipopt.acceptable_tol = 1e-3;
options.ipopt.acceptable_iter = 10;
options.ipopt.mu_strategy = 'adaptive';
options.ipopt.hessian_approximation = 'limited-memory';
options.ipopt.nlp_scaling_method = 'gradient-based';
options.ipopt.alpha_for_y = 'primal';
options.ipopt.recalc_y = 'yes';

% Risolvi con IPOPT
try
    [w_opt, info] = ipopt(w0, funcs, options);
    exitflag = info.status;

    % Calcola risultati
    v_opt = sqrt(max(w_opt, 0));

    % Tempo totale
    t_total = sum(h ./ sqrt(max(w_opt(2:end-1), 1e-6)));

    % Carburante totale
    fuel_total = compute_fuel_consumption(w_opt, h, params);

    fprintf('\nRisultati ottimizzazione:\n');
    fprintf('  Status: %d\n', info.status);
    fprintf('  Tempo totale: %.2f s\n', t_total);
    fprintf('  Carburante totale: %.4f\n', fuel_total);
    fprintf('  Velocità max raggiunta: %.2f m/s\n', max(v_opt));
    fprintf('  Velocità min (escluso bordi): %.2f m/s\n', min(v_opt(2:end-1)));

catch ME
    warning('IPOPT non disponibile. Uso soluzione forward-backward.');
    w_opt = w0;
    v_opt = sqrt(max(w_opt, 0));
    t_total = sum(h ./ sqrt(max(w_opt(2:end-1), 1e-6)));
    fuel_total = compute_fuel_consumption(w_opt, h, params);
    exitflag = -1;
end

end

%% Funzioni ausiliarie

function f = objective_function(w, h, params)
    % Obiettivo: alpha * tempo + (1-alpha) * carburante
    n = length(w);

    % Tempo (approssimazione integrale)
    time_cost = sum(h ./ sqrt(max(w(2:end-1), 1e-6)));

    % Carburante
    fuel_cost = compute_fuel_consumption(w, h, params);

    % Combinazione pesata
    f = params.alpha * time_cost + (1 - params.alpha) * fuel_cost * 100;  % scala carburante
end

function g = objective_gradient(w, h, params)
    n = length(w);
    g = zeros(n, 1);

    % Gradiente del tempo
    for i = 2:n-1
        g(i) = g(i) - params.alpha * 0.5 * h / (w(i)^1.5 + 1e-9);
    end

    % Gradiente del carburante
    c = params.fuel_coeff;
    for i = 1:n-1
        a_i = (w(i+1) - w(i)) / (2*h);
        v_i = sqrt(max(w(i), 1e-6));

        % Contributo velocità
        g(i) = g(i) + (1-params.alpha) * 100 * h * c(2) * 0.5 / (v_i + 1e-9);

        % Contributo accelerazione
        g(i) = g(i) + (1-params.alpha) * 100 * h * c(3) * 2 * a_i * (-1/(2*h));
        g(i+1) = g(i+1) + (1-params.alpha) * 100 * h * c(3) * 2 * a_i * (1/(2*h));
    end
end

function c = constraint_function(w, h, A, n)
    % Vincoli: |w_{i+1} - w_i| / (2h) <= A
    % Riscriviamo come:
    %   (w_{i+1} - w_i) / (2h) - A <= 0
    %   (w_i - w_{i+1}) / (2h) - A <= 0

    c = zeros(2*(n-1), 1);
    for i = 1:n-1
        c(2*i-1) = (w(i+1) - w(i)) / (2*h) - A;
        c(2*i) = (w(i) - w(i+1)) / (2*h) - A;
    end
end

function J = constraint_jacobian(w, h, n)
    % Jacobiano sparso dei vincoli
    row = [];
    col = [];
    val = [];

    for i = 1:n-1
        % Vincolo 2*i-1: (w_{i+1} - w_i) / (2h) - A <= 0
        row = [row; 2*i-1; 2*i-1];
        col = [col; i; i+1];
        val = [val; -1/(2*h); 1/(2*h)];

        % Vincolo 2*i: (w_i - w_{i+1}) / (2*h) - A <= 0
        row = [row; 2*i; 2*i];
        col = [col; i; i+1];
        val = [val; 1/(2*h); -1/(2*h)];
    end

    J = sparse(row, col, val, 2*(n-1), n);
end

function J_struct = constraint_jacobian_structure(n)
    % Struttura del Jacobiano
    row = [];
    col = [];

    for i = 1:n-1
        row = [row; 2*i-1; 2*i-1; 2*i; 2*i];
        col = [col; i; i+1; i; i+1];
    end

    J_struct = sparse(row, col, ones(size(row)), 2*(n-1), n);
end

function fuel = compute_fuel_consumption(w, h, params)
    % Calcola consumo carburante: integrale di (c0 + c1*v + c2*a^2)
    c = params.fuel_coeff;
    n = length(w);
    fuel = 0;

    for i = 1:n-1
        v_i = sqrt(max(w(i), 0));
        a_i = (w(i+1) - w(i)) / (2*h);

        fuel = fuel + h * (c(1) + c(2) * v_i + c(3) * a_i^2);
    end
end

function w = compute_forward_backward(w_in, w_fin, mu_plus, A, h, n)
    % Algoritmo forward-backward per soluzione iniziale

    % Forward pass
    f = zeros(n, 1);
    f(1) = w_in;
    for i = 2:n
        f(i) = min(f(i-1) + 2*h*A, mu_plus(i));
    end

    % Backward pass
    b = zeros(n, 1);
    b(n) = w_fin;
    for i = n-1:-1:1
        b(i) = min(b(i+1) + 2*h*A, mu_plus(i));
    end

    % Soluzione ottimale
    w = min(f, b);
end
