function [s, gamma, gamma_prime, gamma_second, kappa] = generate_path()
% Genera il percorso di esempio: rettilineo + arco + rettilineo
% Output:
%   s: vettore delle posizioni lungo il percorso [0, sf]
%   gamma: matrice (n x 2) delle coordinate (x,y)
%   gamma_prime: derivata prima di gamma (tangente)
%   gamma_second: derivata seconda di gamma
%   kappa: curvatura del percorso

% Parametri del percorso
L1 = 50;        % lunghezza primo rettilineo
R = 60;         % raggio dell'arco
theta = pi/2;   % angolo dell'arco (90 gradi)
L2 = 80;        % lunghezza secondo rettilineo

% Lunghezza totale
L_arc = R * theta;
sf = L1 + L_arc + L2;

% Discretizzazione
n = 150;  % Ridotto per migliori prestazioni con fmincon
s = linspace(0, sf, n)';

% Inizializzazione
gamma = zeros(n, 2);
gamma_prime = zeros(n, 2);
gamma_second = zeros(n, 2);
kappa = zeros(n, 1);

for i = 1:n
    if s(i) <= L1
        % Primo rettilineo (orizzontale)
        gamma(i,:) = [s(i), 0];
        gamma_prime(i,:) = [1, 0];
        gamma_second(i,:) = [0, 0];
        kappa(i) = 0;

    elseif s(i) <= L1 + L_arc
        % Arco di circonferenza
        s_arc = s(i) - L1;
        theta_current = s_arc / R;

        % Centro dell'arco in (L1, R)
        cx = L1;
        cy = R;

        gamma(i,:) = [cx + R*sin(theta_current), cy - R*cos(theta_current)];
        gamma_prime(i,:) = [cos(theta_current), sin(theta_current)];
        gamma_second(i,:) = [-sin(theta_current)/R, cos(theta_current)/R];
        kappa(i) = 1/R;

    else
        % Secondo rettilineo (verticale)
        s_line = s(i) - L1 - L_arc;

        % Punto finale dell'arco
        x_end = L1 + R*sin(theta);
        y_end = R - R*cos(theta);

        gamma(i,:) = [x_end, y_end + s_line];
        gamma_prime(i,:) = [0, 1];
        gamma_second(i,:) = [0, 0];
        kappa(i) = 0;
    end
end

end
