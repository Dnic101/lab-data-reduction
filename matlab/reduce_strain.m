%% Strain Gage Lab Analysis
% Aluminum Beam and CFRP/Honeycomb Sandwich

clear;
clc;
close all;

%% =========================================================
% CONSTANTS
% ==========================================================

GF = 2.02;          % Gage factor
g  = 9.81;          % Gravitational acceleration [m/s^2]

L0_mm = 205;        % Moment arm [mm]
L0 = L0_mm * 1e-3;  % Moment arm [m]

mass_load = [1 2 3];    % Applied masses [kg]
F = mass_load .* g;      % Applied forces [N]

%% =========================================================
% ALUMINUM GEOMETRY
% ==========================================================

mass_Al_g = 95.6;        % Aluminum beam mass [g]

b_Al_measurements = [25.4 25.4 25.4 25.4 25.4];    % [mm]
t_Al_measurements = [4.77 4.80 4.78 4.69 4.71];    % [mm]

b_Al_mm = mean(b_Al_measurements);
t_Al_mm = mean(t_Al_measurements);

b_Al = b_Al_mm * 1e-3;   % [m]
t_Al = t_Al_mm * 1e-3;   % [m]

%% =========================================================
% CFRP / HONEYCOMB GEOMETRY
% ==========================================================

mass_HC_g = 20.38;       % Honeycomb specimen mass [g]

b_HC_measurements = [24.54 24.59 24.45 24.32 24.49]; % [mm]
h_HC_measurements = [10.26 10.26 10.29 10.24 10.25]; % [mm]

b_HC_mm = mean(b_HC_measurements);
h_HC_mm = mean(h_HC_measurements);

tf_mm = 0.5;             % CFRP face-sheet thickness [mm]

b_HC = b_HC_mm * 1e-3;   % [m]
h_HC = h_HC_mm * 1e-3;   % [m]
tf   = tf_mm * 1e-3;      % [m]

%% =========================================================
% RESISTANCE DATA
% ==========================================================

% Aluminum
R0_Al = 119.964;                       % Unloaded [ohm]
R_Al_T = [120.068 120.161 120.249];   % Tension [ohm]
R_Al_C = [119.854 119.763 119.678];   % Compression [ohm]

% CFRP / Honeycomb
R0_HC = 120.080;                       % Unloaded [ohm]
R_HC_T = [120.209 120.329 120.447];   % Tension [ohm]
R_HC_C = [119.948 119.823 119.705];   % Compression [ohm]

%% =========================================================
% CHANGE IN RESISTANCE
% ==========================================================

dR_Al_T = R_Al_T - R0_Al;
dR_Al_C = R_Al_C - R0_Al;

dR_HC_T = R_HC_T - R0_HC;
dR_HC_C = R_HC_C - R0_HC;

%% =========================================================
% STRAIN
%
% epsilon = (DeltaR / R0) / GF
% ==========================================================

eps_Al_T = (dR_Al_T ./ R0_Al) ./ GF;
eps_Al_C = (dR_Al_C ./ R0_Al) ./ GF;

eps_HC_T = (dR_HC_T ./ R0_HC) ./ GF;
eps_HC_C = (dR_HC_C ./ R0_HC) ./ GF;

% Convert to microstrain
microstrain_Al_T = eps_Al_T .* 1e6;
microstrain_Al_C = eps_Al_C .* 1e6;

microstrain_HC_T = eps_HC_T .* 1e6;
microstrain_HC_C = eps_HC_C .* 1e6;

%% =========================================================
% BENDING MOMENT
%
% M = F*L0
% ==========================================================

M = F .* L0;    % [N*m]

%% =========================================================
% ALUMINUM STRESS
%
% I = b*t^3/12
%
% sigma = M*y/I
%
% y = t/2
% ==========================================================

I_Al = (b_Al * t_Al^3) / 12;

y_Al = t_Al / 2;

sigma_Al_T = (M .* y_Al) ./ I_Al;
sigma_Al_C = -(M .* y_Al) ./ I_Al;

sigma_Al_T_MPa = sigma_Al_T ./ 1e6;
sigma_Al_C_MPa = sigma_Al_C ./ 1e6;

%% =========================================================
% CFRP / HONEYCOMB FACE STRESS
%
% sigma_f = M / (h * tf * b)
% ==========================================================

sigma_HC_T = M ./ (h_HC * tf * b_HC);
sigma_HC_C = -M ./ (h_HC * tf * b_HC);

sigma_HC_T_MPa = sigma_HC_T ./ 1e6;
sigma_HC_C_MPa = sigma_HC_C ./ 1e6;

%% =========================================================
% EXPERIMENTAL ELASTIC MODULUS
%
% sigma = E*epsilon
%
% Least-squares fit constrained through origin
% ==========================================================

E_Al_T = eps_Al_T(:) \ sigma_Al_T(:);
E_Al_C = eps_Al_C(:) \ sigma_Al_C(:);

E_HC_T = eps_HC_T(:) \ sigma_HC_T(:);
E_HC_C = eps_HC_C(:) \ sigma_HC_C(:);

% Convert Pa to GPa
E_Al_T_GPa = E_Al_T / 1e9;
E_Al_C_GPa = E_Al_C / 1e9;

E_HC_T_GPa = E_HC_T / 1e9;
E_HC_C_GPa = E_HC_C / 1e9;

%% =========================================================
% TENSION VS COMPRESSION DIFFERENCE
% ==========================================================

percentDiff_Al = ...
    abs(E_Al_T - E_Al_C) / ...
    ((abs(E_Al_T) + abs(E_Al_C))/2) * 100;

percentDiff_HC = ...
    abs(E_HC_T - E_HC_C) / ...
    ((abs(E_HC_T) + abs(E_HC_C))/2) * 100;

%% =========================================================
% DISPLAY GEOMETRY
% ==========================================================

fprintf('\n====================================================\n');
fprintf('SPECIMEN GEOMETRY\n');
fprintf('====================================================\n');

fprintf('Moment arm L0                  = %.3f mm\n', L0_mm);

fprintf('\nALUMINUM\n');
fprintf('Mass                           = %.2f g\n', mass_Al_g);
fprintf('Average width                  = %.3f mm\n', b_Al_mm);
fprintf('Average thickness              = %.3f mm\n', t_Al_mm);
fprintf('Area moment of inertia         = %.6e m^4\n', I_Al);

fprintf('\nCFRP / HONEYCOMB\n');
fprintf('Mass                           = %.2f g\n', mass_HC_g);
fprintf('Average width                  = %.3f mm\n', b_HC_mm);
fprintf('Average total thickness        = %.3f mm\n', h_HC_mm);
fprintf('Face-sheet thickness tf        = %.3f mm\n', tf_mm);

%% =========================================================
% ALUMINUM RESULTS TABLE
% ==========================================================

fprintf('\n====================================================\n');
fprintf('ALUMINUM RESULTS\n');
fprintf('====================================================\n');

T_Al = table( ...
    mass_load', ...
    F', ...
    R_Al_T', ...
    dR_Al_T', ...
    microstrain_Al_T', ...
    sigma_Al_T_MPa', ...
    R_Al_C', ...
    dR_Al_C', ...
    microstrain_Al_C', ...
    sigma_Al_C_MPa', ...
    'VariableNames', ...
    {'Mass_kg', ...
     'Force_N', ...
     'R_Tension_Ohm', ...
     'DeltaR_Tension_Ohm', ...
     'Tension_microstrain', ...
     'Tension_Stress_MPa', ...
     'R_Compression_Ohm', ...
     'DeltaR_Compression_Ohm', ...
     'Compression_microstrain', ...
     'Compression_Stress_MPa'});

disp(T_Al);

fprintf('Aluminum tension modulus       = %.3f GPa\n', E_Al_T_GPa);
fprintf('Aluminum compression modulus   = %.3f GPa\n', E_Al_C_GPa);
fprintf('Tension/compression difference = %.2f %%\n', percentDiff_Al);

%% =========================================================
% CFRP / HONEYCOMB RESULTS TABLE
% ==========================================================

fprintf('\n====================================================\n');
fprintf('CFRP / HONEYCOMB RESULTS\n');
fprintf('====================================================\n');

T_HC = table( ...
    mass_load', ...
    F', ...
    R_HC_T', ...
    dR_HC_T', ...
    microstrain_HC_T', ...
    sigma_HC_T_MPa', ...
    R_HC_C', ...
    dR_HC_C', ...
    microstrain_HC_C', ...
    sigma_HC_C_MPa', ...
    'VariableNames', ...
    {'Mass_kg', ...
     'Force_N', ...
     'R_Tension_Ohm', ...
     'DeltaR_Tension_Ohm', ...
     'Tension_microstrain', ...
     'Tension_Stress_MPa', ...
     'R_Compression_Ohm', ...
     'DeltaR_Compression_Ohm', ...
     'Compression_microstrain', ...
     'Compression_Stress_MPa'});

disp(T_HC);

fprintf('CFRP tension modulus            = %.3f GPa\n', E_HC_T_GPa);
fprintf('CFRP compression modulus        = %.3f GPa\n', E_HC_C_GPa);
fprintf('Tension/compression difference  = %.2f %%\n', percentDiff_HC);

%% =========================================================
% GRAPH 1 - ALUMINUM TENSION
% ==========================================================

figure;

plot(microstrain_Al_T, sigma_Al_T_MPa, ...
    'o', 'MarkerSize', 7, 'LineWidth', 1.5);

hold on;

strainFit = linspace(0, max(eps_Al_T), 100);
stressFit = E_Al_T .* strainFit;

plot(strainFit .* 1e6, stressFit ./ 1e6, ...
    '-', 'LineWidth', 1.5);

grid on;
xlabel('Strain [\muepsilon]');
ylabel('Stress [MPa]');
title('Aluminum Tension: Stress vs. Strain');

legend('Experimental Data', ...
    sprintf('Linear Fit, E = %.2f GPa', E_Al_T_GPa), ...
    'Location', 'best');

%% =========================================================
% GRAPH 2 - ALUMINUM COMPRESSION
% ==========================================================

figure;

plot(microstrain_Al_C, sigma_Al_C_MPa, ...
    'o', 'MarkerSize', 7, 'LineWidth', 1.5);

hold on;

strainFit = linspace(min(eps_Al_C), 0, 100);
stressFit = E_Al_C .* strainFit;

plot(strainFit .* 1e6, stressFit ./ 1e6, ...
    '-', 'LineWidth', 1.5);

grid on;
xlabel('Strain [\muepsilon]');
ylabel('Stress [MPa]');
title('Aluminum Compression: Stress vs. Strain');

legend('Experimental Data', ...
    sprintf('Linear Fit, E = %.2f GPa', E_Al_C_GPa), ...
    'Location', 'best');

%% =========================================================
% GRAPH 3 - CFRP / HONEYCOMB TENSION
% ==========================================================

figure;

plot(microstrain_HC_T, sigma_HC_T_MPa, ...
    'o', 'MarkerSize', 7, 'LineWidth', 1.5);

hold on;

strainFit = linspace(0, max(eps_HC_T), 100);
stressFit = E_HC_T .* strainFit;

plot(strainFit .* 1e6, stressFit ./ 1e6, ...
    '-', 'LineWidth', 1.5);

grid on;
xlabel('Strain [\muepsilon]');
ylabel('CFRP Face Stress [MPa]');
title('CFRP/Honeycomb Tension: Stress vs. Strain');

legend('Experimental Data', ...
    sprintf('Linear Fit, E = %.2f GPa', E_HC_T_GPa), ...
    'Location', 'best');

%% =========================================================
% GRAPH 4 - CFRP / HONEYCOMB COMPRESSION
% ==========================================================

figure;

plot(microstrain_HC_C, sigma_HC_C_MPa, ...
    'o', 'MarkerSize', 7, 'LineWidth', 1.5);

hold on;

strainFit = linspace(min(eps_HC_C), 0, 100);
stressFit = E_HC_C .* strainFit;

plot(strainFit .* 1e6, stressFit ./ 1e6, ...
    '-', 'LineWidth', 1.5);

grid on;
xlabel('Strain [\muepsilon]');
ylabel('CFRP Face Stress [MPa]');
title('CFRP/Honeycomb Compression: Stress vs. Strain');

legend('Experimental Data', ...
    sprintf('Linear Fit, E = %.2f GPa', E_HC_C_GPa), ...
    'Location', 'best');