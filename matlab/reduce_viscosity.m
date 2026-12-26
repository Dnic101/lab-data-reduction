% Experimental Lab Viscosity  -  data reduction (MATLAB / Octave).
% Falling-ball Stokes viscosity with Faxen's wall correction.
% Same steps as reduce_viscosity.py. This script does not invent data.

g = 9.80665;   % m/s^2

% ---------- USER INPUTS ------------------------------------------------
D   = [];      % tube inside diameter, m
L   = [];      % gauge length, m
d   = [];      % sphere diameter, m
rho_s = [];    % kg/m^3
rho_f = [];    % kg/m^3
T_C = [];      % fluid temperature, degC
times = [];    % row or column of fall times, s
% Elemental standard uncertainties (same units); leave [] to skip RSS
u_d = []; u_D = []; u_L = []; u_t = []; u_rs = []; u_rf = [];
% ----------------------------------------------------------------------

if isempty(D) || isempty(L) || isempty(d) || isempty(rho_s) || isempty(rho_f) || isempty(times)
    error('Edit the USER INPUTS after the laboratory geometry and fall times exist.');
end

Vt = L ./ times(:);
mu_St = (rho_s - rho_f) * g * d^2 ./ (18 * Vt);
x = d/D;
k = 1 - 2.104*x + 2.09*x^3;     % Faxen, 1923
mu = mu_St * k;
Re = rho_f .* Vt * d ./ mu;

results.V_t_m_s = Vt;
results.mu_stokes_Pa_s = mu_St;
results.faxen_factor = k;
results.mu_Pa_s = mu;
results.mu_mean_Pa_s = mean(mu);
results.Re = Re;
results.Re_mean = mean(Re);
results.d_over_D = x;
results.T_C = T_C;

if ~isempty(u_d) && ~isempty(u_L) && ~isempty(u_t) && ~isempty(u_rs) && ~isempty(u_rf)
    tmean = mean(times);
    V = L/tmean;
    muSt = (rho_s - rho_f)*g*d^2/(18*V);
    drho = rho_s - rho_f;
    u_drho = hypot(u_rs, u_rf);
    frac = sqrt( (u_drho/drho)^2 + (2*u_d/d)^2 + (u_L/L)^2 + (u_t/tmean)^2 );
    u_st = abs(muSt)*frac;
    if isempty(u_D)
        results.u_mu_Pa_s = k*u_st;
    else
        epsD = 1e-8*D;
        kplus  = 1 - 2.104*((d+epsD)/D) + 2.09*((d+epsD)/D)^3;
        kminus = 1 - 2.104*((d-epsD)/D) + 2.09*((d-epsD)/D)^3;
        dk_dd = (kplus-kminus)/(2*epsD);
        kDp = 1 - 2.104*(d/(D+epsD)) + 2.09*(d/(D+epsD))^3;
        kDm = 1 - 2.104*(d/(D-epsD)) + 2.09*(d/(D-epsD))^3;
        dk_dD = (kDp-kDm)/(2*epsD);
        u_k = hypot(dk_dd*u_d, dk_dD*u_D);
        results.u_mu_Pa_s = sqrt((k*u_st)^2 + (muSt*u_k)^2);
    end
end
disp(results);
