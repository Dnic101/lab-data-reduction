% Experimental Lab Temperature  -  data reduction (MATLAB / Octave).
% Same steps as reduce_temperature.py. This script does not invent data.
%
% IEC 60751:2008 Callendar-Van Dusen coefficients are included.
% ITS-90 thermocouple polynomials are type-specific and are not hard
% coded: supply its90_table.csv (emf_mV, T_C) from NIST Monograph 175,
% or a linear Seebeck coefficient for a narrow range.

A_cvd = 3.9083e-3;
B_cvd = -5.775e-7;
C_cvd = -4.183e-12;

% ---------- USER INPUTS ------------------------------------------------
R0 = 100;                          % ohm (100 = Pt100, 1000 = Pt1000)
% staticPoints rows: T_ref_C, tc_mV, rtd_ohm, therm_ohm   (NaN if unused)
staticPoints = [];                 % e.g. [0, 0.00, 100.00, 10000; ...]
tcTableFile = 'its90_table.csv';
alpha_mV_per_C = [];               % used only if the table file is absent
Tref_C = 0;
SH_A = []; SH_B = []; SH_C = [];   % Steinhart-Hart, T in K, R in ohm
% Optional calibration to fit A,B,C: N-by-2 array [R_ohm, T_C]
SH_cal = [];
transientFile = 'transient.csv';   % columns: time_s, T_C
% ----------------------------------------------------------------------

if isempty(staticPoints) && exist(transientFile,'file') ~= 2 && isempty(SH_cal)
    error(['No static points, Steinhart-Hart calibration, or transient file. ' ...
           'Edit the USER INPUTS after the laboratory data exist.']);
end

if ~isempty(SH_cal)
    R = SH_cal(:,1); Tk = SH_cal(:,2) + 273.15;
    X = [ones(size(R)), log(R), log(R).^3];
    coeff = X \ (1./Tk);
    SH_A = coeff(1); SH_B = coeff(2); SH_C = coeff(3);
end

hasTable = exist(tcTableFile,'file') == 2;
if hasTable
    tab = readmatrix(tcTableFile);
    emf_tab = tab(:,1); T_tab = tab(:,2);
end

results = struct('static',[]);
for i = 1:size(staticPoints,1)
    Tref = staticPoints(i,1);
    row = struct('T_ref_C', Tref);
    if ~isnan(staticPoints(i,2))
        mV = staticPoints(i,2);
        if hasTable
            row.T_tc_C = interp1(emf_tab, T_tab, mV, 'linear', 'extrap');
        elseif ~isempty(alpha_mV_per_C)
            row.T_tc_C = Tref_C + mV/alpha_mV_per_C;
        else
            error('Supply its90_table.csv or alpha_mV_per_C for the thermocouple.');
        end
        row.error_tc_C = row.T_tc_C - Tref;
    end
    if ~isnan(staticPoints(i,3))
        row.T_rtd_C = cvd_inv(staticPoints(i,3), R0, A_cvd, B_cvd, C_cvd);
        row.error_rtd_C = row.T_rtd_C - Tref;
    end
    if ~isnan(staticPoints(i,4))
        if isempty(SH_A) || isempty(SH_B) || isempty(SH_C)
            error('Thermistor reading given but Steinhart-Hart A, B, C are not set.');
        end
        Rth = staticPoints(i,4);
        invT = SH_A + SH_B*log(Rth) + SH_C*log(Rth)^3;
        row.T_therm_C = 1/invT - 273.15;
        row.error_therm_C = row.T_therm_C - Tref;
    end
    results.static = [results.static; row]; %#ok<AGROW>
end
results.SH_A = SH_A; results.SH_B = SH_B; results.SH_C = SH_C;

if exist(transientFile,'file') == 2
    raw = readmatrix(transientFile);
    t = raw(:,1); y = raw(:,2);
    n0 = max(3, floor(numel(y)/20));
    y0 = mean(y(1:n0)); yinf = mean(y(end-n0+1:end));
    step = yinf - y0;
    target = y0 + 0.632*step;
    if step >= 0, k = find(y >= target, 1, 'first'); else, k = find(y <= target, 1, 'first'); end
    results.tau_632_s = t(k) - t(1);
    frac = (y - yinf) ./ (y0 - yinf);
    mask = frac > 0.05 & frac < 0.95 & isfinite(frac);
    if nnz(mask) >= 5
        p = polyfit(t(mask), log(frac(mask)), 1);
        if p(1) < 0, results.tau_logfit_s = -1/p(1); end
    end
end
disp(results);

function t = cvd_inv(R, R0, A, B, C)
    r = R/R0;
    disc = A^2 - 4*B*(1-r);
    if disc < 0, error('CVD discriminant negative'); end
    t = (-A + sqrt(disc)) / (2*B);
    if t >= -0.05, return; end
    f = @(tt) R0*(1 + A*tt + B*tt.^2 + C*(tt-100).*tt.^3) - R;
    lo = -200; hi = 0.5;
    if f(lo)*f(hi) > 0, return; end
    for k = 1:80
        mid = 0.5*(lo+hi);
        if f(mid)*f(lo) <= 0, hi = mid; else, lo = mid; end
    end
    t = 0.5*(lo+hi);
end
