% Experimental Lab Rocket Thrust  -  data reduction (MATLAB / Octave).
% Same steps as reduce_thrust.py. Fill the USER INPUTS and point at a
% laboratory file. This script does not invent data.
%
%   cd extras  (or this folder)
%   reduce_thrust

g0 = 9.80665;   % standard gravity, m/s^2

% ---------- USER INPUTS ------------------------------------------------
dataFile = 'thrust_time.csv';   % columns: time_s, raw_output
cal_N_per_unit = [];            % [] => raw already in N
tareWindow = [0, NaN];          % [t_start, t_end]; NaN end => first 5% of record
peakFraction = 0.05;
m_i = [];                       % kg
m_f = [];                       % kg
u_F = [];                       % N
u_tb = [];                      % s
u_m  = [];                      % kg
% ----------------------------------------------------------------------

if exist(dataFile, 'file') ~= 2
    error(['No data file at ' dataFile ...
           '. Copy the laboratory record there and edit the USER INPUTS.']);
end
raw = readmatrix(dataFile);
t = raw(:,1); y = raw(:,2);
if any(diff(t) <= 0), error('time column must be strictly increasing'); end
F = y;
if ~isempty(cal_N_per_unit), F = y * cal_N_per_unit; end
if isnan(tareWindow(2))
    n0 = max(5, floor(0.05*numel(t)));
    tare = mean(F(1:n0));
else
    mask = t >= tareWindow(1) & t <= tareWindow(2);
    tare = mean(F(mask));
end
Ft = F - tare;
[F_peak, kpeak] = max(Ft); %#ok<ASGLU>
if F_peak <= 0, error('tared peak is not positive'); end
above = find(Ft >= peakFraction * F_peak);
i0 = above(1); i1 = above(end);
tb = t(i1) - t(i0);
It = trapz(t(i0:i1), Ft(i0:i1));
Favg = It / tb;
results = struct('tare_N', tare, 'F_peak_N', F_peak, ...
    't_ignition_s', t(i0), 't_burnout_s', t(i1), 't_b_s', tb, ...
    'I_t_N_s', It, 'F_avg_N', Favg);
if ~isempty(m_i) && ~isempty(m_f)
    mp = m_i - m_f;
    Isp = It / (mp * g0);
    results.m_p_kg = mp;
    results.I_sp_s = Isp;
    results.c_m_s = Isp * g0;
    if ~isempty(u_F) && ~isempty(u_tb)
        uIt = hypot(tb * u_F, Favg * u_tb);
        results.u_I_t_N_s = uIt;
        if ~isempty(u_m)
            ump = sqrt(2)*u_m;
            results.u_I_sp_s = Isp * hypot(uIt/It, ump/mp);
        end
    end
end
disp(results);
