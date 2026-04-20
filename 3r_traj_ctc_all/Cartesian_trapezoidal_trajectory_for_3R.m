

%% 
clear; clc; close all;

%% User inputs 
x0 = [1.1; 0.5; deg2rad(25)];                 % start pose  [x; y; theta] (m, m, rad)
xf = [0.8; 0.7; deg2rad(30)];          % goal pose   [x; y; theta] (m, m, rad)

T  = 5.0;                               % total duration (s)
Ts = 0.001;                           
t  = (0:Ts:T).';
N  = numel(t);

vmax_s = 0.6;                           % max s_dot (1/s)
amax_s = 1.2;                           % max s_ddot (1/s^2)

%% Generate trapezoid for s(t) in [0,1]
[s, sd, sdd] = trap_profile_s(t, T, vmax_s, amax_s);

%% Map s(t) to Cartesian pose
dx = xf - x0;                           % total change in [x;y;theta]

x_d    = x0.' + s  * dx.';              % Nx3
xd_d   =        sd * dx.';              % Nx3
xdd_d  =       sdd * dx.';              % Nx3

%% Plot: show trapezoid in s-space
figure;
subplot(3,1,1); plot(t, s);   grid on; ylabel('s');
title('Trapezoidal profile in path coordinate s(t)');
subplot(3,1,2); plot(t, sd);  grid on; ylabel('s_dot');
subplot(3,1,3); plot(t, sdd); grid on; ylabel('s_ddot'); xlabel('Time (s)');

%% Plot: Cartesian signals (x,y,theta)
figure;
subplot(3,1,1); plot(t, x_d(:,1)); grid on; ylabel('x (m)');
title('Desired Cartesian trajectory');
subplot(3,1,2); plot(t, x_d(:,2)); grid on; ylabel('y (m)');
subplot(3,1,3); plot(t, rad2deg(x_d(:,3))); grid on; ylabel('\theta (deg)'); xlabel('Time (s)');

%% Package for Simulink (timeseries)
x_ts    = timeseries(x_d,   t);
xd_ts   = timeseries(xd_d,  t);
xdd_ts  = timeseries(xdd_d, t);

disp("Created timeseries: x_ts (pose), xd_ts (vel), xdd_ts (acc).");

%% ---------- helper function ----------
function [s, sd, sdd] = trap_profile_s(t, T, vmax, amax)
% Creates trapezoidal (or triangular if needed) profile for s(t): 0 -> 1 in time T.
% vmax in 1/s, amax in 1/s^2.

t = t(:);

% Start with acceleration time from vmax/amax
ta = vmax/amax;
da = 0.5*amax*ta^2;      % s distance during accel

% If too short -> triangular
if 2*da >= 1
    ta = sqrt(1/amax);
    tc = 0;
    vp = amax*ta;
else
    % compute required constant-vel time to reach s=1
    tc = (1 - 2*da)/vmax;
    vp = vmax;
end

% Now scale to fit exactly in total time T by stretching time if needed
Tf = 2*ta + tc;
scale = Tf / T;          % if Tf != T, we scale time so it ends at T
% Equivalent: run the profile in "fast time" then evaluate at scaled time
% We'll implement by using an effective time: te = t*scale
te = t * scale;

s   = zeros(size(te));
sd  = zeros(size(te));
sdd = zeros(size(te));

for k = 1:numel(te)
    tk = te(k);

    if tk <= ta
        % accel
        sdd(k) = amax;
        sd(k)  = amax*tk;
        s(k)   = 0.5*amax*tk^2;

    elseif tk <= ta + tc
        % constant vel
        sdd(k) = 0;
        sd(k)  = vp;
        s(k)   = da + vp*(tk - ta);

    elseif tk <= 2*ta + tc
        % decel
        td = tk - (ta + tc);
        sdd(k) = -amax;
        sd(k)  = vp - amax*td;
        s(k)   = 1 - 0.5*amax*(ta - td)^2;

    else
        % end
        sdd(k) = 0;
        sd(k)  = 0;
        s(k)   = 1;
    end
end

% Because we time-scaled te = t*scale, we must scale derivatives back:
% s(t) = s_base(te), te = scale*t
% ds/dt = ds/dte * dte/dt = sd_base * scale
% d2s/dt2 = sdd_base * scale^2
sd  = sd  * scale;
sdd = sdd * scale^2;

% clamp numeric
s = max(0, min(1, s));
end