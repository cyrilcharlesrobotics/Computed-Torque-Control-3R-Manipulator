%% Smoothed trapezoidal Cartesian trajectory for a 3R planar robot

clear; clc; close all;

%% User inputs
x0 = [1.1; 0.5; deg2rad(25)];      % start pose [x; y; theta]
xf = [0.8; 0.7; deg2rad(30)];      % final pose [x; y; theta]

T  = 5.0;                          % total duration (s)
Ts = 0.001;                        % sample time (s)
t  = (0:Ts:T).';                   % time vector
N  = numel(t);

% Smoothed trapezoid parameters in normalized time
% Must satisfy: 0 < xi_a < xi_b < 1
xi_a = 0.35;                        % end of smooth acceleration phase
xi_b = 0.65;                        % start of smooth deceleration phase

%% Generate smoothed trapezoidal profile s(t) in [0,1]
[s, sd, sdd] = smooth_trap_profile_s(t, T, xi_a, xi_b);

%% Map s(t) to Cartesian pose
dx = xf - x0;                      % total pose change

x_d   = x0.' + s   * dx.';         % Nx3 desired pose
xd_d  =        sd  * dx.';         % Nx3 desired velocity
xdd_d =        sdd * dx.';         % Nx3 desired acceleration

%% Plot: profile in s-space
figure;
subplot(4,1,1);
plot(t, s, 'LineWidth', 1.5); grid on;
ylabel('s');
title('Smoothed trapezoidal profile in path coordinate s(t)');

subplot(4,1,2);
plot(t, sd, 'LineWidth', 1.5); grid on;
ylabel('s\_dot');

subplot(4,1,3);
plot(t, sdd, 'LineWidth', 1.5); grid on;
ylabel('s\_ddot');

subplot(4,1,4);
jerk = gradient(sdd, Ts);
plot(t, jerk, 'LineWidth', 1.5); grid on;
ylabel('s\_jerk');
xlabel('Time (s)');

%% Plot: Cartesian signals
figure;
subplot(3,1,1);
plot(t, x_d(:,1), 'LineWidth', 1.5); grid on;
ylabel('x (m)');
title('Desired Cartesian trajectory');

subplot(3,1,2);
plot(t, x_d(:,2), 'LineWidth', 1.5); grid on;
ylabel('y (m)');

subplot(3,1,3);
plot(t, rad2deg(x_d(:,3)), 'LineWidth', 1.5); grid on;
ylabel('\theta (deg)');
xlabel('Time (s)');

%% Plot: Cartesian velocities
figure;
subplot(3,1,1);
plot(t, xd_d(:,1), 'LineWidth', 1.5); grid on;
ylabel('x\_dot (m/s)');
title('Desired Cartesian velocity');

subplot(3,1,2);
plot(t, xd_d(:,2), 'LineWidth', 1.5); grid on;
ylabel('y\_dot (m/s)');

subplot(3,1,3);
plot(t, rad2deg(xd_d(:,3)), 'LineWidth', 1.5); grid on;
ylabel('\theta\_dot (deg/s)');
xlabel('Time (s)');

%% Plot: Cartesian accelerations
figure;
subplot(3,1,1);
plot(t, xdd_d(:,1), 'LineWidth', 1.5); grid on;
ylabel('x\_ddot (m/s^2)');
title('Desired Cartesian acceleration');

subplot(3,1,2);
plot(t, xdd_d(:,2), 'LineWidth', 1.5); grid on;
ylabel('y\_ddot (m/s^2)');

subplot(3,1,3);
plot(t, rad2deg(xdd_d(:,3)), 'LineWidth', 1.5); grid on;
ylabel('\theta\_ddot (deg/s^2)');
xlabel('Time (s)');

%% Package for Simulink
x_ts   = timeseries(x_d,   t);
xd_ts  = timeseries(xd_d,  t);
xdd_ts = timeseries(xdd_d, t);

disp("Created timeseries for Simulink:");
disp("  x_ts   -> desired pose");
disp("  xd_ts  -> desired Cartesian velocity");
disp("  xdd_ts -> desired Cartesian acceleration");

%% ---------- helper function ----------
function [s, sd, sdd] = smooth_trap_profile_s(t, T, xi_a, xi_b)
% Smoothed trapezoidal profile based on Khalil's continuous-acceleration form
% Input:
%   t    : time vector
%   T    : total motion time
%   xi_a : normalized switching point for end of accel smoothing
%   xi_b : normalized switching point for start of decel smoothing
%
% Output:
%   s    : normalized position in [0,1]
%   sd   : normalized velocity ds/dt
%   sdd  : normalized acceleration d2s/dt2

    % Safety checks
    if xi_a <= 0 || xi_b >= 1 || xi_a >= xi_b
        error('Parameters must satisfy 0 < xi_a < xi_b < 1');
    end

    t = t(:);
    xi = t / T;

    s   = zeros(size(xi));
    sd  = zeros(size(xi));
    sdd = zeros(size(xi));

    denom = (1 + xi_b - xi_a);

    for k = 1:length(xi)
        x = xi(k);

        if x <= xi_a
            % ----- Phase 1: smooth acceleration -----
            s(k) = (1/denom) * ...
                   (2*x^3/xi_a^2 - x^4/xi_a^3);

            ds_dxi = (1/denom) * ...
                     (6*x^2/xi_a^2 - 4*x^3/xi_a^3);

            d2s_dxi2 = (1/denom) * ...
                       (12*x/xi_a^2 - 12*x^2/xi_a^3);

        elseif x <= xi_b
            % ----- Phase 2: constant velocity -----
            s(k) = (2*x - xi_a) / denom;

            ds_dxi = 2 / denom;

            d2s_dxi2 = 0;

        else
            % ----- Phase 3: smooth deceleration -----
            y = 1 - x;
            b = 1 - xi_b;

            s(k) = 1 - (1/denom) * ...
                   (2*y^3/b^2 - y^4/b^3);

            % derivative wrt xi
            ds_dxi = (1/denom) * ...
                     (6*y^2/b^2 - 4*y^3/b^3);

            % second derivative wrt xi
            d2s_dxi2 = (1/denom) * ...
                       (-12*y/b^2 + 12*y^2/b^3);
        end

        % Convert derivatives wrt xi into derivatives wrt time t
        sd(k)  = ds_dxi / T;
        sdd(k) = d2s_dxi2 / T^2;
    end

    % Numerical cleanup
    s(1)   = 0;
    s(end) = 1;
    sd(1)  = 0;
    sd(end)= 0;
    sdd(1) = 0;
    sdd(end)=0;

    s = max(0, min(1, s));
end