clear; clc; close all;

% Parameters
mu = 0.125;   % Mass Ratio
x0 = -0.8475; % y0=0
C = 3.2;      % Jacobi Constant
T = 22;       % Time Period
omega = 1;    % Angular velocity of the rotating frame

% Perturbation & sampling parameters
N = 1000;       % Number of sample points along the cycler
dv = 0.5e-1;    % Velocity perturbation magnitude in x and y
dT = 1;     % Propagation duration for each perturbation

% Four velocity-perturbation sign pairs: [dvx, dvy]
dv_signs = [ +1, 0;
             -1, 0; 
              0, +1; 
              0, -1 ];
num_dirs = size(dv_signs, 1);

% Auxiliary Functions
r1 = @(x,y) sqrt((x+mu).^2 + y.^2);
r2 = @(x,y) sqrt((x+mu-1).^2 + y.^2);
U = @(x,y) -0.5*omega^2*(x.^2 + y.^2) - (1-mu)./r1(x,y) - mu./r2(x,y);

% Initialization
ydot0 = -sqrt(-2*U(x0,0) - C);
s0 = [x0; 0; 0; ydot0];

% Equations of Motion (CR3BP Rotating Frame)
xddot = @(x,y,xdot,ydot) omega^2*x + 2*omega*ydot - (1-mu)*(x+mu)./r1(x,y).^3 - mu*(x+mu-1)./r2(x,y).^3;
yddot = @(x,y,xdot,ydot) omega^2*y - 2*omega*xdot - (1-mu)*y./r1(x,y).^3 - mu*y./r2(x,y).^3;
fcn = @(t,s) [s(3); s(4); xddot(s(1),s(2),s(3),s(4)); yddot(s(1),s(2),s(3),s(4))];

opts = odeset('RelTol', 1e-10, 'AbsTol', 1e-10);
[t, s] = ode45(fcn, [0, T], s0, opts);

x = s(:,1);
y = s(:,2);

% Pick N sample states along the cycler
t_samples = linspace(0, T, N);
s_samples = interp1(t, s, t_samples, 'spline');

% Trace 4 perturbed trajectories per sample point and record overall max deviation
max_dev = zeros(N, 1);
pert_trajs = cell(N, num_dirs);

for i = 1:N
    s_ref0 = s_samples(i, :)';
    [~, s_ref_seg] = ode45(fcn, [0, dT], s_ref0, opts);
    t_ref_grid = linspace(0, dT, size(s_ref_seg, 1));

    point_max = 0;

    for k = 1:num_dirs
        dvx = dv_signs(k, 1) * dv;
        dvy = dv_signs(k, 2) * dv;
        s_pert0 = s_ref0 + [0; 0; dvx; dvy];

        [t_pert_seg, s_pert_seg] = ode45(fcn, [0, dT], s_pert0, opts);
        t_pert_grid = linspace(0, dT, numel(t_pert_seg));

        % Interpolate reference onto perturbed time grid for spatial comparison
        x_ref_i = interp1(t_ref_grid, s_ref_seg(:,1), t_pert_grid, 'linear');
        y_ref_i = interp1(t_ref_grid, s_ref_seg(:,2), t_pert_grid, 'linear');

        dist = sqrt((s_pert_seg(:,1) - x_ref_i').^2 + (s_pert_seg(:,2) - y_ref_i').^2);
        point_max = max(point_max, max(dist));
        pert_trajs{i, k} = [s_pert_seg(:,1), s_pert_seg(:,2)];
    end

    max_dev(i) = point_max;
end

% Figure 1: All 4*N traced trajectories overlaid on top of the cycler + compact start markers
figure;
plot(x, y, 'k', 'LineWidth', 1.5); hold on;
for i = 1:N
    for k = 1:num_dirs
        traj = pert_trajs{i, k};
        plot(traj(:,1), traj(:,2), 'LineWidth', 0.8);
    end
end
plot(s_samples(:,1), s_samples(:,2), 'ko', 'MarkerSize', 3.5, ...
     'MarkerFaceColor', 'y', 'LineWidth', 0.7); % Compact start markers
plot(-mu, 0, 'o', 'MarkerSize', 5, 'MarkerFaceColor', 'b');
plot(1-mu, 0, 'o', 'MarkerSize', 5, 'MarkerFaceColor', 'r');
plot(x0, 0, 'x', 'MarkerSize', 6, 'LineWidth', 1.2);
axis equal; grid on;
xlabel('x'); ylabel('y');
title(sprintf('Perturbed Trajectories Over Cycler (N=%d x 4 dirs, dv=%.1e, dT=%.2f)', N, dv, dT));

% Figure 2: Cycler colored by smoothly blended max spatial deviation across all 4 directions
dev_smooth = interp1(t_samples, max_dev, t, 'pchip', 'extrap');
dev_smooth = max(dev_smooth, 0);

figure;
z_zeros = zeros(size(x));
surface([x(:), x(:)], [y(:), y(:)], [z_zeros(:), z_zeros(:)], [dev_smooth(:), dev_smooth(:)], ...
    'FaceColor', 'none', 'EdgeColor', 'interp', 'LineWidth', 2.2); hold on;
plot(-mu, 0, 'o', 'MarkerSize', 5, 'MarkerFaceColor', 'b');
plot(1-mu, 0, 'o', 'MarkerSize', 5, 'MarkerFaceColor', 'r');
axis equal; grid on;
colorbar;
xlabel('x'); ylabel('y');
title('Cycler Colored by Blended Max Spatial Deviation (4-Dir Envelope)');