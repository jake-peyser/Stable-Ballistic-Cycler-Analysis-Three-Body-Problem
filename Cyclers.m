clear; clc; close all;

% Parameters
mu = 0.125;   % Mass Ratio
x0 = -0.8475; % y0=0
C = 3.2;      % Jacobi Constant
T = 22;       % Time Period
omega = 1;    % Angular velocity of the rotating frame

% Auxiliary Functions
r1 = @(x,y) sqrt((x+mu).^2 + y.^2);
r2 = @(x,y) sqrt((x+mu-1).^2 + y.^2);
U = @(x,y) -0.5*omega^2*(x.^2 + y.^2) - (1-mu)./r1(x,y) - mu./r2(x,y);

% Initialization
ydot0 = -sqrt(-2*U(x0,0) - C);
s0 = [x0; 0; 0; ydot0];

% EOM & RK4 Scheme
xddot = @(x,y,xdot,ydot) omega^2*x + 2*omega*ydot - (1-mu)*(x+mu)./r1(x,y).^3 - mu*(x+mu-1)./r2(x,y).^3;
yddot = @(x,y,xdot,ydot) omega^2*y - 2*omega*xdot - (1-mu)*y./r1(x,y).^3 - mu*y./r2(x,y).^3;
fcn = @(t,s) [s(3); s(4); xddot(s(1),s(2),s(3),s(4)); yddot(s(1),s(2),s(3),s(4))];
[t,s] = ode45(fcn, [0 T], s0, odeset('RelTol',1e-10,'AbsTol',1e-10));

x = s(:,1);
y = s(:,2);
xdot = s(:,3);
ydot = s(:,4);
C67 = -2*U(x,y) - xdot.^2 - ydot.^2;

% Coordinate Transformation: Rotating -> Inertial Frame
X_inertial = x .* cos(omega*t) - y .* sin(omega*t);
Y_inertial = x .* sin(omega*t) + y .* cos(omega*t);

% Plot 1: Rotating Frame
figure;
plot(x, y); hold on;
plot(-mu, 0, 'o', 'MarkerSize', 5, 'MarkerFaceColor', 'b');
plot(1-mu, 0, 'o', 'MarkerSize', 5, 'MarkerFaceColor', 'r');
plot(x0, 0, 'x', 'MarkerSize', 5, 'LineWidth', 1);
axis equal; grid on;
xlabel('x'); ylabel('y');
title('Trajectory in Rotating Frame');

% Plot 2: Inertial Frame
figure;
plot(X_inertial, Y_inertial); hold on;
plot(x0, 0, 'x', 'MarkerSize', 5, 'LineWidth', 1);
axis equal; grid on;
xlabel('X'); ylabel('Y');
title('Trajectory in Inertial Frame');

fprintf('ydot0 = %.6f\n', ydot0);
fprintf('δC: %.2e\n', max(abs(C67 - C)));