%% SECTION 1: Bounds on C  
clear; clc; close all

mu = 0.125; % mass ratio m2/(m1+m2)

% Mechanics
xL1 = fzero(@(x) dUdx(x,mu), [-mu+1e-3, 1-mu-1e-3]);
xL2 = fzero(@(x) dUdx(x,mu), [1-mu+1e-3, 2]);
xL3 = fzero(@(x) dUdx(x,mu), [-2, -mu-1e-3]);

% Jacobi constant of a spacecraft sitting still at each one
C1 = jacobi([xL1 0 0 0], mu);
C2 = jacobi([xL2 0 0 0], mu);
C3 = jacobi([xL3 0 0 0], mu);

fprintf('\nmu = %.10g\n', mu)
fprintf('C1 (at L1) = %.10f   upper bound: the L1 gateway opens below this\n', C1)
fprintf('C2 (at L2) = %.10f   below this the L2 gateway opens too\n', C2)
fprintf('C3 (at L3) = %.10f   lower bound of the range being studied\n', C3)
fprintf('\nPick C between %.10f and %.10f\n', C3, C1)


%% SECTION 2: Simulation and Plot  (set C, then run this section)

% Inputs
C = 3.2;
nCut = 1;             % k1 lower bound
N = 2000;             % points around the Lyapunov orbit (more = smoother)
dist = 1e-6;          % step off the orbit along the manifold direction
tMax = 40;            % max integration time per trajectory

% Mechanics
if ~exist('C1','var') || ~exist('C3','var')
    error('Run section 1 first.')
end
if C >= C1
    error('C must be below %.6f (the Jacobi constant at L1).', C1)
end
if C <= C3
    warning('C is below C3 = %.6f, outside the range this method is meant for.', C3)
end

tol = odeset('RelTol',1e-13,'AbsTol',1e-13);

% L1 Lyapunov orbit at this C, starting from a perpendicular x-axis crossing
[X0, T, PhiHalf] = lyapunovOrbit(mu, C, xL1);

% monodromy matrix from the half-period STM (uses the x-axis symmetry)
G = diag([1 -1 -1 1]);
M = G * (PhiHalf \ G) * PhiHalf;

% stable and unstable directions = eigenvectors with smallest/largest |eigenvalue|
[V, D]  = eig(M);
[~, iU] = max(abs(diag(D)));
[~, iS] = min(abs(diag(D)));
vU = real(V(:,iU));
vS = real(V(:,iS));

% integrate around the orbit, saving the state and STM at N points
s0 = [X0(:); reshape(eye(4),16,1)];
[~, S] = ode45(@(t,s) stmRHS(t,s,mu), linspace(0,T,N+1), s0, tol);

% flip the eigenvectors so we step toward the Earth (smaller x)
signU = -sign(vU(1));
signS = -sign(vS(1));

cutU = nan(N,2);    % unstable cut, columns are [x, xdot]
cutS = nan(N,2);    % stable cut

for i = 1:N
    Xorb = S(i,1:4).';
    Phi  = reshape(S(i,5:20),4,4);

    % move the eigenvectors along the orbit with the STM, scale so the
    % position part has unit length
    wU = signU * Phi * vU;   wU = wU / norm(wU(1:2));
    wS = signS * Phi * vS;   wS = wS / norm(wS(1:2));

    % unstable manifold goes forward in time, stable goes backward
    cutU(i,:) = findCut(Xorb + dist*wU, +1, mu, nCut, tMax, tol);
    cutS(i,:) = findCut(Xorb + dist*wS, -1, mu, nCut, tMax, tol);
end

% drop trajectories that collided, escaped, or timed out, then close the loops
cutU = cutU(all(isfinite(cutU),2),:);   cutU(end+1,:) = cutU(1,:);
cutS = cutS(all(isfinite(cutS),2),:);   cutS(end+1,:) = cutS(1,:);

% Plot
figure; hold on; box on; grid on
plot(cutU(:,1), cutU(:,2), 'r', 'LineWidth', 1.2)
plot(cutS(:,1), cutS(:,2), 'b', 'LineWidth', 1.2)
xlabel('x')
ylabel('xdot')
title(sprintf('L_1 manifold cuts on U_1^-  (cut %d, C = %.10f)', nCut, C))
legend('Unstable manifold', 'Stable manifold', 'Location', 'best')
axis tight

% Overlap on the xdot = 0 line
intU = crossingIntervals(cutU);
intS = crossingIntervals(cutS);

x0Range = zeros(0,2);
for a = 1:size(intU,1)
    for b = 1:size(intS,1)
        lo = max(intU(a,1), intS(b,1));
        hi = min(intU(a,2), intS(b,2));
        if lo < hi
            x0Range(end+1,:) = [lo hi];
        end
    end
end

fprintf('\nC = %.10f, cut %d\n', C, nCut)
if isempty(x0Range)
    fprintf('No overlap on xdot = 0. Try a lower C or a different nCut.\n')
else
    for k = 1:size(x0Range,1)
        fprintf('Overlap %d:  x0 from %.10f to %.10f   (width %.3e)\n', ...
                k, x0Range(k,1), x0Range(k,2), diff(x0Range(k,:)))
        fprintf('            ydot0 from %.10f to %.10f\n', ...
                -ydotFromC(x0Range(k,1),C,mu), -ydotFromC(x0Range(k,2),C,mu))
        plot(x0Range(k,:), [0 0], 'k-', 'LineWidth', 3, 'HandleVisibility', 'off')
        plot(x0Range(k,:), [0 0], 'ko', 'MarkerFaceColor', 'y', 'HandleVisibility', 'off')
    end
end


% Functions
function intervals = crossingIntervals(cut)
x = cut(:,1);
y = cut(:,2);
k = find(y(1:end-1).*y(2:end) < 0);
xc = x(k) - y(k).*(x(k+1) - x(k))./(y(k+1) - y(k));
xc = sort(xc);
if mod(numel(xc), 2) ~= 0
    warning('Odd number of xdot = 0 crossings found; ignoring the largest.')
    xc(end) = [];
end
intervals = reshape(xc, 2, []).';
end

function f = dUdx(x, mu)
f = x - (1-mu)*(x+mu)/abs(x+mu)^3 - mu*(x-1+mu)/abs(x-1+mu)^3;
end

function C = jacobi(X, mu)
x = X(1);  y = X(2);  xd = X(3);  yd = X(4);
r1 = hypot(x+mu, y);
r2 = hypot(x-1+mu, y);
C = x^2 + y^2 + 2*(1-mu)/r1 + 2*mu/r2 - xd^2 - yd^2;
end

function yd = ydotFromC(x, C, mu)
yd = sqrt(x^2 + 2*(1-mu)/abs(x+mu) + 2*mu/abs(x-1+mu) - C);
end

function dX = rhs(~, X, mu)
x = X(1);  y = X(2);  xd = X(3);  yd = X(4);
r1 = hypot(x+mu, y);
r2 = hypot(x-1+mu, y);
xdd =  2*yd + x - (1-mu)*(x+mu)/r1^3 - mu*(x-1+mu)/r2^3;
ydd = -2*xd + y - (1-mu)*y/r1^3      - mu*y/r2^3;
dX = [xd; yd; xdd; ydd];
end

function ds = stmRHS(t, s, mu)
X   = s(1:4);
Phi = reshape(s(5:20), 4, 4);
x = X(1);  y = X(2);
r1 = hypot(x+mu, y);
r2 = hypot(x-1+mu, y);

Uxx = 1 - (1-mu)/r1^3 - mu/r2^3 + 3*(1-mu)*(x+mu)^2/r1^5 + 3*mu*(x-1+mu)^2/r2^5;
Uyy = 1 - (1-mu)/r1^3 - mu/r2^3 + 3*(1-mu)*y^2/r1^5      + 3*mu*y^2/r2^5;
Uxy = 3*(1-mu)*(x+mu)*y/r1^5 + 3*mu*(x-1+mu)*y/r2^5;

A = [ 0   0   1  0
      0   0   0  1
      Uxx Uxy 0  2
      Uxy Uyy -2 0 ];

ds = [rhs(t, X, mu); reshape(A*Phi, 16, 1)];
end

function [tHalf, Xhalf, PhiHalf] = halfPeriod(X0, mu)
opts = odeset('RelTol',1e-13, 'AbsTol',1e-13, 'Events',@yCrossing);
s0   = [X0(:); reshape(eye(4),16,1)];
[~, ~, te, se] = ode45(@(t,s) stmRHS(t,s,mu), [0 20], s0, opts);
if isempty(te)
    error('Orbit never returned to the x-axis.')
end
tHalf   = te(end);
Xhalf   = se(end,1:4).';
PhiHalf = reshape(se(end,5:20), 4, 4);
end

function [value, isterminal, direction] = yCrossing(~, s)
value      = s(2);
isterminal = 1;
direction  = -1;
end

function [X0, T, PhiHalf] = lyapunovOrbit(mu, C, xL1)
c  = (1-mu)/abs(xL1+mu)^3 + mu/abs(xL1-1+mu)^3;
w2 = ((3-c) + sqrt((3-c)^2 + 4*c*(1+2*c))) / 2;
ratio = 2*w2 / (w2 - c);

dA = 2e-3;
A  = 1e-4;
yd = ratio * A;
xPrev = [];  CPrev = [];

while true
    x0 = xL1 - A;
    yd = shootFixedX(x0, yd, mu);
    Cnow = jacobi([x0 0 0 yd], mu);
    if Cnow <= C
        break
    end
    xPrev = x0;  CPrev = Cnow;
    A  = A + dA;
    yd = yd + ratio*dA;
    if A > 0.5
        error('Could not reach this C along the L1 Lyapunov family.')
    end
end

% interpolate between the last two orbits for a first guess at the right x0
if ~isempty(xPrev)
    x0 = xPrev + (C - CPrev) * (x0 - xPrev) / (Cnow - CPrev);
end

for k = 1:40
    yd = ydotFromC(x0, C, mu);
    [tHalf, Xh, Phi] = halfPeriod([x0 0 0 yd], mu);
    if abs(Xh(3)) < 1e-12
        break
    end
    xdd = rhs(0, Xh, mu);  xdd = xdd(3);
    g   = dUdx(x0, mu) / yd;
    dR  = Phi(3,1) + Phi(3,4)*g - xdd/Xh(4) * (Phi(2,1) + Phi(2,4)*g);
    x0  = x0 - Xh(3)/dR;
end

X0      = [x0 0 0 yd];
T       = 2*tHalf;
PhiHalf = Phi;
end

function yd = shootFixedX(x0, yd, mu)
% adjust ydot0 (x0 held fixed) until the orbit is symmetric
for k = 1:30
    [~, Xh, Phi] = halfPeriod([x0 0 0 yd], mu);
    if abs(Xh(3)) < 1e-12
        return
    end
    xdd = rhs(0, Xh, mu);  xdd = xdd(3);
    dR  = Phi(3,4) - xdd/Xh(4) * Phi(2,4);
    yd  = yd - Xh(3)/dR;
end
end

function cut = findCut(X, dir, mu, nCut, tMax, tol)
cut = [NaN NaN];
opts  = odeset(tol, 'Events', @(t,s) stopEvents(t,s,mu));
f     = @(t,s) rhs(t,s,mu);
elapsed = 0;
count   = 0;

while elapsed < tMax
    [~, ~, te, Xe, ie] = ode45(f, [0, dir*(tMax-elapsed)], X, opts);
    if isempty(te) || ie(end) ~= 1
        return
    end
    elapsed = elapsed + abs(te(end));
    Xc = Xe(end,:).';

    if Xc(1) < -mu && Xc(4) < 0
        count = count + 1;
        if count == nCut
            cut = [Xc(1), Xc(3)];
            return
        end
    end

    % take a tiny step so the next y = 0 crossing isn't detected right away
    h = 1e-4;
    [~, Y] = ode45(f, [0, dir*h], Xc, tol);
    X = Y(end,:).';
    elapsed = elapsed + h;
end
end

function [value, isterminal, direction] = stopEvents(~, s, mu)
x = s(1);  y = s(2);
r1 = hypot(x+mu, y);
r2 = hypot(x-1+mu, y);
value      = [y;  r1 - 6378/384400;  r2 - 1740/384400;  4 - hypot(x,y)];
isterminal = [1; 1; 1; 1];
direction  = [0; 0; 0; 0];
end