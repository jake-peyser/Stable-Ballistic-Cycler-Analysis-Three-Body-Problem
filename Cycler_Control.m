clear; clc;
set(findall(0,'Type','figure'),'DeleteFcn','');   % Drop stale close callbacks from previous runs
close all;
delete(timerfind('Tag','cyclerMovie'));   % Clean up movie timers from previous runs

% Initial Orbit (circular-ish about first primary)
mu1 = 0.001;     % Mass Ratio (same system as the cycler)
r0 = 0.25;        % Orbit radius about first primary
orbitDir = 1;    % +1 prograde, -1 retrograde
x01 = -mu1 - r0; % y0=0, left of first primary

% Second Cycler
mu2 = 0.001;                  % Mass Ratio
x02 = -0.647047499999966;     % y0=0
C2 = 3.031605708907296;       % Jacobi Constant
t2 = 14.774502790974823;      % Cycler Period

% Other Parameters
Ttrans = 0.55;        % Transition Time
Tsim = 50;         % Total Simulation Time
omega = 1;         % Angular velocity of the rotating frame

% Disturbance and Control
Kp = 30;
Kd = 20;
usat = 100;         % Control saturation limit on ||u||
Dx = @(t) 0.05*sin(0.1*t) + 0.0001*cos(5*t);
Dy = @(t) 0.01*cos(0.2*t) + 0.00005*sin(4*t);
cancelDisturbance = false;

% Solver
solverTol = 1e-13;    % RelTol/AbsTol for the controlled simulation

% Animation
ptsPerTime = 200;     % Post-processing points per unit time (trajectory resolution)
nPts = ceil(ptsPerTime*Tsim) + 1;   % Number of post-processing time points
frameStep = 5;        % Draw every frameStep-th point in the movie
saveMovie = false;    % Write movie to cyclerTransfer.mp4

% Auxiliary Functions
r1 = @(x,y,mu) sqrt((x+mu).^2 + y.^2);
r2 = @(x,y,mu) sqrt((x+mu-1).^2 + y.^2);
U = @(x,y,mu) -0.5*omega^2*(x.^2 + y.^2) ...
    - (1-mu)./r1(x,y,mu) - mu./r2(x,y,mu);

% Initialization
wOrb = orbitDir*sqrt((1-mu1)/r0^3) - omega;   % Angular rate of circular orbit (rotating frame)
ydot01 = -r0*wOrb;
ydot02 = -sqrt(-2*U(x02,0,mu2) - C2);
s01 = [x01; 0; 0; ydot01];
s02 = [x02; 0; 0; ydot02];

% Reference Cyclers (functions of their own parametric time tau)
refOpts = odeset('RelTol',1e-12,'AbsTol',1e-12);
cyc2 = ode113(@(tau,s) [s(3:4); CR3BPaccel(s,mu2,omega)], ...
    [0 t2+(Tsim-Ttrans)+1], s02, refOpts);   % margin past one period for the aux clock
opts = odeset('RelTol',solverTol,'AbsTol',solverTol);

% Phase 1: Track First Cycler (reference clock = master clock)
ref1 = @(t) circleRef(t,-mu1,r0,wOrb);
fcn1 = @(t,s) controlledEOM(t,s,ref1,mu1,omega,Kp,Kd,usat,Dx,Dy,cancelDisturbance);
sol1 = ode113(fcn1,[0 Ttrans],s01,opts);
sSwitch = sol1.y(:,end);

% Transition: Closest Point on Second Cycler
tauGrid = linspace(0,t2,5000);
pGrid = deval(cyc2,tauGrid,1:2);
[~,k] = min(vecnorm(pGrid - sSwitch(1:2)));
dist = @(tau) norm(deval(cyc2,tau,1:2) - sSwitch(1:2));
tauStar = fminbnd(dist,tauGrid(max(k-1,1)),tauGrid(min(k+1,end)), ...
    optimset('TolX',1e-12));
pStar = deval(cyc2,tauStar,1:2);

% Phase 2: Track Second Cycler (auxiliary clock synced to cycler 2)
tau = @(t) tauStar + (t - Ttrans);
ref2 = @(t) deval(cyc2,tau(t));
fcn2 = @(t,s) controlledEOM(t,s,ref2,mu2,omega,Kp,Kd,usat,Dx,Dy,cancelDisturbance);
sol2 = ode113(fcn2,[Ttrans Tsim],sSwitch,opts);

% Extract States on Master Time Grid
t = linspace(0,Tsim,nPts);
in1 = t <= Ttrans;
s = zeros(4,nPts);
s(:,in1) = deval(sol1,t(in1));
s(:,~in1) = deval(sol2,t(~in1));
sD = zeros(4,nPts);
u = zeros(2,nPts);
D = zeros(2,nPts);
for k = 1:nPts
    if in1(k)
        sD(:,k) = ref1(t(k));
        [~,u(:,k),D(:,k)] = fcn1(t(k),s(:,k));
    else
        sD(:,k) = ref2(t(k));
        [~,u(:,k),D(:,k)] = fcn2(t(k),s(:,k));
    end
end

% Tracking Error Magnitude
errorMagnitude = vecnorm(s(1:2,:) - sD(1:2,:));

% Plot 1: Cyclers + Particle Movie (Rotating Frame)
thc = linspace(0,2*pi,1000);
c1 = [-mu1 + r0*cos(thc); r0*sin(thc)];
c2 = deval(cyc2,linspace(0,t2,ceil(ptsPerTime*t2)*5),1:2);
figure;
plot(c1(1,:),c1(2,:),'b--','LineWidth',1.2); hold on;
plot(c2(1,:),c2(2,:),'r--','LineWidth',1.2);
plot([-mu1 1-mu1],[0 0],'bo','MarkerFaceColor','b','MarkerSize',5);
plot([-mu2 1-mu2],[0 0],'ro','MarkerFaceColor','r','MarkerSize',5);
plot(sSwitch(1),sSwitch(2),'kx','MarkerSize',8,'LineWidth',1.5);
plot(pStar(1),pStar(2),'ks','MarkerSize',7,'LineWidth',1);
trail = plot(nan,nan,'k','LineWidth',1.5);
target = plot(nan,nan,'o','Color',[0.5 0.5 0.5],'MarkerSize',7,'LineWidth',1.5);
particle = plot(nan,nan,'ko','MarkerFaceColor','k','MarkerSize',6);
axis equal; grid on;
allX = [c1(1,:) c2(1,:) s(1,:) -mu1 1-mu1];
allY = [c1(2,:) c2(2,:) s(2,:)];
pad = 0.1;
axis([min(allX)-pad max(allX)+pad min(allY)-pad max(allY)+pad]);
xlabel('x'); ylabel('y');
legend('Initial Orbit','Cycler 2','Primaries (\mu_1)','Primaries (\mu_2)', ...
    'Switch Position','Closest Point on Cycler 2','Particle Path', ...
    'Reference Point','Particle','Location','bestoutside','AutoUpdate','off');
set(gca,'OuterPosition',[0 0.08 1 0.92]);   % Leave room for movie controls
fig = gcf;

% Movie Data
anim.frames = unique([1:frameStep:nPts nPts]);
anim.t = t; anim.s = s; anim.sD = sD; anim.in1 = in1;
anim.trail = trail; anim.particle = particle; anim.target = target;

% Save Movie (rendered once, before interactive playback)
if saveMovie
    vw = VideoWriter('cyclerTransfer.mp4','MPEG-4');
    vw.FrameRate = 30;
    open(vw);
    for i = 1:numel(anim.frames)
        drawFrame(anim,i);
        drawnow;
        writeVideo(vw,getframe(fig));
    end
    close(vw);
end

% Movie Controls (Play/Pause, Replay, Reset, Time Slider)
anim.playBtn = uicontrol(fig,'Style','pushbutton','String','Play', ...
    'Units','normalized','Position',[0.02 0.01 0.10 0.05], ...
    'Callback',@(~,~) togglePlay(fig));
uicontrol(fig,'Style','pushbutton','String','Replay', ...
    'Units','normalized','Position',[0.13 0.01 0.10 0.05], ...
    'Callback',@(~,~) replayMovie(fig));
uicontrol(fig,'Style','pushbutton','String','Reset', ...
    'Units','normalized','Position',[0.24 0.01 0.10 0.05], ...
    'Callback',@(~,~) resetMovie(fig));
nFrames = numel(anim.frames);
anim.slider = uicontrol(fig,'Style','slider','Min',1,'Max',nFrames, ...
    'Value',1,'SliderStep',[1 10]/(nFrames-1), ...
    'Units','normalized','Position',[0.36 0.015 0.60 0.04], ...
    'Callback',@(src,~) scrubMovie(fig,src));
anim.timer = timer('Tag','cyclerMovie','ExecutionMode','fixedRate', ...
    'Period',0.033,'BusyMode','drop', ...
    'TimerFcn',@(~,~) stepMovie(fig));
anim.frame = 1;
setappdata(fig,'anim',anim);
set(fig,'DeleteFcn',@(~,~) delete(timerfind('Tag','cyclerMovie')));
drawFrame(anim,1);

% Plot 2: Control Input and Disturbance vs Master Time
fig2 = figure;
ax1 = subplot(2,1,1,'Parent',fig2);
plot(ax1,t,u(1,:),'LineWidth',1.5); hold(ax1,'on');
plot(ax1,t,u(2,:),'LineWidth',1.5);
plot(ax1,t,vecnorm(u),'k','LineWidth',1);
yline(ax1,usat,'r:','u_{sat}','LineWidth',1.2);
xline(ax1,Ttrans,'k--','T_{trans}');
grid(ax1,'on');
ylabel(ax1,'Control Acceleration');
title(ax1,'Control Input');
legend(ax1,'u_x','u_y','||u||','Location','best');
ax2 = subplot(2,1,2,'Parent',fig2);
plot(ax2,t,D(1,:),'LineWidth',1.5); hold(ax2,'on');
plot(ax2,t,D(2,:),'LineWidth',1.5);
xline(ax2,Ttrans,'k--','T_{trans}');
grid(ax2,'on');
xlabel(ax2,'Time');
ylabel(ax2,'Disturbance Acceleration');
title(ax2,'Disturbance Components');
legend(ax2,'D_x(t)','D_y(t)','Location','best');
linkaxes([ax1 ax2],'x');
xlim(ax1,[0 Tsim]);

togglePlay(fig);   % Autoplay (started after all figures are built)

% Results
fprintf('ydot01 = %.6f\n',ydot01);
fprintf('ydot02 = %.6f\n',ydot02);
fprintf('Switch: tau* = %.6f on cycler 2, distance = %.6e\n', ...
    tauStar,norm(pStar - sSwitch(1:2)));
fprintf('Maximum tracking error (initial orbit): %.6e\n',max(errorMagnitude(in1)));
fprintf('Maximum tracking error (cycler 2): %.6e\n',max(errorMagnitude(~in1)));
fprintf('Final tracking error: %.6e\n',errorMagnitude(end));
fprintf('Time at saturation: %.1f%%\n', ...
    100*mean(vecnorm(u) >= usat*(1-1e-9)));
fprintf('Final Jacobi deviation from C2: %.6e\n', ...
    abs(-2*U(s(1,end),s(2,end),mu2) - s(3,end)^2 - s(4,end)^2 - C2));

% Movie: Draw Frame i
function drawFrame(anim,i)
    k = anim.frames(i);
    set(anim.trail,'XData',anim.s(1,1:k),'YData',anim.s(2,1:k));
    set(anim.particle,'XData',anim.s(1,k),'YData',anim.s(2,k));
    set(anim.target,'XData',anim.sD(1,k),'YData',anim.sD(2,k));
    if anim.in1(k), phase = 'Initial Orbit'; else, phase = 'Cycler 2'; end
    title(anim.trail.Parent, ...
        sprintf('Trajectory in Rotating Frame   t = %.2f   (%s)',anim.t(k),phase));
    if isfield(anim,'slider'), anim.slider.Value = i; end
end

% Movie: Advance One Frame (timer callback)
function stepMovie(fig)
    if ~isgraphics(fig), return; end
    anim = getappdata(fig,'anim');
    drawFrame(anim,anim.frame);
    drawnow limitrate;
    if anim.frame >= numel(anim.frames)
        stop(anim.timer);
        anim.playBtn.String = 'Play';
    else
        anim.frame = anim.frame + 1;
    end
    setappdata(fig,'anim',anim);
end

% Movie: Play/Pause
function togglePlay(fig)
    anim = getappdata(fig,'anim');
    if strcmp(anim.timer.Running,'on')
        stop(anim.timer);
        anim.playBtn.String = 'Play';
    else
        if anim.frame >= numel(anim.frames), anim.frame = 1; end
        anim.playBtn.String = 'Pause';
        setappdata(fig,'anim',anim);
        start(anim.timer);
    end
end

% Movie: Replay From Start
function replayMovie(fig)
    anim = getappdata(fig,'anim');
    stop(anim.timer);
    anim.frame = 1;
    anim.playBtn.String = 'Pause';
    setappdata(fig,'anim',anim);
    start(anim.timer);
end

% Movie: Reset to First Frame (paused)
function resetMovie(fig)
    anim = getappdata(fig,'anim');
    stop(anim.timer);
    anim.frame = 1;
    drawFrame(anim,1);
    anim.playBtn.String = 'Play';
    setappdata(fig,'anim',anim);
end

% Movie: Scrub With Slider (pauses playback)
function scrubMovie(fig,src)
    anim = getappdata(fig,'anim');
    stop(anim.timer);
    anim.frame = round(src.Value);
    drawFrame(anim,anim.frame);
    anim.playBtn.String = 'Play';
    setappdata(fig,'anim',anim);
end

% Controlled Equations of Motion
function [ds,u,D] = controlledEOM(t,s,ref,mu,omega,Kp,Kd,usat,Dx,Dy,cancelDisturbance)
    % Reference State (cycler evaluated on its own clock)
    [sD,dsD] = ref(t);
    % Ideal Acceleration
    aD = dsD(3:4);
    % Position and Velocity Errors
    e = s(1:2)-sD(1:2);
    edot = s(3:4)-sD(3:4);
    % Disturbance
    D = [Dx(t); Dy(t)];
    if cancelDisturbance
        D = zeros(2,1);
    end
    % Natural (Gravitational) Acceleration of the Particle
    aG = CR3BPaccel(s,mu,omega);
    % Control Input (commanded)
    u = aD-aG-Kd*edot-Kp*e;
    % Control Saturation (limit ||u||, keep direction)
    uMag = norm(u);
    if uMag > usat
        u = u*(usat/uMag);
    end
    % Controlled Acceleration
    a = aG+u+D;
    ds = [s(3:4);
          a];
end

% Reference Circle (center xc, radius r0, angular rate w, starts left of center)
function [sD,dsD] = circleRef(t,xc,r0,w)
    th = pi + w*t;
    sD = [xc + r0*cos(th);
          r0*sin(th);
          -r0*w*sin(th);
          r0*w*cos(th)];
    dsD = [sD(3:4);
           -r0*w^2*cos(th);
           -r0*w^2*sin(th)];
end

% CR3BP Acceleration
function a = CR3BPaccel(s,mu,omega)
    x = s(1);
    y = s(2);
    xdot = s(3);
    ydot = s(4);
    r1 = sqrt((x+mu)^2+y^2);
    r2 = sqrt((x+mu-1)^2+y^2);
    xddot = omega^2*x + 2*omega*ydot ...
        -(1-mu)*(x+mu)/r1^3 ...
        -mu*(x+mu-1)/r2^3;
    yddot = omega^2*y - 2*omega*xdot ...
        -(1-mu)*y/r1^3 ...
        -mu*y/r2^3;
    a = [xddot; yddot];
end