%% noisy_observer_sim.m  --  observer with realistic imperfections (EEE 4525)
% Needs these variables in the workspace (from your design script):
%   A (4x4), B (4x1), C (2x4), Ka (1x5 pole-placement gain), L (4x2 observer gain)
% Nonlinear plant parameters (same as the report):
mb=1.0; mw=0.1; r=0.04; l=0.10; Ib=0.003542; Iw=0.00008; g=9.81;
M0 = mb + 2*mw + 2*Iw/r^2;  J = Ib + mb*l^2;

% ---- settings you can change ----
sigx   = 0.5e-3;          % encoder noise on x      [m]
sigth  = 0.1*pi/180;      % IMU noise on theta      [rad]
dist   = 0.03;            % torque disturbance      [N*m]
distT  = 3.0;             % disturbance start       [s]
distLen= 0.05;            % disturbance duration    [s]
umax   = 0.5;             % torque limit            [N*m]
fs = 240; dt = 1/fs; T = 6; n = round(T*fs); sub = 4; xref = 0.2;
rng(1);                   % repeatable noise

den = @(th) M0*J - (mb*l*cos(th))^2;
xdd  = @(th,thd,tau) (J*(2*tau/r + mb*l*sin(th)*thd^2) - mb*l*cos(th)*(-2*tau + mb*g*l*sin(th))) / den(th);
thdd = @(th,thd,tau) (-mb*l*cos(th)*(2*tau/r + mb*l*sin(th)*thd^2) + M0*(-2*tau + mb*g*l*sin(th))) / den(th);
f = @(z,u) [z(2); xdd(z(3),z(4),u); z(4); thdd(z(3),z(4),u)];

z = [0;0;0.05;0];  zh = zeros(4,1);  xi = 0;
t = (0:n-1)'*dt;  Z = zeros(n,4);  Zh = zeros(n,4);  U = zeros(n,1);
for k = 1:n
    y  = [z(1); z(3)] + [sigx; sigth].*randn(2,1);            % noisy measurement
    u  = min(max(-(Ka(1:4)*zh + Ka(5)*xi), -umax), umax);
    Z(k,:) = z';  Zh(k,:) = zh';  U(k) = u;
    zh = zh + dt*(A*zh + B*u + L*(y - C*zh));                  % observer (forward Euler, 240 Hz)
    xi = xi + dt*(xref - y(1));
    ud = u + dist*(t(k) >= distT && t(k) < distT+distLen);     % disturbance acts on the plant only
    h = dt/sub;
    for s = 1:sub                                              % RK4 plant
        k1=f(z,ud); k2=f(z+h/2*k1,ud); k3=f(z+h/2*k2,ud); k4=f(z+h*k3,ud);
        z = z + h/6*(k1+2*k2+2*k3+k4);
    end
end

%% plot: true vs estimated
lab = {'x [m]','xdot [m/s]','\theta [rad]','\thetadot [rad/s]'};
figure; for i = 1:4
    subplot(2,2,i); plot(t,Z(:,i),'b-',t,Zh(:,i),'r--'); grid on; xlabel('t [s]'); ylabel(lab{i}); xlim([0 6]);
end
legend('true','estimated','Location','northeast');

%% numbers for the report (t > 1 s)
late = t > 1;  e = Z - Zh;
fprintf('RMS estimation error (t>1 s): x %.2e m, xdot %.2e m/s, theta %.2e rad, thetadot %.2e rad/s\n', sqrt(mean(e(late,:).^2)));
fprintf('peak |theta| %.1f deg, peak |tau| %.3f N*m, final x %.4f m\n', max(abs(Z(:,3)))*180/pi, max(abs(U)), Z(end,1));
