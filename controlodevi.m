clear; clc;
%% Parametreler (URDF)
mb=1.0; mw=0.1; r=0.04; l=0.10; Ib=0.003542; Iw=0.00008; g=9.81;
M0 = mb + 2*mw + 2*Iw/r^2;
J  = Ib + mb*l^2;
Delta = M0*J - (mb*l)^2;

%% 1) Lagrangian'dan Euler-Lagrange denklemlerini otomatik türet
syms x xd th thd xdd thdd tau real
L  = 0.5*M0*xd^2 + mb*l*cos(th)*xd*thd + 0.5*J*thd^2 - mb*g*l*cos(th);
Qx = 2*tau/r;  Qth = -2*tau;
dt  = @(f) jacobian(f,[x xd th thd])*[xd; xdd; thd; thdd];
eq1 = dt(diff(L,xd))  - diff(L,x)  - Qx;
eq2 = dt(diff(L,thd)) - diff(L,th) - Qth;
sol = solve([eq1==0, eq2==0],[xdd thdd]);
f   = [xd; sol.xdd; thd; sol.thdd];          % nonlineer durum türevi

%% 2) Linearizasyon ve belgenizdeki A, B ile karşılaştırma
p0 = [x xd th thd tau];  v0 = [0 0 0 0 0];
A = double(subs(jacobian(f,[x xd th thd]),p0,v0));
B = double(subs(jacobian(f,tau),p0,v0));
C = [1 0 0 0; 0 0 1 0];  D = zeros(2,1);

A_el = [0 1 0 0; 0 0 -mb^2*g*l^2/Delta 0; 0 0 0 1; 0 0 M0*mb*g*l/Delta 0];
B_el = [0; 2*(J/r+mb*l)/Delta; 0; -2*(M0+mb*l/r)/Delta];
fprintf('||A - A_el|| = %.2e,  ||B - B_el|| = %.2e\n', norm(A-A_el), norm(B-B_el));
disp('A ='); disp(A); disp('B ='); disp(B);
disp('Açık çevrim kutupları:'); disp(eig(A).');

%% 3) Controllability / observability
fprintf('rank(ctrb) = %d,  rank(obsv) = %d\n', rank(ctrb(A,B)), rank(obsv(A,C)));

%% 4) Enerji korunumu (tau = 0): Euler-Lagrange sol tarafının doğruluk testi
fnl = matlabFunction(f,'Vars',{[x;xd;th;thd],tau});
opt = odeset('RelTol',1e-10,'AbsTol',1e-12);
[~,S] = ode45(@(t,s) fnl(s,0),[0 0.3],[0;0;0.2;0],opt);
T = 0.5*M0*S(:,2).^2 + mb*l*cos(S(:,3)).*S(:,2).*S(:,4) + 0.5*J*S(:,4).^2;
V = mb*g*l*cos(S(:,3));
fprintf('Maks. enerji sapması = %.2e (küçük olmalı)\n', max(abs((T+V)-(T(1)+V(1)))));

%% 5) Lineer model, küçük açıda nonlineer ile uyuşuyor mu?
tt = linspace(0,0.15,50);  s0 = [0;0;0.005;0];
[~,Sn] = ode45(@(t,s) fnl(s,0),tt,s0,opt);
[~,Sl] = ode45(@(t,s) A*s,tt,s0,opt);
fprintf('Maks. theta farkı (lineer-nonlineer) = %.2e rad\n', max(abs(Sn(:,3)-Sl(:,3))));
%% 6) Pole placement + integral aksiyon
Cx = [1 0 0 0];
Aa = [A zeros(4,1); -Cx 0];
Ba = [B; 0];
fprintf('rank ctrb(Aa,Ba) = %d (5 olmalı)\n', rank(ctrb(Aa,Ba)));

% >>> SİZİN KARARINIZ: hedef kutuplar
wn = 3; zeta = 0.8;
p_dom = -zeta*wn + [1 -1]*1j*wn*sqrt(1-zeta^2);
poles = [p_dom, -10, -12, -15];
Ka = place(Aa, Ba, poles);
K = Ka(1:4);  Ki = Ka(5);
disp('K ='); disp(K); disp('Ki ='); disp(Ki);
disp('Kapalı çevrim kutupları:'); disp(eig(Aa-Ba*Ka).');

%% 7) Nonlineer model üzerinde simülasyon (tork doyumlu)
xref = 0.2;      % m (referans)
umax = 0.5;      % N*m (kendi motor sınırınızı seçin)
ctrl = @(z) max(min(-Ka*z, umax), -umax);
dyn  = @(t,z) [fnl(z(1:4), ctrl(z)); xref - z(1)];
[t,Z] = ode45(dyn,[0 6],zeros(5,1));
u = arrayfun(@(k) ctrl(Z(k,:).'), 1:numel(t));

figure;
subplot(3,1,1); plot(t,Z(:,1)); yline(xref,'--'); ylabel('x [m]'); grid on
subplot(3,1,2); plot(t,Z(:,3)*180/pi); ylabel('\theta [deg]'); grid on
subplot(3,1,3); plot(t,u); ylabel('\tau [N·m]'); xlabel('t [s]'); grid on
%% 8) Tam mertebe observer + durum geri beslemesi
C = [1 0 0 0; 0 0 1 0];
obs_poles = [-30 -35 -40 -45];          % >>> SİZİN KARARINIZ
L = place(A', C', obs_poles)';
disp('L ='); disp(L);

% s = [x xd th thd | xi | xh(1:4)]  (xh: tahmin edilen durum)
ctrl2 = @(xh,xi) max(min(-K*xh - Ki*xi, umax), -umax);
dyn2 = @(t,s) [ fnl(s(1:4), ctrl2(s(6:9), s(5)));
                xref - s(1);
                A*s(6:9) + B*ctrl2(s(6:9), s(5)) + L*(C*s(1:4) - C*s(6:9)) ];

s0 = [0;0;0.05;0; 0; 0;0;0;0];          % gerçek theta0 = 0.05 rad, tahmin 0
[t2,S2] = ode45(dyn2,[0 6],s0);

figure;
names = {'x [m]','xdot [m/s]','\theta [rad]','\thetadot [rad/s]'};
for k = 1:4
    subplot(2,2,k); plot(t2,S2(:,k)); hold on; plot(t2,S2(:,5+k),'--');
    ylabel(names{k}); xlabel('t [s]'); grid on;
end
legend('gerçek','tahmin');
%% 9) LQR (integral aksiyonlu genişletilmiş sistem)
% Bryson kuralı: Q_ii = 1/(kabul edilebilir maks. değer)^2, R = 1/(maks. tork)^2
xm=0.2; xdm=0.5; thm=10*pi/180; thdm=2; xim=0.1; taum=0.05;   % >>> SİZİN KARARINIZ
Q = diag([1/xm^2, 1/xdm^2, 1/thm^2, 1/thdm^2, 1/xim^2]);
R = 1/taum^2;
[Kl,S,pl] = lqr(Aa,Ba,Q,R);
fprintf('ARE kalıntısı = %.2e\n', norm(Aa'*S + S*Aa - S*Ba*(R\Ba')*S + Q));
disp('Kl ='); disp(Kl);
disp('LQR kapalı çevrim kutupları:'); disp(pl.');

%% 10) Karşılaştırma (tam durum geri besleme, nonlineer plant, aynı başlangıç)
sat = @(u) max(min(u,umax),-umax);
sim_fs = @(Kf) ode45(@(t,z) [fnl(z(1:4), sat(-Kf*z)); xref - z(1)], [0 6], [0;0;0.05;0;0]);
[tp,Zp] = sim_fs(Ka);
[tl,Zl] = sim_fs(Kl);

names = {'Pole placement','LQR'}; T = {tp,tl}; Zs = {Zp,Zl}; Ks = {Ka,Kl};
fprintf('\n%-16s %8s %10s %12s %10s %12s\n','Tasarım','ts [s]','Aşım [%]','max|theta|[deg]','max|tau|','∫tau^2 dt');
for i = 1:2
    t = T{i}; Z = Zs{i}; u = sat(-(Ks{i}*Z.').');
    idx = find(abs(Z(:,1)-xref) > 0.02*xref, 1, 'last');  ts = t(min(idx+1,numel(t)));
    os  = (max(Z(:,1))-xref)/xref*100;
    fprintf('%-16s %8.2f %10.2f %12.2f %10.4f %12.2e\n', names{i}, ts, os, ...
        max(abs(Z(:,3)))*180/pi, max(abs(u)), trapz(t,u.^2));
end

figure;
subplot(3,1,1); plot(tp,Zp(:,1),tl,Zl(:,1)); yline(xref,'--'); ylabel('x [m]'); grid on; legend(names)
subplot(3,1,2); plot(tp,Zp(:,3)*180/pi,tl,Zl(:,3)*180/pi); ylabel('\theta [deg]'); grid on
subplot(3,1,3); plot(tp,sat(-(Ka*Zp.').'),tl,sat(-(Kl*Zl.').')); ylabel('\tau [N·m]'); xlabel('t [s]'); grid on
%% 11) x ağırlığını tarayıp ts'i pole placement'a yaklaştır
for xm = [0.2 0.1 0.06 0.04]
    Qs = diag([1/xm^2, 1/xdm^2, 1/thm^2, 1/thdm^2, 1/xim^2]);
    Ks = lqr(Aa,Ba,Qs,R);
    [t,Z] = sim_fs(Ks);  u = sat(-(Ks*Z.').');
    idx = find(abs(Z(:,1)-xref) > 0.02*xref, 1, 'last');
    fprintf('xm=%.2f  ts=%.2f s  max|theta|=%.2f deg  max|tau|=%.4f  int tau^2=%.2e\n', ...
        xm, t(min(idx+1,numel(t))), max(abs(Z(:,3)))*180/pi, max(abs(u)), trapz(t,u.^2));
end
%% 11b) Integral ağırlığını tara (başlangıç sıfır: sadece referans adımı)
xm = 0.2;                                   % önceki döngü xm'i 0.04'te bırakmıştı, sıfırla
sim0 = @(Kf) ode45(@(t,z) [fnl(z(1:4), sat(-Kf*z)); xref - z(1)], [0 6], zeros(5,1));

[t,Z] = sim0(Ka);  u = sat(-(Ka*Z.').');
idx = find(abs(Z(:,1)-xref) > 0.02*xref, 1, 'last');
fprintf('PolePlace      ts=%.2f s  max|theta|=%.2f deg  max|tau|=%.4f  int tau^2=%.2e\n', ...
    t(min(idx+1,numel(t))), max(abs(Z(:,3)))*180/pi, max(abs(u)), trapz(t,u.^2));

for xim_s = [0.1 0.05 0.03 0.02]
    Qs = diag([1/xm^2, 1/xdm^2, 1/thm^2, 1/thdm^2, 1/xim_s^2]);
    Ks = lqr(Aa,Ba,Qs,R);
    [t,Z] = sim0(Ks);  u = sat(-(Ks*Z.').');
    idx = find(abs(Z(:,1)-xref) > 0.02*xref, 1, 'last');
    fprintf('LQR xim=%.3f  ts=%.2f s  max|theta|=%.2f deg  max|tau|=%.4f  int tau^2=%.2e\n', ...
        xim_s, t(min(idx+1,numel(t))), max(abs(Z(:,3)))*180/pi, max(abs(u)), trapz(t,u.^2));
end
%% 11c) ts - enerji takas grafiği
xims = [0.1 0.05 0.03 0.02 0.015 0.01 0.007];
res = zeros(numel(xims),4);
for i = 1:numel(xims)
    Qs = diag([1/xm^2, 1/xdm^2, 1/thm^2, 1/thdm^2, 1/xims(i)^2]);
    Ks = lqr(Aa,Ba,Qs,R);
    [t,Z] = sim0(Ks);  u = sat(-(Ks*Z.').');
    idx = find(abs(Z(:,1)-xref) > 0.02*xref, 1, 'last');
    res(i,:) = [t(min(idx+1,numel(t))), max(abs(Z(:,3)))*180/pi, max(abs(u)), trapz(t,u.^2)];
end
disp(array2table([xims.' res],'VariableNames',{'xim','ts','max_theta_deg','max_tau','int_tau2'}))

[t,Z] = sim0(Ka);  u = sat(-(Ka*Z.').');
idx = find(abs(Z(:,1)-xref) > 0.02*xref, 1, 'last');
pp = [t(min(idx+1,numel(t))), max(abs(Z(:,3)))*180/pi, max(abs(u)), trapz(t,u.^2)];

figure; plot(res(:,1),res(:,4),'o-'); hold on; plot(pp(1),pp(4),'rs','MarkerFaceColor','r');
xlabel('t_s [s]'); ylabel('\int\tau^2 dt'); grid on
legend('LQR (x_{im} taraması)','Pole placement')
%% 12-14) MATLAB vs PyBullet, PP vs LQR, maliyet karşılaştırması
% --- ortak tanımlar ---
sat1 = @(u) max(min(u,umax),-umax);
o    = odeset('RelTol',1e-8,'AbsTol',1e-10);
s0   = [0;0;0.05;0;0;zeros(4,1)];                 % [x xd th thd xi xh(4)]
ts_f = @(t,x) t(min(find(abs(x-0.2)>0.004,1,'last')+1,numel(t)));

% --- PyBullet loglarını yükle ---
[f1,p1] = uigetfile('pybullet_log.csv','Pole placement logunu seçin');
Dp = readmatrix(fullfile(p1,f1),'NumHeaderLines',1);
[f2,p2] = uigetfile('pybullet_log_lqr.csv','LQR logunu seçin');
Dl = readmatrix(fullfile(p2,f2),'NumHeaderLines',1);
Dp = Dp(Dp(:,1)<=6,:);  Dl = Dl(Dl(:,1)<=6,:);

% --- LQR kazancı ---
Qs  = diag([1/0.2^2, 1/xdm^2, 1/thm^2, 1/thdm^2, 1/0.02^2]);
Kl2 = lqr(Aa,Ba,Qs,R);
disp('Kl2 ='); disp(Kl2)

% --- MATLAB nonlineer simülasyonları (aynı senaryo) ---
sim_case = @(Kc) simcase(Kc,A,B,L,C,fnl,sat1,s0,o);

[tm,Sm,um] = simcase(Ka,A,B,L,C,fnl,sat1,s0,o);    % pole placement
[tl,Sl,ul] = simcase(Kl2,A,B,L,C,fnl,sat1,s0,o);   % LQR
%% 15) Tutarlı J (Qs ve Kl2 ile) + gözlemci geçişi hariç metrikler
z0 = [0;0;0.05;0;0];
Kc_list = {Ka, Kl2};  nms = {'Pole placement','LQR (Kl2)'};
for i = 1:2
    Kc = Kc_list{i};  Acl = Aa - Ba*Kc;
    P = lyap(Acl', Qs + Kc'*R*Kc);
    fprintf('%-15s J = %.4e\n', nms{i}, z0'*P*z0);
end

rep2 = @(name,t,th,u) fprintf('%-14s (t>=0.5 s) max|theta|=%.2f deg, max|tau|=%.4f, int tau^2=%.2e\n', ...
    name, max(abs(th(t>=0.5)))*180/pi, max(abs(u(t>=0.5))), trapz(t(t>=0.5), u(t>=0.5).^2));
rep2('PP  MATLAB',   tm,Sm(:,3),um(:));
rep2('PP  PyBullet', Dp(:,1),Dp(:,4),Dp(:,5));
rep2('LQR MATLAB',   tl,Sl(:,3),ul(:));
rep2('LQR PyBullet', Dl(:,1),Dl(:,4),Dl(:,5));

% --- Şekil 21: LQR için MATLAB vs PyBullet ---
figure(21);
subplot(3,1,1); plot(tl,Sl(:,1),Dl(:,1),Dl(:,2),'--'); yline(0.2,':'); ylabel('x [m]'); grid on; legend('MATLAB (LQR)','PyBullet (LQR)')
subplot(3,1,2); plot(tl,Sl(:,3)*180/pi,Dl(:,1),Dl(:,4)*180/pi,'--'); ylabel('\theta [deg]'); grid on
subplot(3,1,3); plot(tl,ul,Dl(:,1),Dl(:,5),'--'); ylabel('\tau [N·m]'); xlabel('t [s]'); grid on

% --- Şekil 22: PyBullet'te PP vs LQR ---
figure(22);
subplot(3,1,1); plot(Dp(:,1),Dp(:,2),Dl(:,1),Dl(:,2)); yline(0.2,':'); ylabel('x [m]'); grid on; legend('Pole placement','LQR')
subplot(3,1,2); plot(Dp(:,1),Dp(:,4)*180/pi,Dl(:,1),Dl(:,4)*180/pi); ylabel('\theta [deg]'); grid on
subplot(3,1,3); plot(Dp(:,1),Dp(:,5),Dl(:,1),Dl(:,5)); ylabel('\tau [N·m]'); xlabel('t [s]'); grid on

% --- Şekil 23: PP için MATLAB vs PyBullet ---
figure(23);
subplot(3,1,1); plot(tm,Sm(:,1),Dp(:,1),Dp(:,2),'--'); yline(0.2,':'); ylabel('x [m]'); grid on; legend('MATLAB (PP)','PyBullet (PP)')
subplot(3,1,2); plot(tm,Sm(:,3)*180/pi,Dp(:,1),Dp(:,4)*180/pi,'--'); ylabel('\theta [deg]'); grid on
subplot(3,1,3); plot(tm,um,Dp(:,1),Dp(:,5),'--'); ylabel('\tau [N·m]'); xlabel('t [s]'); grid on

% --- Özet tablo ---
rep = @(name,t,x,th,u) fprintf('%-14s ts=%.2f s, max|theta|=%.2f deg, max|tau|=%.4f, int tau^2=%.2e, x_son=%.4f\n', ...
    name, ts_f(t,x), max(abs(th))*180/pi, max(abs(u)), trapz(t,u.^2), x(end));
rep('PP  MATLAB',   tm,Sm(:,1),Sm(:,3),um(:));
rep('PP  PyBullet', Dp(:,1),Dp(:,2),Dp(:,4),Dp(:,5));
rep('LQR MATLAB',   tl,Sl(:,1),Sl(:,3),ul(:));
rep('LQR PyBullet', Dl(:,1),Dl(:,2),Dl(:,4),Dl(:,5));

% --- Aynı maliyetle karşılaştırma ---
Q0 = diag([1/0.2^2, 1/xdm^2, 1/thm^2, 1/thdm^2, 1/0.1^2]);
z0 = [0;0;0.05;0;0];
Kc_list = {Ka, Kl};  nms = {'Pole placement','LQR (Kl)'};
for i = 1:2
    Kc = Kc_list{i};  Acl = Aa - Ba*Kc;
    P = lyap(Acl', Q0 + Kc'*R*Kc);
    fprintf('%-15s J = %.4e\n', nms{i}, z0'*P*z0);
end

%% yerel fonksiyon (dosyanın EN SONUNDA olmalı)
function [t,S,u] = simcase(Kc,A,B,L,C,fnl,sat1,s0,o)
    ctrl = @(s) sat1(-Kc(1:4)*s(6:9) - Kc(5)*s(5));
    mk   = @(xr) @(t,s) [ fnl(s(1:4), ctrl(s));
                          xr - s(1);
                          A*s(6:9) + B*ctrl(s) + L*(C*s(1:4)-C*s(6:9)) ];
    [t1,S1] = ode45(mk(0),  [0 1], s0, o);
    [t2,S2] = ode45(mk(0.2),[1 6], S1(end,:).', o);
    t = [t1;t2];  S = [S1;S2];
    u = arrayfun(@(k) ctrl(S(k,:).'), 1:numel(t));
end