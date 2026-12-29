clear; clc; close all;

% Input data [From Yiga et al. (2025)]
v0 = 109/24; % m^3/h
X  = (0.95:0.01:0.99); % target conversion
mu = 5; % kmol/m^3/h
Ks = 0.5; % kmol/m^3
S0 = 1.0; % kmol/m^3
PV = 1.0; % mixing power per volume, kW/m^3

n = numel(X);
X1 = zeros(n,1); V1 = X1; V2 = X1; Vsingle = X1; flag = X1;
opts = optimoptions('fmincon', Algorithm="sqp", Display="off");

for i = 1:n
    total = @(x) tankvol(0,x,v0,S0,mu,Ks) + tankvol(x,X(i),v0,S0,mu,Ks);
    [X1(i), ~, flag(i)] = fmincon(total, 0.5, [],[],[],[], 0, X(i), [], opts);
    V1(i) = tankvol(0, X1(i), v0,S0,mu,Ks);
    V2(i) = tankvol(X1(i), X(i), v0,S0,mu,Ks);
    Vsingle(i) = tankvol(0, X(i), v0,S0,mu,Ks);
end

Vtotal = V1 + V2;
tau_single = Vsingle/v0;   tau_two = Vtotal/v0;
Sv_single  = 1./tau_single; Sv_two = 1./tau_two;
P_single   = PV*Vsingle;    P_two  = PV*Vtotal;
Saved_pct  = 100*(1 - Vtotal./Vsingle);

T = table(X, X1, V1, V2, Vtotal, Vsingle, Saved_pct, flag);
disp(T);
T2 = table(X, tau_single, tau_two, Sv_single, Sv_two, P_single, P_two);
disp(T2);

% Result
figure;
subplot(1,3,1); plot(X,Vsingle,'-o',X,Vtotal,'-s'); grid on;
xlabel('Conversion'); ylabel('Total volume (m^3)');
legend('One CSTR','Two CSTRs','Location','northwest');
subplot(1,3,2); plot(X,tau_single,'-o',X,tau_two,'-s'); grid on;
xlabel('Conversion'); ylabel('Space time (h)');
subplot(1,3,3); plot(X,P_single,'-o',X,P_two,'-s'); grid on;
xlabel('Conversion'); ylabel('Mixing power (kW)');

% Sensitivity Analysis 
f = (0.5:0.1:1.5)';
Vflow = zeros(numel(f),n); Vconc = Vflow;
for i = 1:n
    for k = 1:numel(f)
        a = @(x) tankvol(0,x,f(k)*v0,S0,mu,Ks) + tankvol(x,X(i),f(k)*v0,S0,mu,Ks);
        [~, Vflow(k,i)] = fmincon(a, 0.5, [],[],[],[], 0, X(i), [], opts);
        b = @(x) tankvol(0,x,v0,f(k)*S0,mu,Ks) + tankvol(x,X(i),v0,f(k)*S0,mu,Ks);
        [~, Vconc(k,i)] = fmincon(b, 0.5, [],[],[],[], 0, X(i), [], opts);
    end
end

figure;
subplot(1,2,1); plot(f*109, Vflow, '-o'); grid on;
xlabel('Flow rate (m^3/day)'); ylabel('Optimum total volume (m^3)');
legend("X = " + string(X), 'Location','northwest');
subplot(1,2,2); plot(f*S0, Vconc/v0, '-o'); grid on;
xlabel('Inlet concentration (kmol/m^3)'); ylabel('Optimum space time (h)');

% Michealis Menten Equation
function V = tankvol(Xin, Xout, v0, S0, mu, Ks)
S = S0*(1 - Xout);
rate = mu*S/(Ks + S);
V = v0*S0*(Xout - Xin)/rate;
end
