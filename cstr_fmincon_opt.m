clear; clc;

% Yiga et al. (2025) Table I data
X = [0.95; 0.96; 0.97; 0.98; 0.99];
V_before = [6.722; 7.345; 8.002; 8.745; 9.209];     % m^3
V_after  = [5.800; 6.200; 6.700; 7.100; 7.500];     % m^3

tau_before = [2.029; 2.230; 2.450; 2.610; 2.780];   % h
tau_after  = [1.800; 1.950; 2.100; 2.250; 2.400];   % h

Sv_before = [0.493; 0.448; 0.408; 0.383; 0.360];    % 1/h
Sv_after  = [0.555; 0.513; 0.476; 0.444; 0.417];    % 1/h

q_before = [1223; 1150; 1080; 990; 930];            % kJ/(m^3*h)
q_after  = [1100; 1040; 980;  920; 860];            % kJ/(m^3*h)

idx = 1; % X = 0.95 conversion 
target = [V_after(idx), tau_after(idx), q_after(idx)];
base   = [V_before(idx), tau_before(idx), q_before(idx)];

x0 = [1.0, 1.0, 1.0];
lb = [0.5, 0.5, 0.5];
ub = [1.5, 1.5, 1.5];

opts = optimoptions('fmincon', Algorithm="sqp", Display="iter");

[x_opt, fval, exitflag, output] = fmincon( ...
    @(x) obj_norm(x, base, target), x0, [], [], [], [], lb, ub, ...
    @(x) nonlcon_bounds(x, target, base), opts);
V_opt   = x_opt(1) * base(1);
tau_opt = x_opt(2) * base(2);
q_opt   = x_opt(3) * base(3);
Sv_opt  = 1 / tau_opt;

fprintf('\nexitflag = %d | iterations = %d | fval = %.6f\n', exitflag, output.iterations, fval);
fprintf('V:   base = %.3f, opt = %.3f, paper_after = %.3f m^3\n', base(1), V_opt, target(1));
fprintf('tau: base = %.3f, opt = %.3f, paper_after = %.3f h\n',   base(2), tau_opt, target(2));
fprintf('q:   base = %.1f,  opt = %.1f,  paper_after = %.1f kJ/(m^3*h)\n', base(3), q_opt, target(3));
fprintf('Sv:  base = %.3f, opt = %.3f, paper_after = %.3f 1/h\n', 1/base(2), Sv_opt, Sv_after(idx));
pct_V_save   = 100 * (V_before - V_after) ./ V_before;
pct_tau_red  = 100 * (tau_before - tau_after) ./ tau_before;
pct_q_save   = 100 * (q_before - q_after) ./ q_before;
pct_Sv_gain  = 100 * (Sv_after - Sv_before) ./ Sv_before;

T = table(X, V_before, V_after, pct_V_save, tau_before, tau_after, pct_tau_red, ...
    Sv_before, Sv_after, pct_Sv_gain, q_before, q_after, pct_q_save);
disp(T);

function cost = obj_norm(x, base, target)
% Weighted normalized deviation toward efficient operating point
w = [0.4, 0.3, 0.3];
val = x .* base;
cost = sum(w .* ((val - target) ./ base).^2);
end

function [c, ceq] = nonlcon_bounds(x, target, base)
val = x .* base;
% Keep optimized values at or below baseline (inequality c <= 0)
c = (val - base) ./ base;
ceq = [];
end
