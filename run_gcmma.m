clear; clc;

% Исходные параметры
x0     = [0.8; 0.8];
xmin   = [0; 0];
xmax   = [1; 1];
m      = 1;
c      = [1000];
d      = [1];
a      = [0];
a0     = 1;

raa0   = 0.01;
raa    = 0.01;
raa0eps= 1e-6;
raaeps = 1e-6;

max_it = 200;
kkttol = 1e-5;

[x_opt, f_opt, constr_vals] = gcmma_optimize(@myfun, x0, xmin, xmax, ...
        m, c, d, a0, a, raa0, raa, raa0eps, raaeps, max_it, kkttol);

fprintf('GCMMA:\n');
fprintf('  x*       = [%g  %g]\n', x_opt(1), x_opt(2));
fprintf('  f0(x*)   = %g\n', f_opt);
fprintf('  f1(x*)   = %g\n', constr_vals);

nGrid = 100;
[x1g, x2g] = meshgrid( linspace(xmin(1), xmax(1), nGrid), ...
                       linspace(xmin(2), xmax(2), nGrid) );

f0grid = (x1g - 1).^2 + (x2g - 1).^2;

figure; hold on; grid on; box on;
contour(x1g, x2g, f0grid, 20, 'ShowText','on');   
colormap(parula);
colorbar;
xlabel('x_1'); ylabel('x_2');
title('GCMMA: линии уровня и точки x_0, x^*');

% --- ограничение f1(x) = x1 + x2 - 2 ----
x1c = linspace(-1, 2, 200);
x2c = 2 - x1c;
plot(x1c, x2c, 'r--', 'LineWidth', 1.5, 'DisplayName', 'f_1(x)=0');

% --- точки ---
plot(x0(1),   x0(2),   'ko', 'MarkerSize', 8, ...
     'MarkerFaceColor', 'y', 'DisplayName', 'x_0');

plot(x_opt(1), x_opt(2), 'ks', 'MarkerSize', 8, ...
     'MarkerFaceColor', 'r', 'DisplayName', 'x^*');

legend('Location','best');
axis equal;
xlim([xmin(1), xmax(1)]);
ylim([xmin(2), xmax(2)]);


function [f0val, df0dx, fval, dfdx] = myfun(x)
    f0val = (x(1) - 1)^2 + (x(2) - 1)^2;
    df0dx = [2*(x(1)-1); 2*(x(2)-1)];

    % ограничение
    fval = x(1) + x(2) - 2;
    dfdx = [1 1];
end
