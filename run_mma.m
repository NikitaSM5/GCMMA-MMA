% Пример запуска MMA для тестовой задачи
% f0(x) = (x1-1)^2 + (x2-1)^2
% f1(x) = x1 + x2 - 2 <= 0

close all; clear; clc;

% Параметры задачи
m    = 1;
x0   = [0.8; 0.8];
xmin = [-1; -1];
xmax = [2; 2];

c      = [1000];
d      = [1];
a      = [0];
a0     = 1;
max_it = 100;
kkttol = 1e-5;

% Запуск MMA
[x_opt, f_opt, constr_vals] = mma_optimize(@myfun, ...
    x0, xmin, xmax, m, c, d, a0, a, max_it, kkttol);

fprintf('MMA:\n');
fprintf('  x*       = [%g  %g]\n', x_opt(1), x_opt(2));
fprintf('  f0(x*)   = %g\n',       f_opt);
fprintf('  f1(x*)   = %g\n',       constr_vals);


nGrid = 100;
[x1g, x2g] = meshgrid( linspace(xmin(1), xmax(1), nGrid), ...
                       linspace(xmin(2), xmax(2), nGrid) );


f0grid = (x1g - 1).^2 + (x2g - 1).^2;

figure; hold on; grid on; box on;
contour(x1g, x2g, f0grid, 20, 'ShowText','on');   
colormap(parula);
colorbar;
xlabel('x_1'); ylabel('x_2');
title('MMA: линии уровня и точки x_0, x^*');

% Начальное приближение x0
plot(x0(1), x0(2), 'ko', 'MarkerSize', 8, ...
     'MarkerFaceColor', 'y', 'DisplayName', 'x_0');

% Найденный минимум x*
plot(x_opt(1), x_opt(2), 'ks', 'MarkerSize', 8, ...
     'MarkerFaceColor', 'r', 'DisplayName', 'x^*');

legend('Location','best');
axis equal;
xlim([xmin(1) xmax(1)]);
ylim([xmin(2) xmax(2)]);

% Локальная целевая функция и ограничения
function [f0val, df0dx, fval, dfdx] = myfun(x)
    % Цель: минимум в точке (1,1)
    f0val = (x(1) - 1)^2 + (x(2) - 1)^2;
    df0dx = [2*(x(1) - 1); 2*(x(2) - 1)];

    % Ограничение: x1 + x2 - 2 <= 0
    fval = x(1) + x(2) - 2;
    dfdx = [1 1];
end