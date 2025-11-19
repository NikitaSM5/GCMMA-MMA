function [xval, f0val, fval] = mma_optimize(fun, x0, xmin, xmax, ...
                                            m, c, d, a0, a, ...
                                            maxoutit, kkttol)
% MMA-оптимизация:
%   minimize   f0(x)
%   subject to f_i(x) <= 0,  i = 1..m
%              xmin <= x <= xmax
%
% fun(x) должен возвращать:
%   [f0val, df0dx, fval, dfdx]
%   df0dx – вектор длины n (столбец или строка),
%   fval  – вектор длины m,
%   dfdx  – матрица m×n (или n×m).

    % Размерности и приведение к столбцам
    n    = length(x0);
    xval = x0(:);
    xmin = xmin(:);
    xmax = xmax(:);

    cvec = c(:);
    dvec = d(:);
    avec = a(:);

    % Предыдущее значение
    xold1 = xval;
    xold2 = xval;

    % Начальные асимптоты
    low = xmin + 0.1*(xmax - xmin);
    upp = xmax - 0.1*(xmax - xmin);

    % Стартовые значения функций и градиентов
    [f0val, df0dx, fval, dfdx] = fun(xval);
    df0dx = df0dx(:);
    fval  = fval(:);
    if ~isempty(dfdx)
        [rows, cols] = size(dfdx);
        if rows ~= m && cols == m
            dfdx = dfdx.';
        end
    end

    outeriter = 0;
    outit     = 0;
    kktnorm   = kkttol + 10;

    % Внешний цикл MMA
    while (kktnorm > kkttol) && (outit < maxoutit)
        outit     = outit + 1;
        outeriter = outeriter + 1;

        % Одна подзадача MMA
        [xmma, ymma, zmma, lam, xsi, eta, mu, zet, s, low, upp] = ...
            mmasub(m, n, outeriter, xval, xmin, xmax, xold1, xold2, ...
                   f0val, df0dx, fval, dfdx, low, upp, ...
                   a0, avec, cvec, dvec);

        % Обновление истории
        xold2 = xold1;
        xold1 = xval;
        xval  = xmma;

        % Новые значения функции и градиентов
        [f0val, df0dx, fval, dfdx] = fun(xval);
        df0dx = df0dx(:);
        fval  = fval(:);
        if ~isempty(dfdx)
            [rows, cols] = size(dfdx);
            if rows ~= m && cols == m
                dfdx = dfdx.';
            end
        end

        % Проверка KKT для исходной задачи
        [~, kktnorm, ~] = kktcheck(m, n, xmma, ymma, zmma, ...
                                   lam, xsi, eta, mu, zet, s, ...
                                   xmin, xmax, df0dx, fval, dfdx, ...
                                   a0, avec, cvec, dvec);

        fprintf('it=%3d  f0=%.6e  max(f)=%.6e  KKT=%.3e\n', ...
                outit, f0val, max(fval), kktnorm);
    end
end
