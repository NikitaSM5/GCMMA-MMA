function [xval, f0val, fval] = gcmma_optimize(fun, x0, xmin, xmax, ...
                                              m, c, d, a0, a, ...
                                              raa0, raa, raa0eps, raaeps, ...
                                              maxoutit, kkttol)
% GCMMA-оптимизация (глобально сходящийся MMA).
%
% fun(x) должен возвращать:
%   [f0val, df0dx, fval, dfdx]
%   df0dx – вектор длины n (столбец или строка),
%   fval  – вектор длины m,
%   dfdx  – матрица m×n (или n×m, тогда повернём).
%
% raa0, raa – начальные параметры GCMMA,
% raa0eps, raaeps – их нижние пределы.

    n    = length(x0);
    xval = x0(:);
    xmin = xmin(:);
    xmax = xmax(:);

    cvec = c(:);
    dvec = d(:);
    avec = a(:);

    raa0    = raa0(1);
    raa     = raa(:);
    raa0eps = raa0eps(1);
    raaeps  = raaeps(:);

    xold1 = xval;
    xold2 = xval;

    % Начальные асимптоты
    low = xmin;
    upp = xmax;

    epsimin = 1e-7;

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

    % Внешний цикл GCMMA
    while (kktnorm > kkttol) && (outit < maxoutit)
        outit     = outit + 1;
        outeriter = outeriter + 1;


        [low, upp, raa0, raa] = asymp(outeriter, n, xval, xold1, xold2, ...
                                      xmin, xmax, low, upp, ...
                                      raa0, raa, raa0eps, raaeps, ...
                                      df0dx, dfdx);

        %  GCMMA-подзадача
        [xmma, ymma, zmma, lam, xsi, eta, mu, zet, s, ...
         f0app, fapp] = gcmmasub(m, n, outeriter, epsimin, ...
                                 xval, xmin, xmax, low, upp, ...
                                 raa0, raa, ...
                                 f0val, df0dx, fval, dfdx, ...
                                 a0, avec, cvec, dvec);

        % Значения функций в новой точке
        [f0valnew, ~, fvalnew, ~] = fun(xmma);
        f0valnew = f0valnew(1);
        fvalnew  = fvalnew(:);

        % Проверка консервативности аппроксимаций
        conserv = concheck(m, epsimin, f0app, f0valnew, fapp, fvalnew);

        % Внутренний цикл: подстройка raa, если аппроксимации не консервативны
        innerit = 0;
        if conserv == 0
            while (conserv == 0) && (innerit <= 15)
                innerit = innerit + 1;

                [raa0, raa] = raaupdate(xmma, xval, xmin, xmax, low, upp, ...
                                        f0valnew, fvalnew, ...
                                        f0app, fapp, ...
                                        raa0, raa, raa0eps, raaeps, epsimin);

                [xmma, ymma, zmma, lam, xsi, eta, mu, zet, s, ...
                 f0app, fapp] = gcmmasub(m, n, outeriter, epsimin, ...
                                         xval, xmin, xmax, low, upp, ...
                                         raa0, raa, ...
                                         f0val, df0dx, fval, dfdx, ...
                                         a0, avec, cvec, dvec);

                [f0valnew, ~, fvalnew, ~] = fun(xmma);
                f0valnew = f0valnew(1);
                fvalnew  = fvalnew(:);

                conserv = concheck(m, epsimin, f0app, f0valnew, fapp, fvalnew);
            end
        end

        % Обновляется x
        xold2 = xold1;
        xold1 = xval;
        xval  = xmma;

        % Новые значения функции и градиенты в текущей точке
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
