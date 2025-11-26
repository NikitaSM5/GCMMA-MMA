classdef TopologyRankUpdates

    methods (Static)
        %% Appendix A
        function IR = RemoveDOFs(Y_E, I_E, R, doPlot)
            %
            % Вход:
            %   Y_E   : [E x E] комплексная матрица проводимостей текущей структуры
            %   I_E   : [E x 1] вектор токов для текущей структуры
            %   R     : [1 x nR] вектор индексов DOF, которые можно удалить
            % Выход:
            %   IR  : [(E-1) x nR] матрица токов
            %         Каждый столбец IR(:,k) = I_{E/r_k}
            %         — токи для структуры, где DOF r_k удалён.

            if nargin < 4
                doPlot = false;
            end

            [E1, E2] = size(Y_E);
            if E1 ~= E2
                error('Y_E must be a square matrix.');
            end
            E = E1;

            if numel(I_E) ~= E
                error('Size mismatch: length(I_E) must equal size(Y_E,1).');
            end
            if isrow(I_E), I_E = I_E.'; end

            nR = numel(R);
            IR = zeros(E-1, nR, class(Y_E));

            for k = 1:nR
                r = R(k);
                if r < 1 || r > E
                    error('Index r = %d is out of bounds (1..%d).', r, E);
                end

                Ir  = I_E(r);
                Yrr = Y_E(r, r);
                if abs(Yrr) < eps
                    error('Y_E(r,r) is (almost) zero, cannot perform rank-1 update for r = %d.', r);
                end

                y_r  = Y_E(:, r);
                I_tmp = I_E - (Ir / Yrr) * y_r;

                mask     = true(E, 1);
                mask(r)  = false;
                I_E_minus_r = I_tmp(mask);
                IR(:, k) = I_E_minus_r;

                if doPlot
                    TopologyRankUpdates.plotAppendixA(Y_E, I_E, r, I_tmp, I_E_minus_r);
                end
            end
        end


        %% Appendix B
        function IA = AddDOFs(Z_full, V_full, Y_E, I_E, A, doPlot)
            %AddDOFs Реализация Appendix B (добавление DOF)
            %
            % Вход:
            %   Z_full : [N x N] полная матрица импедансов для исходной области
            %   V_full : [N x 1] полный вектор возбуждения
            %   Y_E    : [E x E] текущая матрица проводимостей
            %   I_E    : [E x 1] текущий вектор токов
            %   A      : [1 x nA] индексы DOF
            %            которые мы хотим ДОБАВИТЬ (элементы из множества A(g_i))
            %
            %
            % Выход:
            %   IA     : [(E+1) x nA] матрица токов
            %            Каждый столбец IA(:,k) = [I_E_new; I_a_new] —
            %            токи для структуры, где DOF a_k добавлен.

            if nargin < 6
                doPlot = false;
            end

            [N1, N2] = size(Z_full);
            if N1 ~= N2
                error('Z_full must be a square matrix.');
            end
            N = N1;

            if isrow(V_full), V_full = V_full.'; end
            if numel(V_full) ~= N
                error('Size mismatch: length(V_full) must equal size(Z_full,1).');
            end

            [E1, E2] = size(Y_E);
            if E1 ~= E2
                error('Y_E must be a square matrix.');
            end
            E = E1;

            if numel(I_E) ~= E
                error('Size mismatch: length(I_E) must equal size(Y_E,1).');
            end
            if isrow(I_E), I_E = I_E.'; end

            if E > N
                error('E (size of Y_E) cannot exceed N (size of Z_full).');
            end

            activeIdx = 1:E;

            nA = numel(A);
            IA = zeros(E+1, nA, class(Z_full));

            for k = 1:nA
                a = A(k);
                if a < 1 || a > N
                    error('Index a = %d is out of bounds (1..%d).', a, N);
                end

                z_Ea = Z_full(activeIdx, a);
                z_aE = Z_full(a, activeIdx);
                Z_aa = Z_full(a, a);

                x_a = Y_E * z_Ea;
                S   = Z_aa - z_aE * x_a;
                if abs(S) < eps
                    error('Schur complement S is (almost) zero for a = %d.', a);
                end

                v_a  = V_full(a);
                dV_a = v_a - (z_aE * I_E);

                I_a = dV_a / S;

                I_E_new = I_E - x_a * I_a;

                I_new_full = [I_E_new; I_a];

                IA(:, k) = I_new_full;

                if doPlot
                    TopologyRankUpdates.plotAppendixB(Z_full, I_E, I_E_new, a, I_new_full);
                end
            end
        end



        %% Appendix D
        function [Y_new, V_new] = UpdateAfterRemoval(Y_E, V_E, r, doPlot)
            %UpdateAfterRemoval Реализация Appendix D (удаление DOF в системе).
            %
            % Вход:
            %   Y_E   : [E x E] текущая матрица проводимостей (адмиттансов)
            %   V_E   : [E x 1] текущий вектор возбуждения для этих DOF
            %   r     : индекс DOF, который удаляем (1..E)

            % Выход:
            %   Y_new : [(E-1) x (E-1)] новая матрица проводимостей после удаления DOF r
            %   V_new : [(E-1) x 1]     новый вектор возбуждения после удаления DOF r

            if nargin < 4
                doPlot = false;
            end

            [E1, E2] = size(Y_E);
            if E1 ~= E2
                error('Y_E must be a square matrix.');
            end
            E = E1;

            if isrow(V_E), V_E = V_E.'; end
            if numel(V_E) ~= E
                error('Size mismatch: length(V_E) must equal size(Y_E,1).');
            end

            if r < 1 || r > E
                error('Index r = %d is out of bounds (1..%d).', r, E);
            end

            y_r  = Y_E(:, r);
            Y_rr = Y_E(r,  r);
            if abs(Y_rr) < eps
                error('Y_E(r,r) is (almost) zero, cannot perform rank-1 update for r = %d.', r);
            end

            Y_til = Y_E - (1 / Y_rr) * (y_r * y_r.');

            mask = true(E, 1);
            mask(r) = false;

            Y_new = Y_til(mask, mask);
            V_new = V_E(mask);

            if doPlot
                TopologyRankUpdates.plotAppendixD(Y_E, V_E, r, Y_new, V_new);
            end
        end


        %% Appendix E
        function [Y_new, V_new] = UpdateAfterAddition(Y_E, V_E, Z_full, V_full, a, doPlot)
            %UpdateAfterAddition Реализация Appendix E (ранг-1 обновление при ДОБАВЛЕНИИ DOF).
            %
            % Вход:
            %   Y_E    : [E x E] текущая матрица проводимостей (адмиттансов)
            %   V_E    : [E x 1] текущий вектор возбуждения для этих DOF
            %   Z_full : [N x N] полная матрица импедансов
            %   V_full : [N x 1] полный вектор возбуждения
            %   a      : глобальный индекс добавляемого DOF (1..N, обычно a > E)
            %   doPlot : (опционально) логический флаг, рисовать ли визуализацию
            %
            % Выход:
            %   Y_new : [(E+1) x (E+1)] новая матрица проводимостей после добавления DOF a
            %   V_new : [(E+1) x 1]     новый вектор возбуждения после добавления DOF a

            if nargin < 6
                doPlot = false;
            end

            [E1, E2] = size(Y_E);
            if E1 ~= E2
                error('Y_E must be a square matrix.');
            end
            E = E1;

            if isrow(V_E), V_E = V_E.'; end
            if numel(V_E) ~= E
                error('Size mismatch: length(V_E) must equal size(Y_E,1).');
            end

            [N1, N2] = size(Z_full);
            if N1 ~= N2
                error('Z_full must be a square matrix.');
            end
            N = N1;

            if isrow(V_full), V_full = V_full.'; end
            if numel(V_full) ~= N
                error('Size mismatch: length(V_full) must equal size(Z_full,1).');
            end

            if E > N
                error('E (size of Y_E) cannot exceed N (size of Z_full).');
            end

            if a < 1 || a > N
                error('Index a = %d is out of bounds (1..%d).', a, N);
            end

            activeIdx = 1:E;

            z_Ea = Z_full(activeIdx, a);
            z_aE = Z_full(a, activeIdx);
            Z_aa = Z_full(a, a);

            x_a    = Y_E * z_Ea;
            z_a_sc = Z_aa - (z_aE * x_a);
            if abs(z_a_sc) < eps
                error('Schur scalar z_a is (almost) zero for a = %d.', a);
            end

            upper_left  = z_a_sc * Y_E + x_a * x_a.';
            upper_right = -x_a;
            lower_left  = -x_a.';
            lower_right = 1;

            Y_block = [upper_left,  upper_right;
                       lower_left,  lower_right];

            Y_new = (1 / z_a_sc) * Y_block;

            v_a  = V_full(a);
            V_new = [V_E; v_a];

            if doPlot
                TopologyRankUpdates.plotAppendixE(Y_E, V_E, Y_new, V_new);
            end
        end


    end

    methods (Static, Access = private)
        function plotAppendixA(Y_E, I_E, r, I_tmp, I_minus_r)

            E = size(Y_E, 1);

            figure('Name', sprintf('Appendix A: remove DOF r = %d', r));

            subplot(1,3,1);
            imagesc(abs(Y_E));
            axis equal tight;
            colorbar;
            title('|Y_E| (before removal)');
            xlabel('column index');
            ylabel('row index');

            subplot(1,3,2);
            stem(1:E, abs(I_E), 'filled'); hold on;
            stem(1:E, abs(I_tmp), 'r');
            stem(r, abs(I_E(r)), 'k', 'filled');
            legend({'|I_E|', '|I'' (after rank-1)|', sprintf('|I_E(r=%d)|', r)}, ...
                'Location', 'best');
            title('Currents before deletion (E DOFs)');
            xlabel('DOF index');
            ylabel('Magnitude');
            hold off;

            subplot(1,3,3);
            stem(1:(E-1), abs(I_minus_r), 'filled');
            title('Currents after removing DOF r');
            xlabel('New DOF index (without r)');
            ylabel('|I_{E/r}|');
        end

        function plotAppendixB(Z_full, I_E_old, I_E_new, a, I_full_new)
            N = size(Z_full, 1);
            E = numel(I_E_old);
            if isrow(I_E_old), I_E_old = I_E_old.'; end
            if isrow(I_E_new), I_E_new = I_E_new.'; end
            if isrow(I_full_new), I_full_new = I_full_new.'; end

            figure('Name', sprintf('Appendix B: add DOF a = %d', a));

            subplot(1,3,1);
            imagesc(abs(Z_full));
            axis equal tight;
            colorbar;
            title('|Z_{full}| (candidate addition)');

            xlabel('column index');
            ylabel('row index');

            subplot(1,3,2);
            stem(1:E, abs(I_E_old), 'filled'); hold on;
            stem(1:E, abs(I_E_new), 'r');
            legend({'|I_E (old)|', '|I_E (new)|'}, 'Location', 'best');
            title('Currents on existing DOFs');
            xlabel('DOF index (1..E)');
            ylabel('Magnitude');
            hold off;

            subplot(1,3,3);
            stem(1:(E+1), abs(I_full_new), 'filled'); hold on;
            stem(E+1, abs(I_full_new(E+1)), 'r', 'filled');
            title('Currents including new DOF');
            xlabel('Index (1..E existing, E+1 new)');
            ylabel('|I_{E\cup a}|');
            legend({'all DOFs', 'new DOF'}, 'Location', 'best');
            hold off;
        end

        function plotAppendixD(Y_E, V_E, r, Y_new, V_new)
            E = size(Y_E, 1);
            E_new = size(Y_new, 1);

            if isrow(V_E), V_E = V_E.'; end
            if isrow(V_new), V_new = V_new.'; end

            figure('Name', sprintf('Appendix D: update after removing DOF r = %d', r));

            subplot(2,2,1);
            imagesc(abs(Y_E));
            axis equal tight;
            colorbar;
            title('|Y_E| (before removal)');

            hold on;
            plot([r r], [0.5 E+0.5], 'w-', 'LineWidth', 1.5);
            % выделим строку r
            plot([0.5 E+0.5], [r r], 'w-', 'LineWidth', 1.5);
            hold off;

            xlabel('column index');
            ylabel('row index');

            subplot(2,2,2);
            imagesc(abs(Y_new));
            axis equal tight;
            colorbar;
            title('|Y_{new}| (after removal)');

            xlabel('column index');
            ylabel('row index');

            subplot(2,2,3);
            stem(1:E, abs(V_E), 'filled');
            hold on;
            stem(r, abs(V_E(r)), 'r', 'filled');
            hold off;
            title('Excitation |V_E| (before)');
            xlabel('DOF index');
            ylabel('|V_E|');

            subplot(2,2,4);
            stem(1:(E-1), abs(V_new), 'filled');
            title('Excitation |V_{new}| (after)');
            xlabel('DOF index (without r)');
            ylabel('|V_{new}|');
        end

        function plotAppendixE(Y_E, V_E, Y_new, V_new)
            E = size(Y_E, 1);
            if isrow(V_E),   V_E   = V_E.';   end
            if isrow(V_new), V_new = V_new.'; end

            figure('Name', sprintf('Appendix E: update after adding DOF (new index = %d)', E+1));

            subplot(2,2,1);
            imagesc(abs(Y_E));
            axis equal tight;
            colorbar;
            title('|Y_E| (before addition)');
            xlabel('column index');
            ylabel('row index');

            subplot(2,2,2);
            imagesc(abs(Y_new));
            axis equal tight;
            colorbar;
            title('|Y_{new}| (after addition)');
            xlabel('column index');
            ylabel('row index');

            hold on;
            nNew = E + 1;
            plot([nNew nNew], [0.5 nNew+0.5], 'w-', 'LineWidth', 1.5);
            plot([0.5 nNew+0.5], [nNew nNew], 'w-', 'LineWidth', 1.5);
            hold off;

            subplot(2,2,3);
            stem(1:E, abs(V_E), 'filled');
            title('Excitation |V_E| (before)');
            xlabel('DOF index');
            ylabel('|V_E|');

            subplot(2,2,4);
            stem(1:(E+1), abs(V_new), 'filled'); hold on;
            stem(E+1, abs(V_new(E+1)), 'r', 'filled');
            hold off;
            title('Excitation |V_{new}| (after)');
            xlabel('DOF index (with new DOF at E+1)');
            ylabel('|V_{new}|');
        end

    end



end

