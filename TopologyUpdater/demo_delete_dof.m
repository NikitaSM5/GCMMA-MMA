clear; clc; close all;

N = 10;      % всего DOF в полной матрице
E = 6;       % текущих активных DOF (будем считать 1..E)

A = randn(N) + 1j*randn(N);
Z_full = (A + A.')/2 + 0.5*eye(N);

V_full = randn(N,1) + 1j*randn(N,1);

Z_E = Z_full(1:E, 1:E);
Y_E = inv(Z_E);
I_E = Y_E * V_full(1:E);

A_indices = [8 9];

IA_plot = TopologyRankUpdates.AddDOFs(Z_full, V_full, Y_E, I_E, A_indices, true);
