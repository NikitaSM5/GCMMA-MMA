
clear; clc; close all;
E = 5;  % количество DOF
A = randn(E) + 1j*randn(E);
A = (A + A.')/2;

alpha = 0.5;          
Y_E = A + alpha*eye(E);

V_E = randn(E,1) + 1j*randn(E,1);   
I_E = Y_E * V_E;                    

% Например, попробуем удалить 3-й
R = [3];


IR = TopologyRankUpdates.RemoveDOFs(Y_E, I_E, R, true);

