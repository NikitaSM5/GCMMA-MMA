clear; clc; close all;

N = 10;     
E = 6;      

A = randn(N) + 1j*randn(N);
Z_full = (A + A.')/2 + 0.5 * eye(N);

V_full = randn(N,1) + 1j*randn(N,1);

activeIdx = 1:E;
Z_E = Z_full(activeIdx, activeIdx);

Y_E = inv(Z_E);        
V_E = V_full(activeIdx);  

a = 8;

[Y_new_plot, V_new_plot] = TopologyRankUpdates.UpdateAfterAddition(Y_E, V_E, Z_full, V_full, a, true);
