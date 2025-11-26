
clear; clc; close all;

E = 8;
A = randn(E) + 1j*randn(E);

Y_E = (A + A.')/2;

alpha = 0.5;
Y_E = Y_E + alpha * eye(E);

V_E = randn(E,1) + 1j*randn(E,1);

r = 3;

[Y_new_plot, V_new_plot] = TopologyRankUpdates.UpdateAfterRemoval(Y_E, V_E, r, true);
