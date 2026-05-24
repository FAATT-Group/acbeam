%%
clc
clear all
close all
%% Create config object and generate mesh
cfg = acbeam.config();
cfg.compute.use_gpu = true;
mesh = acbeam.mesh.build(cfg);

acbeam.config.print(cfg);
%% load array coordinates
opt = detectImportOptions('array_circular_0p71m_0p00m_35mics_6rings.txt');
arrayData = readmatrix('array_circular_0p71m_0p00m_35mics_6rings.txt', opt);
%% Compute PSF
tic
h = acbeam.steering.monopole(arrayData, mesh, cfg);
toc
%% Plot steering vector
f = 1000;
mic=5;

[~, k] = min(abs(cfg.freqVector-f));

h_k = h(mic,:,k);
h_k = reshape(h_k,mesh.gridSize);

figure;
contourf(mesh.X, mesh.Y,abs(h_k)) 
hold  on
plot(arrayData(:,1), arrayData(:,2),'ko', LineWidth=2)
plot(arrayData(mic,1),arrayData(mic,2),'ro', LineWidth=2)
hold  off

xlabel('X-axis','FontSize',14)
ylabel('Y-axis','FontSize',14)