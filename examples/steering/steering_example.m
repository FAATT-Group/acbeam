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
this_dir = fileparts(mfilename('fullpath'));
if isempty(this_dir), this_dir = pwd; end
array_file = fullfile(this_dir, 'array_circular_0p71m_0p00m_35mics_6rings.txt');
opt = detectImportOptions(array_file);
arrayData = readmatrix(array_file, opt);
%% Compute steering vector
tic
h = acbeam.steering.monopole(arrayData, mesh, cfg);
toc
%% Plot steering vector - Colormap
close all
f = 1500;
mic=[1,5,10];

[~, k] = min(abs(cfg.freqVector-f));

figure(Position=[100, 100, 950, 350]);
for i=1:length(mic)
    h_k = h(mic(i),:,k);
    h_k = reshape(h_k,mesh.gridSize);
    subplot(1,3,i)
    contourf(mesh.X, mesh.Y,abs(h_k)) 
    hold  on
    plot(arrayData(:,1), arrayData(:,2),'ko', LineWidth=2)
    plot(arrayData(mic(i),1),arrayData(mic(i),2),'ro', LineWidth=2)
    hold  off
    
    title(sprintf('mic %d', mic(i)))
    xlabel('X-axis','FontSize',14)
    ylabel('Y-axis','FontSize',14)
end

figure(Position=[100, 100, 500, 350]);
for i=1:length(mic)
    h_k = h(mic(i),:,k);
    h_k = reshape(h_k,mesh.gridSize);
    idx_half_y = ceil(mesh.gridSize(1)/2);
    h_k_x_line = h_k(idx_half_y,:);
    x = mesh.X(idx_half_y,:);

    plot(x, abs(h_k_x_line), LineWidth = 2, DisplayName=sprintf('mic %d', mic(i)))
    if i==1
        hold on
    end
end
legend()
title(sprintf('Steering vector magnitude along y = 0 (f = %.0f Hz)', f))
xlabel('X-axis','FontSize',14)
ylabel('h_{y=0}','FontSize',14)