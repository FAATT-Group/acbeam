%%
clc
clear all
close all
%% Create config
cfg = acbeam.config();
cfg.physics.U = 9;
cfg.physics.Mach = cfg.physics.U/cfg.physics.c;

cfg.freq.fRange = [0, 10000];

cfg.mesh.z = 0.645;
cfg.compute.use_gpu = true;
acbeam.config.print(cfg)
%% Build CSM
file = fullfile('E:\Widmark\acbeam-test\9ms_1.mat');
acbeam.csm.build(file, cfg)
%% Read CSM (only one layer)
k  = 100;
f = cfg.freqResolution*k;
fprintf('f = %f Hz\n', f)
CSM = acbeam.csm.load(file, cfg, k);
CSM = acbeam.utils.to_device(CSM, cfg);

[x,y] = size(CSM);
[X, Y] = meshgrid(1:x, 1:y);
figure;
contourf(X,Y, 10*log10(abs(CSM)))
colormap parula
clim([-60 -35])
c = colorbar;
c.Label.Interpreter = 'latex';
c.Label.String = '$10\log_{10}(|CSM|)$';
c.Label.FontSize = 14;
xlabel('X-axis Label');
ylabel('Y-axis Label');
set(gca,'YDir','reverse')
title(sprintf('Contour Plot of CSM at %.1f Hz', f));

%% Diag remove
CSM = acbeam.csm.diagRemove(CSM);

figure;
contourf(X,Y, 10*log10(abs(CSM)))
colormap parula
clim([-60 -35])
c = colorbar;
c.Label.Interpreter = 'latex';
c.Label.String = '$10\log_{10}(|CSM|)$';
c.Label.FontSize = 14;
xlabel('X-axis Label');
ylabel('Y-axis Label');
set(gca,'YDir','reverse')
title(sprintf('Contour Plot of CSM at %.1f Hz (Diag Remove)', f));

%% Coherence Weight
CSM = acbeam.csm.load(file, cfg, k);
CSM = acbeam.utils.to_device(CSM, cfg);
w = acbeam.csm.coherenceWeighting(CSM);
