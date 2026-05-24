%%
clc
clear all
close all
%% Create config object and generate mesh
cfg = acbeam.config();
cfg.compute.use_gpu = true;
gpuDevice(cfg.compute.gpu_device);
mesh = acbeam.mesh.build(cfg);

acbeam.config.print(cfg);
%% load array coordinates
opt = detectImportOptions('array_circular_0p71m_0p00m_35mics_6rings.txt');
arrayData = readmatrix('array_circular_0p71m_0p00m_35mics_6rings.txt', opt);

figure();
plot(arrayData(:,1), arrayData(:,2), 'ko')

xlim([-0.5, 0.5])
ylim([-0.5, 0.5])

xlabel('Streamwise Direction [m]')
ylabel('Spanwise Direction [m]')
axis equal
%% Compute PSF
tic
psf = acbeam.array.psf(arrayData, mesh, cfg);
toc
%% Plot psf
psf_py = load("psf_acbeam_comp.mat");
psf_val_py = psf_py.psf;
psf_val_py = permute(psf_val_py, [2 3 1]);

f = 3000;
[~,k] = min(abs(cfg.freqVector  - f));

figure;
subplot(1,3,1)
surf(mesh.X, mesh.Y, psf(:,:,k))
title('Matlab')
subplot(1,3,2)
surf(mesh.X, mesh.Y, psf_val_py(:,:,k))
title('Python')
subplot(1,3,3)
surf(mesh.X, mesh.Y, psf(:,:,k) - psf_val_py(:,:,k))
title('Diff')
zlim([-1 1])

sgtitle(sprintf('Python: f = %.2f Hz', f))
%% Compute beamwidth
BW = acbeam.array.beamwidth(psf,mesh, cfg);
fig = figure;
plot(psf_py.frequency, psf_py.BW, 'k',DisplayName='python', LineWidth=2)
hold on
plot(cfg.freqVector, BW,'r', DisplayName='acbeam', LineWidth=2)
hold off

xlabel('Frequency [Hz]')
ylabel('BW')
legend()
