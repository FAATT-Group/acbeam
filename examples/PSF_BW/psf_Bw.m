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
this_dir = fileparts(mfilename('fullpath'));
if isempty(this_dir), this_dir = pwd; end
array_file = fullfile(this_dir, 'array_circular_0p71m_0p00m_35mics_6rings.txt');
opt = detectImportOptions(array_file);
arrayData = readmatrix(array_file, opt);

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
f = 3000;
[~,k] = min(abs(cfg.freqVector  - f));

figure;
surf(mesh.X, mesh.Y, psf(:,:,k))
zlim([-1 1])

sgtitle(sprintf('f = %.2f Hz', f))
%% Compute beamwidth
BW = acbeam.array.beamwidth(psf,mesh, cfg);
fig = figure;
semilogx(cfg.freqVector, BW,'k', LineWidth=2)

xlabel('Frequency [Hz]', 'FontSize',14)
ylabel('BW','FontSize',14)
grid on
