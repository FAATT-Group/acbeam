%%
clc
clear all
close all

%% Path File
run_file = 'E:\Widmark\acbeam-test\ITA-CODE\10ms.mat';
oldBfData = load("E:\Widmark\acbeam-test\USP-CODE\10ms\CBF\Spectrum_CBF_0_10000Hz_6dB_L1_1.1m_dxy0.04m_D0_0m_z0.645m_I0.3_0.8m_d0.025_0m_10ms.mat");
oldMap = load("E:\Widmark\acbeam-test\USP-CODE\10ms\CBF\CBF_1000Hz_Ext0_L1_1.1m_dxy0.04m_D0_0m_z0.645m_10ms.mat");
% Nsamples
data = load(run_file);
Nsamples = data.Signal_00.x_values.number_of_values;
%% Create config object
cfg = acbeam.config();
cfg.compute.use_gpu = false;

% Wind tunnel
cfg.physics.U = 10;
cfg.physics.Mach = cfg.physics.U/cfg.physics.c;

% Freq
cfg.freq.fRange = [0 10000];

% Mesh
cfg.mesh.Lx = 1;
cfg.mesh.Ly = 1.1;
cfg.mesh.Cx = -0.336;
cfg.mesh.Cy = 0.045;
cfg.mesh.gridx = 0.04;
cfg.mesh.gridy = 0.04;

cfg.mesh.forceIncludeCenter = true;

cfg.mesh.z =  0.645;

% ROI
cfg.roi.x = 0.3;
cfg.roi.y = 0.8;
cfg.roi.DeltaX = 0.025;
cfg.roi.DeltaY = 0; 

% Proc
cfg.proc.CSMCalculus = 0;
cfg.proc.CW = 0;
cfg.proc.HardWall = 1;
cfg.proc.PSFNorm = 1;

acbeam.config.validate(cfg);
acbeam.config.print(cfg);

fprintf('Number of Blocks: %d\n', cfg.numberOfBlocks(Nsamples))
%% Compute or load spectrum
tic
[spec,freq, mf] = acbeam.results.spectrum(run_file,cfg,todB=false);
toc

%% Plot
Pref_sq = 20*10^(-6);
figure
loglog(freq, spec, DisplayName='acbeam')
hold on
% loglog(oldBfData.frequency, 10.^(oldBfData.Spectrum/10), DisplayName='old')
loglog(oldBfData.frequency,Pref_sq^2* 10.^(oldBfData.Spectrum/10), DisplayName='old')
hold off
title('Spectrum Analysis Comparison')
xlabel('f [Hz]')
ylabel('PSD [Pa^2/Hz]')
grid on
legend()

%% Compute or load spectrum
tic
[spec,freq, mf] = acbeam.results.spectrum(run_file,cfg,todB=true);
toc

%% Plot
figure
semilogx(freq, spec, DisplayName='acbeam')
hold on
semilogx(oldBfData.frequency,oldBfData.Spectrum, DisplayName='old')
hold off
title('Spectrum Analysis Comparison')
xlabel('f [Hz]')
ylabel('PSD [dB]')
grid on
legend()
ylim([0, max(spec)])

%% Map
f = 1000;
[~,k] = min(abs(cfg.freqVector  - f));
tic 
[b_k, mesh] = acbeam.results.map(run_file,cfg,k=k);
toc

figure(Position=[100 100 600 500])
contourf(mesh.X,mesh.Y, abs(b_k))
cmap = colormap(hot);
cmap = flipud(cmap);
cmap = colormap(cmap);
c = colorbar;
%% 
b = 10*log10(abs(oldMap.b(:,:,1)/(4*10^(-10))));
[X,Y] = meshgrid(oldMap.x,oldMap.y);

figure(Position=[100 100 600 500])
contourf(X,Y,b)
cmap = colormap(hot);
cmap = flipud(cmap);
cmap = colormap(cmap);
c = colorbar;