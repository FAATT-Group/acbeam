%%
clc
clear all
close all

%% Path File
run_file = 'E:\Widmark\acbeam-test\ITA-CODE\10ms.mat';
oldBfData = load("E:\Widmark\acbeam-test\USP-CODE\10ms\CBF\Spectrum_CBF_0_10000Hz_6dB_L1_1.1m_dxy0.04m_D0_0m_z0.645m_I0.3_0.8m_d0.025_0m_10ms.mat");
oldMap = load("E:\Widmark\acbeam-test\USP-CODE\10ms\CBF\CBF_1000Hz_Ext0_L1_1.1m_dxy0.04m_D0_0m_z0.645m_10ms.mat");
oldCSM = load("E:Widmark\acbeam-test\USP-CODE\10ms\CSM_51200Hz_0_3.125_1600_1603.125_3.125_2000_2003.125_3.125_10000_Hz_Overlap_0.75_10ms.mat");

% Nsamples
data = load(run_file);
Nsamples = data.Signal_00.x_values.number_of_values;
%% Create config object
cfg = acbeam.config();
cfg.compute.use_gpu = true;

% Wind tunnel
cfg.physics.U = 10;
cfg.physics.Mach = cfg.physics.U/cfg.physics.c;

% Freq
cfg.freq.fRange = [0 10000];

% Mesh
cfg.mesh.Lx = 1;
cfg.mesh.Ly = 1.1;
cfg.mesh.Cx = 0;
cfg.mesh.Cy = 0;
cfg.mesh.gridx = 0.04;
cfg.mesh.gridy = 0.04;

cfg.mesh.forceIncludeCenter = true;

cfg.mesh.z =  0.645;

% ROI
cfg.roi.Rx = 0.3;
cfg.roi.Ry = 0.8;
cfg.roi.DeltaX = 0.025;
cfg.roi.DeltaY = 0; 

% Proc
cfg.proc.CSMCalculus = 1;
cfg.proc.CW = 0;
cfg.proc.HardWall = 1;
cfg.proc.PSFNorm = 1;

acbeam.config.validate(cfg);
acbeam.config.print(cfg);

fprintf('Number of Blocks: %d\n', cfg.numberOfBlocks(Nsamples))


%% generate mesh
mesh = acbeam.mesh.build(cfg);

%% load array coordinates
opt = detectImportOptions('array24mics.txt');
arrayData = readmatrix('array24mics.txt', opt);

%% Compare steering
h = acbeam.steering.monopole(arrayData,mesh,cfg);
% G = acbeam.steering.steering_maincode(arrayData,mesh,cfg);
G = load('steering_vector.mat');
G = G.G;
%% plot
f = 1500;
[~, k] = min(abs(cfg.freqVector-f));
h_k = h(:,1,k);
G_k = G(:,1,k);

G_k_norm = G_k./sqrt(((abs(G_k))'*(abs(G_k))));
mics = 1:24;

figure
subplot(1,2,1)
plot(mics, abs(h_k),'b', DisplayName='New')
hold on
plot(mics, abs(G_k_norm),'k', DisplayName='Old')

legend()

xlabel('mics')
ylabel('Steering vector')

subplot(1,2,2)
diff_s = abs(h_k - G_k_norm);

semilogy(mics, diff_s)


%% Conventional beamforming
tic
acbeam.algorithms.cbf(run_file,arrayData,mesh,cfg,saveBatch=2^8)
toc

%% Compare csm
f = 1000;
k = find(cfg.freqVector == f);

newCSM = acbeam.csm.load(run_file,cfg,k = k).*10^(-0.6);

Sxx_new = diag(newCSM);
Sxx_old = diag(oldCSM.CSM(:,:,k));

Sxy_new = abs(diag(newCSM,1));
Sxy_old = abs(diag(oldCSM.CSM(:,:,k),1));

Sxy_new2 = abs(diag(newCSM,-1));
Sxy_old2 = abs(diag(oldCSM.CSM(:,:,k),-1));


mics = 1:24;
figure

subplot(1,3,1)
semilogy(mics,Sxx_old,'k')
hold on
semilogy(mics,Sxx_new,'b')
hold off

title('Main Diag')
xlabel('Mics')
ylabel('Sxx')

grid on

mics = 1:23;
subplot(1,3,2)
semilogy(mics,Sxy_old,'k')
hold on
semilogy(mics,Sxy_new,'b')
hold off

title('Sup Diag')
xlabel('Mics')
ylabel('Sxy')

grid on

subplot(1,3,3)
semilogy(mics,Sxy_old2,'k')
hold on
semilogy(mics,Sxy_new2,'b')
hold off

title('Sub Diag')
xlabel('Mics')
ylabel('Sxy')

grid on

%% Compare csm 2
close all
clc
pref = (20e-6)^2;
newCSM = acbeam.csm.load(run_file,cfg);
newCSM = 10*log10(abs(squeeze(newCSM(1,2,:).*10^(-0.6)))./((20e-6)^2));

oldCSM_xy = 10*log10(squeeze(abs(oldCSM.CSM(1,2,:)))./((20e-6)^2));
ratio = oldCSM_xy - newCSM;

figure
semilogx(cfg.freqVector, newCSM,'b')
hold on
semilogx(cfg.freqVector, oldCSM_xy,'k')

figure
semilogx(cfg.freqVector,ratio)


%% Compute or load spectrum
tic
[spec,freq, mf] = acbeam.results.spectrum(run_file,cfg,todB=false);
toc

%% Plot
figure
loglog(freq, spec, DisplayName='acbeam')
hold on
loglog(oldBfData.frequency, 10.^(oldBfData.Spectrum/10), DisplayName='old')
hold off
title('Spectrum Analysis Comparison')
xlabel('f [Hz]')
ylabel('PSD [Pa^2/Hz]')
grid on
legend()
%% Map
f = 1000;
[~,k] = min(abs(cfg.freqVector  - f));
tic 
[b_k, mesh] = acbeam.results.map(run_file,cfg,k=100);
toc

figure(Position=[100 100 600 500])
contourf(mesh.X,mesh.Y, abs(b_k))
cmap = colormap(hot);
cmap = flipud(cmap);
cmap = colormap(cmap);
c = colorbar;
%% 
b = 10*log10(abs(oldMap.b(:,:,2)/(4*10^(-10))));
[X,Y] = meshgrid(oldMap.x,oldMap.y);

figure(Position=[100 100 600 500])
contourf(X,Y,b)
cmap = colormap(hot);
cmap = flipud(cmap);
cmap = colormap(cmap);
c = colorbar;