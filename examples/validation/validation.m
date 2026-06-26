%%
clc
clear all
close all


%% Path File
run_file = 'E:\Widmark\acbeam-test\ITA-CODE\10ms.mat';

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
cfg.freq.BlockOverlap = 0.75;
cfg.freq.nfft = 2^14;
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

%% Load old data
run_file_old = 'E:\Widmark\acbeam-test\USP-CODE\10ms.mat';
[dirpath, name,~] = fileparts(run_file_old);

% load spectrum
dirpath = fullfile(dirpath,name,'CBF');

oldBfData = load(fullfile(dirpath,'\Spectrum_CBF_0_10000Hz_6dB_L1_1.1m_dxy0.04m_D0_0m_z0.645m_I0.3_0.8m_d0.025_0m_10ms.mat'));

% load beamforming data
fselect = 1000;
name = sprintf("CBF_%dHz_Ext0_L1_1.1m_dxy0.04m_D0_0m_z0.645m_10ms.mat", fselect);
filepath = fullfile(dirpath,name);
oldMap = load(filepath);

%% Compare steering
[X,Y] = meshgrid(oldMap.x,oldMap.y);
mesh.X =  X;
mesh.Y = Y;
h = acbeam.steering.monopole(arrayData,mesh,cfg);
h = gather(h);
G = oldMap.e;
%% plot
[~, k] = min(abs(cfg.freqVector-fselect));

n = 100;
figure
h_k = h(:,n,k);
G_k = conj(G(:,n));

G_k_norm = G_k./sqrt(((abs(G_k))'*(abs(G_k))));

% G_k_norm = G_k./sqrt(abs(G_k));
% G_k_norm = G_k;

mics = 1:24;

subplot(1,2,1)
plot(mics, imag(h_k),'b', DisplayName='New')
hold on
plot(mics, imag(G_k_norm),'k', DisplayName='Old')

legend()

xlabel('mics')
ylabel('Steering vector')

subplot(1,2,2)
diff_s = abs(h_k - G_k_norm);
semilogy(mics, diff_s)
hold on

%% Plot
clc
mics = [2,5,10];
h_k = h(mics,:,k);

G_k_norm = zeros(size(G));
for n=1:size(G,2)
    G_k = conj(G(:,n));
    G_k_norm(:,n) = G_k./sqrt(((abs(G_k))'*(abs(G_k))));

    % G_k_norm(:,n) = G_k;
end


figure
for i=1:length(mics)
    pos = mics(i);
    h_k_grid = reshape(h_k(i,:), mesh.gridSize);
    G_k_norm_grid = reshape(G_k_norm(pos,:), mesh.gridSize);

    subplot(2,3,i)
    contourf(mesh.X, mesh.Y, real(h_k_grid))
    title(sprintf('mic %d - h_k',mics(i)))
    subplot(2,3,i+3)
    contourf(mesh.X, mesh.Y, real(G_k_norm_grid))
    title(sprintf('mic %d - G_k',mics(i)))
end

%% Conventional beamforming
tic
acbeam.algorithms.cbf(run_file,arrayData,mesh,cfg,saveBatch=2^8)
toc

%% Compute or load spectrum
tic
[spec,freq, mf] = acbeam.results.spectrum(run_file,cfg,todB=true);
toc

%% Plot Spectrum
close all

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

%% Compute or load spectrum
cfg.proc.PSFNorm = false;
tic
[spec,freq, mf] = acbeam.results.spectrum(run_file,cfg,todB=true);
toc
%% Plot Spectrum without PSF normalization

close all

figure
semilogx(freq, spec, DisplayName='acbeam')
hold on
semilogx(oldBfData.frequency,oldBfData.Spectrum_noPSF, DisplayName='old')

hold off
title('Spectrum Analysis (No PSF normalization) Comparison')
xlabel('f [Hz]')
ylabel('PSD [dB]')
grid on
legend()
ylim([0, max(spec)])

%% plot strouhal

D = 50.8/1000;
V = 10;
St = @(f) f.*D./V;


figure
semilogx(St(freq), spec, DisplayName='acbeam')
hold on
semilogx(St(oldBfData.frequency),oldBfData.Spectrum, DisplayName='old')

xline(0.2,'k--', HandleVisibility='off')
xline(0.15,'k--', HandleVisibility='off', Label='St = 0.15')
xline(0.15*5,'k--', HandleVisibility='off', Label='St = 0.15*5')
hold off
title('Spectrum Analysis Comparison')
xlabel('St')
ylabel('PSD [dB]')
grid on
legend()
ylim([0, max(spec)])

%% Compare PSF
close all
[~, ~, mf] = acbeam.results.map(run_file,cfg,k=k);
psf_old = oldMap.b(:,:,2);
psf_new = mf.PSF(:,:,k);

ddiff = psf_new - psf_old;

figure
t = tiledlayout(1,3);
nexttile
surf(mesh.X,mesh.Y,psf_old)

nexttile
surf(mesh.X,mesh.Y,psf_new)

nexttile
surf(mesh.X,mesh.Y,ddiff)
zlim([-1,1])

