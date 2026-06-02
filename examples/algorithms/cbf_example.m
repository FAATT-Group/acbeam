%%
clc
clear all
close all

%% Path File
run_file = 'E:\Widmark\acbeam-test\ITA-CODE\10ms.mat';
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
cfg.proc.CSMCalculus = 1;
cfg.proc.CW = 0;
cfg.proc.HardWall = 1;

acbeam.config.validate(cfg);
acbeam.config.print(cfg);
%% generate mesh
mesh = acbeam.mesh.build(cfg);

%% load array coordinates
opt = detectImportOptions('array24mics.txt');
arrayData = readmatrix('array24mics.txt', opt);
%% Conventional beamforming
tic
acbeam.algorithms.cbf(run_file,arrayData,mesh,cfg,saveBatch=2^8)
toc
