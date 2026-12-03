%% EXEMPLO: configuração de um caso de beamforming convencional
%
% Este script deve ficar NO SEU PROJETO, não dentro da biblioteca.
% Exemplo de estrutura recomendada:
%
%   D:\meus_processamentos\
%   ├── caso_slat_U30\
%   │   └── config_caso_slat_U30.m   ← este arquivo
%   ├── medições\
%   └── resultados\

clc
clear all
close all

%% 1. Obter struct com todos os defaults
cfg = acbeam.config();

%% 2. Sobrescrever apenas o que muda no seu caso
% (tudo que não for sobrescrito usa o valor padrão documentado)

% Física
cfg.physics.c          = 343.5;       % temperatura ambiente da campanha
cfg.physics.Mach       = 0.088;       % U=30 m/s / c=343.5
cfg.physics.U          = 30;

% Frequências — mesma configuração do InputDataFile_r2025
cfg.freq.BlockOverlap  = 0.75;
cfg.freq.SampleRate = 51200;
cfg.freq.nfft = 2^14;


% Malha — geometria do túnel
cfg.mesh.Lx            = 1.000;
cfg.mesh.Ly            = 1.100;
cfg.mesh.z             = 1.220;
cfg.mesh.Cx            = 0;
cfg.mesh.Cy            = 0;
cfg.mesh.gridx         = 0.04;
cfg.mesh.gridy         = 0.04;
cfg.mesh.type          = 'rectangular';


% ROI
cfg.roi.Rx             = 0.300;
cfg.roi.Ry             = 0.800;
cfg.roi.DeltaX         = 0.025;
cfg.roi.DeltaY         = 0.000;

% Processamento
cfg.proc.CSMCalculus    = 1;          % calcular CSM (abordagem rápida)
cfg.proc.DiagonalRemove = 1;
cfg.proc.CW             = 0;
cfg.proc.PSFNorm        = 1;

% Plot
cfg.plot.DR            = 6;
cfg.plot.SaveMaps      = 2;           % salvar PNG
cfg.plot.PlotMaps      = 1;
cfg.plot.xl            = [-0.5  0.5];
cfg.plot.yl            = [-0.55 0.55];

%% 3. Validar antes de rodar
acbeam.config.validate(cfg);

%% 4. Exibir resumo (opcional)
acbeam.config.print(cfg);

%% 5. Chamar o pipeline
% arrayFile = 'array24mics.txt';
% arrayData = readmatrix(arrayFile);
% mesh = acbeam.mesh.build(cfg);
%
% % Calcular ou carregar CSM
% acbeam.csm.build('data/run01.mat', cfg);
%
% % Executar Conventional Beamforming (CBF)
% acbeam.algorithms.cbf('data/run01.mat', arrayData, mesh, cfg);
%
% % Visualizar mapa acústico e espectro integrado
% [b_k, mesh] = acbeam.results.map('data/run01.mat', cfg, k=50, plot=true);
% [spec, freq] = acbeam.results.spectrum('data/run01.mat', cfg);
