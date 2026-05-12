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

%% 1. Obter struct com todos os defaults
cfg = beamforming.config.default();

%% 2. Sobrescrever apenas o que muda no seu caso
% (tudo que não for sobrescrito usa o valor padrão documentado)

% Física
cfg.physics.c          = 343.5;       % temperatura ambiente da campanha
cfg.physics.Mach       = 0.088;       % U=30 m/s / c=343.5
cfg.physics.U          = 30;
cfg.physics.SampleRate = 51200;

% Frequências — mesma configuração do InputDataFile_r2025
cfg.freq.resolution    = [3.125 3.125 3.125];
cfg.freq.bands         = [0 1600 2000 10000];
cfg.freq.BlockOverlap  = 0.75;

% Malha — geometria do túnel
cfg.mesh.Lx            = 1.000;
cfg.mesh.Ly            = 1.100;
cfg.mesh.z             = 1.220;
cfg.mesh.DeltaLx       = 0;
cfg.mesh.DeltaLy       = 0;
cfg.mesh.SelectMesh    = 0.04;        % resolução fixa de 4 cm

% ROI
cfg.roi.x              = 0.300;
cfg.roi.y              = 0.800;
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
beamforming.config.validate(cfg);

%% 4. Exibir resumo (opcional)
beamforming.config.print(cfg);

%% 5. Chamar o pipeline (descomentar conforme os módulos forem implementados)
% arrayFile = 'array24mics.txt';
% dataFiles = uigetfile('*.mat', 'Selecionar arquivos de dados', 'MultiSelect', 'on');
%
% [freq, fParams, blockSz] = beamforming.frequency_definition(cfg.freq);
% MicPos = beamforming.io.load_array(arrayFile, cfg.physics.ArrayUnit);
% CSM    = beamforming.csm.build(dataFiles, fParams, cfg);
% mesh   = beamforming.mesh.build(freq, cfg);
% map    = beamforming.das(CSM, mesh, MicPos, freq, cfg);
% beamforming.plot.map(map, mesh, freq, cfg.plot);
