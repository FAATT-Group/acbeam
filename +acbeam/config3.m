classdef config
% BEAMFORMING.CONFIG  Configuração centralizada da biblioteca de beamforming.
%
%   cfg = beamforming.config.default()   retorna struct com todos os defaults
%   beamforming.config.validate(cfg)     valida consistência dos campos
%
%   Campos do struct:
%     cfg.physics   — parâmetros físicos e de aquisição
%     cfg.freq      — banda e resolução de frequência
%     cfg.mesh      — geometria da malha de varredura
%     cfg.roi       — região de interesse
%     cfg.proc      — opções de processamento do CBF
%     cfg.plot      — opções de visualização e salvamento
%
%   Exemplo de uso:
%     cfg = beamforming.config.default();
%     cfg.physics.c      = 343.5;
%     cfg.mesh.z         = 1.220;
%     cfg.freq.bands     = [0 1600 2000 10000];
%     cfg.freq.resolution = [3.125 3.125 3.125];
%     beamforming.config.validate(cfg);
%
%   Referência da implementação original:
%     InputDataFile_r2025.m — USP São Carlos / Silent Aircraft Project

    methods (Static)

        function cfg = default()
        % DEFAULT  Retorna struct de configuração com valores padrão documentados.

            %% Física e aquisição
            cfg.physics.c          = 343.0;   % velocidade do som              [m/s]
            cfg.physics.Mach       = 0;        % número de Mach (correção conv.) [—]
            cfg.physics.U          = 0;        % velocidade de escoamento        [m/s]
            cfg.physics.SampleRate = 51200;    % taxa de amostragem              [Hz]
            cfg.physics.ArrayUnit  = 1;        % unidade das coordenadas do array
                                               %   1 = metros (padrão)
                                               %   2 = polegadas

            %% Frequências
            cfg.freq.resolution    = [3.125];  % resolução por banda             [Hz]
            cfg.freq.bands         = [0 10000];% limites das bandas              [Hz]
            cfg.freq.BlockOverlap  = 0.75;     % sobreposição dos blocos         [0–1]
            cfg.freq.DataFraction  = 1.0;      % fração do tempo de aquisição    [0–1]
            cfg.freq.fSelection    = 0;        % seleção manual de faixa
                                               %   0 = toda a faixa (padrão)
                                               %   1 = interativo

            %% Geometria da malha
            cfg.mesh.Lx            = 1.000;   % extensão mínima em x            [m]
            cfg.mesh.Ly            = 1.000;   % extensão mínima em y            [m]
            cfg.mesh.z             = 1.000;   % distância array → plano de varredura [m]
            cfg.mesh.DeltaLx       = 0;        % deslocamento do centro em x     [m]
            cfg.mesh.DeltaLy       = 0;        % deslocamento do centro em y     [m]
            cfg.mesh.MeshExtension = 0.0;      % fator de extensão da malha      [—]
            cfg.mesh.SelectMesh    = 0.04;     % resolução da malha              [m ou modo]
                                               %   0      = esquema padrão (função de freq.)
                                               %   1      = otimizado LAE-1
                                               %   valor  = resolução fixa em [m]

            %% Região de interesse (ROI)
            cfg.roi.x              = 0.300;   % extensão em x                   [m]
            cfg.roi.y              = 0.300;   % extensão em y                   [m]
            cfg.roi.DeltaX         = 0;        % deslocamento do centro em x     [m]
            cfg.roi.DeltaY         = 0;        % deslocamento do centro em y     [m]

            %% Processamento CBF
            cfg.proc.CSMCalculus    = 0;       % cálculo da CSM
                                               %   0 = carregar arquivo existente
                                               %   1 = calcular (abordagem rápida)
                                               %   2 = calcular (abordagem convencional)
            cfg.proc.DiagonalRemove = 1;       % remoção da diagonal da CSM
                                               %   0 = não remover
                                               %   1 = remover (padrão)
            cfg.proc.CW             = 0;       % ponderação por coerência (array shading)
                                               %   0 = não usar
                                               %   1 = usar
            cfg.proc.PSFNorm        = 1;       % normalização da PSF
                                               %   0 = pelo centro da malha
                                               %   1 = pelo centro do ROI (padrão)
            cfg.proc.ArrayReduction = 0;       % redução do array de microfones
                                               %   0 = não reduzir
                                               %   1 = reduzir (define MicSetting manualmente)
            cfg.proc.MicSetting     = [];      % índices dos microfones a usar (se ArrayReduction=1)
            cfg.proc.BWCalculus     = 0;       % cálculo do beamwidth
                                               %   0 = carregar BW.mat (padrão)
                                               %   1 = calcular
            cfg.proc.BWField        = 0;       % campo para cálculo do beamwidth
                                               %   0 = campo distante (padrão)
                                               %   1 = campo próximo

            %% Visualização e salvamento
            cfg.plot.DR            = 6;        % faixa dinâmica do mapa          [dB]
            cfg.plot.MapColor      = 1;        % colormap
                                               %   0 = escala de cinza
                                               %   1 = colorido/autumn (padrão)
            cfg.plot.SaveMaps      = 2;        % formato de salvamento dos mapas
                                               %   0 = não salvar
                                               %   1 = pdf | 2 = png | 3 = eps
                                               %   4 = fig | 5 = svg | 6 = todos
            cfg.plot.PlotMaps      = 0;        % plotar mapas acústicos
                                               %   0 = não | 1 = sim
            cfg.plot.PlotSpectrum  = 1;        % plotar espectro de frequências
                                               %   0 = não | 1 = sim
            cfg.plot.fLimits       = [0 20000];% limites do eixo de frequência   [Hz]
            cfg.plot.PSDLimits     = [0 100];  % limites do eixo de PSD          [dB]
            cfg.plot.SaveSpectrum  = 2;        % formato de salvamento do espectro
                                               %   mesmos códigos de SaveMaps
            cfg.plot.nOctave       = 0;        % banda de oitava
                                               %   0 = não usar | 3 = 1/3 | 12 = 1/12
            cfg.plot.xl            = [-0.5 0.5]; % limites x do mapa plotado     [m]
            cfg.plot.yl            = [-0.5 0.5]; % limites y do mapa plotado     [m]
            cfg.plot.ColormapLimit = 0;        % limites do colormap
                                               %   0 = automático
                                               %   [min max] = fixo, e.g. [33 55]
        end


        function validate(cfg)
        % VALIDATE  Verifica consistência do struct de configuração.
        %   Lança erro com mensagem clara se algum campo estiver ausente ou inválido.

            beamforming.config.check_fields_(cfg);
            beamforming.config.check_physics_(cfg.physics);
            beamforming.config.check_freq_(cfg.freq);
            beamforming.config.check_mesh_(cfg.mesh);
            beamforming.config.check_roi_(cfg.roi);
            beamforming.config.check_proc_(cfg.proc);
            beamforming.config.check_plot_(cfg.plot);

            fprintf('[beamforming.config] Configuração validada com sucesso.\n');
        end


        function print(cfg)
        % PRINT  Exibe resumo formatado da configuração no Command Window.

            fprintf('\n════════════════════════════════════════\n');
            fprintf('  beamforming.config — resumo\n');
            fprintf('════════════════════════════════════════\n');
            fprintf('  Física\n');
            fprintf('    c           = %.1f m/s\n',  cfg.physics.c);
            fprintf('    Mach        = %.3f\n',       cfg.physics.Mach);
            fprintf('    SampleRate  = %d Hz\n',      cfg.physics.SampleRate);
            fprintf('  Frequências\n');
            fprintf('    bands       = [%s] Hz\n',   num2str(cfg.freq.bands));
            fprintf('    resolution  = [%s] Hz\n',   num2str(cfg.freq.resolution));
            fprintf('    BlockOverlap= %.2f\n',       cfg.freq.BlockOverlap);
            fprintf('  Malha\n');
            fprintf('    Lx × Ly     = %.3f × %.3f m\n', cfg.mesh.Lx, cfg.mesh.Ly);
            fprintf('    z           = %.3f m\n',     cfg.mesh.z);
            fprintf('    SelectMesh  = %g\n',         cfg.mesh.SelectMesh);
            fprintf('  ROI\n');
            fprintf('    x × y       = %.3f × %.3f m\n', cfg.roi.x, cfg.roi.y);
            fprintf('  Processamento\n');
            fprintf('    DiagonalRemove = %d\n',      cfg.proc.DiagonalRemove);
            fprintf('    CW             = %d\n',      cfg.proc.CW);
            fprintf('    PSFNorm        = %d\n',      cfg.proc.PSFNorm);
            fprintf('════════════════════════════════════════\n\n');
        end

    end % methods (Static) públicos


    % ─────────────────────────────────────────────────────────────────────
    methods (Static, Access = private)
    % ─────────────────────────────────────────────────────────────────────

        function check_fields_(cfg)
            required = {'physics','freq','mesh','roi','proc','plot'};
            for k = 1:numel(required)
                assert(isfield(cfg, required{k}), ...
                    '[beamforming.config] Campo ausente no struct raiz: cfg.%s\n  Use beamforming.config.default() como ponto de partida.', ...
                    required{k});
            end
        end

        function check_physics_(p)
            assert(isnumeric(p.c) && p.c > 0, ...
                '[beamforming.config] cfg.physics.c deve ser positivo. Valor atual: %g', p.c);
            assert(isnumeric(p.Mach) && p.Mach >= 0 && p.Mach < 1, ...
                '[beamforming.config] cfg.physics.Mach deve estar em [0, 1). Valor atual: %g', p.Mach);
            assert(isnumeric(p.SampleRate) && p.SampleRate > 0, ...
                '[beamforming.config] cfg.physics.SampleRate deve ser positivo. Valor atual: %g', p.SampleRate);
            assert(ismember(p.ArrayUnit, [1 2]), ...
                '[beamforming.config] cfg.physics.ArrayUnit deve ser 1 (m) ou 2 (in). Valor atual: %g', p.ArrayUnit);
        end

        function check_freq_(f)
            assert(numel(f.resolution) == numel(f.bands) - 1, ...
                '[beamforming.config] cfg.freq.resolution deve ter exatamente length(bands)-1 elementos.\n  resolution: %d elementos | bands: %d limites', ...
                numel(f.resolution), numel(f.bands));
            assert(all(f.resolution > 0), ...
                '[beamforming.config] cfg.freq.resolution deve ser positivo em todos os elementos.');
            assert(all(diff(f.bands) > 0), ...
                '[beamforming.config] cfg.freq.bands deve ser estritamente crescente.');
            assert(f.BlockOverlap >= 0 && f.BlockOverlap < 1, ...
                '[beamforming.config] cfg.freq.BlockOverlap deve estar em [0, 1). Valor atual: %g', f.BlockOverlap);
            assert(f.DataFraction > 0 && f.DataFraction <= 1, ...
                '[beamforming.config] cfg.freq.DataFraction deve estar em (0, 1]. Valor atual: %g', f.DataFraction);
        end

        function check_mesh_(m)
            assert(m.Lx > 0 && m.Ly > 0, ...
                '[beamforming.config] cfg.mesh.Lx e Ly devem ser positivos.');
            assert(m.z > 0, ...
                '[beamforming.config] cfg.mesh.z deve ser positivo. Valor atual: %g', m.z);
            assert(m.MeshExtension >= 0, ...
                '[beamforming.config] cfg.mesh.MeshExtension deve ser >= 0. Valor atual: %g', m.MeshExtension);
        end

        function check_roi_(r)
            assert(r.x > 0 && r.y > 0, ...
                '[beamforming.config] cfg.roi.x e roi.y devem ser positivos.');
        end

        function check_proc_(p)
            assert(ismember(p.DiagonalRemove, [0 1]), ...
                '[beamforming.config] cfg.proc.DiagonalRemove deve ser 0 ou 1.');
            assert(ismember(p.CW, [0 1]), ...
                '[beamforming.config] cfg.proc.CW deve ser 0 ou 1.');
            assert(ismember(p.PSFNorm, [0 1]), ...
                '[beamforming.config] cfg.proc.PSFNorm deve ser 0 ou 1.');
            if p.ArrayReduction == 1
                assert(~isempty(p.MicSetting), ...
                    '[beamforming.config] cfg.proc.MicSetting não pode ser vazio quando ArrayReduction = 1.');
            end
        end

        function check_plot_(p)
            assert(p.DR > 0, ...
                '[beamforming.config] cfg.plot.DR deve ser positivo. Valor atual: %g', p.DR);
            assert(numel(p.fLimits) == 2 && p.fLimits(1) < p.fLimits(2), ...
                '[beamforming.config] cfg.plot.fLimits deve ser [fmin fmax] com fmin < fmax.');
            assert(numel(p.xl) == 2 && p.xl(1) < p.xl(2), ...
                '[beamforming.config] cfg.plot.xl deve ser [xmin xmax].');
            assert(numel(p.yl) == 2 && p.yl(1) < p.yl(2), ...
                '[beamforming.config] cfg.plot.yl deve ser [ymin ymax].');
        end

    end % methods privados

end % classdef
