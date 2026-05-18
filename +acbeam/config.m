classdef config
% ACBEAM.CONFIG  Centralized configuration for the beamforming library.
%
% USAGE
%   cfg = acbeam.config.default()   returns struct with all default values
%   acbeam.config.validate(cfg)     checks consistency of all fields
%   acbeam.config.print(cfg)        prints a formatted summary
%
% STRUCT FIELDS
%   cfg.physics   physical and acquisition parameters
%   cfg.freq      frequency definition (nfft-based)
%   cfg.mesh      scan plane geometry
%   cfg.roi       region of interest
%   cfg.proc      CBF processing options
%   cfg.compute   CPU/GPU execution settings
%   cfg.plot      visualization and export options
%
% EXAMPLE
%   cfg = acbeam.config.default();
%   cfg.physics.c          = 343.5;
%   cfg.freq.SampleRate = 51200;
%   cfg.freq.nfft          = 16384;
%   cfg.freq.fRange        = [500 8000];
%   cfg.mesh.z             = 1.220;
%   acbeam.config.validate(cfg);
%   acbeam.config.print(cfg);
%
% REFERENCES
%   Original implementation:
%     InputDataFile_r2025.m — USP Sao Carlos / Silent Aircraft Project
%
%   % ------------------------------------------------------------------ %
%   %  references here:                                                   %
%   %                                                                     %
%   %                                                                     %
%   %                                                                     %
%   % ------------------------------------------------------------------ %
    
% Features:
% - Adicionar métodos para calcular: número de blocos, resolução em
% frequência

    methods (Static)

        function cfg = default()
        % DEFAULT  Returns configuration struct populated with documented defaults.
        % Override only the fields relevant to your case — everything else
        % keeps the value defined here.

            % ----------------------------------------------------------
            % Physics and acquisition
            % ----------------------------------------------------------
            cfg.physics.c          = 343.0;  % speed of sound                      [m/s]
            cfg.physics.Mach       = 0;       % Mach number (convective correction)  [—]
            cfg.physics.U          = 0;       % freestream velocity                  [m/s]
            cfg.physics.ArrayUnit  = 1;       % microphone coordinate unit
                                              %   1 = meters (default)
                                              %   2 = inches

            % ----------------------------------------------------------
            % Frequency definition
            % ----------------------------------------------------------
            cfg.freq.SampleRate   = 51200;   % acquisition sample rate              [Hz]
            cfg.freq.nfft         = 16384;   % FFT block size
                                              % frequency resolution = SampleRate/nfft [Hz]
                                              % use powers of 2 for efficiency: 4096, 8192, 16384, 32768
            cfg.freq.BlockOverlap = 0.75;    % block overlap fraction                [0–1]
            cfg.freq.DataFraction = 1.0;     % fraction of total acquisition time    [0–1]
            cfg.freq.fRange       = [0 Inf]; % frequency range to retain             [Hz]
                                              % Inf = Nyquist (SampleRate / 2)
                                              % applied BEFORE CSM computation
            cfg.freq.window = 'hanning';    % Window applied in psd estimation. Exemples: rectwin (rectangular), hanning, hann, hamming
                                              

            % ----------------------------------------------------------
            % Scan plane geometry
            % ----------------------------------------------------------
            cfg.mesh.Lx            = 1.000;  % minimum scan plane width  (x)        [m]
            cfg.mesh.Ly            = 1.000;  % minimum scan plane height (y)        [m]
            cfg.mesh.z             = 1.000;  % array-to-scan-plane distance         [m]
            cfg.mesh.DeltaLx       = 0;       % scan plane center offset in x        [m]
            cfg.mesh.DeltaLy       = 0;       % scan plane center offset in y        [m]
            cfg.mesh.MeshExtension = 0.0;     % mesh extension factor                [—]
            cfg.mesh.SelectMesh    = 0.04;    % grid spacing scheme
                                              %   0     = frequency-dependent (standard)
                                              %   1     = optimized (LAE-1 wind tunnel)
                                              %   value = fixed resolution in [m]

            % ----------------------------------------------------------
            % Region of interest (ROI)
            % ----------------------------------------------------------
            cfg.roi.x      = 0.300;           % ROI width  (x direction)             [m]
            cfg.roi.y      = 0.300;           % ROI height (y direction)             [m]
            cfg.roi.DeltaX = 0;               % ROI center offset in x               [m]
            cfg.roi.DeltaY = 0;               % ROI center offset in y               [m]

            % ----------------------------------------------------------
            % CBF processing options
            % ----------------------------------------------------------
            cfg.proc.CSMCalculus    = 0;      % CSM computation mode
                                              %   0 = load existing file (default)
                                              %   1 = compute (fast approach)
            cfg.proc.DiagonalRemove = 1;      % CSM main diagonal removal
                                              %   0 = keep diagonal
                                              %   1 = remove (default)
            cfg.proc.CW             = 0;      % coherence weighting (array shading)
                                              %   0 = disabled (default)
                                              %   1 = enabled
            cfg.proc.PSFNorm        = 1;      % PSF normalization reference point
                                              %   0 = mesh center
                                              %   1 = ROI center (default)
            cfg.proc.ArrayReduction = 0;      % microphone array reduction
                                              %   0 = use full array (default)
                                              %   1 = use subset defined in MicSetting
            cfg.proc.MicSetting     = [];     % microphone indices to keep
                                              %   required when ArrayReduction = 1
                                              %   e.g. [1 3 7 12 24]
            cfg.proc.BWCalculus     = 0;      % beamwidth computation
                                              %   0 = load BW.mat (default)
                                              %   1 = compute from PSF
            cfg.proc.BWField        = 0;      % field assumption for beamwidth
                                              %   0 = far field (default)
                                              %   1 = near field

            % ----------------------------------------------------------
            % CPU / GPU execution
            % ----------------------------------------------------------
            cfg.compute.use_gpu      = false; % enable GPU acceleration
                                              %   false = CPU only (default)
                                              %   true  = use GPU via gpuArray()
                                              %           requires Parallel Computing Toolbox
            cfg.compute.gpu_device   = 1;     % GPU device index (if multiple GPUs available)
            cfg.compute.fallback_cpu = true;  % behaviour when GPU is requested but unavailable
                                              %   true  = warn and continue on CPU (default)
                                              %   false = throw error and stop

            % ----------------------------------------------------------
            % Visualization and export
            % ----------------------------------------------------------
            cfg.plot.DR            = 6;       % acoustic map dynamic range           [dB]
            cfg.plot.MapColor      = 1;       % colormap selection
                                              %   0 = grayscale
                                              %   1 = autumn (default)
            cfg.plot.SaveMaps      = 2;       % map export format
                                              %   0 = do not save
                                              %   1 = pdf  | 2 = png (default)
                                              %   3 = eps  | 4 = fig
                                              %   5 = svg  | 6 = all formats
            cfg.plot.PlotMaps      = 0;       % display acoustic maps
                                              %   0 = no (default) | 1 = yes
            cfg.plot.PlotSpectrum  = 1;       % display frequency spectrum
                                              %   0 = no | 1 = yes (default)
            cfg.plot.fLimits       = [0 20000]; % frequency axis display limits     [Hz]
            cfg.plot.PSDLimits     = [0 100]; % PSD axis display limits             [dB]
            cfg.plot.SaveSpectrum  = 2;       % spectrum export format
                                              %   same codes as SaveMaps
            cfg.plot.nOctave       = 0;       % octave band averaging
                                              %   0  = narrowband (default)
                                              %   3  = 1/3 octave
                                              %   12 = 1/12 octave
            cfg.plot.xl            = [-0.5 0.5];  % map x-axis display limits      [m]
            cfg.plot.yl            = [-0.5 0.5];  % map y-axis display limits      [m]
            cfg.plot.ColormapLimit = 0;       % colormap level limits
                                              %   0       = automatic (default)
                                              %   [lo hi] = fixed, e.g. [33 55]
        end
        
        function nblocks = numberOfBlocks(cfg, nsamples)
        % NUMBEROFBLOCKS  Returns the number of ensemble blocks given signal length.
        %
        %   nblocks = acbeam.config.numberOfBlocks(cfg, nsamples)
        %
        %   Computes the number of overlapping blocks that fit in a signal
        %   of length nsamples, using cfg.freq.nfft and cfg.freq.BlockOverlap.
        %
        %   Example:
        %     cfg.freq.nfft         = 16384;
        %     cfg.freq.BlockOverlap = 0.75;
        %     nblocks = acbeam.config.numberOfBlocks(cfg, 51200*60);
 
            BlockSize = cfg.freq.nfft;          % FFT block size [samples]
            Overlap   = cfg.freq.BlockOverlap;  % overlap fraction [0-1]
            nblocks   = floor((nsamples - BlockSize * Overlap) / ...
                              (BlockSize - Overlap * BlockSize));
        end

        function fres = freqResolution(cfg)
        % FREQRESOLUTION  Returns the frequency resolution in Hz.
        %
        %   fres = acbeam.config.freqResolution(cfg)
        %
        %   Computes the frequency bin width from SampleRate and nfft.
        %
        %   Example:
        %     cfg.freq.SampleRate = 51200;
        %     cfg.freq.nfft       = 16384;
        %     fres = acbeam.config.freqResolution(cfg);
        %     % fres = 3.125 Hz
 
            fres = cfg.freq.SampleRate / cfg.freq.nfft;
        end

        function fvec = freqVector(cfg)
        % FREQVECTOR  Returns the frequency vector filtered by cfg.freq.fRange.
        %
        %   fvec = acbeam.config.freqVector(cfg)
        %
        %   Builds the full one-sided frequency vector from nfft and SampleRate,
        %   then retains only the bins that fall within cfg.freq.fRange.
        %   This vector is ready to be passed directly to the CSM computation.
        %
        %   Example:
        %     cfg.freq.SampleRate = 51200;
        %     cfg.freq.nfft       = 16384;
        %     cfg.freq.fRange     = [500 8000];
        %     fvec = acbeam.config.freqVector(cfg);
        %     % fvec: 500, 503.125, ..., 8000  Hz
        
            fs   = cfg.freq.SampleRate;
            nfft = cfg.freq.nfft;
        
            % full one-sided frequency vector (DC to Nyquist)
            fvec = (0 : nfft/2) * (fs / nfft);
        
            % resolve upper bound: Inf -> Nyquist
            flo = cfg.freq.fRange(1);
            fhi = cfg.freq.fRange(2);
            if isinf(fhi)
                fhi = fs / 2;
            end
        
            % retain only bins within [flo, fhi]
            fvec = fvec(fvec >= flo & fvec <= fhi);
        end

        function validate(cfg)
        % VALIDATE  Checks configuration struct consistency.
        % Throws a descriptive error if any field is missing or invalid.
        % Call this before running the pipeline to catch mistakes early.

            acbeam.config.check_fields_(cfg);
            acbeam.config.check_physics_(cfg.physics);
            acbeam.config.check_freq_(cfg.freq, cfg.freq.SampleRate);
            acbeam.config.check_mesh_(cfg.mesh);
            acbeam.config.check_roi_(cfg.roi);
            acbeam.config.check_proc_(cfg.proc);
            acbeam.config.check_compute_(cfg.compute);
            acbeam.config.check_plot_(cfg.plot);

            fprintf('[acbeam.config] Configuration validated successfully.\n');
        end


        function print(cfg)
        % PRINT  Displays a formatted configuration summary in the Command Window.
            fs = cfg.freq.SampleRate;
            fres = acbeam.config.freqResolution(cfg);
            fmax = cfg.freq.fRange(2);

            if isinf(fmax), fmax = fs / 2; end

            fprintf('\n%s\n',   repmat('=', 1, 48));
            fprintf('  acbeam.config — summary\n');
            fprintf('%s\n',     repmat('=', 1, 48));
            fprintf('  Physics\n');
            fprintf('    c              = %.1f m/s\n',      cfg.physics.c);
            fprintf('    Mach           = %.4f\n',           cfg.physics.Mach);
            fprintf('  Frequency\n');
            fprintf('    SampleRate     = %d Hz\n',          fs);
            fprintf('    nfft           = %d\n',             cfg.freq.nfft);
            fprintf('    fResolution    = %.4f Hz\n',        fres);
            fprintf('    fRange         = [%.1f  %.1f] Hz\n', cfg.freq.fRange(1), fmax);
            fprintf('    BlockOverlap   = %.2f\n',            cfg.freq.BlockOverlap);
            fprintf('  Mesh\n');
            fprintf('    Lx x Ly        = %.3f x %.3f m\n', cfg.mesh.Lx, cfg.mesh.Ly);
            fprintf('    z              = %.3f m\n',         cfg.mesh.z);
            fprintf('    SelectMesh     = %g\n',             cfg.mesh.SelectMesh);
            fprintf('  ROI\n');
            fprintf('    x x y          = %.3f x %.3f m\n', cfg.roi.x, cfg.roi.y);
            fprintf('  Processing\n');
            fprintf('    DiagonalRemove = %d\n',             cfg.proc.DiagonalRemove);
            fprintf('    CW             = %d\n',             cfg.proc.CW);
            fprintf('    PSFNorm        = %d\n',             cfg.proc.PSFNorm);
            fprintf('  Compute\n');
            fprintf('    use_gpu        = %d\n',             cfg.compute.use_gpu);
            if cfg.compute.use_gpu
            fprintf('    gpu_device     = %d\n',             cfg.compute.gpu_device);
            fprintf('    fallback_cpu   = %d\n',             cfg.compute.fallback_cpu);
            end
            fprintf('%s\n\n',   repmat('=', 1, 48));
        end

    end % public static methods


    % =====================================================================
    methods (Static, Access = private)
    % =====================================================================

        function check_fields_(cfg)
            required = {'physics','freq','mesh','roi','proc','compute','plot'};
            for k = 1:numel(required)
                assert(isfield(cfg, required{k}), ...
                    ['[acbeam.config] Missing top-level field: cfg.%s\n' ...
                     '  Start from acbeam.config.default() and override only what you need.'], ...
                    required{k});
            end
        end

        function check_physics_(p)
            assert(isnumeric(p.c) && isscalar(p.c) && p.c > 0, ...
                '[acbeam.config] cfg.physics.c must be a positive scalar. Got: %g', p.c);
            assert(isnumeric(p.Mach) && isscalar(p.Mach) && p.Mach >= 0 && p.Mach < 1, ...
                '[acbeam.config] cfg.physics.Mach must be in [0, 1). Got: %g', p.Mach);
            assert(ismember(p.ArrayUnit, [1 2]), ...
                '[acbeam.config] cfg.physics.ArrayUnit must be 1 (meters) or 2 (inches). Got: %g', p.ArrayUnit);
        end

        function check_freq_(f, fs)
            assert(isnumeric(f.nfft) && isscalar(f.nfft) && f.nfft > 0 && mod(f.nfft,1) == 0, ...
                '[acbeam.config] cfg.freq.nfft must be a positive integer. Got: %g', f.nfft);

            % warn if nfft is not a power of 2
            if bitand(f.nfft, f.nfft - 1) ~= 0
                warning('[acbeam.config] cfg.freq.nfft = %d is not a power of 2. FFT efficiency is reduced. Consider: 4096, 8192, 16384, 32768.', f.nfft);
            end
            
            assert(isnumeric(f.SampleRate) && isscalar(f.SampleRate) && f.SampleRate > 0, ...
                '[acbeam.config] cfg.freq.SampleRate must be a positive scalar. Got: %g', f.SampleRate);
            assert(f.BlockOverlap >= 0 && f.BlockOverlap < 1, ...
                '[acbeam.config] cfg.freq.BlockOverlap must be in [0, 1). Got: %g', f.BlockOverlap);
            assert(f.DataFraction > 0 && f.DataFraction <= 1, ...
                '[acbeam.config] cfg.freq.DataFraction must be in (0, 1]. Got: %g', f.DataFraction);
            assert(numel(f.fRange) == 2, ...
                '[acbeam.config] cfg.freq.fRange must have exactly 2 elements [fmin fmax].');
            assert(f.fRange(1) >= 0, ...
                '[acbeam.config] cfg.freq.fRange(1) must be >= 0. Got: %g', f.fRange(1));
            assert(f.fRange(2) > f.fRange(1), ...
                '[acbeam.config] cfg.freq.fRange(2) must be greater than fRange(1).');

            % resolve Inf and validate against Nyquist
            if ~isinf(f.fRange(2))
                nyquist = fs / 2;
                assert(f.fRange(2) <= nyquist, ...
                    '[acbeam.config] cfg.freq.fRange(2) = %.1f Hz exceeds Nyquist frequency (%.1f Hz).', ...
                    f.fRange(2), nyquist);
            end
        end

        function check_mesh_(m)
            assert(isnumeric(m.Lx) && m.Lx > 0, ...
                '[acbeam.config] cfg.mesh.Lx must be a positive scalar. Got: %g', m.Lx);
            assert(isnumeric(m.Ly) && m.Ly > 0, ...
                '[acbeam.config] cfg.mesh.Ly must be a positive scalar. Got: %g', m.Ly);
            assert(isnumeric(m.z) && isscalar(m.z) && m.z > 0, ...
                '[acbeam.config] cfg.mesh.z must be a positive scalar. Got: %g', m.z);
            assert(isnumeric(m.MeshExtension) && m.MeshExtension >= 0, ...
                '[acbeam.config] cfg.mesh.MeshExtension must be >= 0. Got: %g', m.MeshExtension);
        end

        function check_roi_(r)
            assert(isnumeric(r.x) && r.x > 0, ...
                '[acbeam.config] cfg.roi.x must be a positive scalar. Got: %g', r.x);
            assert(isnumeric(r.y) && r.y > 0, ...
                '[acbeam.config] cfg.roi.y must be a positive scalar. Got: %g', r.y);
        end

        function check_proc_(p)
            assert(ismember(p.CSMCalculus, [0 1 2]), ...
                '[acbeam.config] cfg.proc.CSMCalculus must be 0, 1, or 2. Got: %g', p.CSMCalculus);
            assert(ismember(p.DiagonalRemove, [0 1]), ...
                '[acbeam.config] cfg.proc.DiagonalRemove must be 0 or 1. Got: %g', p.DiagonalRemove);
            assert(ismember(p.CW, [0 1]), ...
                '[acbeam.config] cfg.proc.CW must be 0 or 1. Got: %g', p.CW);
            assert(ismember(p.PSFNorm, [0 1]), ...
                '[acbeam.config] cfg.proc.PSFNorm must be 0 or 1. Got: %g', p.PSFNorm);
            assert(ismember(p.ArrayReduction, [0 1]), ...
                '[acbeam.config] cfg.proc.ArrayReduction must be 0 or 1. Got: %g', p.ArrayReduction);
            if p.ArrayReduction == 1
                assert(~isempty(p.MicSetting) && isnumeric(p.MicSetting), ...
                    '[acbeam.config] cfg.proc.MicSetting must be a non-empty numeric vector when ArrayReduction = 1.');
            end
            assert(ismember(p.BWCalculus, [0 1]), ...
                '[acbeam.config] cfg.proc.BWCalculus must be 0 or 1. Got: %g', p.BWCalculus);
            assert(ismember(p.BWField, [0 1]), ...
                '[acbeam.config] cfg.proc.BWField must be 0 or 1. Got: %g', p.BWField);
        end

        function check_compute_(c)
            assert(islogical(c.use_gpu) || ismember(c.use_gpu, [0 1]), ...
                '[acbeam.config] cfg.compute.use_gpu must be true or false.');
            assert(isnumeric(c.gpu_device) && isscalar(c.gpu_device) && c.gpu_device >= 1 && mod(c.gpu_device,1) == 0, ...
                '[acbeam.config] cfg.compute.gpu_device must be a positive integer. Got: %g', c.gpu_device);
            assert(islogical(c.fallback_cpu) || ismember(c.fallback_cpu, [0 1]), ...
                '[acbeam.config] cfg.compute.fallback_cpu must be true or false.');
        end

        function check_plot_(p)
            assert(isnumeric(p.DR) && isscalar(p.DR) && p.DR > 0, ...
                '[acbeam.config] cfg.plot.DR must be a positive scalar. Got: %g', p.DR);
            assert(numel(p.fLimits) == 2 && p.fLimits(1) < p.fLimits(2), ...
                '[acbeam.config] cfg.plot.fLimits must be [fmin fmax] with fmin < fmax.');
            assert(numel(p.xl) == 2 && p.xl(1) < p.xl(2), ...
                '[acbeam.config] cfg.plot.xl must be [xmin xmax] with xmin < xmax.');
            assert(numel(p.yl) == 2 && p.yl(1) < p.yl(2), ...
                '[acbeam.config] cfg.plot.yl must be [ymin ymax] with ymin < ymax.');
            assert(ismember(p.nOctave, [0 3 12]), ...
                '[acbeam.config] cfg.plot.nOctave must be 0, 3, or 12. Got: %g', p.nOctave);
        end

    end % private static methods

end % classdef
