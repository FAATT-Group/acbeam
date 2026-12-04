classdef config
% ACBEAM.CONFIG  Centralized configuration object for the beamforming library.
%
% USAGE
%   cfg = acbeam.config()              create object with default values
%   cfg = acbeam.config.default()      same as above (explicit static call)
%   acbeam.config.validate(cfg)        check consistency of all fields
%   acbeam.config.print(cfg)           print formatted summary
%
% PROPERTIES (configurable)
%   cfg.physics   physical and acquisition parameters
%   cfg.freq      frequency definition (nfft-based)
%   cfg.mesh      scan plane geometry
%   cfg.roi       region of interest
%   cfg.proc      CBF processing options
%   cfg.compute   CPU/GPU execution settings
%   cfg.plot      visualization and export options
%
% DEPENDENT PROPERTIES (read-only, computed from cfg.freq)
%   cfg.freqResolution   frequency bin width                    [Hz]
%   cfg.freqVector       one-sided frequency vector (filtered)  [Hz]
%
% EXAMPLE
%   cfg = acbeam.config();
%   cfg.physics.c        = 343.5;
%   cfg.freq.SampleRate  = 51200;
%   cfg.freq.nfft        = 16384;
%   cfg.freq.fRange      = [500 8000];
%   cfg.mesh.z           = 1.220;
%   acbeam.config.validate(cfg);
%   acbeam.config.print(cfg);
%
%   % computed properties — no input needed
%   cfg.freqResolution       % → 3.125 Hz
%   cfg.freqVector           % → [500, 503.125, ..., 8000] Hz
%   cfg.numberOfBlocks(N)    % → number of blocks for N samples
%
% REFERENCES
%   Original implementation:
%     InputDataFile_r2025.m — USP Sao Carlos / Silent Aircraft Project
%
%   % ------------------------------------------------------------------ %
%   % Add your references here:                                           %
%   %                                                                     %
%   %                                                                     %
%   %                                                                     %
%   % ------------------------------------------------------------------ %

    % =====================================================================
    properties
    % =====================================================================

        % ------------------------------------------------------------------
        % Physics and acquisition
        % ------------------------------------------------------------------
        physics = struct(...
            'c',         343.0, ... % speed of sound                      [m/s]
            'Mach',      0,     ... % Mach number (convective correction)  [—]
            'U',         0,     ... % freestream velocity                  [m/s]
            'ArrayUnit', 1      ... % microphone coordinate unit
            )                       %   1 = meters (default) | 2 = inches

        % ------------------------------------------------------------------
        % Frequency definition
        % ------------------------------------------------------------------
        freq = struct(...
            'SampleRate',       51200,   ... % acquisition sample rate              [Hz]
            'nfft',             16384,   ... % FFT block size
            ...                              % fResolution = SampleRate/nfft        [Hz]
            ...                              % use powers of 2: 4096,8192,16384,32768
            'BlockOverlap',     0.75,    ... % block overlap fraction               [0–1]
            'DataFraction',     1.0,     ... % fraction of total acquisition time   [0–1]
            'fRange',           [0 Inf], ... % frequency range to retain            [Hz]
            ...                              % Inf = Nyquist — applied BEFORE CSM
            'window',           'hanning', ... % spectral window function
            'customFreqVector', []       ... % custom arbitrary frequency vector    [Hz]
            )                            % options: 'hann','hamming','rectwin'

        % ------------------------------------------------------------------
        % Scan plane geometry
        % ------------------------------------------------------------------
        mesh = struct(...
            'Lx',            1.000, ... % minimum scan plane width  (x)        [m]
            'Ly',            1.000, ... % minimum scan plane height (y)        [m]
            'z',             1.000, ... % array-to-scan-plane distance         [m]
            'Cx',                0, ... % scan plane center position in x      [m]
            'Cy',                0, ... % scan plane center position in y      [m]
            'MeshExtension', 0.0,   ... % mesh extension factor                [—]
            'gridx',          0.04, ... % grid spacing in x                    [m]
            'gridy',          0.04, ... % grid spacing in y                    [m]
            'type',   'rectangular',... % mesh type
                                    ...    % 'rectangular' = uniform grid (default)
                                    ...    % function_handle = custom mesh function
            'forceIncludeCenter', true ... % force odd number of points to include center
            )                               
                                        
        % ------------------------------------------------------------------
        % Region of interest (ROI)
        % ------------------------------------------------------------------
        roi = struct(...
            'Rx',      0.300, ... % ROI width  (x direction)                   [m]
            'Ry',      0.300, ... % ROI height (y direction)                   [m]
            'DeltaX', 0,     ... % ROI center offset in x                     [m]
            'DeltaY', 0,     ... % ROI center offset in y                     [m]
            'tag',    ""     ... % optional ROI identifier/tag (e.g. 'prop', 'airfoil')
            )

        % ------------------------------------------------------------------
        % CBF processing options
        % ------------------------------------------------------------------
        proc = struct(...
            'CSMCalculus',    0,  ... % CSM computation mode
            ...                       %   0 = load existing file (default)
            ...                       %   1 = compute
            'DiagonalRemove', 1,  ... % CSM main diagonal removal
            ...                       %   0 = keep | 1 = remove (default)
            'CW',             0,  ... % coherence weighting (array shading)
            ...                       %   0 = disabled (default) | 1 = enabled
            'PSFNorm',        1,  ... % PSF normalization of ROI spectra (acbeam.results.spectrum)
            ...                       %   0 = none | 1 = normalized by the ROI-integrated PSF (default)
            'PSFCenter',      "mesh", ... % position of the unit source of the PSF
            ...                       %   "mesh" = mesh centre (default, original methodology)
            ...                       %   "roi"  = ROI centre
            'PSFSteering',    "phase", ... % steering vectors of the PSF
            ...                       %   "phase"    = phase-only, no flow, 1/M, unit peak
            ...                       %                (default, original methodology)
            ...                       %   "monopole" = acbeam.steering.monopole, as the map
            ...                       %                (Mach, amplitude R_on/R_mn, normalization)
            ...                       %   "mesh" + "phase" uses the PSF stored in the CBF file
            'ArrayReduction', 0,  ... % microphone array reduction
            ...                       %   0 = full array (default) | 1 = subset
            'MicSetting',     [], ... % mic indices to keep (if ArrayReduction=1)
            ...                       %   e.g. [1 3 7 12 24]
            'BWCalculus',     0,  ... % beamwidth computation
            ...                       %   0 = load BW.mat (default) | 1 = compute
            'BWField',        0,  ... % field assumption for beamwidth
            ...                       %   0 = far field (default) | 1 = near field
            'HardWall',       1,  ... % discount -6dB if the antenna are positioned on wall
            ...                       %   1 = on wall (default) | 0 = free
            'namingStyle',    'compact' ... % output filename format: 'compact' (default, short tokens) | 'clean' (descriptive) | 'legacy' (with run name)
            )

        % ------------------------------------------------------------------
        % CPU / GPU execution
        % ------------------------------------------------------------------
        compute = struct(...
            'use_gpu',      false, ... % enable GPU acceleration
            ...                        %   false = CPU only (default)
            ...                        %   true  = use gpuArray()
            ...                        %           requires Parallel Computing Toolbox
            'gpu_device',   1,     ... % GPU device index (if multiple GPUs)
            'fallback_cpu', true,  ... % on GPU failure:
            ...                        %   true  = warn + continue on CPU (default)
            ...                        %   false = throw error and stop
            'compressOutput', true ... % HDF5 compression of the CBF/DBF map files
            )                          %   true  = compressed (default, smaller files)
                                       %   false = uncompressed: much faster writes and
                                       %           partial reads, files about 1.5x larger

        % ------------------------------------------------------------------
        % Visualization and export
        % ------------------------------------------------------------------
        plot = struct(...
            'DR',            6,          ... % acoustic map dynamic range          [dB]
            'MapColor',      1,          ... % colormap: 0=grayscale | 1=autumn
            'SaveMaps',      2,          ... % export format
            ...                              %   0=none | 1=pdf | 2=png | 3=eps
            ...                              %   4=fig  | 5=svg | 6=all
            'PlotMaps',      0,          ... % display maps: 0=no | 1=yes
            'PlotSpectrum',  1,          ... % display spectrum: 0=no | 1=yes
            'fLimits',       [0 20000],  ... % frequency axis limits               [Hz]
            'PSDLimits',     [0 100],    ... % PSD axis limits                     [dB]
            'SaveSpectrum',  2,          ... % spectrum export (same codes as SaveMaps)
            'nOctave',       0,          ... % octave band averaging
            ...                              %   0=narrowband | 3=1/3oct | 12=1/12oct
            'xl',            [-0.5 0.5], ... % map x-axis display limits           [m]
            'yl',            [-0.5 0.5], ... % map y-axis display limits           [m]
            'ColormapLimit', 0           ... % colormap limits
            )                                %   0=[auto] | [lo hi]=fixed e.g.[33 55]

    end % properties


    % =====================================================================
    properties (Dependent)
    % =====================================================================
    % Read-only. Computed on-the-fly from cfg.freq — no need to set them.

        freqResolution   % frequency bin width = SampleRate / nfft           [Hz]
        freqVector       % one-sided frequency vector filtered by fRange      [Hz]

    end % properties (Dependent)


    % =====================================================================
    methods
    % =====================================================================

        function obj = config()
        % CONFIG  Constructor — creates object with all default values.
        % All defaults are defined in the properties block above.
        % No arguments needed; override individual fields after construction.
        %
        %   cfg = acbeam.config();
        %   cfg.physics.c   = 343.5;
        %   cfg.freq.nfft   = 8192;
        end

        function obj = set.roi(obj, val)
            if ~isstruct(val)
                error('[acbeam.config] roi must be a struct.');
            end
            if ~isfield(val, 'DeltaX') || isempty(val.DeltaX)
                val.DeltaX = 0;
            end
            if ~isfield(val, 'DeltaY') || isempty(val.DeltaY)
                val.DeltaY = 0;
            end
            if ~isfield(val, 'tag')
                val.tag = "";
            end
            obj.roi = val;
        end


        function fres = get.freqResolution(obj)
        % FREQRESOLUTION  Frequency bin width [Hz].
        %   Computed as SampleRate / nfft (or mean spacing if customFreqVector is provided).
        %   Example: SampleRate=51200, nfft=16384 → fres = 3.125 Hz
            if isfield(obj.freq, 'customFreqVector') && ~isempty(obj.freq.customFreqVector)
                if numel(obj.freq.customFreqVector) > 1
                    fres = mean(diff(obj.freq.customFreqVector));
                else
                    fres = NaN;
                end
                return;
            end
            fres = obj.freq.SampleRate / obj.freq.nfft;
        end


        function fvec = get.freqVector(obj)
        % FREQVECTOR  One-sided frequency vector filtered by fRange [Hz].
        %   If customFreqVector is specified, returns it directly as a row vector.
        %   Otherwise, builds the full vector from DC to Nyquist filtered by fRange.
        %
        %   Example:
        %     cfg.freq.fRange = [500 8000];
        %     cfg.freqVector  % → [500, 503.125, ..., 8000] Hz

            if isfield(obj.freq, 'customFreqVector') && ~isempty(obj.freq.customFreqVector)
                fvec = obj.freq.customFreqVector(:).';
                return;
            end

            fs   = obj.freq.SampleRate;
            nfft = obj.freq.nfft;

            % full one-sided vector: DC to Nyquist
            fvec = (0 : nfft/2) * (fs / nfft);

            % resolve Inf upper bound to Nyquist
            flo = obj.freq.fRange(1);
            fhi = obj.freq.fRange(2);
            if isinf(fhi), fhi = fs / 2; end

            % retain only bins within [flo, fhi]
            fvec = fvec(fvec >= flo & fvec <= fhi);
        end


        function nblocks = numberOfBlocks(obj, nsamples)
        % NUMBEROFBLOCKS  Number of ensemble blocks for a given signal length.
        %
        %   nblocks = cfg.numberOfBlocks(nsamples)
        %
        %   Computes how many overlapping blocks of size nfft fit in a
        %   signal of length nsamples, given the configured BlockOverlap.
        %
        %   Example:
        %     cfg.freq.nfft         = 16384;
        %     cfg.freq.BlockOverlap = 0.75;
        %     cfg.numberOfBlocks(51200 * 60)   % 60 s at 51200 Hz

            arguments
                obj
                nsamples (1,1) double {mustBePositive, mustBeInteger}
            end

            BlockSize = obj.freq.nfft;
            Overlap   = obj.freq.BlockOverlap;
            nblocks   = floor((nsamples - BlockSize * Overlap) / ...
                              (BlockSize - Overlap * BlockSize));
        end

    end % methods


    % =====================================================================
    methods (Static)
    % =====================================================================

        function cfg = default()
        % DEFAULT  Returns a config object populated with all default values.
        % Equivalent to calling acbeam.config() directly.
        %
        %   cfg = acbeam.config.default();
            cfg = acbeam.config();
        end


        function validate(cfg)
        % VALIDATE  Checks configuration object consistency.
        % Throws a descriptive error if any field is missing or invalid.
        % Call this before running the pipeline to catch mistakes early.
        %
        %   acbeam.config.validate(cfg)

            acbeam.config.check_physics_(cfg.physics);
            acbeam.config.check_freq_(cfg.freq);
            acbeam.config.check_mesh_(cfg.mesh);
            acbeam.config.check_roi_(cfg.roi);
            acbeam.config.check_proc_(cfg.proc);
            acbeam.config.check_compute_(cfg.compute);
            acbeam.config.check_plot_(cfg.plot);

            fprintf('[acbeam.config] Configuration validated successfully.\n');
        end


        function print(cfg)
        % PRINT  Displays a formatted configuration summary in the Command Window.
        %
        %   acbeam.config.print(cfg)

            fs   = cfg.freq.SampleRate;
            fmax = cfg.freq.fRange(2);
            if isinf(fmax), fmax = fs / 2; end

            fprintf('\n%s\n', repmat('=', 1, 48));
            fprintf('  acbeam.config — summary\n');
            fprintf('%s\n',   repmat('=', 1, 48));
            fprintf('  Physics\n');
            fprintf('    c              = %.1f m/s\n',        cfg.physics.c);
            fprintf('    Mach           = %.4f\n',             cfg.physics.Mach);
            fprintf('    U              = %.2f m/s\n',         cfg.physics.U);
            fprintf('  Frequency\n');
            if isfield(cfg.freq, 'customFreqVector') && ~isempty(cfg.freq.customFreqVector)
                fprintf('    Type           = Custom (%d bins: %.1f to %.1f Hz)\n', ...
                    numel(cfg.freq.customFreqVector), min(cfg.freq.customFreqVector), max(cfg.freq.customFreqVector));
                fprintf('    SampleRate     = %d Hz\n',            fs);
                fprintf('    BlockOverlap   = %.2f\n',             cfg.freq.BlockOverlap);
            else
                fprintf('    SampleRate     = %d Hz\n',            fs);
                fprintf('    nfft           = %d\n',               cfg.freq.nfft);
                fprintf('    fResolution    = %.4f Hz\n',          cfg.freqResolution);
                fprintf('    fRange         = [%.1f  %.1f] Hz\n',  cfg.freq.fRange(1), fmax);
                fprintf('    BlockOverlap   = %.2f\n',             cfg.freq.BlockOverlap);
            end
            fprintf('    window         = %s\n',                   cfg.freq.window);
            fprintf('  Mesh\n');
            fprintf('    Lx x Ly        = %.3f x %.3f m\n',   cfg.mesh.Lx, cfg.mesh.Ly);
            fprintf('    Cx x Cy        = %.3f x %.3f m\n',   cfg.mesh.Cx, cfg.mesh.Cy);
            fprintf('    z              = %.3f m\n',           cfg.mesh.z);
            fprintf('    Gridx x Gridy  = %.3f x %.3f m\n',          cfg.mesh.gridx, cfg.mesh.gridy);
            fprintf('  ROI\n');
            fprintf('    Rx x Ry        = %.3f x %.3f m\n',   cfg.roi.Rx, cfg.roi.Ry);
            fprintf('  Processing\n');
            fprintf('    DiagonalRemove = %d\n',               cfg.proc.DiagonalRemove);
            fprintf('    CW             = %d\n',               cfg.proc.CW);
            fprintf('    PSFNorm        = %d\n',               cfg.proc.PSFNorm);
            if isfield(cfg.proc, 'PSFCenter')
                fprintf('    PSFCenter      = %s\n',               cfg.proc.PSFCenter);
            end
            if isfield(cfg.proc, 'PSFSteering')
                fprintf('    PSFSteering    = %s\n',               cfg.proc.PSFSteering);
            end
            fprintf('    HardWall       = %d\n',               cfg.proc.HardWall);
            fprintf('    namingStyle    = %s\n',               cfg.proc.namingStyle);
            fprintf('  Compute\n');
            fprintf('    use_gpu        = %d\n',               cfg.compute.use_gpu);
            if cfg.compute.use_gpu
            fprintf('    gpu_device     = %d\n',               cfg.compute.gpu_device);
            fprintf('    fallback_cpu   = %d\n',               cfg.compute.fallback_cpu);
            end
            if isfield(cfg.compute, 'compressOutput')
            fprintf('    compressOutput = %d\n',               cfg.compute.compressOutput);
            end
            fprintf('%s\n\n', repmat('=', 1, 48));
        end

    end % methods (Static) public


    % =====================================================================
    methods (Static, Access = private)
    % =====================================================================

        function check_physics_(p)
            assert(isnumeric(p.c) && isscalar(p.c) && p.c > 0, ...
                '[acbeam.config] physics.c must be a positive scalar. Got: %g', p.c);
            assert(isnumeric(p.Mach) && isscalar(p.Mach) && p.Mach >= 0 && p.Mach < 1, ...
                '[acbeam.config] physics.Mach must be in [0, 1). Got: %g', p.Mach);
            assert(ismember(p.ArrayUnit, [1 2]), ...
                '[acbeam.config] physics.ArrayUnit must be 1 (meters) or 2 (inches). Got: %g', p.ArrayUnit);
        end

        function check_freq_(f)
            has_custom = isfield(f, 'customFreqVector') && ~isempty(f.customFreqVector);
            if has_custom
                assert(isnumeric(f.customFreqVector) && isvector(f.customFreqVector) && ...
                       all(f.customFreqVector >= 0) && all(isfinite(f.customFreqVector)), ...
                    '[acbeam.config] freq.customFreqVector must be a non-negative finite numeric vector.');
                if numel(f.customFreqVector) > 1
                    assert(all(diff(f.customFreqVector) > 0), ...
                        '[acbeam.config] freq.customFreqVector must be strictly monotonically increasing (no duplicate or unordered frequencies).');
                end
            end
            assert(isnumeric(f.SampleRate) && isscalar(f.SampleRate) && f.SampleRate > 0, ...
                '[acbeam.config] freq.SampleRate must be a positive scalar. Got: %g', f.SampleRate);
            assert(f.BlockOverlap >= 0 && f.BlockOverlap < 1, ...
                '[acbeam.config] freq.BlockOverlap must be in [0, 1). Got: %g', f.BlockOverlap);
            assert(f.DataFraction > 0 && f.DataFraction <= 1, ...
                '[acbeam.config] freq.DataFraction must be in (0, 1]. Got: %g', f.DataFraction);
            if isfield(f, 'window') && ~isempty(f.window)
                assert(ismember(string(f.window), ["hann","hanning","hamming","rectwin"]), ...
                    '[acbeam.config] freq.window must be ''hann'', ''hanning'', ''hamming'', or ''rectwin''. Got: %s', string(f.window));
            end

            if ~has_custom
                assert(isnumeric(f.nfft) && isscalar(f.nfft) && f.nfft > 0 && mod(f.nfft,1) == 0, ...
                    '[acbeam.config] freq.nfft must be a positive integer. Got: %g', f.nfft);
                if bitand(f.nfft, f.nfft - 1) ~= 0
                    warning('[acbeam.config] freq.nfft = %d is not a power of 2. FFT efficiency is reduced. Consider: 4096, 8192, 16384, 32768.', f.nfft);
                end
                assert(numel(f.fRange) == 2, ...
                    '[acbeam.config] freq.fRange must have exactly 2 elements [fmin fmax].');
                assert(f.fRange(1) >= 0, ...
                    '[acbeam.config] freq.fRange(1) must be >= 0. Got: %g', f.fRange(1));
                assert(f.fRange(2) > f.fRange(1), ...
                    '[acbeam.config] freq.fRange(2) must be greater than fRange(1).');
                if ~isinf(f.fRange(2))
                    assert(f.fRange(2) <= f.SampleRate/2, ...
                        '[acbeam.config] freq.fRange(2) = %.1f Hz exceeds Nyquist (%.1f Hz).', ...
                        f.fRange(2), f.SampleRate/2);
                end
            end
        end

        function check_mesh_(m)
            assert(isnumeric(m.Lx) && m.Lx > 0, ...
                '[acbeam.config] mesh.Lx must be a positive scalar. Got: %g', m.Lx);
            assert(isnumeric(m.Ly) && m.Ly > 0, ...
                '[acbeam.config] mesh.Ly must be a positive scalar. Got: %g', m.Ly);
            assert(isnumeric(m.z) && isscalar(m.z) && m.z > 0, ...
                '[acbeam.config] mesh.z must be a positive scalar. Got: %g', m.z);
            assert(isnumeric(m.MeshExtension) && m.MeshExtension >= 0, ...
                '[acbeam.config] mesh.MeshExtension must be >= 0. Got: %g', m.MeshExtension);
            assert(acbeam.utils.mustBeTextOrFunction(m.type),...
                '[acbeam.config] mesh.type must be a string or function handle')
            assert(islogical(m.forceIncludeCenter),...
                   '[acbeam.config] mesh.forceIncludeCenter must be logical. Got: %g', m.forceIncludeCenter)
        end

        function check_roi_(r)
            assert(isnumeric(r.Rx) && r.Rx > 0, ...
                '[acbeam.config] roi.Rx must be a positive scalar. Got: %g', r.Rx);
            assert(isnumeric(r.Ry) && r.Ry > 0, ...
                '[acbeam.config] roi.Ry must be a positive scalar. Got: %g', r.Ry);
            if isfield(r, 'DeltaX') && ~isempty(r.DeltaX)
                assert(isnumeric(r.DeltaX) && isscalar(r.DeltaX), ...
                    '[acbeam.config] roi.DeltaX must be a numeric scalar.');
            end
            if isfield(r, 'DeltaY') && ~isempty(r.DeltaY)
                assert(isnumeric(r.DeltaY) && isscalar(r.DeltaY), ...
                    '[acbeam.config] roi.DeltaY must be a numeric scalar.');
            end
            if isfield(r, 'tag') && ~isempty(r.tag)
                assert(ischar(r.tag) || isstring(r.tag), ...
                    '[acbeam.config] roi.tag must be a char array or string.');
            end
            if isfield(r, 'name') && ~isempty(r.name)
                assert(ischar(r.name) || isstring(r.name), ...
                    '[acbeam.config] roi.name must be a char array or string.');
            end
        end

        function check_proc_(p)
            assert(ismember(p.CSMCalculus, [0 1]), ...
                '[acbeam.config] proc.CSMCalculus must be 0 or 1. Got: %g', p.CSMCalculus);
            assert(ismember(p.DiagonalRemove, [0 1]), ...
                '[acbeam.config] proc.DiagonalRemove must be 0 or 1. Got: %g', p.DiagonalRemove);
            assert(ismember(p.CW, [0 1]), ...
                '[acbeam.config] proc.CW must be 0 or 1. Got: %g', p.CW);
            assert(ismember(p.PSFNorm, [0 1]), ...
                '[acbeam.config] proc.PSFNorm must be 0 or 1. Got: %g', p.PSFNorm);
            if isfield(p, 'PSFCenter')
                assert(any(strcmpi(string(p.PSFCenter), ["mesh", "roi"])), ...
                    '[acbeam.config] proc.PSFCenter must be "mesh" or "roi".');
            end
            if isfield(p, 'PSFSteering')
                assert(any(strcmpi(string(p.PSFSteering), ["phase", "monopole"])), ...
                    '[acbeam.config] proc.PSFSteering must be "phase" or "monopole".');
            end
            % Options removed in favour of PSFCenter and PSFSteering
            assert(~isfield(p, 'PSFDiagonalRemove') || ~p.PSFDiagonalRemove, ...
                '[acbeam.config] proc.PSFDiagonalRemove was removed: use proc.PSFCenter and proc.PSFSteering.');
            assert(~isfield(p, 'PSFlegacy') || p.PSFlegacy, ...
                ['[acbeam.config] proc.PSFlegacy was removed: the original normalization is ' ...
                 'PSFCenter = "mesh" with PSFSteering = "phase" (default).']);
            assert(ismember(p.ArrayReduction, [0 1]), ...
                '[acbeam.config] proc.ArrayReduction must be 0 or 1. Got: %g', p.ArrayReduction);
            if p.ArrayReduction == 1
                assert(~isempty(p.MicSetting) && isnumeric(p.MicSetting), ...
                    '[acbeam.config] proc.MicSetting must be a non-empty numeric vector when ArrayReduction = 1.');
            end
            assert(ismember(p.BWCalculus, [0 1]), ...
                '[acbeam.config] proc.BWCalculus must be 0 or 1. Got: %g', p.BWCalculus);
            assert(ismember(p.BWField, [0 1]), ...
                '[acbeam.config] proc.BWField must be 0 or 1. Got: %g', p.BWField);
            assert(ismember(p.HardWall, [0 1]), ...
                '[acbeam.config] proc.HardWall must be 0 or 1. Got: %g', p.HardWall);
            assert(ischar(p.namingStyle) || isstring(p.namingStyle), ...
                '[acbeam.config] proc.namingStyle must be a char array or string.');
            assert(ismember(lower(string(p.namingStyle)), ["compact", "clean", "legacy"]), ...
                '[acbeam.config] proc.namingStyle must be ''compact'', ''clean'' or ''legacy''. Got: %s', string(p.namingStyle));
        end

        function check_compute_(c)
            assert(islogical(c.use_gpu) || ismember(c.use_gpu, [0 1]), ...
                '[acbeam.config] compute.use_gpu must be true or false.');
            assert(isnumeric(c.gpu_device) && isscalar(c.gpu_device) && ...
                   c.gpu_device >= 1 && mod(c.gpu_device,1) == 0, ...
                '[acbeam.config] compute.gpu_device must be a positive integer. Got: %g', c.gpu_device);
            assert(islogical(c.fallback_cpu) || ismember(c.fallback_cpu, [0 1]), ...
                '[acbeam.config] compute.fallback_cpu must be true or false.');
            if isfield(c, 'compressOutput')
                assert(islogical(c.compressOutput) || ismember(c.compressOutput, [0 1]), ...
                    '[acbeam.config] compute.compressOutput must be true or false.');
            end
        end

        function check_plot_(p)
            assert(isnumeric(p.DR) && isscalar(p.DR) && p.DR > 0, ...
                '[acbeam.config] plot.DR must be a positive scalar. Got: %g', p.DR);
            assert(numel(p.fLimits) == 2 && p.fLimits(1) < p.fLimits(2), ...
                '[acbeam.config] plot.fLimits must be [fmin fmax] with fmin < fmax.');
            assert(numel(p.xl) == 2 && p.xl(1) < p.xl(2), ...
                '[acbeam.config] plot.xl must be [xmin xmax] with xmin < xmax.');
            assert(numel(p.yl) == 2 && p.yl(1) < p.yl(2), ...
                '[acbeam.config] plot.yl must be [ymin ymax] with ymin < ymax.');
            assert(ismember(p.nOctave, [0 3 12]), ...
                '[acbeam.config] plot.nOctave must be 0, 3, or 12. Got: %g', p.nOctave);
        end

    end % methods (Static, Access = private)

end % classdef
