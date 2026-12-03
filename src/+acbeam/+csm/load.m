function CSM = load(run_file, cfg, options)
% ACBEAM.CSM.LOAD  Loads a precomputed CSM from disk.
%
% USAGE
%   CSM = acbeam.csm.load(run_file, cfg)            load full CSM [M x M x Nf]
%   CSM = acbeam.csm.load(run_file, cfg, k=5)       load single frequency slice [M x M]
%   CSM = acbeam.csm.load(run_file, cfg, k=-1)      return the matfile object reference
%
% DESCRIPTION
%   Resolves the CSM file path from run_file and cfg (using the same
%   naming convention as acbeam.csm.build), then loads either the full
%   matrix or a single frequency slice k.
%
%   When k > 0, uses MATLAB's matfile() for partial loading — only the
%   requested slice is read from disk, avoiding loading the full [M x M x Nf]
%   matrix into memory. This is the recommended pattern inside the
%   beamforming frequency loop.
%
%   When k = 0 (default), the full CSM is loaded into memory. Use this
%   when processing all frequencies at once or when memory allows.
%
% INPUT
%   run_file   (1,1) string        full path to the original raw data .mat
%                                  used to resolve the CSM file path
%   cfg        (1,1) acbeam.config configuration object
%
% OPTIONS (name-value)
%   k          (1,1) int16         frequency slice index (1-based)
%                                    0 = load full CSM (default)
%                                    k > 0 = load only slice k → [M x M]
%                                   -1 = return the matfile object reference
%
% OUTPUT
%   CSM        {double or matfile} [M x M x Nf] if k=0, [M x M] if k>0, matfile if k=-1
%
% EXAMPLE
%   cfg = acbeam.config();
%   cfg.freq.SampleRate   = 51200;
%   cfg.freq.BlockOverlap = 0.75;
%   %
%   % load full CSM
%   CSM = acbeam.csm.load('data/run01.mat', cfg);
%   %
%   % load frequency by frequency inside beamforming loop
%   fvec = cfg.freqVector;
%   for k = 1:numel(fvec)
%       CSM_k = acbeam.csm.load('data/run01.mat', cfg, k=k);
%       % ... beamforming at frequency fvec(k)
%   end
%
% SEE ALSO
%   acbeam.csm.build, acbeam.csm.diagRemove, acbeam.csm.coherenceWeighting

    arguments (Input)
        run_file (1,1) string
        cfg      (1,1) acbeam.config
        options.k        (1,1) int16   = int16(0)    % default: load full CSM
    end

    arguments (Output)
        CSM {acbeam.utils.mustBeMatrixOrMatFile}
    end

    % ------------------------------------------------------------------
    % Resolve CSM file path (mirrors naming convention in build.m)
    % ------------------------------------------------------------------
    [filepath, name, ~] = fileparts(run_file);
    if filepath == ""
        dirpath = fullfile(pwd, name);
    else
        dirpath = fullfile(filepath, name);
    end
    nameCSM  = sprintf('CSM_%dHz_Overlap_%.2f_%s.mat', ...
                       round(cfg.freq.SampleRate), cfg.freq.BlockOverlap, name);
    csm_path = fullfile(dirpath, nameCSM);

    % Fallback 1: if run_file is already a direct path to a CSM .mat file
    if ~isfile(csm_path) && isfile(run_file) && endsWith(run_file, '.mat', 'IgnoreCase', true)
        if startsWith(name, 'CSM_', 'IgnoreCase', true)
            csm_path = char(run_file);
        else
            vars = who('-file', run_file);
            if ismember('CSM', vars)
                csm_path = char(run_file);
            end
        end
    end

    % Fallback 2: if exact csm_path does not exist, search dirpath for any matching CSM file
    if ~isfile(csm_path) && isfolder(dirpath)
        items = dir(fullfile(dirpath, sprintf('CSM_*_%s.mat', name)));
        if isempty(items)
            items = dir(fullfile(dirpath, 'CSM_*.mat'));
        end
        if ~isempty(items)
            csm_path = fullfile(dirpath, items(1).name);
        end
    end

    if ~isfile(csm_path)
        error('[acbeam.csm.load] CSM file not found: %s\n  Run acbeam.csm.build first.', csm_path);
    end

    % ------------------------------------------------------------------
    % Load — partial (single slice) or full
    % ------------------------------------------------------------------
    k = options.k;
    if k > 0
        % partial load via matfile: reads only slice k from HDF5
        % much faster and memory-efficient inside a frequency loop
        m   = matfile(csm_path);
        CSM = m.CSM(:, :, k);               % [M x M]
    elseif k == 0
        % full load: reads entire [M x M x Nf] into memory
        tmp = load(csm_path, 'CSM');
        CSM = tmp.CSM;                       % [M x M x Nf]
    elseif k == -1
        % Return the reference object create by matfile
        CSM   = matfile(csm_path);
    end
end