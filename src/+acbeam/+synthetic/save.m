function save_path = save(target_path, CSM, cfg)
% ACBEAM.SYNTHETIC.SAVE Save synthetic CSM to standard acbeam file format
%
%   save_path = acbeam.synthetic.save(target_path, CSM, cfg)
%
%   Saves the synthetic CSM [M x M x Nf] to disk in v7.3 format using the
%   standard folder and file naming structure so that algorithms (cbf, damas,
%   cleansc) can load it seamlessly with cfg.proc.CSMCalculus = 0.
%
%   Inputs:
%       target_path - File path or directory path identifying the case
%       CSM         - [M x M x Nf] Cross-Spectral Matrix
%       cfg         - acbeam.config object

arguments
    target_path (1, :) {mustBeTextScalar}
    CSM (:, :, :) double
    cfg (1, 1)
end

target_path = char(target_path);
[filepath, name, ~] = fileparts(target_path);
if filepath == ""
    filepath = pwd;
end
csm_folder = fullfile(filepath, name);
if ~isfolder(csm_folder)
    mkdir(csm_folder);
end

csm_file_name = sprintf('CSM_%dHz_Overlap_%.2f_%s.mat', ...
    round(cfg.freq.SampleRate), cfg.freq.BlockOverlap, name);
save_path = fullfile(csm_folder, csm_file_name);

% Safeguard against corrupted empty (0-byte) files from aborted runs
if exist(save_path, "file")
    info = dir(save_path);
    if ~isempty(info) && info.bytes == 0
        warning('[acbeam.synthetic.save] Found empty (0-byte) file at: %s. Removing corrupt file.', save_path);
        delete(save_path);
    end
end

% Validate dimension consistency between CSM and cfg.freqVector
Nf_csm = size(CSM, 3);
Nf_cfg = numel(cfg.freqVector);
assert(Nf_csm == Nf_cfg, ...
    '[acbeam.synthetic.save] Dimension mismatch: CSM has %d frequency slices, but cfg.freqVector has %d frequencies.', ...
    Nf_csm, Nf_cfg);

fprintf('[acbeam.synthetic.save] Saving synthetic CSM to: %s\n', save_path);
matObj = matfile(save_path, 'Writable', true);
matObj.CSM = CSM;
matObj.nfft = cfg.freq.nfft;
matObj.fRange = cfg.freq.fRange;
matObj.SampleRate = cfg.freq.SampleRate;
matObj.BlockOverlap = cfg.freq.BlockOverlap;
matObj.fvec = cfg.freqVector;

end
