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
%       cfg         - Configuration struct

arguments
    target_path (1, :) char
    CSM (:, :, :) double
    cfg (1, 1)
end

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

fprintf('[acbeam.synthetic.save] Saving synthetic CSM to: %s\n', save_path);
matObj = matfile(save_path, 'Writable', true);
matObj.CSM = CSM;
matObj.nfft = cfg.freq.nfft;
matObj.fRange = cfg.freq.fRange;
matObj.SampleRate = cfg.freq.SampleRate;
matObj.BlockOverlap = cfg.freq.BlockOverlap;
matObj.fvec = cfg.freqVector;

end
