function nameFile = filename(cfg, name, method)
% ACBEAM.UTILS.CBF_FILENAME_  Resolves the standard CBF output filename.
%
% USAGE
%   nameFile = acbeam.utils.filename(cfg, name, method)
%
% DESCRIPTION
%   Builds the canonical filename for a beamforming output file based on
%   the processing parameters in cfg and the run name. Used internally by
%   acbeam.algorithms.cbf, acbeam.results.map and acbeam.results.spectrum
%   to ensure consistent file naming across the pipeline.
%
% INPUT
%   cfg     (1,1) acbeam.config   configuration object
%   name    (1,1) string          run name (from fileparts of run_file)
%   method  (1,1) string          beamforming method label
%                                   e.g. 'CBF', 'DAMAS', 'CLEAN'
%
% OUTPUT
%   nameFile  (1,1) string   filename with .mat extension
%
% EXAMPLE
%   [~, name, ~] = fileparts('data/run01.mat');
%   nameFile = acbeam.utils.cbf_filename_(cfg, name, 'CBF');
%   % → 'CBF_51200Hz_Overlap_0.75_Lxy_1.000_1.000m_dxy_0.040_0.040m_
%   %    Cxy_0.000_0.000_z_1.000m_run01.mat'
%
% SEE ALSO
%   acbeam.algorithms.cbf, acbeam.results.map, acbeam.results.spectrum

    arguments (Input)
        cfg    (1,1) acbeam.config
        name   (1,1) string
        method (1,1) string
    end

    nameFile = sprintf(['%s_%dHz_Overlap_%.2f_' ...
                        'Lxy_%.3f_%.3fm_dxy_%.3f_%.3fm_' ...
                        'Cxy_%.3f_%.3f_z_%.3fm_%s.mat'], ...
                        method, ...
                        cfg.freq.SampleRate, ...
                        cfg.freq.BlockOverlap, ...
                        cfg.mesh.Lx,   cfg.mesh.Ly, ...
                        cfg.mesh.gridx, cfg.mesh.gridy, ...
                        cfg.mesh.Cx,   cfg.mesh.Cy, ...
                        cfg.mesh.z, ...
                        name);
end