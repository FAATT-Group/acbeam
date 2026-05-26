function [b_k,mesh,matFileObj] = map(run_file,cfg, options)
    %PLOTMAP Summary of this function goes here
    %   Detailed explanation goes here
    arguments (Input)
        run_file (1,1) string
        cfg acbeam.config
        options.method (1,1) string {mustBeMember(options.method, "CBF")} = 'CBF'
        options.k int16 = 0;
        options.todB logical = true
        options.plot logical = false
    end
    
    arguments (Output)
        b_k (:,:) double
        mesh struct
        matFileObj matlab.io.MatFile
    end
    
    % ------------------------------------------------------------------
    % Resolve input path
    % ------------------------------------------------------------------
    [filepath, name, ~] = fileparts(run_file);
    dirpath = fullfile(filepath, name, options.method);
    
    if isequal(options.method,'CBF')
        nameFile   = sprintf(['CBF_%dHz_Overlap_%.2f_' ...
                                'Lxy_%.3f_%.3fm_dxy_%.3f_%.3fm_Cxy_%.3f_%.3f_z_%.3fm' ...
                                '_%s.mat'], ...
                                cfg.freq.SampleRate, cfg.freq.BlockOverlap, ...
                                cfg.mesh.Lx,cfg.mesh.Ly,cfg.mesh.gridx,cfg.mesh.gridy,...
                                cfg.mesh.Cx,cfg.mesh.Cy,cfg.mesh.z,...
                                name);
    end
    dataPath = fullfile(dirpath,nameFile);

    if ~exist(dataPath,"file")
        error('[acbeam.results.map] %s file not found: %s\n  Run acbeam.algorithms.%s first.', ...
            options.method, dataPath, lower(options.method));
    end

    mfData = matfile(dataPath);
    
    % ------------------------------------------------------------------
    % Select Partial data
    % ------------------------------------------------------------------
    % Load beamforming map
    if options.k > 0
        b_k = abs(mfData.b(:,:,options.k));
    else
        b_k = abs(mfData.b);
    end

    % ------------------------------------------------------------------
    % Convert to dB
    % - The Power spectrum density has dimension of [Pa^2/Hz]
    % - For dimensional agreement, the reference pressure needs to have 
    % dimension of [Pa/sqrt(Hz)]
    % Therefore, after the tranformation the PSD has dimension of [dB]
    % ------------------------------------------------------------------
    
    Pref = 20*10^(-6);                                                      % [Pa/sqrt(Hz)] 
    if options.todB
        b_k = 10*log10(b_k/(Pref^2));
    end
    % Load mesh data from the mat file
    mesh = mfData.mesh;

    if nargout ==3
        matFileObj = mfData;
    end

end