function [spec, freq, matFileObj] = spectrum(run_file,cfg, options)
%SPECTRUM Summary of this function goes here
%   Detailed explanation goes here
    arguments (Input)
        run_file (1,1) string
        cfg acbeam.config
        options.method (1,1) string {mustBeMember(options.method, "CBF")} = 'CBF'
        options.todB logical = true
        options.load logical = false
    end
    
    arguments (Output)
        spec (:,1) {mustBeNumeric}
        freq (:,1) {mustBeNumeric}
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
        error('[acbeam.results.spectrum] %s file not found: %s\n  Run acbeam.algorithms.%s first.', ...
            options.method, dataPath, lower(options.method));
    end

    mfData = matfile(dataPath);

    % ------------------------------------------------------------------
    % Resolve output path
    % ------------------------------------------------------------------
    nameSaveFile = strcat(['Spectrum_', nameFile]);
    dataSavePath = fullfile(dirpath, nameSaveFile);

    % ------------------------------------------------------------------
    % Resolve load condition
    % ------------------------------------------------------------------
    
    if options.load
        mf = matfile(dataSavePath);
        spec = mf.spectrum;
        freq = mf.frequency;

        if nargout == 3
            matFileObj = mf;
        end
        return
    end
    
    
    if exist(dataSavePath,"file")
        delete(dataSavePath);
    end

    % ------------------------------------------------------------------
    % PSF normalization reference index
    %
    % PSFNorm = 1 → use ROI reference  
    % PSFNorm = 0 → use 1 as reference 
    %
    % Note: DeltaROI does NOT affect PSF or steering computation.
    %       It only defines which grid point is the normalization ref.
    % ------------------------------------------------------------------
    mesh = mfData.mesh;
    ref_x = mesh.center(1) + cfg.roi.DeltaX;
    ref_y = mesh.center(2) + cfg.roi.DeltaY;

    Rx = cfg.roi.Rx;
    Ry = cfg.roi.Ry;
    roi_x_pos = mesh.X(1,:) <= ref_x + Rx/2 & mesh.X(1,:) >= ref_x - Rx/2;
    roi_y_pos = mesh.Y(:,1) <= ref_y + Ry/2 & mesh.Y(:,1) >= ref_y - Ry/2;
    
    roi = struct();
    roi.Rx = Rx;
    roi.Ry = Ry;
    roi.center = [ref_x, ref_y];
    roi.Xpos = roi_x_pos;
    roi.Ypos = roi_y_pos;
    
    % ------------------------------------------------------------------
    % Compute spectrum
    % ------------------------------------------------------------------
    
    b = mfData.b;
    PSF = mfData.PSF;
    
    freq = cfg.freqVector';
    PSFnorm = sum(PSF(roi_y_pos,roi_x_pos,:),[1 2]);
    PSFnorm = squeeze(PSFnorm);

    spec = sum(abs(b(roi_y_pos,roi_x_pos,:)),[1 2]);
    spec = squeeze(spec);
    if cfg.proc.PSFNorm
        spec = spec./PSFnorm;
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
        spec = 10*log10(spec/(Pref^2));
    end

    % ------------------------------------------------------------------
    % Save output matfile — enables partial writes per batch
    % ------------------------------------------------------------------
    
    mfSpec = matfile(dataSavePath);
    mfSpec.spectrum = spec;                           
    mfSpec.frequency= freq;
    mfSpec.mesh     = mesh;
    mfSpec.roi      = roi;
    mfSpec.z        = cfg.mesh.z;
    mfSpec.PSFNormVec  = PSFnorm;
    mfSpec.PSFNormBool = cfg.proc.PSFNorm; % 1 - if the normalization was applied
                                           % 0 - without normalization
    mfSpec.todB        = options.todB;     
    mfSpec.method      = options.method;

    if nargout ==3
        matFileObj = mfSpec;
    end
end