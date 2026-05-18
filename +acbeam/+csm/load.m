function CSM = load(run_file,cfg, k)
    %LOAD Summary of this function goes here
    %   Detailed explanation goes here
    arguments (Input)
        run_file string
        cfg acbeam.config
        k int16 = 0
    end
    
    arguments (Output)
        CSM double
    end
    fs = cfg.freq.SampleRate;
    Overlap = cfg.freq.BlockOverlap;
    [filepath, name, ~] = fileparts(run_file);
    dirpath = fullfile(filepath, name);
    
    nameCSM = sprintf('CSM_%dHz_Overlap_%.2f_%s.mat', fs, Overlap, name);
    
    CSM = matfile(fullfile(dirpath, nameCSM));
    CSM = CSM.CSM;
    if k > 0
        CSM = CSM(:, :, k);
    end
end