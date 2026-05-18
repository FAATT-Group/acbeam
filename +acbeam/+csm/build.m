function build(run_file,cfg)
    %BUILD Summary of this function goes here
    %   Detailed explanation goes here
    arguments (Input)
        run_file string
        cfg acbeam.config
    end
    
    %% Paths
    [filepath, name,~] = fileparts(run_file);
    dirpath = fullfile(filepath, name);
    [~, ~, ~] = mkdir(dirpath);
    %% FFT Parameters
    fs = cfg.freq.SampleRate;
    nfft = cfg.freq.nfft;
    Overlap = cfg.freq.BlockOverlap;
    noverlap = Overlap*nfft;
    win = window(str2func(cfg.freq.window), nfft);                              
    
    fmin = cfg.freq.fRange(1);
    fmax = cfg.freq.fRange(2);
    
    %% Store signals
    data = load(run_file);
    names = fieldnames(data);
    
    pp = cell(1,length(names));
    for i=1:length(names)
        pp{i} = data.(names{i}).y_values.values';
    end
    pp = cell2mat(pp);
    
    if cfg.compute.use_gpu
        pp = gpuArray(pp);
        win = gpuArray(win);
    end
    
    %% Perform CSM
    tic
    [CSM, freq] = cpsd(pp, pp, win, noverlap, nfft, fs,'mimo');
    pos = (freq >= fmin) & (freq <= fmax);
    CSM = CSM(pos, :, :);
    CSM = permute(CSM, [2 3 1]); %ijk -> kij
    toc
    %% Save CSM
    CSM = gather(CSM);
    nameCSM = sprintf('CSM_%dHz_Overlap_%.2f_%s.mat', fs, Overlap, name);
    
    save(fullfile(dirpath, nameCSM), 'CSM', '-v7.3');
end