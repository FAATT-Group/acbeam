function y = to_device(x,cfg)
%TO_DEVICE Summary of this function goes here
%   Detailed explanation goes here
    arguments (Input)
        x double
        cfg acbeam.config
    end
    
    arguments (Output)
        y double
    end
    
    if cfg.compute.use_gpu
        y = gpuArray(x);
    end
end