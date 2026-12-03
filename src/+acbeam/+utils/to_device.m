function y = to_device(x, cfg)
% ACBEAM.UTILS.TO_DEVICE  Transfers an array to GPU if enabled in cfg.
%
% USAGE
%   y = acbeam.utils.to_device(x, cfg)
%
% DESCRIPTION
%   Transfers the input array to the configured GPU device when
%   cfg.compute.use_gpu is true. If the GPU is unavailable at runtime,
%   behaviour is controlled by cfg.compute.fallback_cpu:
%     true  = issue a warning and return x on CPU (default)
%     false = rethrow the GPU error and stop execution
%
%   On CPU (use_gpu = false), the function is a no-op and returns x
%   unchanged — safe to call unconditionally in all compute functions.
%
%   IMPORTANT: always capture the return value. MATLAB passes arguments
%   by value, so the input x is never modified in place:
%     x = acbeam.utils.to_device(x, cfg);   % correct
%     acbeam.utils.to_device(x, cfg);        % x unchanged — has no effect
%
% INPUT
%   x    array   numeric array to transfer (double, single, etc.)
%   cfg  (1,1) acbeam.config   configuration object
%
% OUTPUT
%   y    array   gpuArray if GPU enabled and available, otherwise x as-is
%
% NOTES
%   - Functions that receive the output of to_device should NOT restrict
%     their arguments block to type 'double', as this forces an implicit
%     gather back to CPU. Use untyped (:,:) instead.
%   - gather(y) is always safe to call on the output — it is a no-op
%     if y is already on CPU.
%
% EXAMPLE
%   cfg = acbeam.config();
%   cfg.compute.use_gpu    = true;
%   cfg.compute.gpu_device = 1;
%
%   CSM_k = acbeam.csm.load(run_file, cfg, k=k);
%   CSM_k = acbeam.utils.to_device(CSM_k, cfg);   % → gpuArray if GPU available
%   CSM_k = acbeam.csm.diagRemove(CSM_k);         % operates on GPU
%   CSM_k = gather(CSM_k);                         % back to CPU
%
% SEE ALSO
%   gpuArray, gather, gpuDevice

    arguments (Input)
        x    {mustBeNumeric}
        cfg  (1,1) acbeam.config
    end

    if ~cfg.compute.use_gpu
        % GPU disabled — return input unchanged
        y = x;
        return
    end

    try
        % gpuDevice(cfg.compute.gpu_device);
        y = gpuArray(x);
    catch ME
        if cfg.compute.fallback_cpu
            warning('[acbeam.utils.to_device] GPU unavailable (device %d): %s\n  Falling back to CPU.', ...
                    cfg.compute.gpu_device, ME.message);
            y = x;
        else
            rethrow(ME);
        end
    end

end