function cfg = resolveDevice(cfg, caller)
% ACBEAM.UTILS.RESOLVEDEVICE  Checks once whether the configured GPU is usable.
%
% USAGE
%   cfg = acbeam.utils.resolveDevice(cfg, "acbeam.algorithms.cbf")
%
% DESCRIPTION
%   When cfg.compute.use_gpu is true, probes the GPU with a small gpuArray.
%   If the probe fails and cfg.compute.fallback_cpu is true, a warning is
%   issued and the returned cfg has use_gpu = false, so every later call
%   (acbeam.utils.to_device, steering vectors) runs on the CPU without
%   repeating the failure. If fallback_cpu is false, the error is rethrown.
%   Call it once before a computation loop; use acbeam.utils.to_device to
%   move each array.
%
% INPUT
%   cfg     (1,1) acbeam.config  configuration object
%   caller  (1,1) string         tag used in messages
%
% OUTPUT
%   cfg     (1,1) acbeam.config  copy with the effective use_gpu
%
% SEE ALSO
%   acbeam.utils.to_device

    arguments
        cfg    (1,1) acbeam.config
        caller (1,1) string = "acbeam"
    end

    if ~cfg.compute.use_gpu
        return
    end

    try
        g = gpuArray(ones(2)); %#ok<NASGU>
        fprintf('[%s] Running on GPU (device %d).\n', caller, cfg.compute.gpu_device);
    catch ME
        if cfg.compute.fallback_cpu
            warning('[%s] GPU unavailable: %s. Falling back to CPU.', caller, ME.message);
            cfg.compute.use_gpu = false;
        else
            rethrow(ME);
        end
    end
end
