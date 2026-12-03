classdef AlgorithmRunner < handle
% ACBEAM.INTERNAL.ALGORITHMRUNNER  Generic runner for beamforming algorithms.
%
% Orchestrates device selection (GPU/CPU fallback), on-demand frequency batching,
% steering vector evaluation, CSM loading/preprocessing, kernel execution, and
% immediate 1:1 disk checkpointing via CheckpointManager.
%
% USAGE (Internal):
%   acbeam.internal.AlgorithmRunner.execute(methodName, kernelFunc, ...
%       run_file, array, mesh, cfg, options);
%
% SEE ALSO
%   acbeam.internal.CheckpointManager, acbeam.algorithms.cbf

    methods (Static)
        function execute(methodName, kernelFunc, run_file, array, mesh, cfg, options)
            arguments
                methodName (1,1) string
                kernelFunc function_handle
                run_file   (1,1) string
                array      (:,3) double
                mesh       struct
                cfg        (1,1) acbeam.config
                options    struct = struct()
            end

            callerTag = sprintf('acbeam.algorithms.%s', lower(methodName));

            % Normalize options
            if ~isfield(options, 'data'),         options.data = [];                 end
            if ~isfield(options, 'saveBatch'),    options.saveBatch = 64;            end
            if ~isfield(options, 'startFrom'),    options.startFrom = "firstFreq";   end
            if ~isfield(options, 'steeringFunc'), options.steeringFunc = [];         end
            if ~isfield(options, 'dirpath'),      options.dirpath = "";              end

            options.startFrom = string(options.startFrom);

            % ------------------------------------------------------------------
            % Resolve output destination
            % ------------------------------------------------------------------
            [filepath, name, ~] = fileparts(run_file);
            if options.dirpath ~= ""
                dirpathMethod = options.dirpath;
            elseif filepath == ""
                dirpathMethod = fullfile(pwd, name, char(methodName));
            else
                dirpathMethod = fullfile(filepath, name, char(methodName));
            end
            [~, ~, ~] = mkdir(dirpathMethod);

            [nameMethod, save_path] = acbeam.utils.filename(cfg, name, char(methodName), dirpath=dirpathMethod);

            % ------------------------------------------------------------------
            % Parameters
            % ------------------------------------------------------------------
            fvec = cfg.freqVector;
            Nf   = numel(fvec);
            Ny   = mesh.gridSize(1);
            Nx   = mesh.gridSize(2);

            % ------------------------------------------------------------------
            % Checkpoint Manager & Resumption (before any CSM work, so that
            % completed runs exit without recomputing or reloading the CSM)
            % ------------------------------------------------------------------
            cpm = acbeam.internal.CheckpointManager(save_path, options.startFrom, callerTag);
            [startFrom, k0] = cpm.prepare(Nf, options.saveBatch);

            if k0 > Nf
                fprintf('[%s] All %d frequencies already computed. Skipping %s.\n', ...
                    callerTag, Nf, nameMethod);
                return;
            end

            % ------------------------------------------------------------------
            % CSM: compute if requested, then load matfile object for partial reading
            % ------------------------------------------------------------------
            if cfg.proc.CSMCalculus
                if isempty(options.data)
                    acbeam.csm.build(run_file, cfg);
                else
                    acbeam.csm.build(run_file, options.data, cfg);
                end
            end
            CSM = acbeam.csm.load(run_file, cfg, 'k', -1);

            % Compute PSF on fresh runs and release it from GPU/RAM right after
            % saving, so the full [Ny x Nx x Nf] array does not stay resident
            % during the beamforming loop
            if isequal(startFrom, "firstFreq")
                PSF = acbeam.array.psf(array, mesh, cfg);
                cpm.initStorage(Ny, Nx, Nf, fvec, mesh, cfg.mesh.z, PSF);
                clear PSF;
            end

            % ------------------------------------------------------------------
            % Device selection (GPU / CPU Fallback)
            % ------------------------------------------------------------------
            use_gpu = cfg.compute.use_gpu;
            if use_gpu
                try
                    g = gpuArray(ones(2)); %#ok<NASGU>
                    fprintf('[%s] Running on GPU (device %d).\n', callerTag, cfg.compute.gpu_device);
                    clear g
                catch ME
                    if cfg.compute.fallback_cpu
                        warning('[%s] GPU unavailable: %s. Falling back to CPU.', callerTag, ME.message);
                        use_gpu = false;
                        cfg.compute.use_gpu = false;
                    else
                        rethrow(ME);
                    end
                end
            end

            % ------------------------------------------------------------------
            % Pre-evaluated conditional operations
            % ------------------------------------------------------------------
            % Steering function
            if isempty(options.steeringFunc)
                steeringFunc = @acbeam.steering.monopole;
            else
                steeringFunc = options.steeringFunc;
            end

            % Diagonal removal
            if cfg.proc.DiagonalRemove
                apply_dr = @acbeam.csm.diagRemove;
            else
                apply_dr = @(x) x;
            end

            % Coherence weighting
            if cfg.proc.CW
                apply_cw = @(CSM_k, H_k) H_k .* acbeam.csm.coherenceWeighting(CSM_k);
            else
                apply_cw = @(~, H_k) H_k;
            end

            % HardWall - discount 6 dB if antenna is mounted on a hard wall
            DC = 1;
            if cfg.proc.HardWall
                DC = 10^(-0.6);
            end

            % ------------------------------------------------------------------
            % Execution loop with 1:1 batch checkpointing
            % ------------------------------------------------------------------
            batchFreq = options.saveBatch;
            if k0 > 1
                fprintf('[%s] Resuming %s loop from frequency %d/%d (batch=%d)...\n', ...
                    callerTag, methodName, k0, Nf, batchFreq);
            else
                fprintf('[%s] Starting %s loop (%d frequencies, batch=%d)...\n', ...
                    callerTag, methodName, Nf, batchFreq);
            end
            t0 = tic;

            for kb = k0:batchFreq:Nf
                k_end = min(kb + batchFreq - 1, Nf);

                % CSM batch slice
                CSM_raw = CSM.CSM(:, :, kb:k_end);
                if use_gpu
                    CSM_k = acbeam.utils.to_device(CSM_raw, cfg);
                else
                    CSM_k = CSM_raw;
                end

                % Steering vector batch evaluated on-demand
                H_k = steeringFunc(array, mesh, cfg, frequency=fvec(kb:k_end), normalized=true, verbose=false);
                H_k = apply_cw(CSM_k, H_k);

                % Preprocess CSM
                CSM_k = apply_dr(CSM_k) .* DC;

                % Pure numerical kernel execution
                b_k = kernelFunc(CSM_k, H_k, cfg);

                % Reshape to 2D grid slice(s)
                b_k = reshape(b_k, Ny, Nx, []);

                % Flush batch to disk (1:1 coupling) and update latestFreqIdx
                cpm.writeBatch(kb, k_end, b_k, Nf);
            end

            elapsed = toc(t0);
            fprintf('[%s] Done in %.1f s. Saved to: %s\n', callerTag, elapsed, save_path);
        end
    end
end
