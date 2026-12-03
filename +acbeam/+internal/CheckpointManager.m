classdef CheckpointManager < handle
% ACBEAM.INTERNAL.CHECKPOINTMANAGER  Manages v7.3 matfile persistence,
% self-healing against corrupt files, and incremental frequency batch checkpoints.
%
% This internal class is used by AlgorithmRunner and beamforming algorithms
% to decouple file I/O and recovery mechanics from numerical kernel execution.
%
% USAGE (Internal):
%   cpm = acbeam.internal.CheckpointManager(save_path, startFrom, callerName);
%   [startFrom, k0] = cpm.prepare(totalFreqs, saveBatch);
%   if isequal(startFrom, "firstFreq")
%       cpm.initStorage(Ny, Nx, totalFreqs, fvec, mesh, z, PSF);
%   end
%   cpm.writeBatch(kb, k_end, b_batch, totalFreqs);
%
% SEE ALSO
%   acbeam.internal.AlgorithmRunner, acbeam.algorithms.cbf

    properties (SetAccess = private)
        savePath    (1,1) string
        startFrom   (1,1) string = "firstFreq"
        callerName  (1,1) string = "acbeam.internal.CheckpointManager"
        matfileObj
    end

    methods
        function obj = CheckpointManager(savePath, startFrom, callerName)
            % CHECKPOINTMANAGER Constructor
            arguments
                savePath   (1,1) string
                startFrom  (1,1) string = "firstFreq"
                callerName (1,1) string = "acbeam.internal.CheckpointManager"
            end
            obj.savePath = savePath;
            obj.startFrom = startFrom;
            obj.callerName = callerName;
        end

        function [startFrom, k0] = prepare(obj, totalFreqs, saveBatch)
            % PREPARE Validates file integrity, cleans corrupted/incomplete files,
            % and determines starting frequency index (k0).
            arguments
                obj        (1,1) acbeam.internal.CheckpointManager
                totalFreqs (1,1) double
                saveBatch  (1,1) double
            end

            % Self-healing: safeguard against 0-byte or corrupted files from aborted runs
            if exist(obj.savePath, "file")
                fileInfo = dir(obj.savePath);
                if ~isempty(fileInfo) && fileInfo.bytes == 0
                    warning('[%s] Found empty (0-byte) file at: %s. Removing corrupt file.', ...
                        obj.callerName, obj.savePath);
                    obj.safeDelete();
                    obj.startFrom = "firstFreq";
                elseif isequal(obj.startFrom, "firstFreq")
                    % Starting fresh: remove any previous file to guarantee clean HDF5 allocation
                    obj.safeDelete();
                elseif isequal(obj.startFrom, "latestFreq")
                    try
                        test_mf = matfile(obj.savePath, 'Writable', true);
                        idx_check = test_mf.latestFreqIdx;
                        if idx_check <= 0
                            clear test_mf;
                            warning('[%s] Incomplete file with latestFreqIdx <= 0: %s. Removing and recomputing.', ...
                                obj.callerName, obj.savePath);
                            obj.safeDelete();
                            obj.startFrom = "firstFreq";
                        elseif idx_check >= totalFreqs
                            % All frequencies already computed: signal early exit (k0 > totalFreqs)
                            clear test_mf;
                            startFrom = obj.startFrom;
                            k0 = totalFreqs + 1;
                            return;
                        else
                            % Verify the dataset chunk up to latestFreqIdx is readable and intact
                            test_b = test_mf.b(1, 1, idx_check); %#ok<NASGU>
                            clear test_mf test_b;
                        end
                    catch ME
                        clear test_mf;
                        warning('[%s] Incomplete or corrupt file detected (%s): %s. Removing and recomputing.', ...
                            obj.callerName, ME.message, obj.savePath);
                        obj.safeDelete();
                        obj.startFrom = "firstFreq";
                    end
                end
            end

            if ~exist(obj.savePath, "file")
                obj.startFrom = "firstFreq";
            end

            switch obj.startFrom
                case "firstFreq"
                    k0 = 1;
                case "latestFreq"
                    obj.matfileObj = matfile(obj.savePath, 'Writable', true);
                    saved_idx = obj.matfileObj.latestFreqIdx;
                    % If an older run initialized latestFreqIdx=1 on firstFreq before writing:
                    if saved_idx == 1 && saveBatch > 1 && totalFreqs > 1
                        saved_idx = 0;
                    end
                    k0 = saved_idx + 1;
                otherwise
                    error('acbeam:internal:CheckpointManager:unknownStartFrom', ...
                        'Unknown startFrom option: %s', obj.startFrom);
            end

            startFrom = obj.startFrom;
        end

        function initStorage(obj, Ny, Nx, Nf, fvec, mesh, z, PSF)
            % INITSTORAGE Pre-allocates v7.3 matfile storage for output fields.
            arguments
                obj  (1,1) acbeam.internal.CheckpointManager
                Ny   (1,1) double
                Nx   (1,1) double
                Nf   (1,1) double
                fvec (:,:) double
                mesh struct
                z    (1,1) double
                PSF
            end

            obj.matfileObj = matfile(obj.savePath, 'Writable', true);
            obj.matfileObj.b = complex(zeros(Ny, Nx, Nf, 'single'));
            obj.matfileObj.fvec = fvec;
            obj.matfileObj.mesh = mesh;
            obj.matfileObj.z = z;
            obj.matfileObj.PSF = gather(PSF);
            obj.matfileObj.latestFreqIdx = 0;
        end

        function writeBatch(obj, kb, k_end, b_batch, totalFreqs)
            % WRITEBATCH Writes processed frequency batch to disk and updates latestFreqIdx.
            arguments
                obj        (1,1) acbeam.internal.CheckpointManager
                kb         (1,1) double
                k_end      (1,1) double
                b_batch
                totalFreqs (1,1) double
            end

            b_batch = gather(b_batch);
            if totalFreqs == 1
                obj.matfileObj.b(:, :) = b_batch;
            else
                obj.matfileObj.b(:, :, kb:k_end) = b_batch;
            end
            obj.matfileObj.latestFreqIdx = k_end;
            fprintf('[%s]   written freqs %d–%d / %d\n', obj.callerName, kb, k_end, totalFreqs);
        end

        function safeDelete(obj)
            % SAFEDELETE Removes the checkpoint file, ignoring locked/missing-file errors.
            obj.matfileObj = [];
            try
                delete(obj.savePath);
            catch
            end
        end

        function idx = getLatestFreqIdx(obj)
            % GETLATESTFREQIDX Reads latestFreqIdx from matfile or returns 0.
            if isempty(obj.matfileObj)
                if exist(obj.savePath, "file")
                    obj.matfileObj = matfile(obj.savePath, 'Writable', true);
                    idx = obj.matfileObj.latestFreqIdx;
                else
                    idx = 0;
                end
            else
                idx = obj.matfileObj.latestFreqIdx;
            end
        end
    end
end
