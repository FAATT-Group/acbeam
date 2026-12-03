classdef Checkpoint < handle
% ACBEAM.IO.CHECKPOINT  Disk persistence and resumption for beamforming methods.
%
% Owns the v7.3 output file of a method: allocation of the declared outputs,
% partial writes along a progress dimension (usually frequency), resumption
% from the last saved index, self-healing of empty/corrupt files and a
% parameter signature (meta) that prevents resuming a file computed with a
% different configuration.
%
% The method keeps its own computation loop and only calls this class to
% read and write the file. See acbeam.algorithms.cbf for a reference use.
%
% USAGE
%   ck = acbeam.io.Checkpoint(savePath, startFrom="latestFreq", ...
%            caller="acbeam.algorithms.cbf", meta=meta);
%   ck.declare("b", [Ny Nx Nf], class="single", complex=true, progressDim=3);
%   k0 = ck.prepare(Nf);
%   if ck.isDone, return; end
%   if ck.isFresh
%       ck.init(fvec=fvec, mesh=mesh, z=cfg.mesh.z, PSF=PSF);
%   end
%   for kb = k0:batch:Nf
%       ...
%       ck.write(kb:k_end, b=b_k);
%   end
%   ck.finalize();
%
% MODES
%   "batch" (default)  outputs are written in place after each call to
%                      write() and latestFreqIdx is updated, so an
%                      interrupted run resumes from the last written index.
%   "final"            outputs are written to <savePath>.partial.mat and the
%                      file is renamed to savePath only by finalize(). An
%                      interrupted run is discarded and restarted. Use it
%                      for methods whose result is only meaningful once
%                      complete (e.g. broadband estimates coupled across
%                      frequencies).
%
% FILE CONTRACT
%   Every file contains the declared outputs, the static variables passed
%   to init() (fvec, mesh, z and, when available, PSF), latestFreqIdx
%   (number of progress indices already written) and meta (method name,
%   schema version and the parameter signature). Files without meta are
%   treated as legacy files (written before acbeam.io.Checkpoint) and are
%   resumed without parameter check.
%
% META MISMATCH
%   When resuming (startFrom="latestFreq") a file whose meta.params differ
%   from the requested ones, the file is recomputed from scratch with a
%   warning (onMismatch="recompute", default) or an error is raised
%   (onMismatch="error").
%
% SEE ALSO
%   acbeam.io.Checkpoint.buildMeta, acbeam.algorithms.cbf,
%   acbeam.algorithms.dbf

    properties (Constant)
        SchemaVersion = 1
    end

    properties (SetAccess = private)
        savePath    (1,1) string
        startFrom   (1,1) string = "firstFreq"
        caller      (1,1) string = "acbeam.io.Checkpoint"
        meta        struct = struct()
        mode        (1,1) string = "batch"
        onMismatch  (1,1) string = "recompute"
        outputs     struct = struct('name', {}, 'size', {}, 'class', {}, ...
                                    'complex', {}, 'progressDim', {})
        total       (1,1) double = 0
        isDone      (1,1) logical = false   % all indices already on disk
        isFresh     (1,1) logical = true    % storage must be (re)initialized
        compress    (1,1) logical = true    % HDF5 compression of the file written by init()
    end

    properties (Access = private)
        matfileObj
    end

    properties (Dependent)
        writePath   % file actually written (savePath or the .partial file)
    end

    methods
        function obj = Checkpoint(savePath, options)
            arguments
                savePath (1,1) string
                options.startFrom  (1,1) string {mustBeMember(options.startFrom, ["firstFreq", "latestFreq"])} = "firstFreq"
                options.caller     (1,1) string = "acbeam.io.Checkpoint"
                options.meta       struct = struct()
                options.mode       (1,1) string {mustBeMember(options.mode, ["batch", "final"])} = "batch"
                options.onMismatch (1,1) string {mustBeMember(options.onMismatch, ["recompute", "error"])} = "recompute"
                options.compress   (1,1) logical = true
            end
            obj.savePath   = savePath;
            obj.startFrom  = options.startFrom;
            obj.caller     = options.caller;
            obj.meta       = options.meta;
            obj.mode       = options.mode;
            obj.onMismatch = options.onMismatch;
            obj.compress   = options.compress;
        end

        function p = get.writePath(obj)
            if obj.mode == "final"
                [d, n] = fileparts(obj.savePath);
                p = string(fullfile(d, n + ".partial.mat"));
            else
                p = obj.savePath;
            end
        end

        function declare(obj, name, sz, options)
            % DECLARE Registers an output array that grows along progressDim.
            %   ck.declare("b", [Ny Nx Nf], class="single", complex=true, progressDim=3)
            arguments
                obj  (1,1) acbeam.io.Checkpoint
                name (1,1) string
                sz   (1,:) double {mustBeInteger, mustBePositive}
                options.class       (1,1) string = "single"
                options.complex     (1,1) logical = true
                options.progressDim (1,1) double {mustBeInteger, mustBePositive} = numel(sz)
            end
            assert(options.progressDim <= numel(sz), ...
                'acbeam:io:Checkpoint:progressDim', ...
                'progressDim (%d) exceeds the number of dimensions of "%s".', options.progressDim, name);
            assert(~any(arrayfun(@(o) o.name == name, obj.outputs)), 'acbeam:io:Checkpoint:duplicate', ...
                'Output "%s" already declared.', name);
            obj.outputs(end+1) = struct('name', name, 'size', sz, 'class', options.class, ...
                'complex', options.complex, 'progressDim', options.progressDim);
        end

        function k0 = prepare(obj, total)
            % PREPARE Validates the existing file and returns the first index
            % to compute. Sets isDone (nothing left to compute) and isFresh
            % (init() must be called before writing).
            arguments
                obj   (1,1) acbeam.io.Checkpoint
                total (1,1) double {mustBeInteger, mustBePositive}
            end
            assert(~isempty(obj.outputs), 'acbeam:io:Checkpoint:noOutputs', ...
                'Declare at least one output before prepare().');
            obj.total   = total;
            obj.isDone  = false;
            obj.isFresh = true;
            k0 = 1;

            % A leftover .partial file is never resumed
            if obj.mode == "final" && isfile(obj.writePath)
                obj.deleteFile(obj.writePath);
            end

            if ~isfile(obj.savePath)
                return;
            end

            info = dir(obj.savePath);
            if info.bytes == 0
                warning('acbeam:io:Checkpoint:emptyFile', ...
                    '[%s] Found empty (0-byte) file at: %s. Removing corrupt file.', obj.caller, obj.savePath);
                obj.deleteFile(obj.savePath);
                return;
            end

            if obj.startFrom == "firstFreq"
                % Starting fresh: remove the previous file for a clean HDF5 allocation
                obj.deleteFile(obj.savePath);
                return;
            end

            % startFrom == "latestFreq": check integrity, parameters and progress
            try
                mf = matfile(obj.savePath, 'Writable', true);
                vars = who(mf);
                idx = mf.latestFreqIdx;
                hasMeta = ismember('meta', vars);
                if hasMeta
                    saved = mf.meta;
                else
                    saved = struct();
                end
            catch ME
                warning('acbeam:io:Checkpoint:corrupt', ...
                    '[%s] Incomplete or corrupt file detected (%s): %s. Removing and recomputing.', ...
                    obj.caller, ME.message, obj.savePath);
                obj.deleteFile(obj.savePath);
                return;
            end

            if hasMeta && ~obj.metaMatches(saved)
                msg = sprintf('[%s] File was computed with different parameters: %s.', obj.caller, obj.savePath);
                if obj.onMismatch == "error"
                    error('acbeam:io:Checkpoint:metaMismatch', '%s', msg);
                end
                warning('acbeam:io:Checkpoint:metaMismatch', '%s Recomputing.', msg);
                obj.deleteFile(obj.savePath);
                return;
            end

            if idx <= 0
                warning('acbeam:io:Checkpoint:noProgress', ...
                    '[%s] Incomplete file with latestFreqIdx <= 0: %s. Removing and recomputing.', ...
                    obj.caller, obj.savePath);
                obj.deleteFile(obj.savePath);
                return;
            end

            % Older runs initialized latestFreqIdx = 1 before writing anything
            if ~hasMeta && idx == 1 && total > 1
                idx = 0;
            end

            if idx >= total
                obj.isDone  = true;
                obj.isFresh = false;
                k0 = total + 1;
                return;
            end

            % Verify that every progressive output is readable at the last index
            try
                for o = obj.outputs
                    if idx > 0
                        sub = obj.subscripts(o, idx, true);
                        tmp = mf.(char(o.name))(sub{:}); %#ok<NASGU>
                    end
                end
            catch ME
                warning('acbeam:io:Checkpoint:corrupt', ...
                    '[%s] Incomplete or corrupt file detected (%s): %s. Removing and recomputing.', ...
                    obj.caller, ME.message, obj.savePath);
                obj.deleteFile(obj.savePath);
                return;
            end

            obj.matfileObj = mf;
            obj.isFresh = false;
            k0 = idx + 1;
        end

        function init(obj, varargin)
            % INIT Allocates the declared outputs and writes static variables.
            %   ck.init(fvec=fvec, mesh=mesh, z=z, PSF=PSF)
            % gpuArrays are gathered. Callers may clear large inputs (PSF)
            % right after this call.
            % With compress = false the file is created by save(-v7.3,
            % -nocompression): the HDF5 datasets are then stored without
            % deflate, and the later partial writes and reads skip the
            % compression of every chunk (about 8x faster for a 241 x 241
            % x 601 map, for a file about 1.5x larger).
            assert(obj.isFresh, 'acbeam:io:Checkpoint:notFresh', ...
                'init() is only valid after prepare() on a fresh run.');
            assert(mod(numel(varargin), 2) == 0, 'acbeam:io:Checkpoint:nameValue', ...
                'init() expects name-value pairs.');

            m = obj.meta;
            m.schema = obj.SchemaVersion;
            if obj.compress
                mf = matfile(obj.writePath, 'Writable', true);
                for o = obj.outputs
                    if o.complex
                        mf.(char(o.name)) = complex(zeros(o.size, char(o.class)));
                    else
                        mf.(char(o.name)) = zeros(o.size, char(o.class));
                    end
                end
                for i = 1:2:numel(varargin)
                    mf.(char(varargin{i})) = gather(varargin{i+1});
                end
                mf.meta = m;
                mf.latestFreqIdx = 0;
            else
                S = struct();
                for o = obj.outputs
                    if o.complex
                        S.(char(o.name)) = complex(zeros(o.size, char(o.class)));
                    else
                        S.(char(o.name)) = zeros(o.size, char(o.class));
                    end
                end
                for i = 1:2:numel(varargin)
                    S.(char(varargin{i})) = gather(varargin{i+1});
                end
                S.meta = m;
                S.latestFreqIdx = 0;
                save(obj.writePath, '-struct', 'S', '-v7.3', '-nocompression');
                clear S
                mf = matfile(obj.writePath, 'Writable', true);
            end
            obj.matfileObj = mf;
        end

        function write(obj, kRange, varargin)
            % WRITE Writes a contiguous block of progress indices and updates
            % latestFreqIdx.
            %   ck.write(kb:k_end, b=b_k)
            % Every declared output must be provided.
            assert(~isempty(obj.matfileObj), 'acbeam:io:Checkpoint:notReady', ...
                'Call prepare() (and init() on fresh runs) before write().');
            assert(isequal(kRange, kRange(1):kRange(end)), 'acbeam:io:Checkpoint:range', ...
                'kRange must be contiguous.');
            names = string(varargin(1:2:end));
            for o = obj.outputs
                i = find(names == o.name, 1);
                assert(~isempty(i), 'acbeam:io:Checkpoint:missingOutput', ...
                    'Output "%s" missing in write().', o.name);
                sub = obj.subscripts(o, kRange, false);
                obj.matfileObj.(char(o.name))(sub{:}) = gather(varargin{2*i});
            end
            obj.matfileObj.latestFreqIdx = kRange(end);
            if obj.mode == "batch"
                fprintf('[%s]   written freqs %d–%d / %d\n', obj.caller, kRange(1), kRange(end), obj.total);
            end
        end

        function finalize(obj)
            % FINALIZE Closes the file. In "final" mode, atomically moves the
            % .partial file to savePath.
            idx = obj.matfileObj.latestFreqIdx;
            obj.matfileObj = [];
            assert(idx >= obj.total, 'acbeam:io:Checkpoint:incomplete', ...
                'finalize() called with %d of %d indices written.', idx, obj.total);
            if obj.mode == "final"
                if isfile(obj.savePath)
                    delete(obj.savePath);
                end
                movefile(obj.writePath, obj.savePath);
            end
        end
    end

    methods (Access = private)
        function ok = metaMatches(obj, saved)
            % Only method name and parameters are compared, so files written
            % by other acbeam versions with the same physics are still resumed.
            ok = isfield(saved, 'method') && isfield(obj.meta, 'method') ...
                && isequal(string(saved.method), string(obj.meta.method));
            if ok && isfield(obj.meta, 'params')
                ok = isfield(saved, 'params') && isequaln(saved.params, obj.meta.params);
            end
        end

        function sub = subscripts(~, o, k, singleElement)
            % Index along progressDim. Trailing singleton dimensions are
            % dropped by MATLAB in the file, so they must not be indexed.
            nd = max(2, find(o.size ~= 1, 1, 'last'));
            if isempty(nd), nd = 2; end
            if singleElement
                sub = repmat({1}, 1, nd);
            else
                sub = repmat({':'}, 1, nd);
            end
            if o.progressDim <= nd
                sub{o.progressDim} = k;
            end
        end

        function deleteFile(obj, f)
            obj.matfileObj = [];
            try
                delete(f);
            catch
            end
        end
    end

    methods (Static)
        function m = buildMeta(method, cfg, array, mesh, extra)
            % BUILDMETA Parameter signature of a beamforming run.
            %   meta = acbeam.io.Checkpoint.buildMeta("CBF", cfg, array, mesh)
            %   meta = acbeam.io.Checkpoint.buildMeta("DBF", cfg, array, mesh, ...
            %              struct('dipole_axis', axis))
            % Includes everything that changes the computed values (frequency
            % vector, physics, scan grid, array, CSM preprocessing) and
            % excludes execution settings (GPU, batch size, naming style).
            arguments
                method (1,1) string
                cfg    (1,1) acbeam.config
                array  (:,3) double
                mesh   struct
                extra  struct = struct()
            end
            p = struct();
            p.fvec    = cfg.freqVector;
            p.freq    = cfg.freq;
            p.physics = cfg.physics;
            p.z       = cfg.mesh.z;
            p.X       = mesh.X;
            p.Y       = mesh.Y;
            p.array   = array;
            p.proc    = struct('DiagonalRemove', cfg.proc.DiagonalRemove, ...
                               'CW', cfg.proc.CW, 'HardWall', cfg.proc.HardWall);
            p.method  = extra;
            m = struct('method', method, 'params', p);
        end
    end
end
