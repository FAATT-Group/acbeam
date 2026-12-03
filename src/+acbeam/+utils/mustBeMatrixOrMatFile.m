function mustBeMatrixOrMatFile(x)
% ACBEAM.UTILS.MUSTBEMATRIXORMATFILE  Validate output is a double array or a matlab.io.MatFile.
%
% USAGE
%   acbeam.utils.mustBeMatrixOrMatFile(x)
%
% DESCRIPTION
%   Validation function for use in arguments blocks (input or output).
%   Throws an error if x is neither a double numeric array (any dimensions) nor a
%   matlab.io.MatFile object (a reference to a MAT file).
%
% INPUT
%   x   any   value to validate
%
% ERROR
%   Throws an error if x is not a double numeric array (any dimensions) or matlab.io.MatFile.
%
% EXAMPLE (Output argument validation)
%   function out = maybeReturnMatFile(flag)
%   arguments (Output)
%       out {mustBeMatrixOrMatFile(out)}
%   end
%   if flag
%       out = rand(10);                % returns a double matrix
%   else
%       out = matfile('big.mat');      % returns a matlab.io.MatFile
%   end
%   end
%
% NOTE
%   Validation functions do not return outputs. They should only throw
%   an error when validation fails.

    % Accept matlab.io.MatFile
    if isa(x, 'matlab.io.MatFile')
        return;
    end

    if isnumeric(x) && isa(x, 'double')
        return;
    end

    error('mustBeArrayOrMatFile:invalidType', ...
        'Value must be either a double numeric array (any dimensions) or a matlab.io.MatFile. Got: %s.', class(x));
end
