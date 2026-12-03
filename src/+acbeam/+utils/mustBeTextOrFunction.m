function cond = mustBeTextOrFunction(x)
% ACBEAM.UTILS.MUSTBETEXTORFUNCTION  Validation function for text or function handle inputs.
%
% USAGE
%   acbeam.utils.mustBeTextOrFunction(x)
%
% DESCRIPTION
%   Custom validation function for use in arguments blocks. Throws an
%   error if the input is not a char array, string, or function handle.
%   Designed to validate cfg.mesh.type, which accepts either a built-in
%   mesh type name or a user-supplied function handle.
%
% INPUT
%   x   any   value to validate
%
% OUTPUT
%   cond logical validation
%
% ERROR
%   Throws an error if x is not char, string, or function_handle.
%
% EXAMPLE
%   % used inside an arguments block:
%   arguments
%       type {acbeam.utils.mustBeTextOrFunction(type)} = 'rectangular'
%   end
%
% SEE ALSO
%   acbeam.mesh.build
    if ~(ischar(x) || isstring(x) || isa(x, 'function_handle'))
        error('[acbeam.utils.mustBeTextOrFunction] Input must be a string or function handle. Got: %s.', class(x));
    end
    
    if nargout == 1
        cond = ~(ischar(x) || isstring(x) || isa(x, 'function_handle'));
        cond = ~cond;
    end
end