function mustBeTextOrFunction(x)

    if ~(ischar(x) || isstring(x) || isa(x,'function_handle'))
        error('type must be text or function_handle')
    end

end