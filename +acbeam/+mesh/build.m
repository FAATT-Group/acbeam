function mesh = build(cfg,options)
    %BUILD Summary of this function goes here
    %   Detailed explanation goes here
    arguments (Input)
        cfg acbeam.config
        options.forceIncludeCenter logical = false
        options.type {acbeam.utils.mustBeTextOrFunction(options.type)} = 'rectangular'
    end
    
    arguments (Output)
        mesh struct
    end
    
    type = options.type;  % Extract the type from options

    if ischar(type)
        switch type
            case 'rectangular'
                mesh = acbeam.mesh.rectangular(cfg, options.forceIncludeCenter);
            otherwise
                
        end
    else
        mesh = type(cfg, options.forceIncludeCenter);
    end
    
end
