function BW = beamwidth(psf,mesh,cfg, options)
%BEAMWIDTH Summary of this function goes here
%   Detailed explanation goes here
    arguments (Input)
        psf (:,:,:) double
        mesh struct
        cfg acbeam.config
        options.factor double = 100
    end
    
    arguments (Output)
        BW double
    end
    
    % mesh parameters
    nx = mesh.gridSize(1);
    ny = mesh.gridSize(2);
    
    x = mesh.X(1,:);
    y = mesh.Y(:,1);
    
    nfreq = length(cfg.freqVector);
    BW = zeros(1, nfreq);
    for k=1:nfreq
        psf_k = psf(:,:,k);
        psf_x_line = psf_k(:,floor(ny/2));                                  % PSF line along the x-axis at the center
        psf_y_line = psf_k(floor(nx/2),:);                                  % PSF line along the y-axis at the center
    
        [x_l1,x_l2,x_r1,x_r2] =lobe_points(psf_x_line, x, options.factor);
        [y_l1,y_l2,y_r1,y_r2] =lobe_points(psf_y_line, y, options.factor);
        
        BW_x1 = (x_l1 + x_l2)/2;
        BW_x2 = (x_r1 + x_r2)/2;

        BW_y1 = (y_l1 + y_l2)/2;
        BW_y2 = (y_r1 + y_r2)/2;

        if ~all(isfinite([BW_x1, BW_x2, BW_y1, BW_y2]))
            BW(k) = nan;
            continue
        end
        BW(k) = (abs(BW_x2 - BW_x1) + abs(BW_y2 - BW_y1))/2;
    end

end

function [l1, l2, r1, r2] = lobe_points(psf_line, line, factor)
    arguments 
        psf_line double
        line double
        factor double
    end

    % Get the points of the PSF central line, multiplying by interpolation factor the number of points
    line_interp = linspace(min(line), max(line), length(line)*factor);
    psf_interp = interp1(line,psf_line,line_interp,"linear");
    
    % Get the mesh points at the left and right of the maximum PSF value
    split_idx = floor(length(line_interp)/2);
    line1_interp = line_interp(1:split_idx-1); % mesh points at the left
    line2_interp = line_interp(split_idx:end); % mesh points at the right
    
    % Get the PSF points at the left and right of the maximum PSF value
    psf_1_half= psf_interp(1:split_idx-1); % psf points at the left 
    psf_2_half= psf_interp(split_idx:end); % psf points at the right
    
    % Find the central point of the PSF lobe (the -3dB points)
    l1 = line1_interp(psf_1_half <= 0.5); % The left left point of the lobe 
    l2 = line1_interp(psf_1_half >= 0.5); % The left right point of the lobe
    
    r1 = line2_interp(psf_2_half <= 0.5); % The right left point of the lobe
    r2 = line2_interp(psf_2_half >= 0.5); % The right right point of the lobe
    
    % Get values
    l1 = get_point(l1,'ll');
    l2 = get_point(l2,'lr');

    r1 = get_point(r1,'rl');
    r2 = get_point(r2,'rr');
    
end

function val = get_point(p, loc)
    arguments
        p double
        loc string
    end
    
    loc = lower(loc);

    if isempty(p)
        val = inf;
        return
    end

    if isequal(loc,'ll') || isequal(loc,'rr')
        val = p(end);
        return
    end

    if isequal(loc,'lr') || isequal(loc,'rl')
        val = p(end);
        return
    end
end