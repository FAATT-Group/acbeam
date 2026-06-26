% compare_raw_maps.m
% Loads the raw beamforming results from new and old runs at a specific frequency
% and compares the raw maps (b) and point spread functions (PSF).

fselect = 1000;

% New map path
new_map_path = 'E:\Widmark\acbeam-test\ITA-CODE\10ms\CBF\CBF_51200Hz_Overlap_0.50_Lxy_1.000_1.100m_dxy_0.040_0.040m_Cxy_0.000_0.000_z_0.645m_10ms.mat';
new_m = matfile(new_map_path);

% Old map path
old_map_path = sprintf('E:\\Widmark\\acbeam-test\\USP-CODE\\10ms\\CBF\\CBF_%dHz_Ext0_L1_1.1m_dxy0.04m_D0_0m_z0.645m_10ms.mat', fselect);
old_data = load(old_map_path);

% Find frequency index in new map
fvec = new_m.fvec;
[~, k_new] = min(abs(fvec - fselect));
fprintf('Aligned new frequency: %.1f Hz (index %d)\n', fvec(k_new), k_new);

freqs = [500, 1000, 2000, 5000, 8000];

for fselect = freqs
    % Old map path
    old_map_path = sprintf('E:\\Widmark\\acbeam-test\\USP-CODE\\10ms\\CBF\\CBF_%dHz_Ext0_L1_1.1m_dxy0.04m_D0_0m_z0.645m_10ms.mat', fselect);
    if ~isfile(old_map_path)
        continue;
    end
    old_data = load(old_map_path);

    % Find frequency index in new map
    [~, k_new] = min(abs(fvec - fselect));

    % Load new b and PSF slices at this frequency
    b_new = abs(new_m.b(:, :, k_new));
    PSF_new = abs(new_m.PSF(:, :, k_new));

    % Load old b and PSF
    b_old = abs(old_data.b(:, :, 1));
    PSF_old = abs(old_data.b(:, :, 2));

    max_b_new = max(b_new(:));
    max_b_old = max(b_old(:));
    ratio_max = max_b_new / max_b_old;

    max_psf_new = max(PSF_new(:));
    max_psf_old = max(PSF_old(:));
    ratio_psf = max_psf_new / max_psf_old;

    fprintf('Freq: %5d Hz | Max b_new: %e | Max b_old: %e | Ratio b: %9.6f | Ratio PSF: %9.6f\n', ...
            fselect, max_b_new, max_b_old, ratio_max, ratio_psf);
end

mesh = new_m.mesh;
fprintf('New mesh center: [%.3f, %.3f]\n', mesh.center(1), mesh.center(2));
fprintf('Old mesh center: [%.3f, %.3f]\n', old_data.x(round(end/2)), old_data.y(round(end/2)));
