function [b_k, mesh, matFileObj] = map(run_file, cfg, options)
% ACBEAM.RESULTS.MAP  Loads and optionally plots a beamforming acoustic map.
%
% USAGE
%   [b_k, mesh] = acbeam.results.map(run_file, cfg)
%   [b_k, mesh] = acbeam.results.map(run_file, cfg, k=50)
%   [b_k, mesh] = acbeam.results.map(run_file, cfg, k=50, plot=true)
%   [b_k, mesh] = acbeam.results.map(run_file, cfg, todB=false)
%   [b_k, mesh, mf] = acbeam.results.map(run_file, cfg)
%
% DESCRIPTION
%   Loads a precomputed beamforming map from disk (output of
%   acbeam.algorithms.cbf) and returns it as a 2D or 3D array.
%   Optionally converts to dB and plots the acoustic map using
%   contourf with the dynamic range and colormap defined in cfg.plot.
%
%   The map is in units of [Pa²/Hz] (linear) or [dB/Hz] re 20 µPa/√Hz.
%   The plot follows the convention of the original PlotMapsSpectrum_r2021:
%     - contourf with DR dB dynamic range below the map maximum
%     - flipped hot or gray colormap
%     - ROI boundary shown as dashed rectangle (optional)
%     - equal aspect ratio
%
% INPUT
%   run_file  (1,1) string        path to raw data .mat (resolves CBF path)
%   cfg       (1,1) acbeam.config configuration object
%
% OPTIONS (name-value)
%   method       string    beamforming method to load (default: 'CBF')
%   k            int16     frequency index to load
%                            k > 0 → load single slice [Ny x Nx]
%                            k = 0 → load full map     [Ny x Nx x Nf] (default)
%   todB         logical   convert to dB re 20 µPa/√Hz (default: true)
%   plot         logical   plot the acoustic map (default: false)
%                          requires k > 0 for a meaningful single-frequency plot
%   plotROI      logical   overlay ROI boundary on plot (default: true)
%   plotROIOnly  logical   crop map display to ROI bounding box (default: false)
%   flipX        logical   flip X-axis (-x) to match wind-tunnel streamwise convention (default: true)
%   plotPaper    logical   publication-style formatting without ticks/labels (default: false)
%   save         logical   save plot to file using cfg.plot.SaveMaps format
%                          (default: false)
%   freq_Hz      double    frequency label for plot title [Hz]
%                          used only when plot=true and k > 0
%
% OUTPUT
%   b_k          (:,:) or (:,:,:) double   acoustic map
%                                           [Ny x Nx]    if k > 0
%                                           [Ny x Nx x Nf] if k = 0
%   mesh         struct                    scan plane grid data
%   matFileObj   matlab.io.MatFile         handle to CBF matfile
%                                          (only when nargout == 3)
%
% NOTES
%   - b is read from disk via matfile partial indexing — only the
%     requested frequency slice is loaded when k > 0.
%   - The plot uses the x/y axis limits from cfg.plot.xl and cfg.plot.yl.
%   - When cfg.plot.ColormapLimit is non-zero it overrides the automatic
%     DR-based colormap limits.
%
% EXAMPLE
%   % load single frequency map and plot
%   fvec = cfg.freqVector;
%   k    = find(fvec >= 2000, 1);
%   [b_k, mesh] = acbeam.results.map('data/run01.mat', cfg, k=k, ...
%                     plot=true, freq_Hz=fvec(k));
%
%   % load full map in linear units
%   [b, mesh] = acbeam.results.map('data/run01.mat', cfg, todB=false);
%
% SEE ALSO
%   acbeam.algorithms.cbf, acbeam.results.spectrum
%
% REFERENCES
%   Amaral, F.R., Pagani Jr., C.C., Medeiros, M.A.F. (2019). Improvements
%   in closed-section wind-tunnel beamforming experiments of acoustic
%   sources distributed along a line. Applied Acoustics, 156, 336-350.

    arguments (Input)
        run_file (1,1) string
        cfg      (1,1) acbeam.config
        options.method      (1,1) string  {mustBeMember(options.method, ["CBF", "DBF"])} = 'CBF'
        options.k           (1,1) int16   = int16(0)
        options.todB        (1,1) logical = true
        options.plot        (1,1) logical = false
        options.plotROI     (1,1) logical = true
        options.plotROIOnly (1,1) logical = false
        options.flipX       (1,1) logical = true
        options.plotPaper   (1,1) logical = false
        options.save        (1,1) logical = false
        options.freq_Hz     (1,1) double  = 0
    end

    arguments (Output)
        b_k        double
        mesh       struct
        matFileObj matlab.io.MatFile
    end

    % ------------------------------------------------------------------
    % Resolve file path
    % ------------------------------------------------------------------
    [filepath, name, ~] = fileparts(run_file);
    dirpath  = fullfile(filepath, name, options.method);
    [nameFile, dataPath] = acbeam.utils.filename(cfg, name, options.method, dirpath=dirpath);

    if ~isfile(dataPath)
        error('[acbeam.results.map] %s file not found: %s\n  Run acbeam.algorithms.%s first.', ...
              options.method, dataPath, lower(options.method));
    end

    mfData = matfile(dataPath);

    % ------------------------------------------------------------------
    % Load map — partial (single slice) or full
    % b is stored as single in the matfile; cast to double for processing
    % ------------------------------------------------------------------
    if options.k > 0
        b_size = size(mfData, 'b');
        if numel(b_size) == 2
            b_k = abs(mfData.b(:, :));         % [Ny x Nx] when Nf == 1
        else
            b_k = abs(mfData.b(:,:, options.k)); % [Ny x Nx]
        end
    else
        b_k = abs(mfData.b);                    % [Ny x Nx x Nf] or [Ny x Nx]
    end

    mesh = mfData.mesh;

    % ------------------------------------------------------------------
    % Convert to dB
    % - PSD units: [Pa²/Hz]
    % - For dimensional agreement, the reference pressure needs to be:
    %             p_ref = 20 µPa/√Hz → p_ref² = 4e-10 Pa²/Hz
    % - Results: PSD [dB]
    % ------------------------------------------------------------------
    Pref2 = (20e-6)^2;                             % = 4e-10 Pa²/Hz
    if options.todB
        b_k = 10 * log10(max(b_k, 0) / Pref2);    % max(...,0) guards log of negatives
    end

    % ------------------------------------------------------------------
    % Plot acoustic map
    % ------------------------------------------------------------------
    if options.plot
        if options.k == 0
            warning('[acbeam.results.map] plot=true with k=0 plots the first frequency only.');
            b_plot = b_k(:,:,1);
        else
            b_plot = b_k;
        end

        plot_map_(b_plot, mesh, cfg, options, name, dirpath, nameFile);
    end

    if nargout == 3
        matFileObj = mfData;
    end

end


% ======================================================================
function plot_map_(b_dB, mesh, cfg, options, run_name, dirpath, nameFile)
% PLOT_MAP_  Internal function — renders the acoustic map as contourf.
%
%   Follows the plotting convention of PlotMapsSpectrum_r2021:
%     - contourf with DR dB dynamic range below map maximum
%     - flipped hot (color) or gray (grayscale) colormap
%     - ROI boundary as dashed rectangle
%     - equal aspect ratio, LaTeX axis labels

    x = mesh.X(1,:);     % [1 x Nx]
    y = mesh.Y(:,1);     % [Ny x 1]

    % dynamic range limits (matching PlotMapsSpectrum_r2021 logic)
    MapMax = floor(max(b_dB(:)));
    if MapMax >= cfg.plot.DR
        MapMin = MapMax - cfg.plot.DR;
    else
        MapMin = MapMax - floor(MapMax/1.5);
    end

    levels = MapMin : 0.1 : MapMax;

    % ROI limits
    rx1 = mesh.center(1) + cfg.roi.DeltaX - cfg.roi.Rx/2;
    rx2 = mesh.center(1) + cfg.roi.DeltaX + cfg.roi.Rx/2;
    ry1 = mesh.center(2) + cfg.roi.DeltaY - cfg.roi.Ry/2;
    ry2 = mesh.center(2) + cfg.roi.DeltaY + cfg.roi.Ry/2;

    % ROI color: green for color mode, black for gray
    roi_color = [0 0.7 0];
    if cfg.plot.MapColor == 0
        roi_color = [0 0 0];
    end

    % ------------------------------------------------------------------
    % Figure and contourf
    % ------------------------------------------------------------------
    hFig = figure;
    hold on;

    if options.plotROIOnly
        % Crop map to ROI
        lx = find(x >= rx1 & x <= rx2);
        ly = find(y >= ry1 & y <= ry2);
        x_plot = x(lx);
        y_plot = y(ly);
        b_plot = b_dB(ly, lx);

        [~, hC] = contourf(x_plot, y_plot, b_plot, levels);
        set(hC, 'LineColor', 'none');

        if options.plotROI
            rectangle('Position', [rx1, ry1, rx2-rx1, ry2-ry1], ...
                      'LineStyle', '--', 'LineWidth', 1.5, ...
                      'EdgeColor', roi_color);
        end
    else
        if options.flipX
            % Plot with flipped X-axis (-x)
            [~, hC] = contourf(-x, y, b_dB, levels);
            set(hC, 'LineColor', 'none');

            if options.plotROI
                % ROI boundary needs to be flipped too: [-rx2, ry1, rx2-rx1, ry2-ry1]
                rectangle('Position', [-rx2, ry1, rx2-rx1, ry2-ry1], ...
                          'LineStyle', '--', 'LineWidth', 1.5, ...
                          'EdgeColor', roi_color);
            end
        else
            % Plot standard X-axis (x)
            [~, hC] = contourf(x, y, b_dB, levels);
            set(hC, 'LineColor', 'none');

            if options.plotROI
                rectangle('Position', [rx1, ry1, rx2-rx1, ry2-ry1], ...
                          'LineStyle', '--', 'LineWidth', 1.5, ...
                          'EdgeColor', roi_color);
            end
        end
    end

    hold off;

    % ------------------------------------------------------------------
    % Colormap — flipped hot (color) or gray (grayscale)
    % ------------------------------------------------------------------
    switch cfg.plot.MapColor
        case 1
            cmap = flipud(hot(256));
        case 0
            cmap = flipud(gray(256));
        otherwise
            cmap = flipud(hot(256));
    end
    colormap(cmap);

    % colorbar
    hcb = colorbar;
    
    % Colorbar ticks (matching PlotMapsSpectrum_r2021 logic)
    if MapMax >= cfg.plot.DR
        ticks = (MapMax - cfg.plot.DR) : 3 : MapMax;
    else
        ticks = (MapMax - MapMin) : 1 : MapMax;
    end
    set(hcb, 'YTick', ticks, 'TickLabelInterpreter', 'latex', 'FontSize', 20);

    % override colormap limits if configured
    if numel(cfg.plot.ColormapLimit) == 2
        clim(cfg.plot.ColormapLimit);
    end

    % ------------------------------------------------------------------
    % Axes formatting
    % ------------------------------------------------------------------
    axis equal;
    
    if options.plotROIOnly
        xlim([rx1, rx2]);
        ylim([ry1, ry2]);
    else
        if options.flipX
            % Flip x-limits
            xlim([-cfg.plot.xl(2), -cfg.plot.xl(1)]);
        else
            xlim(cfg.plot.xl);
        end
        ylim(cfg.plot.yl);
    end

    if options.plotPaper
        set(gca, 'XTick', [], 'YTick', []);
        set(gca, 'Visible', 'off');
    else
        xlabel('Streamwise Direction [m]', 'Interpreter', 'latex', 'FontSize', 20);
        ylabel('Spanwise Direction [m]',   'Interpreter', 'latex', 'FontSize', 20);
        ylabel(hcb, 'PSD [dB/Hz]',          'Interpreter', 'latex', 'FontSize', 20);
        set(gca, 'TickLabelInterpreter', 'latex', 'FontSize', 20);
        
        if options.freq_Hz > 0
            title(sprintf('%.0f [Hz] - %s', options.freq_Hz, run_name), ...
                  'Interpreter', 'latex', 'FontSize', 20);
        end
    end

    set(gcf, 'Renderer', 'painters');

    % ------------------------------------------------------------------
    % Save figure
    % ------------------------------------------------------------------
    if options.save
        [~, baseName, ~] = fileparts(nameFile);
        freqStr = '';
        if options.freq_Hz > 0
            freqStr = sprintf('_%.0fHz', options.freq_Hz);
        end
        plotName = fullfile(dirpath, [baseName freqStr]);

        switch cfg.plot.SaveMaps
            case 1,  saveas(hFig, [plotName '.pdf'],  'pdf');
            case 2,  saveas(hFig, [plotName '.png'],  'png');
            case 3,  saveas(hFig, [plotName '.eps'],  'epsc');
            case 4,  saveas(hFig, [plotName '.fig'],  'fig');
            case 5,  saveas(hFig, [plotName '.svg'],  'svg');
            case 6
                saveas(hFig, [plotName '.pdf'],  'pdf');
                saveas(hFig, [plotName '.png'],  'png');
                saveas(hFig, [plotName '.eps'],  'epsc');
                saveas(hFig, [plotName '.fig'],  'fig');
                saveas(hFig, [plotName '.svg'],  'svg');
        end
    end

end