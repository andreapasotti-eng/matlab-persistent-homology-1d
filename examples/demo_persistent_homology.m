function demo_persistent_homology()
%DEMO_PERSISTENT_HOMOLOGY Synthetic bimodal distribution test & visualization.
%   Compatible with MATLAB core and GNU Octave (zero external toolboxes).
%   Generates a reproducible 2-component Gaussian mixture (N=600), evaluates
%   1D Persistent Homology via superlevel-set filtration, asserts bimodal detection,
%   and exports docs/demo_persistence_1d.png headlessly.

    thisDir = fileparts(mfilename('fullpath'));
    repoRoot = fileparts(thisDir);
    addpath(fullfile(repoRoot, 'src'));

    docsDir = fullfile(repoRoot, 'docs');
    if ~exist(docsDir, 'dir'), mkdir(docsDir); end

    randn('seed', 42); %#ok<RAND>
    mode1 = 18.0 + 3.2 * randn(340, 1);
    mode2 = 34.5 + 3.8 * randn(260, 1);
    x = [mode1; mode2];

    res = persistent_homology_1d(x, 'NumLevels', 120, 'PersistenceThreshold', 0.10, 'Plot', false);

    assert(res.is_bimodal, 'Expected bimodal distribution to be detected.');
    assert(res.n_modes == 2, 'Expected 2 significant topological modes, got %d.', res.n_modes);
    fprintf('[PASS] Synthetic Bimodal TDA -> modes=%d, peaks=[%.2f, %.2f], pers_ratio=%.3f\n', ...
        res.n_modes, res.peaks(1), res.peaks(2), res.persistence_ratio);

    % Export clean 2x2 showcase figure if offscreen plotting backend is available
    try
        fig = figure('Visible', 'off', 'Position', [100, 100, 1120, 740], 'Color', 'w');
        colors = {[0.85, 0.25, 0.2], [0.15, 0.6, 0.3], [0.55, 0.25, 0.7]};
        nShow = min(3, numel(res.persistence));
        xl = [min(res.xi), max(res.xi)];

        subplot(2, 2, 1);
        [counts, centers] = hist(x, 30);
        binWidth = centers(2) - centers(1);
        pdfCounts = counts / (numel(x) * binWidth);
        bar(centers, pdfCounts, 1.0, 'FaceColor', [0.82, 0.88, 0.95], 'EdgeColor', 'none'); hold on;
        plot(res.xi, res.density, 'b-', 'LineWidth', 2.2);
        for k = 1:nShow
            if res.persistence(k) <= res.threshold, continue; end
            pkY = interp1(res.xi, res.density, res.peaks(k));
            plot(res.peaks(k), pkY, 'o', 'Color', colors{k}, 'MarkerFaceColor', colors{k}, 'MarkerSize', 8);
            plot(xl, [res.births(k), res.births(k)], '--', 'Color', colors{k}, 'LineWidth', 1.3);
            plot(xl, [res.deaths(k), res.deaths(k)], ':', 'Color', colors{k}, 'LineWidth', 1.3);
        end
        xlim(xl); grid on;
        xlabel('Signal / Metric Value'); ylabel('Density');
        title('KDE Superlevel Critical Birth & Death Levels');

        subplot(2, 2, 2);
        maxD = max([res.births; res.deaths; eps]);
        scatter(res.deaths, res.births, 110, res.persistence, 'filled'); hold on;
        plot([0, maxD * 1.05], [0, maxD * 1.05], 'k--', 'LineWidth', 1.1);
        plot([0, maxD * 1.05], [res.threshold, maxD * 1.05 + res.threshold], ':', 'Color', [0.6, 0.2, 0.2], 'LineWidth', 1.1);
        colorbar; grid on; axis equal;
        xlim([0, maxD * 1.05]); ylim([0, maxD * 1.05]);
        xlabel('Death (density)'); ylabel('Birth (density)');
        title('Persistence Diagram (dotted: 10% threshold)');

        subplot(2, 2, 3);
        for k = 1:numel(res.births)
            col = [0.6, 0.6, 0.6];
            if res.persistence(k) > res.threshold, col = [0.16, 0.48, 0.72]; end
            line([res.deaths(k), res.births(k)], [k, k], 'LineWidth', 4, 'Color', col); hold on;
        end
        grid on;
        xlabel('Density Level'); ylabel('Component Index');
        title('Persistence Barcode');

        subplot(2, 2, 4);
        levelsFine = linspace(0, max(res.density), 200);
        nComp = zeros(size(levelsFine));
        for k = 1:numel(levelsFine)
            m = res.density >= levelsFine(k);
            d = diff([false, m(:)', false]);
            nComp(k) = sum(d == 1);
        end
        plot(levelsFine, nComp, 'LineWidth', 2, 'Color', [0.15, 0.35, 0.65]);
        grid on;
        xlabel('Density Superlevel Threshold'); ylabel('Active Components');
        title(sprintf('Detected: BIMODAL (%d modes, ratio %.2f)', res.n_modes, res.persistence_ratio));

        outImg = fullfile(docsDir, 'demo_persistence_1d.png');
        saveFigurePng(fig, outImg);
        close(fig);
        fprintf('Demo exported: %s\n', outImg);
    catch err
        fprintf('Note: Skipping PNG export in headless environment (%s).\n', err.message);
    end
end

function saveFigurePng(fig, outPath)
    if exist('exportgraphics', 'file')
        exportgraphics(fig, outPath, 'Resolution', 150);
    else
        set(fig, 'PaperPositionMode', 'auto');
        print(fig, outPath, '-dpng', '-r150');
    end
end
