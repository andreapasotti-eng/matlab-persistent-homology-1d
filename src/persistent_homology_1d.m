function result = persistent_homology_1d(data, varargin)
%PERSISTENT_HOMOLOGY_1D 1D Topological Data Analysis for bimodal/multimodal distributions.
%   Zero external toolbox requirements (compatible with MATLAB core and GNU Octave).
%   RESULT = PERSISTENT_HOMOLOGY_1D(DATA) computes a Gaussian Kernel Density Estimate
%   (KDE) of the 1D numeric vector DATA and performs superlevel-set filtration with
%   Elder-Rule component tracking to extract topological peak births, deaths,
%   persistence values, and automatic bimodality classification without arbitrary
%   histogram thresholds.
%
%   RESULT = PERSISTENT_HOMOLOGY_1D(DATA, 'Name', Value, ...) accepts:
%     'NumLevels'            - Number of filtration steps (default: 100)
%     'PersistenceThreshold' - Relative peak persistence threshold as a fraction
%                              of max(density) (default: 0.10)
%     'GridPoints'           - Number of KDE evaluation points (default: 500)
%     'Plot'                 - Generate diagnostic figure (default: false)
%
%   Output struct RESULT contains:
%     .is_bimodal         - True if >= 2 modes exceed PersistenceThreshold
%     .n_modes            - Number of significant topological modes
%     .peaks              - Mode x-locations sorted by decreasing persistence
%     .births             - Mode birth density levels
%     .deaths             - Mode death (merge) density levels
%     .persistence        - Persistence values (birth - death)
%     .persistence_ratio  - Ratio of 2nd to 1st mode persistence (0 if unimodal)
%     .density            - KDE density values
%     .xi                 - KDE grid coordinates

    p = inputParser;
    addRequired(p, 'data', @(x) isnumeric(x) && isvector(x) && numel(x) >= 4);
    addParameter(p, 'NumLevels', 100, @(x) isnumeric(x) && isscalar(x) && x >= 10);
    addParameter(p, 'PersistenceThreshold', 0.10, @(x) isnumeric(x) && isscalar(x) && x > 0 && x < 1);
    addParameter(p, 'GridPoints', 500, @(x) isnumeric(x) && isscalar(x) && x >= 50);
    addParameter(p, 'Plot', false, @(x) islogical(x) || isnumeric(x));
    parse(p, data, varargin{:});
    opts = p.Results;

    data = double(data(:));
    data = data(~isnan(data) & ~isinf(data));
    if numel(data) < 4
        error('persistent_homology_1d:InsufficientData', 'At least 4 finite samples are required.');
    end

    % 1. Kernel Density Estimation (uses ksdensity if present, pure Gaussian fallback otherwise)
    sigma = std(data);
    if sigma == 0, sigma = 1; end
    xGrid = linspace(min(data) - 3 * sigma, max(data) + 3 * sigma, opts.GridPoints);
    [density, xi] = computeKde1D(data, xGrid);

    % 2. Superlevel-set filtration via inverted density
    [births, deaths, peaks] = computePersistence1D(density, xi, opts.NumLevels);
    persistence = births - deaths;

    [sortedPers, sortIdx] = sort(persistence, 'descend');
    sortedBirths = births(sortIdx);
    sortedDeaths = deaths(sortIdx);
    sortedPeaks = peaks(sortIdx);

    threshold = opts.PersistenceThreshold * max(density);
    nModes = sum(sortedPers > threshold);
    isBimodal = (nModes >= 2);

    result = struct();
    result.is_bimodal = isBimodal;
    result.n_modes = nModes;
    result.peaks = sortedPeaks;
    result.births = sortedBirths;
    result.deaths = sortedDeaths;
    result.persistence = sortedPers;
    result.density = density;
    result.xi = xi;
    result.threshold = threshold;
    if numel(sortedPers) >= 2 && sortedPers(1) > 0
        result.persistence_ratio = sortedPers(2) / sortedPers(1);
    else
        result.persistence_ratio = 0;
    end

    if opts.Plot
        plotPersistenceFigure(result);
    end
end

function [density, xi] = computeKde1D(data, xGrid)
    if exist('ksdensity', 'file')
        [density, xi] = ksdensity(data, xGrid);
        return;
    end
    xi = xGrid(:)';
    n = numel(data);
    iqrVal = diff(prctile_compat(data, [25, 75]));
    scaleEst = min(std(data), iqrVal / 1.34);
    if scaleEst <= 0, scaleEst = std(data); end
    if scaleEst <= 0, scaleEst = 1; end
    bw = 0.9 * scaleEst * n^(-1/5);
    diffMat = bsxfun(@minus, xi, data(:)) / bw;
    density = mean(exp(-0.5 * diffMat.^2), 1) / (bw * sqrt(2 * pi));
end

function q = prctile_compat(x, p)
    xs = sort(x(:));
    n = numel(xs);
    idx = 1 + (n - 1) * (p(:) / 100);
    lo = floor(idx);
    hi = ceil(idx);
    frac = idx - lo;
    q = xs(lo) .* (1 - frac) + xs(hi) .* frac;
    q = q(:);
end

function cc = connComp1D(mask)
    if exist('bwconncomp', 'file')
        cc = bwconncomp(mask);
        return;
    end
    m = logical(mask(:)');
    d = diff([false, m, false]);
    starts = find(d == 1);
    ends = find(d == -1) - 1;
    cc.NumObjects = numel(starts);
    cc.PixelIdxList = cell(1, cc.NumObjects);
    for k = 1:cc.NumObjects
        cc.PixelIdxList{k} = (starts(k):ends(k))';
    end
end

function [births, deaths, peaks] = computePersistence1D(density, xi, nLevels)
%COMPUTEPERSISTENCE1D Track connected components across filtration with Elder Rule.
    f = max(density) - density;
    levels = linspace(min(f), max(f), nLevels);

    compBirthLevel = [];
    compDeathLevel = [];
    compPeakX = [];
    compAlive = false(0, 1);
    labelMap = zeros(size(xi));

    for i = 1:numel(levels)
        curLevel = levels(i);
        below = (f <= curLevel);
        cc = connComp1D(below);
        newLabelMap = zeros(size(xi));

        for k = 1:cc.NumObjects
            idxList = cc.PixelIdxList{k};
            prevLabels = unique(labelMap(idxList));
            prevLabels = prevLabels(prevLabels > 0);
            prevLabels = prevLabels(compAlive(prevLabels));

            if isempty(prevLabels)
                [~, minLocal] = min(f(idxList));
                newId = numel(compBirthLevel) + 1;
                compBirthLevel(newId, 1) = curLevel; %#ok<AGROW>
                compDeathLevel(newId, 1) = NaN; %#ok<AGROW>
                compPeakX(newId, 1) = xi(idxList(minLocal)); %#ok<AGROW>
                compAlive(newId, 1) = true; %#ok<AGROW>
                newLabelMap(idxList) = newId;
            elseif numel(prevLabels) == 1
                newLabelMap(idxList) = prevLabels;
            else
                [~, oldestPos] = min(compBirthLevel(prevLabels));
                survivorId = prevLabels(oldestPos);
                dyingIds = prevLabels(prevLabels ~= survivorId);
                for m = 1:numel(dyingIds)
                    did = dyingIds(m);
                    compAlive(did) = false;
                    compDeathLevel(did) = curLevel;
                end
                newLabelMap(idxList) = survivorId;
            end
        end
        labelMap = newLabelMap;
    end

    stillAlive = find(compAlive);
    compDeathLevel(stillAlive) = max(f);

    births = max(density) - compBirthLevel;
    deaths = max(density) - compDeathLevel;
    peaks = compPeakX;
end

function plotPersistenceFigure(res)
    figure('Position', [100, 100, 1100, 750], 'Color', 'w');
    colors = {[0.85, 0.25, 0.2], [0.1, 0.65, 0.25], [0.55, 0.25, 0.7]};
    nShow = min(3, numel(res.persistence));
    xl = [min(res.xi), max(res.xi)];

    subplot(2, 2, 1);
    plot(res.xi, res.density, 'b-', 'LineWidth', 2); hold on;
    for k = 1:nShow
        pkY = interp1(res.xi, res.density, res.peaks(k));
        plot(res.peaks(k), pkY, 'o', 'Color', colors{k}, 'MarkerFaceColor', colors{k}, 'MarkerSize', 8);
        plot(xl, [res.births(k), res.births(k)], '--', 'Color', colors{k}, 'LineWidth', 1.2);
        plot(xl, [res.deaths(k), res.deaths(k)], ':', 'Color', colors{k}, 'LineWidth', 1.2);
    end
    xlim(xl); grid on;
    xlabel('Value'); ylabel('KDE Density');
    title('KDE with Critical Birth/Death Levels');

    subplot(2, 2, 2);
    maxD = max([res.births; res.deaths; eps]);
    scatter(res.deaths, res.births, 90, res.persistence, 'filled'); hold on;
    plot([0, maxD], [0, maxD], 'k--', 'LineWidth', 1);
    colorbar; grid on; axis equal;
    xlim([0, maxD * 1.05]); ylim([0, maxD * 1.05]);
    xlabel('Death (density)'); ylabel('Birth (density)');
    title('Persistence Diagram');

    subplot(2, 2, 3);
    for k = 1:numel(res.births)
        line([res.deaths(k), res.births(k)], [k, k], 'LineWidth', 3, 'Color', [0.15, 0.45, 0.75]);
        hold on;
    end
    grid on;
    xlabel('Density Level'); ylabel('Component ID');
    title('Persistence Barcode');

    subplot(2, 2, 4);
    levelsFine = linspace(0, max(res.density), 150);
    nComp = zeros(size(levelsFine));
    for k = 1:numel(levelsFine)
        cc = connComp1D(res.density >= levelsFine(k));
        nComp(k) = cc.NumObjects;
    end
    plot(levelsFine, nComp, 'LineWidth', 2);
    grid on;
    xlabel('Density Threshold'); ylabel('Connected Components');
    if res.is_bimodal
        clsStr = 'BIMODAL';
    else
        clsStr = 'UNIMODAL';
    end
    title(sprintf('1D Persistence: %s (%d modes)', clsStr, res.n_modes));
end
