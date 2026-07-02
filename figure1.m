scriptDir = fileparts(mfilename('fullpath'));
addpath(scriptDir);
packageDir = fileparts(scriptDir);
dataDir = fullfile(packageDir, 'figures_data');
figureDir = fullfile(packageDir, 'figures');
bxClim = {[-10, 10], [-10, 10], [-10, 10]};
fluxClim = {[4,6.5], [4,5.2], [3.4,4]};
fluxCiWidthClim = [0, 1];
densityClim = {[-2, 1], [-2, -0.5], [-3, -1.5]};
vxClim = {[-5, 0], [-15, 0], [-30, -10]};
countClim = {[50, 300], [50, 300], [50, 300]};
plotDataMat = fullfile(dataDir, 'figure1_data.mat');
assert(isfile(plotDataMat), 'Missing packaged figure data: %s', plotDataMat);
S_plot = load(plotDataMat, 'data', 'energyRangesEv', 'inputRoot', 'inputDirs', ...
    'xRangeRm', 'gridResolutionRm', 'minOrbitCount', 'aggregateMethod', 'aggregatePercentile', ...
    'bootstrapSamples', 'bootstrapPercentiles', 'bootstrapSeed', 'maxFluxCiWidthDex', ...
    'folderNames', 'energyLabels', 'plotEnergyLabels', 'outputTag', 'reusePreparedData', ...
    'processingSettings');
data = S_plot.data;
energyRangesEv = S_plot.energyRangesEv;
inputRoot = S_plot.inputRoot;
inputDirs = S_plot.inputDirs;
xRangeRm = S_plot.xRangeRm;
gridResolutionRm = S_plot.gridResolutionRm;
minOrbitCount = S_plot.minOrbitCount;
aggregateMethod = S_plot.aggregateMethod;
aggregatePercentile = S_plot.aggregatePercentile;
bootstrapSamples = S_plot.bootstrapSamples;
bootstrapPercentiles = S_plot.bootstrapPercentiles;
bootstrapSeed = S_plot.bootstrapSeed;
maxFluxCiWidthDex = S_plot.maxFluxCiWidthDex;
folderNames = S_plot.folderNames;
energyLabels = S_plot.energyLabels;
plotEnergyLabels = S_plot.plotEnergyLabels;
outputTag = S_plot.outputTag;
reusePreparedData = S_plot.reusePreparedData;
processingSettings = S_plot.processingSettings;
nEnergy = numel(data);
assert(nEnergy == 3, 'This script expects exactly three energy ranges for the three columns.');
style = struct();
style.figPosition = [60, 80, 1450, 430];
style.renderer = 'painters';
style.fontName = 'Times New Roman';
style.axisFontSize = 13;
style.labelFontSize = 15;
style.titleFontSize = 15;
style.cbarTickSize = 12;
style.cbarLabelSize = 13;
style.panelFontSize = 16;
style.fluxCmap = r20omics_colormap(256);
style.divergingCmap = localDivergingColormap(256);
style.bxClim = localPanelClims(data, 'medBxMap', bxClim, 'symmetric');
style.fluxClim = localPanelClims(data, 'medFluxYZMap', fluxClim, 'log');
style.fluxCiWidthClim = localPanelClims(data, 'fluxCiWidthDexMap', fluxCiWidthClim, 'linear');
style.densityClim = localPanelClims(data, 'medDensityYZMap', densityClim, 'log');
style.vxClim = localPanelClims(data, 'medVxYZMap', vxClim, 'linear');
style.countClim = localPanelClims(data, 'orbitCountFluxYZMap', countClim, 'count');
if ~isfolder(figureDir)
    mkdir(figureDir);
end
outPng = fullfile(figureDir, 'figure1.png');
fig = figure('Color', 'w', 'Position', style.figPosition, 'Renderer', style.renderer);
titleLayout = tiledlayout(fig, 1, 3, 'Padding', 'compact', 'TileSpacing', 'compact');
for iEnergy = 1:nEnergy
    ax = nexttile;
    S = data{iEnergy};
    uncertaintyMask = localFluxCiMask(S.fluxCiWidthDexMap, maxFluxCiWidthDex);
    mapToPlot = S.medFluxYZMap;
    mapToPlot(~uncertaintyMask) = NaN;
    validGridMap = S.medFluxYZMap;
    validGridMap(~uncertaintyMask) = NaN;
    localPlotEnergyPanel(ax, S.yCenters, S.zCenters, mapToPlot, validGridMap, ...
        char(plotEnergyLabels(iEnergy)), 'log10(cm^{-2} s^{-1})', 'flux', 1, iEnergy, style);
end
print(fig, outPng, '-dpng', '-r300');
fprintf('Saved %s\n', outPng);
function mask = localFluxCiMask(fluxCiWidthDexMap, maxFluxCiWidthDex)
if isempty(maxFluxCiWidthDex)
    mask = true(size(fluxCiWidthDexMap));
    return;
end
assert(isscalar(maxFluxCiWidthDex) && isfinite(maxFluxCiWidthDex) && maxFluxCiWidthDex > 0, ...
    'maxFluxCiWidthDex must be a positive scalar, or [] to disable CI-width masking.');
mask = isfinite(fluxCiWidthDexMap) & fluxCiWidthDexMap < maxFluxCiWidthDex;
end
function [S_cached, cacheOk, reason] = localLoadCachedEnergyData(cacheFile, inputDir, energyLabel, ...
    xRangeRm, gridResolutionRm, minOrbitCount, aggregateMethod, aggregatePercentile, ...
    bootstrapSamples, bootstrapPercentiles, bootstrapSeed)
S_cached = struct();
cacheOk = false;
reason = '';
try
    S_cached = load(cacheFile);
catch ME
    reason = sprintf('load failed: %s', ME.message);
    return;
end
requiredFields = {'user', 'cfg', 'speciesLabel', 'yCenters', 'zCenters', ...
    'medBxMap', 'medFluxYZMap', 'fluxMedianLogMap', 'fluxCiLowLogMap', ...
    'fluxCiHighLogMap', 'fluxCiWidthDexMap', 'medDensityYZMap', 'medVxYZMap', ...
    'orbitCountBxYZMap', 'orbitCountFluxYZMap', 'orbitCountDensityYZMap', ...
    'orbitCountVxYZMap', 'aggregationMethod', 'bootstrapMethod', 'bFieldCoordinate'};
missingFields = setdiff(requiredFields, fieldnames(S_cached));
if ~isempty(missingFields)
    reason = sprintf('missing fields: %s', strjoin(missingFields, ', '));
    return;
end
user = S_cached.user;
if ~isstruct(user)
    reason = 'cached user settings are not a struct';
    return;
end
[settingsOk, reason] = localCachedSettingsMatch(user, inputDir, energyLabel, xRangeRm, ...
    gridResolutionRm, minOrbitCount, aggregateMethod, aggregatePercentile, ...
    bootstrapSamples, bootstrapPercentiles, bootstrapSeed);
if ~settingsOk
    return;
end
cacheOk = true;
end
function [tf, reason] = localCachedSettingsMatch(user, inputDir, energyLabel, xRangeRm, ...
    gridResolutionRm, minOrbitCount, aggregateMethod, aggregatePercentile, ...
    bootstrapSamples, bootstrapPercentiles, bootstrapSeed)
tf = false;
reason = '';
checks = {
    'inputDir', @() localHasField(user, 'inputDir') && localSamePath(user.inputDir, inputDir);
    'energyLabel', @() localHasField(user, 'energyLabel') && localSameText(user.energyLabel, energyLabel);
    'xRangeRm', @() localHasField(user, 'xRangeRm') && localSameNumeric(user.xRangeRm, xRangeRm);
    'gridResolutionRm', @() localHasField(user, 'gridResolutionRm') && localSameNumeric(user.gridResolutionRm, gridResolutionRm);
    'minOrbitCount', @() localHasField(user, 'minOrbitCount') && localSameNumeric(user.minOrbitCount, minOrbitCount);
    'aggregateMethod', @() localHasField(user, 'aggregateMethod') && localSameText(user.aggregateMethod, aggregateMethod);
    'aggregatePercentile', @() localHasField(user, 'aggregatePercentile') && localSameNumeric(user.aggregatePercentile, aggregatePercentile);
    'bootstrapSamples', @() localHasField(user, 'bootstrapSamples') && localSameNumeric(user.bootstrapSamples, bootstrapSamples);
    'bootstrapPercentiles', @() localHasField(user, 'bootstrapPercentiles') && localSameNumeric(user.bootstrapPercentiles, bootstrapPercentiles);
    'bootstrapSeed', @() localHasField(user, 'bootstrapSeed') && localSameNumeric(user.bootstrapSeed, bootstrapSeed)
    };
for iCheck = 1:size(checks, 1)
    checkFn = checks{iCheck, 2};
    if ~checkFn()
        reason = sprintf('%s changed or missing', checks{iCheck, 1});
        return;
    end
end
tf = true;
end
function tf = localHasField(S, fieldName)
tf = isstruct(S) && isfield(S, fieldName);
end
function tf = localSameText(a, b)
tf = strcmp(char(string(a)), char(string(b)));
end
function tf = localSamePath(a, b)
tf = strcmpi(localNormalizePath(a), localNormalizePath(b));
end
function txt = localNormalizePath(value)
txt = char(string(value));
txt = strrep(txt, '/', filesep);
txt = strrep(txt, '\', filesep);
while ~isempty(txt) && (txt(end) == '/' || txt(end) == '\')
    txt(end) = [];
end
end
function tf = localSameNumeric(a, b)
a = double(a);
b = double(b);
tf = isequal(size(a), size(b)) && all(abs(a(:) - b(:)) <= 1e-12 | (isnan(a(:)) & isnan(b(:))));
end
function S_out = localPrepareEnergyData(inputDir, energyLabel, cMetaFile, xRangeRm, gridResolutionRm, minOrbitCount, ...
    aggregateMethod, aggregatePercentile, bootstrapSamples, bootstrapPercentiles, bootstrapSeed)
cfg = struct();
cfg.massTarget = 32;
cfg.vxRangeKms = [-inf, 0];
cfg.nRangeCm3 = [0, inf];
cfg.grid = struct();
cfg.grid.yRange = [-3, 3];
cfg.grid.zRange = [-3, 3];
cfg.grid.resolution = 0.1;
cfg.grid.minCount = 1;
cfg.grid.minOrbitCount = 20;
assert(isscalar(gridResolutionRm) && isfinite(gridResolutionRm) && gridResolutionRm > 0, ...
    'gridResolutionRm must be a positive scalar in R_M.');
cfg.grid.resolution = gridResolutionRm;
user = struct();
user.inputDir = inputDir;
user.cMetaFile = cMetaFile;
user.startTime = datetime(2015, 1, 1, 0, 0, 0, 'TimeZone', 'UTC');
user.endTime = datetime(2024, 12, 31, 23, 59, 59, 'TimeZone', 'UTC');
user.xRangeRm = xRangeRm;
user.gridResolutionRm = gridResolutionRm;
user.matchToleranceSeconds = 1;
user.bxEdges = -20:1:20;
user.energyLabel = energyLabel;
user.minOrbitCount = minOrbitCount;
user.aggregateMethod = aggregateMethod;
user.aggregatePercentile = aggregatePercentile;
user.bootstrapSamples = bootstrapSamples;
user.bootstrapPercentiles = bootstrapPercentiles;
user.bootstrapSeed = bootstrapSeed;
assert(isfolder(user.inputDir), 'Missing orbit MAT directory: %s', user.inputDir);
assert(isfile(user.cMetaFile), 'Missing C meta file: %s', user.cMetaFile);
speciesLabel = localMassLabel(cfg.massTarget);
S_meta = load(user.cMetaFile, 'C_list', 'segmentStart', 'segmentEnd');
C_list = S_meta.C_list;
segmentStart = S_meta.segmentStart;
segmentEnd = S_meta.segmentEnd;
yEdges = cfg.grid.yRange(1):cfg.grid.resolution:cfg.grid.yRange(2);
if abs(yEdges(end) - cfg.grid.yRange(2)) > eps
    yEdges(end+1) = cfg.grid.yRange(2);
end
zEdges = cfg.grid.zRange(1):cfg.grid.resolution:cfg.grid.zRange(2);
if abs(zEdges(end) - cfg.grid.zRange(2)) > eps
    zEdges(end+1) = cfg.grid.zRange(2);
end
yCenters = yEdges(1:end-1) + diff(yEdges) / 2;
zCenters = zEdges(1:end-1) + diff(zEdges) / 2;
ny = numel(yCenters);
nz = numel(zCenters);
R_M_km = 3396;
orbitMedBxYZ = localEmptyBinRecords();
orbitMedFluxYZ = localEmptyBinRecords();
orbitMedVxYZ = localEmptyBinRecords();
orbitMedDensityYZ = localEmptyBinRecords();
files = dir(fullfile(user.inputDir, 'orbit_*.mat'));
assert(~isempty(files), 'No orbit MAT files found in %s', user.inputDir);
fprintf('Reading %d orbit MAT files from %s\n', numel(files), user.inputDir);
for f = 1:numel(files)
    filePath = fullfile(files(f).folder, files(f).name);
    S_orbit = load(filePath, 'segmentStartTime', 'segmentEndTime', ...
        'n_O2plus_cm3', 'vx_O2plus_mso_kms', 'pos_mso_km', 'B_mso_nT');
    if ~isfield(S_orbit, 'segmentStartTime') || ~isfield(S_orbit, 'segmentEndTime')
        continue;
    end
    if S_orbit.segmentEndTime < user.startTime || S_orbit.segmentStartTime > user.endTime
        continue;
    end
    if ~isfield(S_orbit, 'pos_mso_km') || isempty(S_orbit.pos_mso_km) || ...
            ~isfield(S_orbit, 'B_mso_nT') || isempty(S_orbit.B_mso_nT) || ...
            ~isfield(S_orbit, 'n_O2plus_cm3') || isempty(S_orbit.n_O2plus_cm3) || ...
            ~isfield(S_orbit, 'vx_O2plus_mso_kms') || isempty(S_orbit.vx_O2plus_mso_kms)
        continue;
    end
    idxC = localMatchSegmentIndex(segmentStart, segmentEnd, ...
        S_orbit.segmentStartTime, S_orbit.segmentEndTime, user.matchToleranceSeconds);
    if isempty(idxC) || idxC < 1 || idxC > numel(C_list)
        continue;
    end
    C = C_list{idxC};
    if isempty(C) || ~all(size(C) == [3, 3]) || any(~isfinite(C), 'all')
        continue;
    end
    pos_mso_km = double(S_orbit.pos_mso_km);
    pos_mse_km = (C * pos_mso_km.').';
    pos_mse_rm = pos_mse_km ./ R_M_km;
    X = pos_mse_rm(:, 1);
    Y = pos_mse_rm(:, 2);
    Z = pos_mse_rm(:, 3);
    B_mso_nT = double(S_orbit.B_mso_nT);
    if size(B_mso_nT, 2) < 3
        continue;
    end
    B_mse_nT = (C * B_mso_nT(:, 1:3).').';
    Bx = B_mse_nT(:, 1);
    density = double(S_orbit.n_O2plus_cm3(:));
    vx = double(S_orbit.vx_O2plus_mso_kms(:));
    if numel(Bx) ~= numel(X) || numel(density) ~= numel(X) || numel(vx) ~= numel(X)
        continue;
    end
    flux = density .* vx * 100000;
    keepFlux = isfinite(flux) & isfinite(density) & isfinite(vx) & ...
        isfinite(X) & isfinite(Y) & isfinite(Z) & isfinite(Bx);
    keepFlux = keepFlux & density >= cfg.nRangeCm3(1) & density <= cfg.nRangeCm3(2);
    keepFlux = keepFlux & vx >= cfg.vxRangeKms(1) & vx <= cfg.vxRangeKms(2);
    keepFlux = keepFlux & X >= user.xRangeRm(1) & X <= user.xRangeRm(2);
    if ~any(keepFlux)
        continue;
    end
    absFlux = abs(flux(keepFlux));
    orbitMedBxYZ = localAppendBinRecords(orbitMedBxYZ, ...
        localAggregateRecordsByBin(Bx(keepFlux), Y(keepFlux), Z(keepFlux), ...
        yEdges, zEdges, [ny, nz], user.aggregateMethod, user.aggregatePercentile));
    orbitMedFluxYZ = localAppendBinRecords(orbitMedFluxYZ, ...
        localAggregateRecordsByBin(absFlux, Y(keepFlux), Z(keepFlux), ...
        yEdges, zEdges, [ny, nz], user.aggregateMethod, user.aggregatePercentile));
    orbitMedVxYZ = localAppendBinRecords(orbitMedVxYZ, ...
        localAggregateRecordsByBin(vx(keepFlux), Y(keepFlux), Z(keepFlux), ...
        yEdges, zEdges, [ny, nz], user.aggregateMethod, user.aggregatePercentile));
    orbitMedDensityYZ = localAppendBinRecords(orbitMedDensityYZ, ...
        localAggregateRecordsByBin(density(keepFlux), Y(keepFlux), Z(keepFlux), ...
        yEdges, zEdges, [ny, nz], user.aggregateMethod, user.aggregatePercentile));
end
[medBxMap, orbitCountBxYZMap] = localAggregateMapFromBinRecords( ...
    orbitMedBxYZ.values, orbitMedBxYZ.xIdx, orbitMedBxYZ.yIdx, ...
    [ny, nz], minOrbitCount, user.aggregateMethod, user.aggregatePercentile);
[medFluxYZMap, orbitCountFluxYZMap] = localAggregateMapFromBinRecords( ...
    orbitMedFluxYZ.values, orbitMedFluxYZ.xIdx, orbitMedFluxYZ.yIdx, ...
    [ny, nz], minOrbitCount, user.aggregateMethod, user.aggregatePercentile);
[medVxYZMap, orbitCountVxYZMap] = localAggregateMapFromBinRecords( ...
    orbitMedVxYZ.values, orbitMedVxYZ.xIdx, orbitMedVxYZ.yIdx, ...
    [ny, nz], minOrbitCount, user.aggregateMethod, user.aggregatePercentile);
[medDensityYZMap, orbitCountDensityYZMap] = localAggregateMapFromBinRecords( ...
    orbitMedDensityYZ.values, orbitMedDensityYZ.xIdx, orbitMedDensityYZ.yIdx, ...
    [ny, nz], minOrbitCount, user.aggregateMethod, user.aggregatePercentile);
[fluxMedianLogMap, fluxCiLowLogMap, fluxCiHighLogMap, fluxCiWidthDexMap] = ...
    localBootstrapMedianLogMap(orbitMedFluxYZ.values, orbitMedFluxYZ.xIdx, orbitMedFluxYZ.yIdx, ...
    [ny, nz], minOrbitCount, bootstrapSamples, bootstrapPercentiles, bootstrapSeed);
aggregationMethod = localAggregationMethodLabel(user.aggregateMethod, user.aggregatePercentile);
bootstrapMethod = sprintf('orbit-level bootstrap of log10 flux median, N=%d, CI=[%g %g] percentile', ...
    bootstrapSamples, bootstrapPercentiles(1), bootstrapPercentiles(2));
S_out = struct();
S_out.user = user;
S_out.cfg = cfg;
S_out.speciesLabel = speciesLabel;
S_out.yCenters = yCenters;
S_out.zCenters = zCenters;
S_out.medBxMap = medBxMap;
S_out.medFluxYZMap = medFluxYZMap;
S_out.fluxMedianLogMap = fluxMedianLogMap;
S_out.fluxCiLowLogMap = fluxCiLowLogMap;
S_out.fluxCiHighLogMap = fluxCiHighLogMap;
S_out.fluxCiWidthDexMap = fluxCiWidthDexMap;
S_out.medDensityYZMap = medDensityYZMap;
S_out.medVxYZMap = medVxYZMap;
S_out.orbitCountBxYZMap = orbitCountBxYZMap;
S_out.orbitCountFluxYZMap = orbitCountFluxYZMap;
S_out.orbitCountDensityYZMap = orbitCountDensityYZMap;
S_out.orbitCountVxYZMap = orbitCountVxYZMap;
S_out.aggregationMethod = aggregationMethod;
S_out.bootstrapMethod = bootstrapMethod;
S_out.bFieldCoordinate = 'MSE';
end
function records = localEmptyBinRecords()
records = struct('values', zeros(0, 1), 'xIdx', zeros(0, 1), 'yIdx', zeros(0, 1));
end
function out = localAppendBinRecords(out, records)
out.values = [out.values; records.values];
out.xIdx = [out.xIdx; records.xIdx];
out.yIdx = [out.yIdx; records.yIdx];
end
function records = localAggregateRecordsByBin(values, xVals, yVals, xEdges, yEdges, mapSize, aggregateMethod, percentileValue)
valid = isfinite(values) & isfinite(xVals) & isfinite(yVals);
[~, xIdx] = histc(xVals, xEdges);
[~, yIdx] = histc(yVals, yEdges);
valid = valid & xIdx >= 1 & xIdx <= mapSize(1) & yIdx >= 1 & yIdx <= mapSize(2);
if ~any(valid)
    records = localEmptyBinRecords();
    return;
end
lin = sub2ind(mapSize, xIdx(valid), yIdx(valid));
[binLin, ~, binGroup] = unique(lin);
aggVals = accumarray(binGroup, values(valid), [], ...
    @(x) localAggregateValues(x, aggregateMethod, percentileValue), NaN);
[binXIdx, binYIdx] = ind2sub(mapSize, binLin);
records = struct();
records.values = aggVals(:);
records.xIdx = binXIdx(:);
records.yIdx = binYIdx(:);
end
function [map, countMap] = localAggregateMapFromBinRecords(values, xIdx, yIdx, mapSize, minCount, aggregateMethod, percentileValue)
valid = isfinite(values) & ~isnan(xIdx) & ~isnan(yIdx);
valid = valid & xIdx >= 1 & xIdx <= mapSize(1) & yIdx >= 1 & yIdx <= mapSize(2);
values = values(valid);
xIdx = xIdx(valid);
yIdx = yIdx(valid);
if isempty(values)
    map = NaN(mapSize);
    countMap = zeros(mapSize);
    return;
end
lin = sub2ind(mapSize, xIdx, yIdx);
aggVals = accumarray(lin, values, [prod(mapSize), 1], ...
    @(x) localAggregateValues(x, aggregateMethod, percentileValue), NaN);
map = reshape(aggVals, mapSize);
countMap = accumarray(lin, 1, [prod(mapSize), 1], @sum, 0);
countMap = reshape(countMap, mapSize);
map(countMap < minCount) = NaN;
end
function [medianLogMap, ciLowLogMap, ciHighLogMap, ciWidthDexMap] = ...
    localBootstrapMedianLogMap(values, xIdx, yIdx, mapSize, minCount, nBoot, ciPercentiles, rngSeed)
valid = isfinite(values) & values > 0 & ~isnan(xIdx) & ~isnan(yIdx);
valid = valid & xIdx >= 1 & xIdx <= mapSize(1) & yIdx >= 1 & yIdx <= mapSize(2);
values = log10(values(valid));
xIdx = xIdx(valid);
yIdx = yIdx(valid);
medianLogMap = NaN(mapSize);
ciLowLogMap = NaN(mapSize);
ciHighLogMap = NaN(mapSize);
ciWidthDexMap = NaN(mapSize);
if isempty(values)
    return;
end
rng(rngSeed, 'twister');
lin = sub2ind(mapSize, xIdx, yIdx);
[binLin, ~, binGroup] = unique(lin);
for iBin = 1:numel(binLin)
    binValues = values(binGroup == iBin);
    binValues = binValues(isfinite(binValues));
    nValue = numel(binValues);
    if nValue < minCount
        continue;
    end
    [ix, iy] = ind2sub(mapSize, binLin(iBin));
    medianLogMap(ix, iy) = median(binValues, 'omitnan');
    bootIdx = randi(nValue, nValue, nBoot);
    bootMedian = median(binValues(bootIdx), 1, 'omitnan');
    ci = prctile(bootMedian, ciPercentiles);
    ciLowLogMap(ix, iy) = ci(1);
    ciHighLogMap(ix, iy) = ci(2);
    ciWidthDexMap(ix, iy) = ci(2) - ci(1);
end
end
function y = localAggregateValues(x, aggregateMethod, percentileValue)
x = x(isfinite(x));
if isempty(x)
    y = NaN;
    return;
end
switch lower(string(aggregateMethod))
    case "percentile"
        y = prctile(x, percentileValue);
    case "mean"
        y = mean(x, 'omitnan');
    otherwise
        error('Unsupported aggregateMethod: %s', string(aggregateMethod));
end
end
function label = localAggregationMethodLabel(aggregateMethod, percentileValue)
switch lower(string(aggregateMethod))
    case "percentile"
        if abs(percentileValue - 50) < eps
            label = 'median of per-orbit per-bin median values';
        else
            label = sprintf('p%g of per-orbit per-bin p%g values', percentileValue, percentileValue);
        end
    case "mean"
        label = 'mean of per-orbit per-bin mean values';
    otherwise
        label = char(string(aggregateMethod));
end
end
function idxC = localMatchSegmentIndex(segmentStart, segmentEnd, orbitStart, orbitEnd, tolSec)
idxC = [];
ds = abs(seconds(segmentStart - orbitStart));
de = abs(seconds(segmentEnd - orbitEnd));
idxExact = find(ds <= tolSec & de <= tolSec, 1, 'first');
if ~isempty(idxExact)
    idxC = idxExact;
    return;
end
overlapStart = max(segmentStart, orbitStart);
overlapEnd = min(segmentEnd, orbitEnd);
overlapSec = seconds(overlapEnd - overlapStart);
overlapSec(~isfinite(overlapSec)) = -inf;
overlapSec(overlapSec < 0) = -inf;
[bestOverlap, idxOverlap] = max(overlapSec);
if isfinite(bestOverlap) && bestOverlap > 0
    idxC = idxOverlap;
    return;
end
score = ds + de;
score(~isfinite(score)) = inf;
[bestScore, idxNear] = min(score);
if isfinite(bestScore)
    idxC = idxNear;
end
end
function clims = localPanelClims(data, fieldName, userClim, mode)
nPanel = numel(data);
clims = cell(nPanel, 1);
if iscell(userClim)
    assert(numel(userClim) == nPanel, 'Color-limit cell arrays must have one entry per energy column.');
    for i = 1:nPanel
        clims{i} = localResolvePanelClim(data{i}.(fieldName), userClim{i}, mode);
    end
elseif isempty(userClim)
    for i = 1:nPanel
        clims{i} = localResolvePanelClim(data{i}.(fieldName), [], mode);
    end
else
    userClim = double(userClim);
    if isequal(size(userClim), [1, 2])
        for i = 1:nPanel
            clims{i} = localResolvePanelClim(data{i}.(fieldName), userClim, mode);
        end
    else
        assert(isequal(size(userClim), [nPanel, 2]), ...
            'Numeric color limits must be [lo hi] or N-by-2 with one row per energy column.');
        for i = 1:nPanel
            clims{i} = localResolvePanelClim(data{i}.(fieldName), userClim(i, :), mode);
        end
    end
end
end
function clim = localResolvePanelClim(map, userClim, mode)
if ~isempty(userClim)
    clim = double(userClim);
    assert(numel(clim) == 2 && all(isfinite(clim)) && clim(1) < clim(2), ...
        'Color limits must be a finite increasing two-element vector.');
    return;
end
values = double(map);
values = values(isfinite(values));
if strcmp(mode, 'log')
    values = values(values > 0);
end
if isempty(values)
    clim = [];
    return;
end
switch mode
    case 'symmetric'
        maxAbs = max(abs(values));
        if maxAbs > 0
            clim = [-maxAbs, maxAbs];
        else
            clim = [-1, 1];
        end
    case 'count'
        clim = [0, max(values)];
        if clim(2) <= clim(1)
            clim(2) = clim(1) + 1;
        end
    case 'log'
        logValues = log10(values);
        clim = [min(logValues), max(logValues)];
        if clim(2) <= clim(1)
            clim(2) = clim(1) + 1;
        end
    otherwise
        clim = [min(values), max(values)];
        if clim(2) <= clim(1)
            clim(2) = clim(1) + 1;
        end
end
end
function localPlotEnergyPanel(ax, yCenters, zCenters, map, validGridMap, titleText, cbarText, plotKind, iRow, iCol, style)
switch plotKind
    case 'bx'
        plotMap = map.';
        cmap = style.divergingCmap;
        clim = style.bxClim{iCol};
        alphaData = isfinite(plotMap);
    case 'flux'
        plotMap = log10(map).';
        cmap = style.fluxCmap;
        clim = style.fluxClim{iCol};
        alphaData = isfinite(plotMap);
    case 'flux_ci_width'
        plotMap = map.';
        cmap = style.fluxCmap;
        clim = style.fluxCiWidthClim{iCol};
        alphaData = isfinite(plotMap);
    case 'density'
        plotMap = log10(map).';
        cmap = style.fluxCmap;
        clim = style.densityClim{iCol};
        alphaData = isfinite(plotMap);
    case 'vx'
        plotMap = map.';
        cmap = style.fluxCmap;
        clim = style.vxClim{iCol};
        alphaData = isfinite(plotMap);
    otherwise
        plotMap = double(map).';
        cmap = style.fluxCmap;
        clim = style.countClim{iCol};
        alphaData = isfinite(validGridMap.');
        plotMap(~alphaData) = NaN;
end
img = imagesc(ax, yCenters, zCenters, plotMap);
set(img, 'AlphaData', alphaData);
set(ax, 'YDir', 'normal');
colormap(ax, cmap);
if ~isempty(clim)
    caxis(ax, clim);
end
localStyleAxes(ax, titleText, iRow, iCol, style);
cb = colorbar(ax, 'eastoutside');
cb.Label.String = cbarText;
localStyleColorbar(cb, style);
end
function localStyleAxes(ax, titleText, iRow, iCol, style)
set(ax, 'FontSize', style.axisFontSize, 'FontName', style.fontName, ...
    'FontWeight', 'bold', 'LineWidth', 0.9, 'TickDir', 'out', ...
    'TickLength', [0.012, 0.012], 'Layer', 'top', 'Color', 'w');
box(ax, 'on');
pbaspect(ax, [1, 1, 1]);
title(ax, titleText, 'FontSize', style.titleFontSize, ...
    'FontName', style.fontName, 'FontWeight', 'bold');
if iRow == 1
    xlabel(ax, 'Y_{MSE} (R_M)', 'FontSize', style.labelFontSize, ...
        'FontName', style.fontName, 'FontWeight', 'bold');
else
    xlabel(ax, '');
end
if iCol == 1
    ylabel(ax, 'Z_{MSE} (R_M)', 'FontSize', style.labelFontSize, ...
        'FontName', style.fontName, 'FontWeight', 'bold');
else
    ylabel(ax, '');
end
xlim(ax, [-2, 2]);
xticks(ax, -2:1:2);
ylim(ax, [-2, 2]);
localFormatAxesTicks(ax);
hold(ax, 'on');
theta = linspace(0, 2*pi, 361);
plot(ax, cos(theta), sin(theta), 'k--', 'LineWidth', 1.0);
hold(ax, 'off');
localAddPanelLabel(ax, iCol, style);
end
function localStyleColorbar(cb, style)
cb.Label.FontSize = style.cbarLabelSize;
cb.Label.FontName = style.fontName;
cb.Label.FontWeight = 'bold';
cb.FontSize = style.cbarTickSize;
cb.FontName = style.fontName;
cb.FontWeight = 'bold';
cb.LineWidth = 0.8;
cb.TickDirection = 'out';
localFormatColorbarTicks(cb);
end
function localFormatAxesTicks(ax)
ax.XTickLabel = arrayfun(@(v) sprintf('%.1f', v), ax.XTick, 'UniformOutput', false);
ax.YTickLabel = arrayfun(@(v) sprintf('%.1f', v), ax.YTick, 'UniformOutput', false);
end
function localFormatColorbarTicks(cb)
cb.TickLabels = arrayfun(@(v) sprintf('%.1f', v), cb.Ticks, 'UniformOutput', false);
end
function localAddPanelLabel(ax, iPanel, style)
labelText = sprintf('(%c)', char('a' + iPanel - 1));
text(ax, 0.00, 1.015, labelText, ...
    'Units', 'normalized', ...
    'HorizontalAlignment', 'left', ...
    'VerticalAlignment', 'bottom', ...
    'FontSize', style.panelFontSize, ...
    'FontName', style.fontName, ...
    'FontWeight', 'bold', ...
    'Color', 'k', ...
    'Clipping', 'off');
end
function cmap = localDivergingColormap(n)
if nargin < 1
    n = 256;
end
anchorX = [0, 0.5, 1];
anchorC = [
    0.145, 0.282, 0.749;
    1.000, 1.000, 1.000;
    0.706, 0.016, 0.150
    ];
queryX = linspace(0, 1, n).';
cmap = interp1(anchorX, anchorC, queryX, 'linear');
end
function folderName = localDefaultFolderName(energyRangeEv)
lo = energyRangeEv(1);
hi = energyRangeEv(2);
if isfinite(lo) && isfinite(hi)
    folderName = sprintf('STATIC_%sto%seV', localEnergyToken(lo), localEnergyToken(hi));
elseif isfinite(lo)
    folderName = sprintf('STATIC_gt_%seV', localEnergyToken(lo));
else
    folderName = sprintf('STATIC_lt_%seV', localEnergyToken(hi));
end
end
function txt = localRangeLabel(energyRangeEv)
lo = energyRangeEv(1);
hi = energyRangeEv(2);
if isfinite(lo) && isfinite(hi)
    txt = sprintf('%g-%g eV', lo, hi);
elseif isfinite(lo)
    txt = sprintf('>%g eV', lo);
else
    txt = sprintf('<%g eV', hi);
end
end
function token = localEnergyToken(value)
token = strrep(sprintf('%g', value), '.', 'p');
end
function label = localMassLabel(massTarget)
if ~isfinite(massTarget)
    label = 'Ion';
elseif abs(massTarget - 32) < 1e-6
    label = 'O_2^+';
elseif abs(massTarget - 16) < 1e-6
    label = 'O^+';
else
    label = sprintf('m=%g amu', massTarget);
end
end
