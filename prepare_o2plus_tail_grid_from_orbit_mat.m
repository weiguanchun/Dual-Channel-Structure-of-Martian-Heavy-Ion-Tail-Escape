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
scriptDir = fileparts(mfilename('fullpath'));
packageDir = fileparts(scriptDir);
dataDir = fullfile(packageDir, 'figures_data');
user = struct();
defaultOrbitMatDir = fullfile(dataDir, 'orbit_mat');
if isfolder(defaultOrbitMatDir)
    user.inputDir = defaultOrbitMatDir;
else
    user.inputDir = fullfile(dataDir, 'STATIC_40to1000eV');
end
user.cMetaFile = fullfile(dataDir, 'C_mso2mse_fixedVx_meta_20141101_20241231.mat');
user.startTime = datetime(2015, 1, 1, 0, 0, 0, 'TimeZone', 'UTC');
user.endTime = datetime(2024, 12, 31, 23, 59, 59, 'TimeZone', 'UTC');
user.xRangeRm = [-1.0, -0.5];
user.matchToleranceSeconds = 1;
user.bxEdges = -20:1:20;
user.outMat = fullfile(dataDir, 'o2plus_tail_grid_from_orbit_mat_data.mat');
user.aggregateMethod = 'percentile';
user.aggregatePercentile = 50;
user.minOrbitCount = [];
user.clockAngleRangesDeg = [];
user.coneAngleRangesDeg = [];
user.imfBMagRangesNt = [];
if exist('prepareOverride', 'var') && isstruct(prepareOverride)
    if isfield(prepareOverride, 'inputDir')
        user.inputDir = prepareOverride.inputDir;
    end
    if isfield(prepareOverride, 'outMat')
        user.outMat = prepareOverride.outMat;
    end
    if isfield(prepareOverride, 'energyLabel')
        user.energyLabel = prepareOverride.energyLabel;
    end
    if isfield(prepareOverride, 'startTime')
        user.startTime = prepareOverride.startTime;
    end
    if isfield(prepareOverride, 'endTime')
        user.endTime = prepareOverride.endTime;
    end
    if isfield(prepareOverride, 'xRangeRm')
        user.xRangeRm = prepareOverride.xRangeRm;
    end
    if isfield(prepareOverride, 'gridResolutionRm')
        cfg.grid.resolution = prepareOverride.gridResolutionRm;
        assert(isscalar(cfg.grid.resolution) && isfinite(cfg.grid.resolution) && cfg.grid.resolution > 0, ...
            'prepareOverride.gridResolutionRm must be a positive finite scalar.');
    end
    if isfield(prepareOverride, 'aggregatePercentile')
        user.aggregatePercentile = prepareOverride.aggregatePercentile;
    end
    if isfield(prepareOverride, 'aggregateMethod')
        user.aggregateMethod = localValidateAggregateMethod(prepareOverride.aggregateMethod);
    end
    if isfield(prepareOverride, 'minOrbitCount')
        user.minOrbitCount = prepareOverride.minOrbitCount;
        assert(isscalar(user.minOrbitCount) && isfinite(user.minOrbitCount) && user.minOrbitCount >= 0, ...
            'prepareOverride.minOrbitCount must be a finite nonnegative scalar.');
    end
    if isfield(prepareOverride, 'clockAngleRangesDeg')
        user.clockAngleRangesDeg = localValidateClockRangeSet(prepareOverride.clockAngleRangesDeg);
        user.clockAngleLabel = localClockRangeLabel(user.clockAngleRangesDeg);
    end
    if isfield(prepareOverride, 'coneAngleRangesDeg')
        user.coneAngleRangesDeg = localValidateConeRangeSet(prepareOverride.coneAngleRangesDeg);
        user.coneAngleLabel = localConeRangeLabel(user.coneAngleRangesDeg);
    end
    if isfield(prepareOverride, 'imfBMagRangesNt')
        user.imfBMagRangesNt = localValidateImfBMagRangeSet(prepareOverride.imfBMagRangesNt);
        user.imfBMagLabel = localImfBMagRangeLabel(user.imfBMagRangesNt);
    end
end
user.gridResolutionRm = cfg.grid.resolution;
assert(isfolder(user.inputDir), 'Missing orbit MAT directory: %s', user.inputDir);
assert(isfile(user.cMetaFile), 'Missing C meta file: %s', user.cMetaFile);
speciesLabel = localMassLabel(cfg.massTarget);
fprintf('Preparing combined figure data from orbit MAT for %s.\n', speciesLabel);
S = load(user.cMetaFile, 'C_list', 'segmentStart', 'segmentEnd', 'B_mean_mso');
C_list = S.C_list;
segmentStart = S.segmentStart;
segmentEnd = S.segmentEnd;
if ~isempty(user.clockAngleRangesDeg)
    assert(isfield(S, 'B_mean_mso'), 'Missing B_mean_mso in %s for IMF clock-angle filtering.', user.cMetaFile);
    clockAngleDeg = localClockAngleDeg(S.B_mean_mso);
else
    clockAngleDeg = NaN(numel(C_list), 1);
end
if ~isempty(user.coneAngleRangesDeg)
    assert(isfield(S, 'B_mean_mso'), 'Missing B_mean_mso in %s for IMF cone-angle filtering.', user.cMetaFile);
    coneAngleDeg = localConeAngleDeg(S.B_mean_mso);
else
    coneAngleDeg = NaN(numel(C_list), 1);
end
if ~isempty(user.imfBMagRangesNt)
    assert(isfield(S, 'B_mean_mso'), 'Missing B_mean_mso in %s for IMF |B| filtering.', user.cMetaFile);
    imfBMagNt = localImfBMagNt(S.B_mean_mso);
else
    imfBMagNt = NaN(numel(C_list), 1);
end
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
bxEdges = user.bxEdges;
bxCenters = bxEdges(1:end-1) + diff(bxEdges) / 2;
numBxBins = numel(bxCenters);
R_M_km = 3396;
if ~isempty(user.minOrbitCount)
    minOrbitCount = user.minOrbitCount;
elseif isfield(cfg.grid, 'minOrbitCount')
    minOrbitCount = cfg.grid.minOrbitCount;
else
    minOrbitCount = cfg.grid.minCount;
end
orbitMedFluxYZ = localEmptyBinRecords();
orbitMedBxYZ = localEmptyBinRecords();
orbitMedByYZ = localEmptyBinRecords();
orbitMedBzYZ = localEmptyBinRecords();
orbitMedBmagYZ = localEmptyBinRecords();
orbitMedFluxBxZ = localEmptyBinRecords();
orbitMedVxYZ = localEmptyBinRecords();
orbitMedDensityYZ = localEmptyBinRecords();
files = dir(fullfile(user.inputDir, 'orbit_*.mat'));
assert(~isempty(files), 'No orbit MAT files found in %s', user.inputDir);
for f = 1:numel(files)
    filePath = fullfile(files(f).folder, files(f).name);
    S_orbit = load(filePath, 'segmentStartTime', 'segmentEndTime', 'n_O2plus_cm3', ...
        'vx_O2plus_mso_kms', 'pos_mso_km', 'B_mso_nT');
    if ~isfield(S_orbit, 'segmentStartTime') || ~isfield(S_orbit, 'segmentEndTime')
        continue;
    end
    if S_orbit.segmentEndTime < user.startTime || S_orbit.segmentStartTime > user.endTime
        continue;
    end
    if ~isfield(S_orbit, 'pos_mso_km') || isempty(S_orbit.pos_mso_km) || ...
            ~isfield(S_orbit, 'B_mso_nT') || isempty(S_orbit.B_mso_nT)
        continue;
    end
    idxC = localMatchSegmentIndex(segmentStart, segmentEnd, ...
        S_orbit.segmentStartTime, S_orbit.segmentEndTime, user.matchToleranceSeconds);
    if isempty(idxC)
        continue;
    end
    if ~isempty(user.clockAngleRangesDeg)
        if idxC > numel(clockAngleDeg) || ~localClockAngleInRanges(clockAngleDeg(idxC), user.clockAngleRangesDeg)
            continue;
        end
    end
    if ~isempty(user.coneAngleRangesDeg)
        if idxC > numel(coneAngleDeg) || ~localConeAngleInRanges(coneAngleDeg(idxC), user.coneAngleRangesDeg)
            continue;
        end
    end
    if ~isempty(user.imfBMagRangesNt)
        if idxC > numel(imfBMagNt) || ~localImfBMagInRanges(imfBMagNt(idxC), user.imfBMagRangesNt)
            continue;
        end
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
    By = B_mse_nT(:, 2);
    Bz = B_mse_nT(:, 3);
    Bmag = sqrt(sum(B_mse_nT.^2, 2));
    if ~isfield(S_orbit, 'n_O2plus_cm3') || ~isfield(S_orbit, 'vx_O2plus_mso_kms')
        continue;
    end
    density = double(S_orbit.n_O2plus_cm3(:));
    vx = double(S_orbit.vx_O2plus_mso_kms(:));
    flux = density .* vx * 100000;
    keepFlux = isfinite(flux) & isfinite(density) & isfinite(vx) & ...
        isfinite(X) & isfinite(Y) & isfinite(Z) & ...
        isfinite(Bx) & isfinite(By) & isfinite(Bz) & isfinite(Bmag);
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
    orbitMedByYZ = localAppendBinRecords(orbitMedByYZ, ...
        localAggregateRecordsByBin(By(keepFlux), Y(keepFlux), Z(keepFlux), ...
        yEdges, zEdges, [ny, nz], user.aggregateMethod, user.aggregatePercentile));
    orbitMedBzYZ = localAppendBinRecords(orbitMedBzYZ, ...
        localAggregateRecordsByBin(Bz(keepFlux), Y(keepFlux), Z(keepFlux), ...
        yEdges, zEdges, [ny, nz], user.aggregateMethod, user.aggregatePercentile));
    orbitMedBmagYZ = localAppendBinRecords(orbitMedBmagYZ, ...
        localAggregateRecordsByBin(Bmag(keepFlux), Y(keepFlux), Z(keepFlux), ...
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
    orbitMedFluxBxZ = localAppendBinRecords(orbitMedFluxBxZ, ...
        localAggregateRecordsByBin(absFlux, Bx(keepFlux), Z(keepFlux), ...
        bxEdges, zEdges, [numBxBins, nz], user.aggregateMethod, user.aggregatePercentile));
end
[medBxMap, orbitCountBxYZMap] = localAggregateMapFromBinRecords( ...
    orbitMedBxYZ.values, orbitMedBxYZ.xIdx, orbitMedBxYZ.yIdx, ...
    [ny, nz], minOrbitCount, user.aggregateMethod, user.aggregatePercentile);
[medByMap, orbitCountByYZMap] = localAggregateMapFromBinRecords( ...
    orbitMedByYZ.values, orbitMedByYZ.xIdx, orbitMedByYZ.yIdx, ...
    [ny, nz], minOrbitCount, user.aggregateMethod, user.aggregatePercentile);
[medBzMap, orbitCountBzYZMap] = localAggregateMapFromBinRecords( ...
    orbitMedBzYZ.values, orbitMedBzYZ.xIdx, orbitMedBzYZ.yIdx, ...
    [ny, nz], minOrbitCount, user.aggregateMethod, user.aggregatePercentile);
[medBmagMap, orbitCountBmagYZMap] = localAggregateMapFromBinRecords( ...
    orbitMedBmagYZ.values, orbitMedBmagYZ.xIdx, orbitMedBmagYZ.yIdx, ...
    [ny, nz], minOrbitCount, user.aggregateMethod, user.aggregatePercentile);
[medFluxYZMap, orbitCountFluxYZMap] = localAggregateMapFromBinRecords( ...
    orbitMedFluxYZ.values, orbitMedFluxYZ.xIdx, orbitMedFluxYZ.yIdx, ...
    [ny, nz], minOrbitCount, user.aggregateMethod, user.aggregatePercentile);
[medFluxBxZMap, orbitCountFluxBxZMap] = localAggregateMapFromBinRecords( ...
    orbitMedFluxBxZ.values, orbitMedFluxBxZ.xIdx, orbitMedFluxBxZ.yIdx, ...
    [numBxBins, nz], minOrbitCount, user.aggregateMethod, user.aggregatePercentile);
[medVxYZMap, orbitCountVxYZMap] = localAggregateMapFromBinRecords( ...
    orbitMedVxYZ.values, orbitMedVxYZ.xIdx, orbitMedVxYZ.yIdx, ...
    [ny, nz], minOrbitCount, user.aggregateMethod, user.aggregatePercentile);
[medDensityYZMap, orbitCountDensityYZMap] = localAggregateMapFromBinRecords( ...
    orbitMedDensityYZ.values, orbitMedDensityYZ.xIdx, orbitMedDensityYZ.yIdx, ...
    [ny, nz], minOrbitCount, user.aggregateMethod, user.aggregatePercentile);
aggregationMethod = localAggregationMethodLabel(user.aggregateMethod, user.aggregatePercentile);
bFieldCoordinate = 'MSE';
orbitMedFluxYZRecords = orbitMedFluxYZ;
outMat = user.outMat;
save(outMat, 'user', 'cfg', 'speciesLabel', 'yCenters', 'zCenters', 'bxCenters', ...
    'medBxMap', 'medByMap', 'medBzMap', 'medBmagMap', ...
    'medFluxYZMap', 'medFluxBxZMap', 'medVxYZMap', 'medDensityYZMap', ...
    'orbitCountBxYZMap', 'orbitCountByYZMap', 'orbitCountBzYZMap', 'orbitCountBmagYZMap', ...
    'orbitCountFluxYZMap', 'orbitCountFluxBxZMap', ...
    'orbitCountVxYZMap', 'orbitCountDensityYZMap', ...
    'aggregationMethod', 'bFieldCoordinate', 'orbitMedFluxYZRecords', '-v7.3');
fprintf('Saved plotting data to %s\n', outMat);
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
values = values(valid);
xVals = xVals(valid);
yVals = yVals(valid);
[xIdx, ~] = discretize(xVals, xEdges);
[yIdx, ~] = discretize(yVals, yEdges);
good = ~isnan(xIdx) & ~isnan(yIdx);
if ~any(good)
    records = localEmptyBinRecords();
    return;
end
lin = sub2ind(mapSize, xIdx(good), yIdx(good));
[binLin, ~, binGroup] = unique(lin);
medVals = accumarray(binGroup, values(good), [], ...
    @(x) localAggregateValues(x, aggregateMethod, percentileValue), NaN);
[binXIdx, binYIdx] = ind2sub(mapSize, binLin);
records = struct();
records.values = medVals(:);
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
medVals = accumarray(lin, values, [prod(mapSize), 1], ...
    @(x) localAggregateValues(x, aggregateMethod, percentileValue), NaN);
map = reshape(medVals, mapSize);
countMap = accumarray(lin, 1, [prod(mapSize), 1], @sum, 0);
countMap = reshape(countMap, mapSize);
map(countMap < minCount) = NaN;
end
function y = localAggregateValues(x, aggregateMethod, percentileValue)
x = x(isfinite(x));
if isempty(x)
    y = NaN;
    return;
end
switch lower(string(aggregateMethod))
    case "mean"
        y = mean(x);
    otherwise
        y = localPercentile(x, percentileValue);
end
end
function y = localPercentile(x, percentileValue)
x = sort(x(isfinite(x)));
if isempty(x)
    y = NaN;
    return;
end
percentileValue = max(0, min(100, percentileValue));
if numel(x) == 1
    y = x(1);
    return;
end
pos = 1 + (numel(x) - 1) * percentileValue / 100;
lo = floor(pos);
hi = ceil(pos);
if lo == hi
    y = x(lo);
else
    y = x(lo) + (pos - lo) * (x(hi) - x(lo));
end
end
function method = localValidateAggregateMethod(method)
method = lower(string(method));
assert(isscalar(method) && any(method == ["percentile", "mean"]), ...
    'aggregateMethod must be ''percentile'' or ''mean''.');
method = char(method);
end
function label = localAggregationMethodLabel(aggregateMethod, percentileValue)
switch lower(string(aggregateMethod))
    case "mean"
        label = 'mean of per-orbit per-bin mean values';
    otherwise
        label = sprintf('%s of per-orbit per-bin %s values', ...
            localPercentileLabel(percentileValue), localPercentileLabel(percentileValue));
end
end
function label = localPercentileLabel(percentileValue)
if abs(percentileValue - 50) < eps
    label = 'median';
elseif abs(percentileValue - 75) < eps
    label = '75th percentile';
else
    label = sprintf('%gth percentile', percentileValue);
end
end
function angleDeg = localClockAngleDeg(B_mso)
B_mso = double(B_mso);
angleDeg = NaN(size(B_mso, 1), 1);
if size(B_mso, 2) < 3
    return;
end
By = B_mso(:, 2);
Bz = B_mso(:, 3);
yzMag = hypot(By, Bz);
valid = isfinite(By) & isfinite(Bz) & isfinite(yzMag) & yzMag > 0;
angleDeg(valid) = mod(atan2d(By(valid), Bz(valid)), 360);
end
function rangeSet = localValidateClockRangeSet(rangeSet)
rangeSet = double(rangeSet);
assert(~isempty(rangeSet) && size(rangeSet, 2) == 2, ...
    'clockAngleRangesDeg must be an N-by-2 [lo hi] array.');
assert(all(isfinite(rangeSet), 'all'), 'Clock-angle ranges must be finite.');
assert(all(rangeSet(:, 1) >= 0 & rangeSet(:, 2) <= 360), ...
    'Clock-angle ranges must stay within [0, 360] deg.');
assert(all(rangeSet(:, 1) <= rangeSet(:, 2)), ...
    'Each clock-angle range must satisfy lo <= hi.');
end
function tf = localClockAngleInRanges(angleDeg, rangeSet)
tf = false;
if ~isfinite(angleDeg)
    return;
end
for i = 1:size(rangeSet, 1)
    tf = tf || (angleDeg >= rangeSet(i, 1) && angleDeg <= rangeSet(i, 2));
end
end
function label = localClockRangeLabel(rangeSet)
parts = cell(size(rangeSet, 1), 1);
for i = 1:size(rangeSet, 1)
    parts{i} = sprintf('%g-%g', rangeSet(i, 1), rangeSet(i, 2));
end
label = sprintf('IMF \\psi_Z = %s deg', strjoin(parts, ' or '));
end
function angleDeg = localConeAngleDeg(B_mso)
B_mso = double(B_mso);
angleDeg = NaN(size(B_mso, 1), 1);
if size(B_mso, 2) < 3
    return;
end
Bmag = sqrt(sum(B_mso(:, 1:3).^2, 2));
valid = isfinite(Bmag) & Bmag > 0 & isfinite(B_mso(:, 1));
cosTheta = NaN(size(Bmag));
cosTheta(valid) = B_mso(valid, 1) ./ Bmag(valid);
cosTheta(valid) = max(min(cosTheta(valid), 1), -1);
angleDeg(valid) = acosd(cosTheta(valid));
end
function rangeSet = localValidateConeRangeSet(rangeSet)
rangeSet = double(rangeSet);
assert(~isempty(rangeSet) && size(rangeSet, 2) == 2, ...
    'coneAngleRangesDeg must be an N-by-2 [lo hi] array.');
assert(all(isfinite(rangeSet), 'all'), 'Cone-angle ranges must be finite.');
assert(all(rangeSet(:, 1) >= 0 & rangeSet(:, 2) <= 180), ...
    'Cone-angle ranges must stay within [0, 180] deg.');
assert(all(rangeSet(:, 1) <= rangeSet(:, 2)), ...
    'Each cone-angle range must satisfy lo <= hi.');
end
function tf = localConeAngleInRanges(angleDeg, rangeSet)
tf = false;
if ~isfinite(angleDeg)
    return;
end
for i = 1:size(rangeSet, 1)
    tf = tf || (angleDeg >= rangeSet(i, 1) && angleDeg <= rangeSet(i, 2));
end
end
function label = localConeRangeLabel(rangeSet)
parts = cell(size(rangeSet, 1), 1);
for i = 1:size(rangeSet, 1)
    parts{i} = sprintf('%g-%g', rangeSet(i, 1), rangeSet(i, 2));
end
label = sprintf('IMF \\theta_X = %s deg', strjoin(parts, ' or '));
end
function bMagNt = localImfBMagNt(B_mso)
B_mso = double(B_mso);
bMagNt = NaN(size(B_mso, 1), 1);
if size(B_mso, 2) < 3
    return;
end
bMagNt = sqrt(sum(B_mso(:, 1:3).^2, 2));
bMagNt(~isfinite(bMagNt)) = NaN;
end
function rangeSet = localValidateImfBMagRangeSet(rangeSet)
rangeSet = double(rangeSet);
assert(~isempty(rangeSet) && size(rangeSet, 2) == 2, ...
    'imfBMagRangesNt must be an N-by-2 [lo hi] array.');
assert(isreal(rangeSet) && all(~isnan(rangeSet), 'all'), ...
    'IMF |B| ranges must be real and cannot contain NaN.');
assert(all(rangeSet(:, 1) >= 0 & rangeSet(:, 2) >= 0), ...
    'IMF |B| ranges must be nonnegative nT values.');
assert(all(rangeSet(:, 1) <= rangeSet(:, 2)), ...
    'Each IMF |B| range must satisfy lo <= hi.');
end
function tf = localImfBMagInRanges(valueNt, rangeSet)
tf = false;
if ~isfinite(valueNt)
    return;
end
for i = 1:size(rangeSet, 1)
    tf = tf || (valueNt >= rangeSet(i, 1) && valueNt <= rangeSet(i, 2));
end
end
function label = localImfBMagRangeLabel(rangeSet)
parts = cell(size(rangeSet, 1), 1);
for i = 1:size(rangeSet, 1)
    parts{i} = sprintf('%s-%s', localScalarLabel(rangeSet(i, 1)), localScalarLabel(rangeSet(i, 2)));
end
label = sprintf('IMF |B| = %s nT', strjoin(parts, ' or '));
end
function label = localScalarLabel(value)
if isinf(value)
    label = 'Inf';
else
    label = sprintf('%g', value);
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
