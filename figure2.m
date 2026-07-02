scriptDir = fileparts(mfilename('fullpath'));
addpath(scriptDir);
packageDir = fileparts(scriptDir);
dataDir = fullfile(packageDir, 'figures_data');
figureDir = fullfile(packageDir, 'figures');
fluxClim = [4, 5.4];
plotDataMat = fullfile(dataDir, 'figure2_data.mat');
assert(isfile(plotDataMat), 'Missing packaged figure data: %s', plotDataMat);
S_plot = load(plotDataMat, 'data', 'energyRangeEv', 'energyLabel', 'plotEnergyLabel', ...
    'inputRoot', 'inputDir', 'xRangesRm', 'xRangeLabels', 'gridResolutionRm', ...
    'minOrbitCount', 'folderName', 'outputTag', 'reusePreparedData', 'processingSettings');
data = S_plot.data;
energyRangeEv = S_plot.energyRangeEv;
energyLabel = S_plot.energyLabel;
plotEnergyLabel = S_plot.plotEnergyLabel;
inputRoot = S_plot.inputRoot;
inputDir = S_plot.inputDir;
xRangesRm = S_plot.xRangesRm;
xRangeLabels = S_plot.xRangeLabels;
gridResolutionRm = S_plot.gridResolutionRm;
minOrbitCount = S_plot.minOrbitCount;
folderName = S_plot.folderName;
outputTag = S_plot.outputTag;
reusePreparedData = S_plot.reusePreparedData;
processingSettings = S_plot.processingSettings;
nXRange = numel(data);
assert(nXRange == 6, 'This script expects exactly six X ranges.');
style = struct();
style.figPosition = [60, 60, 1350, 820];
style.renderer = 'painters';
style.fontName = 'Times New Roman';
style.axisFontSize = 13;
style.labelFontSize = 15;
style.titleFontSize = 14;
style.cbarTickSize = 12;
style.cbarLabelSize = 13;
style.panelFontSize = 16;
style.fluxCmap = r20omics_colormap(256);
style.fluxClim = localPanelClims(data, fluxClim);
if ~isfolder(figureDir)
    mkdir(figureDir);
end
outPng = fullfile(figureDir, 'figure2.png');
fig = figure('Color', 'w', 'Position', style.figPosition, 'Renderer', style.renderer);
t = tiledlayout(fig, 2, 3, 'Padding', 'compact', 'TileSpacing', 'compact');
axList = gobjects(nXRange, 1);
for iX = 1:nXRange
    ax = nexttile;
    axList(iX) = ax;
    S = data{iX};
    titleText = char(xRangeLabels(iX));
    localPlotFluxPanel(ax, S.yCenters, S.zCenters, S.medFluxYZMap, ...
        titleText, iX, 3, style);
end
cb = colorbar(axList(end), 'eastoutside');
try
    cb.Layout.Tile = 'east';
catch
end
localStyleColorbar(cb, style);
localAddSharedColorbarLabel(fig, cb, 'log_{10} F (cm^{-2} s^{-1})', style);
print(fig, outPng, '-dpng', '-r300');
fprintf('Saved %s\n', outPng);
function S = localLoadPreparedData(cacheFile)
fields = localPreparedDataFields();
S = load(cacheFile, fields{:});
missingFields = setdiff(fields, fieldnames(S));
assert(isempty(missingFields), 'Missing fields in %s: %s', cacheFile, strjoin(missingFields, ', '));
end
function [S_cached, cacheOk, reason] = localLoadCachedPreparedData(cacheFile, inputDir, energyLabel, ...
    xRangeRm, gridResolutionRm, minOrbitCount)
S_cached = struct();
cacheOk = false;
reason = '';
try
    S_cached = localLoadPreparedData(cacheFile);
catch ME
    reason = sprintf('load failed: %s', ME.message);
    return;
end
if ~isfield(S_cached, 'user') || ~isstruct(S_cached.user)
    reason = 'cached user settings are missing';
    return;
end
user = S_cached.user;
checks = {
    'inputDir', @() isfield(user, 'inputDir') && localSamePath(user.inputDir, inputDir);
    'energyLabel', @() isfield(user, 'energyLabel') && localSameText(user.energyLabel, energyLabel);
    'xRangeRm', @() isfield(user, 'xRangeRm') && localSameNumeric(user.xRangeRm, xRangeRm);
    'gridResolutionRm', @() isfield(S_cached, 'cfg') && isfield(S_cached.cfg, 'grid') && ...
        isfield(S_cached.cfg.grid, 'resolution') && localSameNumeric(S_cached.cfg.grid.resolution, gridResolutionRm);
    'minOrbitCount', @() isfield(user, 'minOrbitCount') && localSameNumeric(user.minOrbitCount, minOrbitCount)
    };
for iCheck = 1:size(checks, 1)
    checkFn = checks{iCheck, 2};
    if ~checkFn()
        reason = sprintf('%s changed or missing', checks{iCheck, 1});
        return;
    end
end
cacheOk = true;
end
function fields = localPreparedDataFields()
fields = {'user', 'cfg', 'speciesLabel', 'yCenters', 'zCenters', ...
    'medFluxYZMap', 'orbitCountFluxYZMap', 'bFieldCoordinate'};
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
function clims = localPanelClims(data, userClim)
nPanel = numel(data);
clims = cell(nPanel, 1);
if isempty(userClim)
    values = [];
    for iPanel = 1:nPanel
        map = double(data{iPanel}.medFluxYZMap);
        values = [values; map(isfinite(map) & map > 0)];
    end
    if isempty(values)
        clim = [];
    else
        logValues = log10(values);
        clim = [min(logValues), max(logValues)];
        if clim(2) <= clim(1)
            clim(2) = clim(1) + 1;
        end
    end
    for iPanel = 1:nPanel
        clims{iPanel} = clim;
    end
else
    clim = double(userClim);
    assert(numel(clim) == 2 && all(isfinite(clim)) && clim(1) < clim(2), ...
        'fluxClim must be [] or a finite increasing two-element vector.');
    for iPanel = 1:nPanel
        clims{iPanel} = clim;
    end
end
end
function localPlotFluxPanel(ax, yCenters, zCenters, fluxMap, titleText, iPanel, nCol, style)
plotMap = log10(fluxMap).';
alphaData = isfinite(plotMap);
img = imagesc(ax, yCenters, zCenters, plotMap);
set(img, 'AlphaData', alphaData);
set(ax, 'YDir', 'normal');
colormap(ax, style.fluxCmap);
if ~isempty(style.fluxClim{iPanel})
    caxis(ax, style.fluxClim{iPanel});
end
localStyleAxes(ax, titleText, iPanel, nCol, style);
end
function localStyleAxes(ax, titleText, iPanel, nCol, style)
set(ax, 'FontSize', style.axisFontSize, 'FontName', style.fontName, ...
    'FontWeight', 'bold', 'LineWidth', 0.9, 'TickDir', 'out', ...
    'TickLength', [0.012, 0.012], 'Layer', 'top', 'Color', 'w');
box(ax, 'on');
pbaspect(ax, [1, 1, 1]);
title(ax, titleText, 'FontSize', style.titleFontSize, ...
    'FontName', style.fontName, 'FontWeight', 'bold');
if iPanel > nCol
    xlabel(ax, 'Y_{MSE} (R_M)', 'FontSize', style.labelFontSize, ...
        'FontName', style.fontName, 'FontWeight', 'bold');
else
    xlabel(ax, '');
end
if mod(iPanel - 1, nCol) == 0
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
localAddPanelLabel(ax, iPanel, style);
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
function localAddSharedColorbarLabel(fig, cb, labelText, style)
drawnow;
cbPos = cb.Position;
xText = min(cbPos(1) + cbPos(3) + 0.085, 0.992);
labelAx = axes(fig, 'Position', [0, 0, 1, 1], ...
    'Visible', 'off', ...
    'HitTest', 'off', ...
    'HandleVisibility', 'off');
xlim(labelAx, [0, 1]);
ylim(labelAx, [0, 1]);
text(labelAx, xText, cbPos(2) + 0.5 * cbPos(4), labelText, ...
    'Units', 'data', ...
    'Rotation', 90, ...
    'HorizontalAlignment', 'center', ...
    'VerticalAlignment', 'middle', ...
    'FontSize', style.cbarLabelSize - 1, ...
    'FontName', style.fontName, ...
    'FontWeight', 'bold', ...
    'Interpreter', 'tex', ...
    'Clipping', 'off');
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
function txt = localPlotRangeLabel(energyRangeEv)
lo = energyRangeEv(1);
hi = energyRangeEv(2);
if lo <= 0 && isfinite(hi)
    txt = sprintf('<%g eV', hi);
elseif isfinite(lo) && isinf(hi)
    txt = sprintf('>%g eV', lo);
elseif isfinite(lo) && isfinite(hi)
    txt = sprintf('%g-%g eV', lo, hi);
else
    txt = localRangeLabel(energyRangeEv);
end
end
function token = localEnergyToken(value)
token = strrep(sprintf('%g', value), '.', 'p');
end
function token = localXRangeToken(xRangeRm)
token = sprintf('X_%sto%sRm', localSignedToken(xRangeRm(1)), localSignedToken(xRangeRm(2)));
end
function token = localSignedToken(value)
token = strrep(sprintf('%g', abs(value)), '.', 'p');
if value < 0
    token = ['m', token];
else
    token = ['p', token];
end
end
