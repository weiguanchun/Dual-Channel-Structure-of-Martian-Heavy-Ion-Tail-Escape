scriptDir = fileparts(mfilename('fullpath'));
addpath(scriptDir);
packageDir = fileparts(scriptDir);
dataDir = fullfile(packageDir, 'figures_data');
figureDir = fullfile(packageDir, 'figures');
bxClim = [-10, 10];
fluxClim = [4,5.2];
vxClim = [-15,-5];
densityClim = [-2,-0.5];
plotDataMat = fullfile(dataDir, 'figure3_data.mat');
assert(isfile(plotDataMat), 'Missing packaged figure data: %s', plotDataMat);
S_plot = load(plotDataMat, 'S_data', 'energyRangeEv', 'energyLabel', 'plotEnergyLabel', ...
    'inputRoot', 'inputDir', 'xRangeRm', 'gridResolutionRm', 'minOrbitCount', ...
    'folderName', 'outputTag', 'reusePreparedData', 'processingSettings');
S_data = S_plot.S_data;
energyRangeEv = S_plot.energyRangeEv;
energyLabel = S_plot.energyLabel;
plotEnergyLabel = S_plot.plotEnergyLabel;
inputRoot = S_plot.inputRoot;
inputDir = S_plot.inputDir;
xRangeRm = S_plot.xRangeRm;
gridResolutionRm = S_plot.gridResolutionRm;
minOrbitCount = S_plot.minOrbitCount;
folderName = S_plot.folderName;
outputTag = S_plot.outputTag;
reusePreparedData = S_plot.reusePreparedData;
processingSettings = S_plot.processingSettings;
style = struct();
style.figPosition = [80, 80, 980, 820];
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
style.bxClim = localResolvePanelClim(S_data.medBxMap, bxClim, 'symmetric');
style.fluxClim = localResolvePanelClim(S_data.medFluxYZMap, fluxClim, 'log');
style.vxClim = localResolvePanelClim(S_data.medVxYZMap, vxClim, 'linear');
style.densityClim = localResolvePanelClim(S_data.medDensityYZMap, densityClim, 'log');
if ~isfolder(figureDir)
    mkdir(figureDir);
end
outPng = fullfile(figureDir, 'figure3.png');
fig = figure('Color', 'w', 'Position', style.figPosition, 'Renderer', style.renderer);
tiledlayout(fig, 2, 2, 'Padding', 'compact', 'TileSpacing', 'compact');
panelSpecs = {
    'medBxMap', 'B_{X,MSE}', 'B_{X,MSE} (nT)', 'bx';
    'medFluxYZMap', 'Flux', 'log10(cm^{-2} s^{-1})', 'flux';
    'medVxYZMap', 'V_X', 'V_X (km s^{-1})', 'vx';
    'medDensityYZMap', 'Density', 'log10(cm^{-3})', 'density'
    };
for iPanel = 1:size(panelSpecs, 1)
    ax = nexttile;
    mapName = panelSpecs{iPanel, 1};
    panelLabel = panelSpecs{iPanel, 2};
    cbarLabel = panelSpecs{iPanel, 3};
    plotKind = panelSpecs{iPanel, 4};
    titleText = panelLabel;
    localPlotPanel(ax, S_data.yCenters, S_data.zCenters, S_data.(mapName), ...
        titleText, cbarLabel, plotKind, iPanel, style);
end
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
    'medBxMap', 'medFluxYZMap', 'medDensityYZMap', 'medVxYZMap', ...
    'orbitCountFluxYZMap', 'bFieldCoordinate'};
end
function localPlotPanel(ax, yCenters, zCenters, map, titleText, cbarText, plotKind, iPanel, style)
switch plotKind
    case 'bx'
        plotMap = map.';
        cmap = style.divergingCmap;
        clim = style.bxClim;
    case 'flux'
        plotMap = log10(map).';
        cmap = style.fluxCmap;
        clim = style.fluxClim;
    case 'vx'
        plotMap = map.';
        cmap = style.fluxCmap;
        clim = style.vxClim;
    case 'density'
        plotMap = log10(map).';
        cmap = style.fluxCmap;
        clim = style.densityClim;
    otherwise
        error('Unsupported plotKind: %s', plotKind);
end
alphaData = isfinite(plotMap);
img = imagesc(ax, yCenters, zCenters, plotMap);
set(img, 'AlphaData', alphaData);
set(ax, 'YDir', 'normal');
colormap(ax, cmap);
if ~isempty(clim)
    caxis(ax, clim);
end
localStyleAxes(ax, titleText, iPanel, style);
cb = colorbar(ax, 'eastoutside');
cb.Label.String = cbarText;
localStyleColorbar(cb, style);
end
function localStyleAxes(ax, titleText, iPanel, style)
set(ax, 'FontSize', style.axisFontSize, 'FontName', style.fontName, ...
    'FontWeight', 'bold', 'LineWidth', 0.9, 'TickDir', 'out', ...
    'TickLength', [0.012, 0.012], 'Layer', 'top', 'Color', 'w');
box(ax, 'on');
pbaspect(ax, [1, 1, 1]);
title(ax, titleText, 'FontSize', style.titleFontSize, ...
    'FontName', style.fontName, 'FontWeight', 'bold');
if iPanel > 2
    xlabel(ax, 'Y_{MSE} (R_M)', 'FontSize', style.labelFontSize, ...
        'FontName', style.fontName, 'FontWeight', 'bold');
else
    xlabel(ax, '');
end
if mod(iPanel, 2) == 1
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
function clim = localResolvePanelClim(map, userClim, mode)
if ~isempty(userClim)
    clim = double(userClim);
    assert(numel(clim) == 2 && all(isfinite(clim)) && clim(1) < clim(2), ...
        'Color limits must be [] or a finite increasing two-element vector.');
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
