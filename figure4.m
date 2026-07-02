if ~exist('data', 'var')
    error('final_figure2_manual_layout:MissingData', ...
        'Variable `data` not found in the workspace.');
end
scriptDir = fileparts(mfilename('fullpath'));
dataDir = fullfile(fileparts(scriptDir), 'figures_data');
column_layout_mode = 'auto';
force_density_clim = [-1 1] * 1e7 * 1.602176634e-19 * 1e-3;
lower_panel_options = struct( ...
    'cmap_style', 'science_div', ...
    'clim_mode', 'fixed', ...
    'fixed_clim', force_density_clim, ...
    'clip_percentile', 99.5, ...
    'nan_fill_mode', 'nearest', ...
    'n_levels', 2000);
layout = struct();
layout.top_ax = [0.08 0.63 0.860 0.34];
layout.top_cb = [0.123 0.66 0.240 0.017];
layout.bottom_ax = [
    0.1 0.37 0.218 0.205
    0.375 0.37 0.218 0.205
    0.65 0.37 0.218 0.205
    0.1 0.07 0.218 0.205
    0.375 0.07 0.218 0.205
    0.65 0.07 0.218 0.205
];
layout.bottom_cb = [
    0.305 0.37 0.0115 0.205
    0.58 0.37 0.0115 0.205
    0.855 0.37 0.0115 0.205
    0.305 0.07 0.0115 0.205
    0.58 0.07 0.0115 0.205
    0.855 0.07 0.0115 0.205
];
layout.labels = struct( ...
    'a', [0.1 0.96 0.040 0.030], ...
    'b', [0.1 0.37+0.215 0.040 0.030], ...
    'c', [0.375 0.37+0.215 0.040 0.030], ...
    'd', [0.65 0.37+0.215 0.040 0.030], ...
    'e', [0.1 0.07+0.215 0.040 0.030], ...
    'f', [0.375 0.07+0.215 0.040 0.030], ...
    'g', [0.65 0.07+0.215 0.040 0.030]);
[iX, iY, iZ, iBx, iBy, iBz, iPex, iPey, iPez, ...
 iRho_Hp, iUx_Hp, iUy_Hp, iUz_Hp, ...
 iRho_O2p, iUx_O2p, iUy_O2p, iUz_O2p, ...
 iRho_Op, iUx_Op, iUy_Op, iUz_Op, ...
 iRho_CO2p, iUx_CO2p, iUy_CO2p, iUz_CO2p, ...
 iJx, iJy, iJz] = resolve_column_indices(size(data, 2), column_layout_mode);
X = data(:, iX);
Y = data(:, iY);
Z = data(:, iZ);
B = data(:, [iBx iBy iBz]) * 1e-9;
J = data(:, [iJx iJy iJz]) * 1e-6;
Pe = data(:, [iPex iPey iPez]) * 1e-9;
uH = data(:, [iUx_Hp iUy_Hp iUz_Hp]) * 1e3;
uO2 = data(:, [iUx_O2p iUy_O2p iUz_O2p]) * 1e3;
uO = data(:, [iUx_Op iUy_Op iUz_Op]) * 1e3;
uCO2 = data(:, [iUx_CO2p iUy_CO2p iUz_CO2p]) * 1e3;
nH = data(:, iRho_Hp) / 1 * 1e6;
nO2 = data(:, iRho_O2p) / 32 * 1e6;
nO = data(:, iRho_Op) / 16 * 1e6;
nCO2 = data(:, iRho_CO2p) / 44 * 1e6;
ne = nH + nO2 + nO + nCO2;
fig = figure('Color', 'w', 'Position', [60 40 1600 1320]);
ax_top = axes('Parent', fig, 'Position', layout.top_ax);
plot_panel_a(ax_top, layout.top_cb, X, Y, Z, uO2(:,1), nO2);
ax_b = axes('Parent', fig, 'Position', layout.bottom_ax(1,:));
ax_c = axes('Parent', fig, 'Position', layout.bottom_ax(2,:));
ax_d = axes('Parent', fig, 'Position', layout.bottom_ax(3,:));
ax_e = axes('Parent', fig, 'Position', layout.bottom_ax(4,:));
ax_f = axes('Parent', fig, 'Position', layout.bottom_ax(5,:));
ax_g = axes('Parent', fig, 'Position', layout.bottom_ax(6,:));
plot_bottom_group( ...
    {ax_b, ax_c, ax_d, ax_e, ax_f, ax_g}, layout.bottom_cb, ...
    X, Y, Z, B, J, Pe, uH, uO2, uO, uCO2, nH, nO2, nO, nCO2, ne, ...
    lower_panel_options);
add_fixed_label(fig, layout.labels.a, '(a)', 21);
add_fixed_label(fig, layout.labels.b, '(b)', 21);
add_fixed_label(fig, layout.labels.c, '(c)', 21);
add_fixed_label(fig, layout.labels.d, '(d)', 21);
add_fixed_label(fig, layout.labels.e, '(e)', 21);
add_fixed_label(fig, layout.labels.f, '(f)', 21);
add_fixed_label(fig, layout.labels.g, '(g)', 21);
function plot_panel_a(ax, cb_position, X, Y, Z, uO2x, nO2)
    plane_positions = -3:0.5:0.5;
    x_stretch = 5;
    colorbar_limits = [0 1e8];
    r_min = [3 2.5 2.0 1.5];
    r_delta = [0.02 0.02 0.02 0.005];
    y_lim = [-2 2];
    z_lim = [-2 2];
    y_samples = y_lim(1):0.01:y_lim(2);
    z_samples = z_lim(1):0.01:z_lim(2);
    [Ygrid, Zgrid] = meshgrid(y_samples, z_samples);
    [r_min_sorted, sort_idx] = sort(r_min, 'descend');
    r_delta_sorted = r_delta(sort_idx);
    plot_positions = plane_positions * x_stretch;
    flux_slices = cell(1, numel(plane_positions));
    for k = 1:numel(plane_positions)
        plane_x = plane_positions(k);
        radial_anchor = abs(plane_x);
        idx = find(radial_anchor >= r_min_sorted, 1, 'first');
        if isempty(idx)
            half_width = r_delta_sorted(end);
        else
            half_width = r_delta_sorted(idx);
        end
        dist = abs(X - plane_x);
        mask = dist <= half_width;
        while nnz(mask) < 20 && half_width < 1
            half_width = half_width * 1.5;
            mask = dist <= half_width;
        end
        if nnz(mask) < 10
            flux_slices{k} = NaN(size(Ygrid));
            continue;
        end
        vx_tail = max(-uO2x(mask), 0);
        flux_tail_cm2s = vx_tail .* nO2(mask) * 1e-4;
        F_flux = scatteredInterpolant(Y(mask), Z(mask), flux_tail_cm2s, 'natural', 'none');
        flux_slices{k} = F_flux(Ygrid, Zgrid);
    end
    hold(ax, 'on');
    plasma_data = load(fullfile(dataDir, 'plasma_256.mat'));
    plasma_name = fieldnames(plasma_data);
    colormap(ax, plasma_data.(plasma_name{1}));
    contour_levels = 10.^(log10(1e4):0.5:log10(colorbar_limits(2)));
    for k = 1:numel(plane_positions)
        flux_display = flux_slices{k};
        if all(isnan(flux_display), 'all')
            continue;
        end
        plot_x = plot_positions(k);
        surf(ax, plot_x * ones(size(Ygrid)), Ygrid, Zgrid, flux_display, ...
            'EdgeColor', 'none', 'FaceAlpha', 1.0);
        contour3(ax, plot_x * ones(size(Ygrid)), Ygrid, Zgrid, flux_display, ...
            contour_levels, 'LineColor', [0 0 0], 'LineWidth', 0.6);
        plot3(ax, plot_x * ones(size(z_samples)), zeros(size(z_samples)), z_samples, ...
            'k--', 'LineWidth', 0.9, 'Clipping', 'off');
        plot3(ax, plot_x * ones(size(y_samples)), y_samples, zeros(size(y_samples)), ...
            'k--', 'LineWidth', 0.9, 'Clipping', 'off');
    end
    cb = colorbar(ax, 'southoutside');
    cb.Position = cb_position;
    cb.Label.String = 'O_2^+ Flux (10^7 cm^{-2} s^{-1})';
    cb.Label.Units = 'normalized';
    cb.Label.Position(2) = 2.8;
    cb.Ticks = [0 2 4 6 8 10] * 1e7;
    cb.TickLabels = {'0', '2', '4', '6', '8', '10'};
    cb.FontSize = 14;
    cb.Label.FontSize = 14;
    set(ax, 'CLim', colorbar_limits);
    set(ax, 'Projection', 'orthographic');
    axis(ax, 'tight');
    box(ax, 'on');
    grid(ax, 'on');
    set(ax, 'FontSize', 16, 'FontName', 'Times New Roman', 'FontWeight', 'bold');
    xlabel(ax, '');
    ylabel(ax, '');
    zlabel(ax, 'Z_{MSE} (R_M)');
    light(ax, 'Position', [-5 5 10], 'Style', 'infinite');
    light(ax, 'Position', [5 -5 5], 'Style', 'infinite');
    set(ax, 'TickDir', 'in');
    set(ax, 'TickLength', [0.00 0.00]);
    set(ax, 'Color', [0.95 0.95 0.95]);
    x_margin = x_stretch * 0.3;
    xlim(ax, [min(plot_positions) - x_margin, max(plot_positions) + x_margin]);
    ylim(ax, y_lim);
    zlim(ax, z_lim);
    xticks(ax, plot_positions);
    xticklabels(ax, repmat({''}, size(plot_positions)));
    yticks(ax, [-2 0 2]);
    yticklabels(ax, {'', '', ''});
    pbaspect(ax, [x_stretch 1 1]);
    view(ax, [27 20]);
    add_top_x_axis_annotations(ax, plane_positions, plot_positions, y_lim, z_lim);
    add_bottom_left_y_axis_annotations(ax, plot_positions, y_lim, z_lim);
end
function plot_bottom_group(ax_cells, cb_positions, X, Y, Z, B, J, Pe, uH, uO2, uO, uCO2, nH, nO2, nO, nCO2, ne, lower_panel_options)
    y_aim = 0;
    y_band = 0;
    x_limits = [-2 2];
    z_limits = [-2 2];
    grid_step = 0.01;
    body_radius = 1.0;
    ne_threshold = 0;
    q_e = 1.602176634e-19;
    force_density_scale = q_e * 1e-3;
    cmap_used = get_lower_panel_colormap(lower_panel_options.cmap_style);
    valid_ne = ne > ne_threshold;
    ne_safe = ne;
    ne_safe(~valid_ne) = NaN;
    Fe_vec = -Pe ./ [ne_safe ne_safe ne_safe] / q_e * 1e3;
    up = (uH.*nH + uO2.*nO2 + uO.*nO + uCO2.*nCO2) ./ [ne_safe ne_safe ne_safe];
    FJ_vec = cross(J, B, 2) ./ [ne_safe ne_safe ne_safe] / q_e * 1e3;
    Fp_vec = -cross(up, B, 2) * 1e3;
    Fmag_vec = cross(uO2, B, 2) * 1e3;
    mask = abs(Y - y_aim) <= y_band & ...
           X >= x_limits(1) & X <= x_limits(2) & ...
           Z >= z_limits(1) & Z <= z_limits(2) & valid_ne;
    mask = mask & all(isfinite([X Y Z nO2 ne]), 2) & ...
                  all(isfinite(FJ_vec), 2) & all(isfinite(Fp_vec), 2) & ...
                  all(isfinite(Fmag_vec), 2) & all(isfinite(Fe_vec), 2);
    Xr = X(mask);
    Zr = Z(mask);
    nO2_r = nO2(mask);
    FJx = FJ_vec(mask, 1) .* nO2_r * force_density_scale;
    Fpx = Fp_vec(mask, 1) .* nO2_r * force_density_scale;
    Fmagx = Fmag_vec(mask, 1) .* nO2_r * force_density_scale;
    Fex = Fe_vec(mask, 1) .* nO2_r * force_density_scale;
    xg = x_limits(1):grid_step:x_limits(2);
    zg = z_limits(1):grid_step:z_limits(2);
    [Xgrid, Zgrid] = meshgrid(xg, zg);
    FJ_grid = interpolate_field(Xr, Zr, FJx, Xgrid, Zgrid, lower_panel_options.nan_fill_mode);
    Fp_grid = interpolate_field(Xr, Zr, Fpx, Xgrid, Zgrid, lower_panel_options.nan_fill_mode);
    Fmag_grid = interpolate_field(Xr, Zr, Fmagx, Xgrid, Zgrid, lower_panel_options.nan_fill_mode);
    Fe_grid = interpolate_field(Xr, Zr, Fex, Xgrid, Zgrid, lower_panel_options.nan_fill_mode);
    Fmc_grid = Fmag_grid + Fp_grid;
    Ftot_grid = FJ_grid + Fp_grid + Fe_grid + Fmag_grid;
    planet_mask = hypot(Xgrid, Zgrid) <= body_radius;
    for fld = {'FJ_grid', 'Fp_grid', 'Fe_grid', 'Fmag_grid', 'Fmc_grid', 'Ftot_grid'}
        tmp = eval(fld{1});
        tmp(planet_mask) = NaN;
        eval([fld{1} ' = tmp;']);
    end
    clim = lower_panel_options.fixed_clim;
    titles = {
        '(E_{x}+(v_{O_2^+}\times B)_{x})\cdot en_{O_2^+}'
        '((J\times B)/(n_e e))_{x}\cdot en_{O_2^+}'
        '(-\nabla P_e/(n_e e))_{x}\cdot en_{O_2^+}'
        '(-(u_+\times B))_{x}\cdot en_{O_2^+}'
        '(v_{O_2^+}\times B)_{x}\cdot en_{O_2^+}'
        '(v_{O_2^+}\times B-u_+\times B)_{x}\cdot en_{O_2^+}'
    };
    fields = {Ftot_grid, FJ_grid, Fe_grid, Fp_grid, Fmag_grid, Fmc_grid};
    for k = 1:6
        plot_bottom_panel(ax_cells{k}, cb_positions(k,:), Xgrid, Zgrid, fields{k}, ...
            clim, cmap_used, lower_panel_options, titles{k}, body_radius);
    end
end
function plot_bottom_panel(ax, cb_position, X, Z, field, climits, cmap_used, lower_panel_options, title_str, body_radius)
    contourf(ax, X, Z, field, lower_panel_options.n_levels, 'LineColor', 'none');
    colormap(ax, cmap_used);
    caxis(ax, climits);
    hold(ax, 'on');
    theta = linspace(0, 2*pi, 200);
    fill(ax, body_radius * cos(theta), body_radius * sin(theta), [0.93 0.93 0.93], ...
        'EdgeColor', [0.65 0.65 0.65], 'LineWidth', 1.2);
    hold(ax, 'off');
    title(ax, title_str, 'FontWeight', 'bold', 'FontSize', 14);
    xlabel(ax, 'X_{MSE} (R_M)');
    ylabel(ax, 'Z_{MSE} (R_M)');
    xlim(ax, [min(X(:)) max(X(:))]);
    ylim(ax, [min(Z(:)) max(Z(:))]);
    axis(ax, 'equal');
    grid(ax, 'on');
    box(ax, 'on');
    set(ax, 'Layer', 'top', 'FontSize', 14, 'FontName', 'Times New Roman', 'FontWeight', 'bold');
    cb = colorbar(ax);
    cb.Position = cb_position;
    cb.Label.String = 'Force density (N m^{-3})';
    cb.Ticks = [-1.602176634 0 1.602176634] * 1e-15;
    cb.TickLabels = {'-1.6', '0', '1.6'};
    cb.Title.String = '\times 10^{-15}';
    cb.Label.FontSize = 16;
    cb.Title.FontSize = 16;
    cb.FontSize = 16;
end
function add_fixed_label(fig, pos, label_text, font_size)
    annotation(fig, 'textbox', pos, ...
        'String', label_text, ...
        'LineStyle', 'none', ...
        'FitBoxToText', 'on', ...
        'FontName', 'Times New Roman', ...
        'FontSize', font_size, ...
        'Interpreter', 'tex', ...
        'VerticalAlignment', 'bottom', ...
        'HorizontalAlignment', 'left', 'FontWeight', 'bold');
end
function add_top_x_axis_annotations(ax, plane_positions, plot_positions, y_lim, z_lim)
    y_text = -1.6;
    z_text = z_lim(2) + 0.34;
    for i = 1:numel(plot_positions)
        text(ax, plot_positions(i)+0.05, 1.9, z_text, sprintf('%.1f', plane_positions(i)), ...
            'FontName', 'Times New Roman', ...
            'FontSize', 16, ...
            'FontWeight', 'bold', ...
            'HorizontalAlignment', 'center', ...
            'VerticalAlignment', 'bottom', ...
            'Clipping', 'off');
    end
    text(ax, mean(plot_positions), 3, z_text, 'X_{MSE} (R_M)', ...
        'FontName', 'Times New Roman', ...
        'FontSize', 16, ...
        'FontWeight', 'bold', ...
        'HorizontalAlignment', 'center', ...
        'VerticalAlignment', 'bottom', ...
        'Clipping', 'off');
end
function add_bottom_left_y_axis_annotations(ax, plot_positions, y_lim, z_lim)
    x_text = max(plot_positions) + 0.95;
    z_text = z_lim(1) - 0.02;
    tick_vals = [-2 0 2];
    for i = 1:numel(tick_vals)
        text(ax, 4.5, tick_vals(i)+0.5, z_text, sprintf('%g', tick_vals(i)), ...
            'FontName', 'Times New Roman', ...
            'FontSize', 16, ...
            'Rotation', 0, ...
            'FontWeight', 'bold', ...
            'HorizontalAlignment', 'center', ...
            'VerticalAlignment', 'top', ...
            'Clipping', 'off');
    end
    text(ax, x_text +2.3, mean(y_lim)+0.5, z_text - 0.02, 'Y_{MSE} (R_M)', ...
        'FontName', 'Times New Roman', ...
        'FontSize', 16, ...
        'FontWeight', 'bold', ...
        'Rotation', 45, ...
        'HorizontalAlignment', 'center', ...
        'VerticalAlignment', 'middle', ...
        'Clipping', 'off');
end
function [iX, iY, iZ, iBx, iBy, iBz, iPex, iPey, iPez, ...
          iRho_Hp, iUx_Hp, iUy_Hp, iUz_Hp, ...
          iRho_O2p, iUx_O2p, iUy_O2p, iUz_O2p, ...
          iRho_Op, iUx_Op, iUy_Op, iUz_Op, ...
          iRho_CO2p, iUx_CO2p, iUy_CO2p, iUz_CO2p, ...
          iJx, iJy, iJz] = resolve_column_indices(ncols, mode)
    iX = 1; iY = 2; iZ = 3;
    iBx = 8; iBy = 9; iBz = 10;
    if nargin < 2 || isempty(mode)
        mode = 'auto';
    end
    switch lower(mode)
        case 'current'
            use_current = true;
        case 'legacy'
            use_current = false;
        otherwise
            use_current = ncols >= 38;
    end
    if use_current
        iRho_Hp = 13;  iUx_Hp = 14;  iUy_Hp = 15;  iUz_Hp = 16;
        iRho_O2p = 18; iUx_O2p = 19; iUy_O2p = 20; iUz_O2p = 21;
        iRho_Op = 23;  iUx_Op = 24;  iUy_Op = 25;  iUz_Op = 26;
        iRho_CO2p = 28; iUx_CO2p = 29; iUy_CO2p = 30; iUz_CO2p = 31;
        iJx = 33; iJy = 34; iJz = 35;
        iPex = 36; iPey = 37; iPez = 38;
    elseif ncols >= 37
        iRho_Hp = 12;  iUx_Hp = 13;  iUy_Hp = 14;  iUz_Hp = 15;
        iRho_O2p = 17; iUx_O2p = 18; iUy_O2p = 19; iUz_O2p = 20;
        iRho_Op = 22;  iUx_Op = 23;  iUy_Op = 24;  iUz_Op = 25;
        iRho_CO2p = 27; iUx_CO2p = 28; iUy_CO2p = 29; iUz_CO2p = 30;
        iJx = 32; iJy = 33; iJz = 34;
        iPex = 35; iPey = 36; iPez = 37;
    else
        error('final_figure2_manual_layout:UnsupportedColumns', ...
            'Expected at least 37 columns, but data has %d.', ncols);
    end
end
function grid_vals = interpolate_field(x_samp, z_samp, values, Xgrid, Zgrid, nan_fill_mode)
    if nargin < 6 || isempty(nan_fill_mode)
        nan_fill_mode = 'none';
    end
    F = scatteredInterpolant(x_samp, z_samp, values, 'natural', 'none');
    grid_vals = reshape(F(Xgrid(:), Zgrid(:)), size(Xgrid));
    if strcmpi(nan_fill_mode, 'nearest') && any(~isfinite(grid_vals), 'all')
        F_nearest = scatteredInterpolant(x_samp, z_samp, values, 'nearest', 'nearest');
        nearest_vals = reshape(F_nearest(Xgrid(:), Zgrid(:)), size(Xgrid));
        grid_vals(~isfinite(grid_vals)) = nearest_vals(~isfinite(grid_vals));
    end
end
function cmap = get_lower_panel_colormap(style_name)
    switch lower(style_name)
        case 'science_div'
            anchors = [
                49 54 149
                69 117 180
                247 247 247
                214 96 77
                165 0 38
            ] / 255;
            cmap = interpolate_colormap(anchors, 256);
        case 'nature_div'
            anchors = [
                39 100 145
                133 182 219
                245 245 245
                246 195 134
                178 83 9
            ] / 255;
            cmap = interpolate_colormap(anchors, 256);
        case 'top_like_div'
            anchors = [
                8 48 107
                66 190 201
                240 244 228
                241 196 92
                165 54 3
            ] / 255;
            cmap = interpolate_colormap(anchors, 256);
        otherwise
            cmap = jet(256);
    end
end
function cmap = interpolate_colormap(anchors, n)
    xi = linspace(0, 1, size(anchors, 1));
    xq = linspace(0, 1, n);
    cmap = interp1(xi, anchors, xq, 'pchip');
end
