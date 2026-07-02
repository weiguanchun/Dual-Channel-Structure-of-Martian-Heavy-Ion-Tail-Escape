function cmap = r20omics_colormap(n)
    if nargin < 1 || isempty(n)
        n = 256;
    end
    validateattributes(n, {'numeric'}, {'scalar', 'integer', '>=', 2}, mfilename, 'n');
    anchors = [
        73, 101, 176;
        128, 203, 164;
        233, 244, 163;
        251, 218, 131;
        243, 111, 67;
        163, 5, 67
    ] / 255;
    x = linspace(0, 1, size(anchors, 1));
    xi = linspace(0, 1, n);
    cmap = interp1(x, anchors, xi, 'pchip');
    cmap = max(0, min(1, cmap));
end
