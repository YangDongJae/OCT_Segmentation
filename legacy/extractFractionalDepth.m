function slabInt = extractFractionalDepth(img, depth, range)
% slabAmp = extractFractionalDepth_abs_cubic(img, depth, range)
%
% img   : Z x X x Y (complex)
% depth : X x Y (fractional, 1-based z index)
% range : [r1 r2] integer offsets (r1 <= r2)
%
% slabAmp: X x Y x K  (amplitude, real >= 0)
%          where K = r2-r1+1 corresponds to offsets r1:r2
%
% Notes:
% - abs() is applied ONLY to gathered samples (fast).
% - Cubic convolution (Keys / Catmull-Rom), aK = -0.5 (hard-coded).
% - NaN depth -> output 0.
% - Depth is clamped so cubic taps exist for all requested offsets.

r1 = range(1);
r2 = range(2);
assert(r1 <= r2, 'range must satisfy range(1) <= range(2)');

[Z, X, Y] = size(img);
Kslab = r2 - r1 + 1;

% ---- Ensure depth dimensions match img dimensions ----
[D_X, D_Y] = size(depth);
if D_X ~= X || D_Y ~= Y
    depth_new = ones(X, Y) * median(depth(:), 'omitnan');
    copyX = min(X, D_X);
    copyY = min(Y, D_Y);
    depth_new(1:copyX, 1:copyY) = depth(1:copyX, 1:copyY);
    depth = depth_new;
end

% ---- handle NaNs & clamp depth so ALL cubic taps exist ----
% For each k in [r1,r2], cubic needs (z0+k-1) .. (z0+k+2)
finiteMask = isfinite(depth);
d = depth;
d(~finiteMask) = 1 - r1 + 1;   % dummy value (will be zeroed later)

z0_min = 1 - r1 + 1;
z0_max = Z - r2 - 2;
d = min(max(d, z0_min), z0_max);

z0 = floor(d);      % X x B
t  = d - z0;        % X x B in [0,1)

% ---- cubic weights ----
t2 = t.^2;
t3 = t.^3;

w_m1 = -0.5*t + 1.0*t2 - 0.5*t3;
w_0  =  1.0 - 2.5*t2 + 1.5*t3;
w_p1 =  0.5*t + 2.0*t2 - 1.5*t3;
w_p2 = -0.5*t2 + 0.5*t3;

% grids for linear indexing
[xGrid, bGrid] = ndgrid(1:X, 1:Y);  % X x B

% OUTPUT: X x B x K
slabInt = zeros(X, Y, Kslab, 'like', real(img));

kk = r1:r2;
for ii = 1:Kslab
    k = kk(ii);

    zc = z0 + k;   % X x B anchor indices

    idx1 = sub2ind([Z,X,Y], zc-1, xGrid, bGrid);
    idx2 = sub2ind([Z,X,Y], zc  , xGrid, bGrid);
    idx3 = sub2ind([Z,X,Y], zc+1, xGrid, bGrid);
    idx4 = sub2ind([Z,X,Y], zc+2, xGrid, bGrid);

    a1 = abs(img(idx1)).^2;
    a2 = abs(img(idx2)).^2;
    a3 = abs(img(idx3)).^2;
    a4 = abs(img(idx4)).^2;

    slabInt(:,:,ii) = ...
        w_m1 .* a1 + ...
        w_0  .* a2 + ...
        w_p1 .* a3 + ...
        w_p2 .* a4;
end

% ---- NaN depth -> 0 ----
if any(~finiteMask(:))
    mask3 = repmat(~finiteMask, [1 1 Kslab]);   % X x B x K
    slabInt(mask3) = 0;
end

% optional safety clamp (rare cubic overshoot)
slabInt(slabInt < 0) = 0;

end