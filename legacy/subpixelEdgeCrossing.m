function Zsub = subpixelEdgeCrossing(Zidx, vol, thr, sense, xyMask)
% Sub-pixel threshold crossing at (z-1,z) around Zidx for each (x,y)
% sense: 'up'  (I(z-1) < thr, I(z) >= thr)   e.g., ILM / ISOS
%        'down'(I(z-1) >= thr, I(z) <  thr)  e.g., NFL
% xyMask (optional): W x H logical where refinement is desired
% Zidx: W x H (can be Inf/NaN). Needs Zidx >= 2 to use z-1.

    if nargin < 4 || isempty(sense), sense = 'up'; end
    [L, W, H] = size(vol);

    Zsub = double(Zidx);

    % 1) Build "valid" mask and bounds
    valid = isfinite(Zidx) & (Zidx >= 2) & (Zidx <= L);
    if nargin >= 5 && ~isempty(xyMask)
        valid = valid & logical(xyMask);
    end
    if ~any(valid, 'all'), return; end

    % 2) Prepare indices restricted to "valid"
    [X, Y] = ndgrid(1:W, 1:H);
    z0_full = floor(Zidx);              % W x H
    % Clamp to [2, L] to be safe, then restrict to "valid"
    z0_full(z0_full < 2) = 2;
    z0_full(z0_full > L) = L;

    z0 = z0_full(valid);                % vector over valid set
    z1 = z0 - 1;                        % z-1 exists by construction

    xV = X(valid);                      % vectors over valid set
    yV = Y(valid);

    % 3) Gather intensities at z0 and z1 over the valid set
    lin_z0 = sub2ind([L W H], z0, xV, yV);
    lin_z1 = sub2ind([L W H], z1, xV, yV);
    I0 = vol(lin_z0);                   % I(z0)
    I1 = vol(lin_z1);                   % I(z0-1)

    % 4) Orientation check and non-zero slope, all in the valid vector space
    switch lower(sense)
        case 'up'    % I1 < thr, I0 >= thr
            orient_ok = (I1 < thr) & (I0 >= thr);
        case 'down'  % I1 >= thr, I0 < thr
            orient_ok = (I1 >= thr) & (I0 <  thr);
        otherwise
            orient_ok = true(size(I0));
    end
    denom = (I0 - I1);
    slope_ok = abs(denom) > eps;

    ok = orient_ok & slope_ok;          % vector over valid set
    if ~any(ok), return; end

    % 5) Subpixel interpolation only on ok subset (same vector length)
    zstar = double(z1);                 % start with integer (vector)
    zstar(ok) = double(z1(ok)) + (thr - I1(ok)) ./ denom(ok);

    % 6) Write back into Zsub at the valid positions
    Zsub_valid = Zsub(valid);           % vector
    Zsub_valid(ok) = zstar(ok);
    Zsub(valid) = Zsub_valid;           % restore to W x H
end
