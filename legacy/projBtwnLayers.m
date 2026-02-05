function enFace = projBtwnLayers(img, layer1, layer2, t)
% enFace = projBtwnLayers(img, layer1, layer2, t)
%
% img    : I x J x K
% layer1 : I x J (fractional allowed)
% layer2 : I x J (fractional allowed)
% t      : optional normalization (default = median thickness)
%
% Implements the same piecewise-constant-with-fractional-ends integral as your loop:
% sum(img(ceil(l1):floor(l2))) + img(floor(l1))*(ceil(l1)-l1) + img(ceil(l2))*(l2-floor(l2))

[I, J, K] = size(img);

% ---- Ensure layer dimensions match img dimensions ----
[L1_I, L1_J] = size(layer1);
[L2_I, L2_J] = size(layer2);

% If layer sizes don't match img, crop or pad them
if L1_I ~= I || L1_J ~= J
    layer1_new = ones(I, J) * median(layer1(:), 'omitnan');
    copyI = min(I, L1_I);
    copyJ = min(J, L1_J);
    layer1_new(1:copyI, 1:copyJ) = layer1(1:copyI, 1:copyJ);
    layer1 = layer1_new;
end

if L2_I ~= I || L2_J ~= J
    layer2_new = ones(I, J) * median(layer2(:), 'omitnan');
    copyI = min(I, L2_I);
    copyJ = min(J, L2_J);
    layer2_new(1:copyI, 1:copyJ) = layer2(1:copyI, 1:copyJ);
    layer2 = layer2_new;
end

% ---- clamp layers (preserve NaNs) ----
l1 = layer1;
l2 = layer2;

% clamp to [1,K]
l1 = min(max(l1, 1), K);
l2 = min(max(l2, 1), K);

% enforce l2 >= l1 where finite
finiteMask = isfinite(l1) & isfinite(l2);
swapMask = finiteMask & (l2 < l1);
l2(swapMask) = l1(swapMask);

% ---- normalization factor ----
if nargin < 4 || isempty(t)
    t = median(l2(:) - l1(:) + 1, 'omitnan');
    if isempty(t) || ~isfinite(t) || t == 0, t = 1; end
end

% ---- cumulative sum along z with leading zero slice ----
% S0(:,:,m) = sum_{q=1..m-1} img(:,:,q), so sum(k1..k2)=S0(:,:,k2+1)-S0(:,:,k1)
S0 = cat(3, zeros(I,J,1,'like',img), cumsum(img, 3));  % I x J x (K+1)

% ---- integer-span indices ----
k1 = ceil(l1);      % I x J
k2 = floor(l2);     % I x J

% Ensure k1 and k2 are within valid range [1, K]
k1 = min(max(k1, 1), K);
k2 = min(max(k2, 1), K);

hasFull = finiteMask & (k1 <= k2);

% grids for I,J indices (I x J)
[iGrid, jGrid] = ndgrid(1:I, 1:J);

% ---- full voxel sum using masked linear indexing ----
fullSum = zeros(I,J,'like',img);
if any(hasFull(:))
    iL = iGrid(hasFull);
    jL = jGrid(hasFull);

    k1L = k1(hasFull);          % in 1..K
    k2L = k2(hasFull) + 1;      % in 2..K+1
    
    % Clamp to valid range for S0 indexing (1 to K+1)
    k1L = min(max(k1L, 1), K+1);
    k2L = min(max(k2L, 1), K+1);

    idxA = sub2ind([I,J,K+1], iL, jL, k2L);
    idxB = sub2ind([I,J,K+1], iL, jL, k1L);

    tmp = S0(idxA) - S0(idxB);
    fullSum(hasFull) = tmp;
end

% ---- fractional low boundary: img(floor(l1))*(ceil(l1)-l1) ----
kf = floor(l1);
kf = min(max(kf, 1), K);  % Clamp to valid range
wLow = k1 - l1;                 % in [0,1)
lowPart = zeros(I,J,'like',img);

lowMask = finiteMask & (wLow ~= 0);
if any(lowMask(:))
    iL = iGrid(lowMask);
    jL = jGrid(lowMask);
    kL = kf(lowMask);
    kL = min(max(kL, 1), K);  % Ensure within bounds

    idx = sub2ind([I,J,K], iL, jL, kL);
    lowPart(lowMask) = img(idx) .* wLow(lowMask);
end

% ---- fractional high boundary: img(ceil(l2))*(l2-floor(l2)) ----
kc = ceil(l2);
kc = min(max(kc, 1), K);  % Clamp to valid range
wHigh = l2 - k2;                % in [0,1)
highPart = zeros(I,J,'like',img);

highMask = finiteMask & (wHigh ~= 0);
if any(highMask(:))
    iL = iGrid(highMask);
    jL = jGrid(highMask);
    kL = kc(highMask);
    kL = min(max(kL, 1), K);  % Ensure within bounds

    idx = sub2ind([I,J,K], iL, jL, kL);
    highPart(highMask) = img(idx) .* wHigh(highMask);
end

% ---- combine & normalize ----
enFace = (fullSum + lowPart + highPart) ./ t;

% original behavior: NaN layer -> 0
enFace(~finiteMask) = 0;

end