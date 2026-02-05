function zernFun = calcZernike(n,m,Info)

samplingInterval = Info.scanSize./Info.subdivFactors./Info.CAOimSize;
resolution = 1.5e-3;

[ky,kx] = meshgrid(resolution/samplingInterval(2)*(ceil(-Info.CAOimSize(2)/2):ceil(Info.CAOimSize(2)/2)-1)/ceil(Info.CAOimSize(2)/2),...
    resolution/samplingInterval(1)*(ceil(-Info.CAOimSize(1)/2):ceil(Info.CAOimSize(1)/2)-1)/ceil(Info.CAOimSize(1)/2));

% scanning interval -> range of X and Y = -1 to 1
r = sqrt(kx.^2 + ky.^2);
theta = angle(kx + 1i*ky);
zernFun = zernfun(n, m, r, theta, 'norm');

end

function Z = zernfun(n, m, r, theta, nflag, maskMode)
%ZERNFUN Masked Zernike functions on the unit disk.
%
%   Z = ZERNFUN(n,m,r,theta) evaluates Zernike functions Z_n^m(r,theta).
%   n,m can be scalars or vectors of same length.
%   r,theta can be vectors or arrays of same size.
%
%   Z = ZERNFUN(n,m,r,theta,'norm') returns normalized Zernike functions.
%
%   Masking:
%     - Values with r>1 or r<0 or non-finite are masked.
%     - Default masked value is 0.
%     - To output NaN outside disk, call:
%           Z = zernfun(...,'norm','nan') or zernfun(...,[],'nan')
%
%   Output:
%     - If n,m are scalars: Z has the same size as r/theta.
%     - If vectors: Z is [numel(r) x numModes] (if r is array, flattened).
%       (You can reshape later if needed.)

% -------------------------
% 0) Defaults / parsing
% -------------------------
if nargin < 5 || isempty(nflag)
    isnorm = false;
else
    if ischar(nflag) || (isstring(nflag) && isscalar(nflag))
        isnorm = strcmpi(string(nflag), "norm");
        if ~isnorm
            error('zernfun:normalization','Unrecognized normalization flag.');
        end
    else
        error('zernfun:normalization','Normalization flag must be ''norm'' or empty.');
    end
end

if nargin < 6 || isempty(maskMode)
    maskMode = 'zero'; % 'zero' or 'nan'
end
maskMode = lower(string(maskMode));
if maskMode ~= "zero" && maskMode ~= "nan"
    error('zernfun:maskMode','maskMode must be ''zero'' or ''nan''.');
end

% -------------------------
% 1) Validate n,m
% -------------------------
if (~isvector(n)) || (~isvector(m))
    error('zernfun:NMvectors','n and m must be vectors (or scalars).');
end
n = n(:); m = m(:);
if numel(n) ~= numel(m)
    error('zernfun:NMlength','n and m must be the same length.');
end
if any(mod(n - m, 2) ~= 0)
    error('zernfun:NMmultiplesof2','All n and m must differ by multiples of 2.');
end
if any(abs(m) > n)
    error('zernfun:MlessthanN','Each |m| must be <= its corresponding n.');
end
if any(n < 0) || any(fix(n) ~= n) || any(fix(m) ~= m)
    error('zernfun:NMinteger','n and m must be integers with n>=0.');
end

% -------------------------
% 2) Validate r,theta shape
% -------------------------
if ~isequal(size(r), size(theta))
    error('zernfun:RTHsize','r and theta must have the same size.');
end

origSize = size(r);
r = r(:);
theta = theta(:);
L = numel(r);

% -------------------------
% 3) Mask: inside unit disk only
% -------------------------
valid = isfinite(r) & isfinite(theta) & (r >= 0) & (r <= 1);

if any(~valid)
    rValid = r(valid);
    thValid = theta(valid);
else
    rValid = r;
    thValid = theta;
end

numModes = numel(n);

% Prepare output container
if numModes == 1
    if maskMode == "nan"
        Z = nan(L,1);
    else
        Z = zeros(L,1);
    end
else
    if maskMode == "nan"
        Z = nan(L,numModes);
    else
        Z = zeros(L,numModes);
    end
end

% If nothing valid, return early (all masked)
if isempty(rValid)
    if numModes == 1
        Z = reshape(Z, origSize);
    end
    return;
end

% -------------------------
% 4) Compute radial polynomials R_n^{|m|}(r) for valid samples only
%     Using gammaln for stable factorial ratios.
% -------------------------
mAbs = abs(m);

R = zeros(numel(rValid), numModes);
for j = 1:numModes
    nj = n(j);
    mj = mAbs(j);

    % s = 0:(n-m)/2
    sMax = (nj - mj)/2;
    s = 0:sMax;

    % Coeff:
    % (-1)^s * (n-s)! / [ s! * ((n+m)/2 - s)! * ((n-m)/2 - s)! ]
    % Use exp(gammaln(.)) to avoid overflow
    signTerm = (-1).^s;

    a = gammaln(nj - s + 1);                      % log((n-s)!)
    b = gammaln(s + 1);                           % log(s!)
    c = gammaln((nj + mj)/2 - s + 1);             % log(((n+m)/2 - s)!)
    d = gammaln((nj - mj)/2 - s + 1);             % log(((n-m)/2 - s)!)

    logC = a - (b + c + d);
    C = signTerm .* exp(logC);                    % coefficients

    % Powers: r^(n - 2s)
    pows = nj - 2*s;                              % descending even powers
    % Evaluate polynomial: sum_k C(k)*r^pows(k)
    % (vectorized over rValid)
    R(:,j) = (rValid .^ pows(1)) * C(1);
    for kk = 2:numel(pows)
        R(:,j) = R(:,j) + (rValid .^ pows(kk)) * C(kk);
    end

    % Normalization (unit disk orthonormal in ∫∫ Z^2 r dr dθ)
    if isnorm
        R(:,j) = R(:,j) * sqrt((1 + (m(j)~=0)) * (nj + 1) / pi);
    end
end

% -------------------------
% 5) Apply angular dependence
% -------------------------
Zvalid = R;
idxPos = (m > 0);
idxNeg = (m < 0);

if any(idxPos)
    Zvalid(:, idxPos) = Zvalid(:, idxPos) .* cos(thValid * mAbs(idxPos).');
end
if any(idxNeg)
    Zvalid(:, idxNeg) = Zvalid(:, idxNeg) .* sin(thValid * mAbs(idxNeg).');
end

% -------------------------
% 6) Scatter back into masked output
% -------------------------
Z(valid,:) = Zvalid;

% If single mode, reshape back to r's shape for convenience
if numModes == 1
    Z = reshape(Z, origSize);
end

end