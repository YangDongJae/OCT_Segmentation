function [fringes, phaseStabData] = stabilizePhase(fringes, Info)
% stabilizePhase

% ---- figure ----
fig1 = figure(200);
set(fig1,'OuterPosition',Info.figurePos14{2});

% ---- k-axis ----
kl = Info.n*2*pi/Info.wlhigh;
kh = Info.n*2*pi/Info.wllow;
ke = (kh - kl)/(Info.numUsedSamples - 1)*(Info.numFTSamples - Info.numUsedSamples);
kc = (kh + kl)/2;

if Info.FDFlip
    k0 = reshape(linspace(-kh, -kl + ke, Info.numFTSamples),[],1); % [U,1]
    sgn = -1;
else
    k0 = reshape(linspace(kl - ke, kh, Info.numFTSamples),[],1);  % [U,1]
    sgn = 1;
end

ramp = sgn / kc * k0;                 % operator uses exp(-j*ramp*cumPhase)
U = size(fringes,1);
NX = size(fringes,2);
NY = size(fringes,3);

% ---- search settings (tune if needed) ----
searchRangeY = [10 5];                  % unit: pi

methodName = '';
if isfield(Info, 'phaseStabMethod') && ~isempty(Info.phaseStabMethod)
    methodName = char(Info.phaseStabMethod);
end
useExpXMethod = strcmpi(methodName, 'xgauss_xcorr_reliability_localgrad_ukfit_cgauge');

str = sprintf('Stabilizing Phase X');
fprintf('%s', str);

% =========================================================
% X direction: estimate dphi per lateral step (n -> n+1)
% =========================================================
if useExpXMethod
    dphiX = estimateDphiXExperimental(fringes, ramp, Info);
else
    dphiX = zeros(NX-1,1);

    for x = 1:NX-1
        A = fringes(:,x,:);     % [U x 1 x NY]
        B = fringes(:,x+1,:);   % [U x 1 x NY]

        % y-sum of x-adjacent correlation
        Cu = sum(B .* conj(A), 3);

        % direct estimation of x-phase
        dphi_res = angle(Cu)./ramp;         % [U x 1]
        w = abs(Cu);
        den = sum(w);

        if abs(den) > eps
            dphi_res = sum(w .* dphi_res) / den;
        else
            dphi_res = 0;
        end

        dphiX(x) = dphiX(x) + dphi_res;
    end
end

% cumPhase along X
cumX = zeros(NX,1);
cumX(2:end) = cumsum(dphiX);
cumX = cumX - cumX(ceil(NX/2));

% Apply X correction
cumXarr = reshape(cumX, 1, []);
fringes = fringes .* exp(-1i * reshape(ramp,[U 1 1]) .* reshape(cumXarr,[1 NX 1]));

% Plot X
figure(200);
subplot(2,1,1);
plot(dphiX/pi); hold on;
title('Doppler Phase X / \pi');
pause(0.01);

fprintf(repmat('\b', [1,numel(str)]));

cumY_total = zeros(NY,1);
for rep = 1:2
    str = sprintf('Stabilizing Phase Y %d/2', rep);
    fprintf('%s', str);

    % =========================================================
    % Y direction: estimate dphi per frame step (t -> t+1)
    % using orthogonal averaging over X and U
    % =========================================================
    dphiY = zeros(NY-1,1);
    goodY = true(NY-1,1);

    for y = 1:NY-1
        A = fringes(:,:,y);
        B = fringes(:,:,y+1);

        % x-sum of y-adjacent correlation
        Cu = sum(B .* conj(A), 2);

        [dphi, Cu_max] = estimate_dphi(Cu, ramp, searchRangeY(rep));

        if Cu_max < 0.99
            % if max correlation is less than 0.99, mark as bad
            goodY(y) = false;
        else
            % recalculate Cu
            Cu = Cu .* exp(-1i * ramp(:) * dphi);

            % residual refine
            dphi_u = angle(Cu) ./ ramp(:);
            w = abs(Cu);
            den = sum(w);
            if den > eps
                dphi = dphi + sum(w .* dphi_u) / den;
            end
            dphiY(y) = dphi;
        end
    end

    % interpolate through bad Y (low correlation)
    if any(~goodY)
        y = (1:NY-1).';
        dphiY_fit = fit(y(goodY), dphiY(goodY), 'smoothingspline','Normalize','on','SmoothingParam',0.999);
        dphiY(~goodY) = feval(dphiY_fit, y(~goodY));
    end

    % cumPhase along frames
    cumY = zeros(NY,1);
    cumY(2:end) = cumsum(dphiY);
    cumY = cumY - cumY(ceil(NY/2));

    % Accumulate total Y correction across passes
    cumY_total = cumY_total + cumY;

    % Apply Y correction
    % cumYarr: [1 x 1 x NY]
    cumYarr = reshape(cumY, 1, 1, []);
    % k0: [U x 1 x 1]
    fringes = fringes .* exp(-1i * reshape(ramp,[U 1 1]) .* cumYarr);

    % Plot Y
    figure(200);
    subplot(2,1,2);
    plot(dphiY/pi); hold on;
    title('Doppler Phase Y / \pi');
    pause(0.01);

    fprintf(repmat('\b', [1,numel(str)]));
end

% clean up plot holds
figure(200);
subplot(2,1,1); hold off;
subplot(2,1,2); hold off;
pause(0.01);

% Pack output struct for caching
phaseStabData.cumX       = cumX;
phaseStabData.cumY_total = cumY_total;
phaseStabData.dphiX      = dphiX;
phaseStabData.dphiY      = dphiY;
phaseStabData.ramp       = ramp;
phaseStabData.method     = ternary(~isempty(methodName), methodName, 'default');

end

function dphiX = estimateDphiXExperimental(fringes, ramp, Info)
% Experimental X-direction estimator
% 1) x-direction elongated Gaussian smoothing
% 2) spectral correlation along X
% 3) reliability-weighted 2D (u,x) phase smoothing
% 4) local phase-gradient map -> u/k-axis weighted fit

NX = size(fringes, 2);

sigmaX = getFieldOrDefault(Info, 'phaseStabExpSigmaX', 3.5);
sigmaU = getFieldOrDefault(Info, 'phaseStabExpSigmaU', 1.5);
sigmaMapX = getFieldOrDefault(Info, 'phaseStabExpMapSigmaX', 2.0);
sigmaDphi = getFieldOrDefault(Info, 'phaseStabExpDphiSigmaX', 1.2);
relFloor = getFieldOrDefault(Info, 'phaseStabExpReliabilityFloor', 0.05);

gx = gaussianKernel1D(sigmaX);
frSmooth = convn(real(fringes), reshape(gx, 1, [], 1), 'same') + ...
           1i * convn(imag(fringes), reshape(gx, 1, [], 1), 'same');

Cx = sum(frSmooth(:,2:end,:) .* conj(frSmooth(:,1:end-1,:)), 3); % [U x NX-1]
phaseGrad = angle(Cx);
rel = abs(Cx);
rel = rel ./ (max(rel(:)) + eps);

[phaseGradSm, relSm] = smoothWeightedPhaseMap(phaseGrad, rel, sigmaU, sigmaMapX, relFloor);

rampU = ramp(:);
ramp2 = rampU.^2;
dphiX = zeros(NX-1, 1);
for x = 1:(NX-1)
    w = relSm(:, x);
    num = sum(w .* rampU .* phaseGradSm(:, x));
    den = sum(w .* ramp2);
    if den > eps
        dphiX(x) = num / den;
    else
        dphiX(x) = 0;
    end
end

gd = gaussianKernel1D(sigmaDphi);
dphiX = conv(dphiX, gd(:), 'same');
end

function [phaseSm, relSm] = smoothWeightedPhaseMap(phaseMap, relMap, sigmaU, sigmaX, relFloor)
gu = gaussianKernel1D(sigmaU);
gx = gaussianKernel1D(sigmaX);
K = gu(:) * gx(:).';

relEff = max(relMap, relFloor);
complexPhase = relEff .* exp(1i * phaseMap);

numR = conv2(real(complexPhase), K, 'same');
numI = conv2(imag(complexPhase), K, 'same');
den = conv2(relEff, K, 'same');

phaseSm = angle((numR + 1i * numI) ./ (den + eps));
relSm = den ./ (max(den(:)) + eps);
end

function g = gaussianKernel1D(sigma)
if sigma <= 0
    g = 1;
    return;
end
radius = max(1, ceil(3 * sigma));
x = -radius:radius;
g = exp(-0.5 * (x / sigma).^2);
g = g / sum(g);
end

function v = getFieldOrDefault(s, name, defaultValue)
if isfield(s, name)
    v = s.(name);
else
    v = defaultValue;
end
end

function out = ternary(cond, a, b)
if cond
    out = a;
else
    out = b;
end
end

% =====================================================================
% Helper: estimate dphi by maximizing coherence under shift operator
%   maximize | sum_u Cu(u) * exp(-i*ramp*dphi) |
% =====================================================================
function [dphi_hat, Cu_max] = estimate_dphi(Cu, ramp, range)

grid1 = pi*(-range:1/32:range);
E1 = exp(1i * ramp * grid1);
J1 = abs(Cu' * E1);
[Cu_max, idx1] = max(J1);
dphi_hat = grid1(idx1);
Cu_max = Cu_max/sum(abs(Cu));

end