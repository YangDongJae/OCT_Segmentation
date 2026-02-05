function zCoeffs = optimizeZernike_hybrid(ImgSlabProj, Info)

% CAO amplitude profile
Info.CAOamp = makeGaussProfile(abs(ImgSlabProj).^2);

% AdamW-Enhanced SPGD
lossFun = @(zCoeffs) evalContrast(zCoeffs, ImgSlabProj, Info);

figurePos = Info.figurePos24{6};

tic;

% ---------------------------
% Stage 1: Surrogate
% ---------------------------
lb = -50 * ones([Info.CAOzCoeffsN, 1]);
ub =  50 * ones([Info.CAOzCoeffsN, 1]);
maxEvals = 1000;
opts = optimoptions('surrogateopt', ...
    'MaxFunctionEvaluations', maxEvals, ...
    'Display','off', ...              % <-- NO TEXT
    'PlotFcn',[], ... % <-- DEFAULT PLOT
    'UseParallel', false);

loss = @(z) lossFun(z(:));
[zBest, ~] = surrogateopt(loss, lb, ub, opts);
zCoeffs = zBest(:);

% ---------------------------
% Stage 2: AdamW
% ---------------------------
Params.beta = [0.8, 0.98];
Params.lambda = 1e-5;
Params.maxiter = 4000;
Params.alpha = [0.01 0.5];
Params.sigma = 5e-5;

zCoeffs = adamwopt(lossFun,zCoeffs,Params,figurePos);
toc;

% Print
fprintf('Zernike Coefficients:\n[');
if isfinite(Info.CAOzMaxOrder)
    k = 1;
    for n = 2:Info.CAOzMaxOrder
        for m = -n:2:n-2
            fprintf('%.3f, ',zCoeffs(k));
            k = k+1;
        end
        fprintf('%.3f\n',zCoeffs(k));
        k = k+1;
    end
else
    k = 1;
    for n = 2:4
        for m = -(4-n):2:2-n
            fprintf('%.3f, ',zCoeffs(k));
            k = k+1;
        end
        fprintf('%.3f\n',zCoeffs(k));
        k = k+1;
    end
end
fprintf('\b]\n');

end

% ============================================================
% Loss function
% ============================================================
function E = evalContrast(zCoeffs, ImgSlabProj, Info)
imgSlabProj = applyZernike(ImgSlabProj, zCoeffs, Info);
absImg = abs(imgSlabProj);
E = mean(absImg,'all')^2;
end

% ============================================================
% Apply Zernike
% ============================================================
function imgSlabProj = applyZernike(ImgSlabProj, zCoeffs, Info)
% Apply Zernike phase to the FD image
zPhase  = reshape(Info.zFuncsMat * zCoeffs, Info.CAOimSize);
CAOfilter = exp(-1i*zPhase);

% Construct autoconvo phase
if Info.CAOautoconv
    A = Info.CAOamp .* CAOfilter;
    A = fft2(ifft2(A).^2);
    CAOfilter = A./abs(A);
end

% calculate final corrected image
imgSlabProj = ifft2(ImgSlabProj.*CAOfilter);
end
