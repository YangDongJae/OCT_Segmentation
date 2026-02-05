function A_min = adamwopt(lossFun, A0, Params, figurePos)
% AdamW-Enhanced SPGD
% A is zernike polynomial coefficients
A = A0;
A_min = A0;
sz = size(A0);

% Loss function
E_min = Inf;
E_cum = zeros(1, Params.maxiter);
E_mcum = zeros(1, Params.maxiter);

% 1st and 2nd Momentum
m = zeros(sz);
v = zeros(sz);

if nargin >= 4
    fig302 = figure(302);
    set(fig302,'OuterPosition',figurePos);
end

for iter = 1:Params.maxiter
    % --- SPGD perturbation: ±sigma
    u = randi([0,1],sz);
    dA = Params.sigma * u;

    A_pos = A + dA;
    A_neg = A - dA;

    E_pos = lossFun(A_pos);
    E_neg = lossFun(A_neg);

    % gradient estimate (scaled)
    ghat = (E_pos - E_neg) / (2*Params.sigma) * u;

    % AdamW moments
    m = Params.beta(1)*m + (1-Params.beta(1))*ghat;
    v = Params.beta(2)*v + (1-Params.beta(2))*(ghat.^2);

    m_hat = m / (1 - Params.beta(1)^iter);
    v_hat = v / (1 - Params.beta(2)^iter);

    alpha = Params.alpha(1) + 0.5*(Params.alpha(2)-Params.alpha(1))*(1+cos(pi*iter/Params.maxiter));

    update = alpha * (m_hat ./ (sqrt(v_hat) + eps) + Params.lambda * A);

    A = A - update;

    % evaluate proxy (midpoint)
    E = (E_pos + E_neg) / 2;

    % best-so-far
    if E < E_min
        E_min = E;
        A_min = A;
    end

    % plot
    E_cum(iter) = E;
    E_mcum(iter) = E_min;

    if nargin >= 4 && ~mod(iter,100)
        figure(302);
        plot(1:iter,E_cum(1:iter),'b.',1:iter,E_mcum(1:iter),'r.');
        pause(0.01);
    end
end


end