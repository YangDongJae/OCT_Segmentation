function Zsub = parabolicRefine(Zidx, Img, useMask)
% 3-point quadratic peak refinement around index Zidx (max or min).
% Applies only at locations where useMask is true.
% Inputs:
%   Zidx   : W x H integer indices (1..L-1)
%   Img    : (L-1) x W x H array holding the signal whose extremum is at ZIdx
%   useMask: logical W x H mask of locations to refine
[Lm1, W, H] = size(Img);
epsDen = 1e-12;

if ~any(useMask,'all'), return; end

Zidx = min(max(Zidx, 2), Lm1-1);  % ensure interior

[Xgrid, Ygrid] = ndgrid(1:W, 1:H);
lin_km1 = sub2ind([Lm1,W,H], Zidx-1, Xgrid, Ygrid);
lin_k   = sub2ind([Lm1,W,H], Zidx,   Xgrid, Ygrid);
lin_kp1 = sub2ind([Lm1,W,H], Zidx+1, Xgrid, Ygrid);

Img_km1 = Img(lin_km1); Img_k = Img(lin_k); Img_kp1 = Img(lin_kp1);
den = (Img_km1 - 2*Img_k + Img_kp1);
den(abs(den) < epsDen) = epsDen;

delta = 0.5*(Img_km1 - Img_kp1)./den;       % classic 3-point vertex offset
delta = max(min(delta, 0.5), -0.5);  % clamp for stability

Zsub = Zidx;
Zsub(useMask) = double(Zidx(useMask)) + delta(useMask);
end