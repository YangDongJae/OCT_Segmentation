function A = makeGaussProfile(I)

I = fftshift(I);
sz = size(I);
x = (ceil(-sz(1)/2):ceil(sz(1)/2)-1).'/sz(1);
y = (ceil(-sz(2)/2):ceil(sz(2)/2)-1)/sz(2);

[Y,X] = meshgrid(y,x);

R2 = X.^2 + Y.^2;

Ix = sum(I,2);
S = sum(Ix);
mu = sum(Ix.*x)/S;
V = sum(Ix.*(x-mu).^2)/S;

A = exp(-R2/(2*V));
A = ifftshift(A);
% figure(12314)
% subplot(1,2,1)
% imagesc(I);
% subplot(1,2,2)
% imagesc(A);

end