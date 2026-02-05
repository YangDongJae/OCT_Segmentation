function [frAl, shift] = alignFringe(frIn,frBg,searchRange)
% Find trigger delay shift (trigger jitter) and align the raw data to a
% reference raw data or background

N = size(frIn,1);
n = ifftshift(reshape(ceil(-N/2):ceil(N/2)-1,[],1));

imIn = ifft(frIn,[],1);
imBG = ifft(frBg,[],1);

% Linear Phase Term for Shifting the Fringe (3rd dimension)
searchPhi = exp(1i*(2*pi*n/N).*reshape(-searchRange:searchRange,1,1,[]));

% Find shift with minimum mean squared error
imDiff = imIn.*searchPhi - imBG;
imDiffMag = real(imDiff).^2 + imag(imDiff).^2;

% Calculate error
imDiffMagSum = mean(imDiffMag(ceil(N*1/4):ceil(N/2)-1,:,:),1);

% Find shift with minimum mean squared error
[~,minLoc] = min(imDiffMagSum,[],3);
shift = minLoc - searchRange - 1;

shiftPhi = exp(1i*(2*pi*n/N).*shift);
frAl = real(fft(imIn.*shiftPhi,[],1));

end