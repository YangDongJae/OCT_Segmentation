function imgShift = shiftImageDFT(img, shift)

[L,W,H] = size(img);
imgDouble = double(img);

imgShift = cast(real(ifft(fft(imgDouble).*exp(-1i*2*pi*repmat(permute(shift,[3 1 2]),[L 1 1])...
    .*repmat(ifftshift((ceil(-L/2):ceil(L/2)-1).'/L),[1 W H])))),'like',img);

end