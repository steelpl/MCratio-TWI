function I = mct_rescale01(x)
%MCT_RESCALE01 Linear rescaling to [0, 1], identical to MAT2GRAY(x).
%   Uses MAT2GRAY when it is available (Image Processing Toolbox in MATLAB,
%   image package in Octave) so that edge cases (e.g. constant input)
%   follow the host implementation used by the legacy code.

if exist('mat2gray', 'file') == 2
    I = mat2gray(x);
    return
end
x = double(x);
lo = min(x(:));
hi = max(x(:));
if hi == lo
    I = x;  % behaves like a no-op scaling; clipped below
    I(:) = min(max(I(:), 0), 1);
else
    I = (x - lo) ./ (hi - lo);
    I = min(max(I, 0), 1);
end
end
