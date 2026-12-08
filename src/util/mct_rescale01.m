function I = mct_rescale01(x)
%MCT_RESCALE01 Linear rescaling to [0, 1], as MAT2GRAY(x).
%   Calls MAT2GRAY when the Image Processing Toolbox is available
%   (mct_toolbox('image')). The fallback reproduces MAT2GRAY, including
%   its behaviour for constant input (values clipped to [0, 1]).

if mct_toolbox('image')
    I = mat2gray(x);
    return
end
x = double(x);
lo = min(x(:));
hi = max(x(:));
if hi == lo
    I = min(max(x, 0), 1);
else
    k = 1 / (hi - lo);             % same arithmetic as MAT2GRAY: k*x - lo*k
    I = k * x + (-lo * k);
    I = min(max(I, 0), 1);
end
end
