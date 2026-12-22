function filtered = antiAliasFilter(image, sigmaPx)
% ANTIALIASFILTER Gaussian low-pass of an image before resampling.
%
%   filtered = antiAliasFilter(image, sigmaPx) blurs each plane of image
%   (H x W x C) with a separable Gaussian of standard deviation sigmaPx
%   pixels, truncated at ceil(3*sigmaPx) pixels. Edges and NaN pixels are
%   handled by normalized convolution: each output is the weighted mean of
%   the finite input pixels inside the kernel. Pixels that are NaN in the
%   input stay NaN. sigmaPx = 0 returns the image unchanged.
%
%   Used by computeFoveatedOpponentMap (antiAliasSigmaDeg) to remove detail
%   finer than the output grid can represent, which otherwise aliases and
%   flickers as gaze moves the sampling positions from frame to frame.
%   world_util._anti_alias_filter in lightLoggerAnalysis is the Python
%   equivalent.

arguments
    image (:,:,:) double
    sigmaPx (1,1) double {mustBeNonnegative}
end

if sigmaPx == 0
    filtered = image;
    return
end

radius = ceil(3 * sigmaPx);
offsets = -radius:radius;
kernel = exp(-offsets.^2 / (2 * sigmaPx^2));
kernel = kernel / sum(kernel);

filtered = image;
for plane = 1:size(image, 3)
    values = image(:, :, plane);
    finite = isfinite(values);
    values(~finite) = 0;
    numerator = conv2(kernel, kernel, values, "same");
    denominator = conv2(kernel, kernel, double(finite), "same");
    result = numerator ./ denominator;
    result(~finite) = NaN;
    filtered(:, :, plane) = result;
end

end
