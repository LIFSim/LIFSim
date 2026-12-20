function nearestPixels = getNextPixels(processed, mask, fetchLen)
% getNextPixels - Finds the unprocessed pixels nearest to processed pixels
% 
%   nearestPixels = getNextPixels(processed, mask, fetchLen)
%
% Author:    Abbas El Moussawi
%
% DESCRIPTION:
% This function searches for the next target pixels to fit. It considers 
% two binary matrices represent-ing processed and masked pixels to identify 
% neighboring pixels within the specified region of inter-est. It begins by 
% isolating unprocessed pixels within the mask and those adjacent to processed
% ones using convolution with a Laplacian operator of a Gaussian function 
% to detect the edge. If adja-cent pixels are found, it calculates their nearest
% neighbors based on Euclidean distance. Otherwise, it locates the nearest
% unprocessed pixel within the mask. The output provides coordinates of the 
% nearest pixel, for extracting the fit parameters.
% the fit parameters. 
%
% INPUTS: 
%   processed      - A logic matrix indicating the processed pixels as true.
%   mask           - A logix matrix indicating pixels to ignore as false.
%   fetchLen       - The number of pixels to return.
%
% OUTPUT:
%   nearestPixels   - The nearest pixels found.
%
% SEE ALSO:
%  fitExcImageDatase, getNearestPixel, distEuc
% 
% COPYRIGHT 2024:
%   EMPI-RF - University of Duisburg-Essen  
%
% CHANGES:
% 2026-12-06: Bug fix for masks with islands: the start values of an island
%             now come from the nearest fitted pixel (was: possibly an
%             unfitted pixel outside the mask, value Inf).


nearestPixels = [];
toFit = all(cat(3, ~processed,mask),3);

kernel = [0	0	1	0	0
0	1	1	1	0
1	1	0	1	1
0	1	1	1	0
0	0	1	0	0];
result = conv2(processed, kernel, 'same');
[y, x] = find(toFit == 1 & result > 0, fetchLen);

if ~isempty(x)
    nearestPixels = zeros(height(x),5);
    for i = 1:length(x)
        [nearest,d  ] = getNearestPixel(processed, y(i), x(i));
        nearestPixels(i,:)= [y(i) x(i) nearest d];
    end
elseif any(toFit(:))

    % Fix (2026-12-06): the remaining mask pixels do not touch the fitted
    % region (an island in the mask). The start values must come from a
    % FITTED pixel. The former code took any pixel with toFit == 0, which
    % includes pixels outside the mask that were never fitted (value Inf),
    % and the fit then stopped with "+Inf detected in lower bound".
    % Now: the pair (unfitted mask pixel, fitted pixel) with the smallest
    % distance.
    [tfy, tfx] = find(toFit);
    [py, px] = find(processed);
    minD = Inf;
    best = [tfy(1) tfx(1) py(1) px(1)];
    for i = 1:numel(tfy)
        [md, j] = min(distEuc(tfy(i), tfx(i), py, px));
        if md < minD
            minD = md;
            best = [tfy(i) tfx(i) py(j) px(j)];
        end
    end
    nearestPixels = [best minD];
end
end

function [nearest, dist] = getNearestPixel(cond, refy,refx)


[y, x] = find(cond == 1);


dist = distEuc(refy,refx,y,x);

nearest = [y x dist];
nearest = sortrows(nearest,3);
nearest = nearest(~all(nearest == 0, 2), :);
dist = nearest(1, 3);
nearest = nearest(1,1:2);

end

function d = distEuc(y1,x1,y2,x2)
d = sqrt((x1 - x2).^2 + (y1 - y2).^2);
end
