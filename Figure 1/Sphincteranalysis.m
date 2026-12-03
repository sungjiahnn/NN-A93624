%% Pial arteriole and precapillary sphincter diameter from a 2P TIFF stack
% Sung Ji Ahn adopted and customized.
%
% Original code credits:
%   Kevin L. Turner (Penn State) + Patrick J. Drew (DrewLab)
%   https://github.com/KL-Turner   https://github.com/DrewLab
%
% Sub-pixel registration after Guizar-Sicairos et al., Opt Lett 33:156 (2008).

close all
clear
clc

disp('Select a single .tif stack from the current directory'); disp(' ')
[tifFile, path] = uigetfile('*.tif', 'Select TIF Stack');
if isequal(tifFile,0), return; end
tifStack = fullfile(path, tifFile);
disp(['Loading: ' tifFile '...']); disp(' ')

movieInfo = imfinfo(tifStack);   
[~, baseName, ~] = fileparts(tifFile);

MScanData.notes.header.fileName = movieInfo(1).Filename;
MScanData.notes.header.frameWidth = num2str(movieInfo(1).Width);
MScanData.notes.header.frameHeight = num2str(movieInfo(1).Height);
MScanData.notes.header.numberOfFrames = length(movieInfo);
MScanData.notes.xSize = str2double(MScanData.notes.header.frameWidth);
MScanData.notes.ySize = str2double(MScanData.notes.header.frameHeight);

% Metadata Setup
MScanData.notes.header.magnification = 1;
MScanData.notes.header.rotation = 0;
MScanData.notes.frameRate = 1/0.577313;
MScanData.notes.startframe = 1;
MScanData.notes.endframe = length(movieInfo); 
MScanData.notes.vesselType = 'A';
micronsPerPixel = 0.4972;
MScanData.notes.micronsPerPixel = micronsPerPixel;

interpFactor = 10; % spatial upsampling for tiny sphincters
MScanData.notes.interpFactor = interpFactor;
xFactor = micronsPerPixel / interpFactor; 
MScanData.notes.xFactor = xFactor;

% Load first frame
rawImage = imread(tifStack, 'TIFF', 'Index', 1);

upsampledImage = imresize(double(rawImage), interpFactor, 'lanczos3');

% Gaussian smoothing of the upsampled frame, to supress pixel jitter
sigmaValue = 1.5; 
MScanData.notes.sigmaValue = sigmaValue; % Store it for the loop later
displayImage = imgaussfilt(upsampledImage, sigmaValue);

figure('Name', 'ROI Selection (Interpolated & smoothed View)');
imagesc(displayImage)
title(['Interpolated View (', num2str(interpFactor), 'x) - Draw ROI on Smooth Edges'])
colormap('gray');
axis image; xlabel('Upsampled Pixels'); ylabel('Upsampled Pixels');

yString = 'y';
theInput = 'n';
xSize_interp = size(displayImage, 2);
ySize_interp = size(displayImage, 1);

% Draw vessel ROI and axis line on the upsampled image
area = impoly(gca, [1 1; 1 80; 80 80; 80 1]); 
while strcmp(yString, theInput) ~= 1
    theInput = input('Is the diameter of the box ok? (y/n): ', 's'); disp(' ')
end
if strcmp(yString, theInput)
    get_API = iptgetapi(area);
    MScanData.notes.vesselROI.boxPosition.xy = get_API.getPosition();
    theInput = 'n';
end

diamAxis = imline(gca, round(xSize_interp*[.25 .75]), round(ySize_interp*[.25 .75])); 
while strcmp(yString, theInput) ~= 1
    theInput = input('Is the line along the diameter axis ok? (y/n): ', 's'); disp(' ')
end
if strcmp(yString, theInput)
    get_API = iptgetapi(diamAxis);
    MScanData.notes.vesselROI.vesselLine.position.xy = get_API.getPosition();
end

saveas(gcf, 'SPH-.fig');

disp('Analyzing vessel projections from defined polygons...'); disp(' ');
[MScanData] = GetDiameterFromMovie(MScanData, tifStack);

% Calc FWHM 
try
    [MScanData] = FWHM_MovieProjection(MScanData, [MScanData.notes.startframe MScanData.notes.endframe]);
catch
    disp([baseName ' FWHM calculation failed!']); disp(' ')
end

% Remove Motion
if strcmp(MScanData.notes.vesselType, 'D') || strcmp(MScanData.notes.vesselType, 'V')
    MScanData.data.vesselDiameter = RemoveMotion(MScanData.data.tempVesselDiameter, MScanData.notes.vesselROI.modalFixedDiameter, 2, 0.3);
else
    MScanData.data.vesselDiameter = RemoveMotion(MScanData.data.tempVesselDiameter, MScanData.notes.vesselROI.modalFixedDiameter, 2, 0.5);
end

% Final Plot
figure('Name', 'Final Diameter Trace');
plot((1:MScanData.notes.header.numberOfFrames) / MScanData.notes.frameRate, ...
    MScanData.data.vesselDiameter, 'k')
title(['Vessel diameter over time: ' baseName])
xlabel('Time (sec)'); ylabel('Diameter (\mum)');
axis tight
disp('Diameter calculation - complete.'); disp(' ')

saveas(gcf, 'SPH.fig');
save('SPH.mat', 'MScanData');

function [MScanData] = GetDiameterFromMovie(MScanData, fileID)
    firstFrame = double(imread(fileID, 'TIFF', 'Index', 1));
    fftFirstFrame = fft2(firstFrame);
    MScanData.notes.vesselROI.projectionAngle = atand(diff(MScanData.notes.vesselROI.vesselLine.position.xy(:, 1))/diff(MScanData.notes.vesselROI.vesselLine.position.xy(:, 2)));
    
    for theFrame = MScanData.notes.startframe:MScanData.notes.endframe
        rawFrame = double(imread(fileID, 'TIFF', 'Index', theFrame));
        % Sub-pixel Registration
        [shift, ~] = DftRegistration(fftFirstFrame, fft2(rawFrame), 20);
        
        % Upsample and Mask
        upsampled = imresize(rawFrame, MScanData.notes.interpFactor, 'lanczos3');
        [rows, cols] = size(upsampled);
        [X, Y] = meshgrid(1:cols, 1:rows);
        
        scShift = shift * MScanData.notes.interpFactor;
        inpoly = inpolygon(X + scShift(3), Y + scShift(4), ...
            MScanData.notes.vesselROI.boxPosition.xy(:, 1), ...
            MScanData.notes.vesselROI.boxPosition.xy(:, 2));
        
        MScanData.notes.vesselROI.projection(theFrame, :) = radon(double(upsampled) .* inpoly, MScanData.notes.vesselROI.projectionAngle);
    end
end

function [MScanData] = FWHM_MovieProjection(MScanData, theFrames)
    for f = min(theFrames):max(theFrames)
        MScanData.data.rawVesselDiameter(f) = CalcFWHM(medfilt1(MScanData.notes.vesselROI.projection(f, :), 5 * MScanData.notes.interpFactor));
    end
    MScanData.data.tempVesselDiameter = MScanData.data.rawVesselDiameter*MScanData.notes.xFactor;
    [holdHist, d] = hist(MScanData.data.tempVesselDiameter, 0:.25:100);
    [~, maxD] = max(holdHist);
    MScanData.notes.vesselROI.modalFixedDiameter = d(maxD);
end

function width = CalcFWHM(data, smoothing, threshold)
    data = double(data(:));
    if nargin < 2, smoothing = 1; end
    if smoothing > 1, data = conv2(data, rectwin(smoothing)./smoothing, 'valid'); end
    offset = min(data);
    if nargin < 3, threshold = max(data - offset) / 2 + offset; end
    aboveI = find(data > threshold);
    if isempty(aboveI), width = 0; return; end
    firstI = aboveI(1); lastI = aboveI(end);
    if (firstI-1 < 1) || (lastI+1 > length(data)), width = 0; return; end
    p1 = (threshold-data(firstI-1)) / (data(firstI)-data(firstI-1)) + (firstI-1);
    p2 = (threshold-data(lastI)) / (data(lastI+1)-data(lastI)) + lastI;
    width = p2 - p1;
end

function newVesselDiameter = RemoveMotion(vesselDiameter, baseline, diffThresh, rawThresh)
    indx1 = find(diff(vesselDiameter) > diffThresh);
    indx2 = find(abs((vesselDiameter - baseline)/baseline) > (rawThresh));
    indx = union(indx1 + 1, indx2); indx0 = 1:length(vesselDiameter); indx0(indx) = [];
    if isempty(indx), newVesselDiameter = vesselDiameter; return; end
    if indx0(1) ~= 1, indx0 = [1:indx0(1)-1, indx0]; end
    count = 1;
    for a = 1:length(indx0)-1
        step = indx0(a+1) - indx0(a);
        newVesselDiameter(count) = vesselDiameter(count);
        if step ~= 1, newVesselDiameter(count+1:count+step-1) = (vesselDiameter(indx0(a+1))+vesselDiameter(indx0(a)))/2; end
        count = count + step;
    end
    newVesselDiameter(count) = vesselDiameter(indx0(end));
end

function [output, Greg] = DftRegistration(buf1ft, buf2ft, usfac)
    if nargin < 3, usfac = 1; end
    Greg = []; % Initialize Greg to prevent error
    [m, n] = size(buf1ft);
    if usfac == 1
        CC = ifft2(buf1ft .* conj(buf2ft));
        [max1, loc1] = max(CC); [~, loc2] = max(max1);
        rloc = loc1(loc2); cloc = loc2;
        md2 = fix(m/2); nd2 = fix(n/2);
        row_shift = rloc-1; if rloc > md2, row_shift = rloc-m-1; end
        col_shift = cloc-1; if cloc > nd2, col_shift = cloc-n-1; end
        output = [0, 0, row_shift, col_shift];
    else
        mlarge = m*2; nlarge = n*2;
        CC = zeros(mlarge, nlarge);
        CC(m+1-fix(m/2):m+1+fix((m-1)/2), n+1-fix(n/2):n+1+fix((n-1)/2)) = fftshift(buf1ft).*conj(fftshift(buf2ft));
        CC = ifft2(ifftshift(CC));
        [max1, loc1] = max(CC); [~, loc2] = max(max1);
        rloc = loc1(loc2); cloc = loc2;
        md2 = fix(mlarge/2); nd2 = fix(nlarge/2);
        row_shift = (rloc-1)/2; if rloc > md2, row_shift = (rloc-mlarge-1)/2; end
        col_shift = (cloc-1)/2; if cloc > nd2, col_shift = (cloc-nlarge-1)/2; end
        if usfac > 2
            row_shift = round(row_shift*usfac)/usfac; col_shift = round(col_shift*usfac)/usfac;
            dftshift = fix(ceil(usfac*1.5)/2);
            CC = conj(dftups(buf2ft.*conj(buf1ft), ceil(usfac*1.5), ceil(usfac*1.5), usfac, dftshift-row_shift*usfac, dftshift-col_shift*usfac))/(fix(m/2)*fix(n/2)*usfac^2);
            [max1, loc1] = max(CC); [~, loc2] = max(max1);
            rloc = loc1(loc2); cloc = loc2;
            row_shift = row_shift + (rloc-dftshift-1)/usfac;
            col_shift = col_shift + (cloc-dftshift-1)/usfac;
        end
        output = [0, 0, row_shift, col_shift];
    end
end

function out = dftups(in, nor, noc, usfac, roff, coff)
    [nr, nc] = size(in);
    kernc = exp((-1i*2*pi/(nc*usfac))*(ifftshift((0:nc-1)).'-floor(nc/2))*((0:noc-1)-coff));
    kernr = exp((-1i*2*pi/(nr*usfac))*((0:nor-1).'-roff)*(ifftshift((0:nr-1))-floor(nr/2)));
    out = kernr*in*kernc;
end

