% August 11th 2021 isolate line scan from whisker train
% whisker stimulation 20 s 40 s over 1 min
% frame speed differ each LS, length of scanning different. 
% decimated values used.

close all
clear all

filename = dir('*200ExcludedPts.mat');
filename = filename(~startsWith({filename.name}, '._'));  
load(filename.name, 'time2', 'smoothed2','vel2')

framenumber=length(time2); % length of data
abscon=abs(smoothed2); % make absolute value convoluted centerline
absvel=abs(vel2); % absolute velosity

window=7;
centervel=decimate(absvel,window,'fir'); % decimate raw line scan scatters
time1=decimate(time2,window,'fir'); % decimate in time

sampling=floor(time2(framenumber,1)*10); % one value per 0.1 sec

time=0.1:0.1:sampling/10;
vel=interp1(time2,absvel,time,'spline'); %raw
con=interp1(time2,abscon,time,'cubic'); %con
des=interp1(time1,centervel,time,'cubic'); %desimate

whiskerLS=NaN(200,6); % 1st raw, 1st con, 1st des, 2nd raw, 2nd con, 2nd des
frame=[151,351]; % each segment starts

for i=1:2
    for j=1:200
        slide=frame(i)+j;
        whiskerLS(j,3*i-2)=vel(slide); %raw
        whiskerLS(j,3*i-1)=con(slide); %con
        whiskerLS(j,3*i)=des(slide); %desimate
    end
end

puffline=ones(1,50)*0.9*mean(whiskerLS(:,1));
pufflineX=[5.1:0.1:10];

X=[0.1:0.1:20];
figure
for i=1:2
    subplot(2,1,i)
    hold on
    scatter(X,whiskerLS(:,3*i-2),10)
    plot(X,whiskerLS(:,3*i-1),'LineWidth',3)
    plot(X,whiskerLS(:,3*i),'LineWidth',3)
    %axis([0 20 0.88 1.20])
    plot(pufflineX,puffline,'k')
    hold off
end

savefig('LSdissect.fig')
save( 'whiskerLS');
figFile = dir('*motion.fig');
figFile = figFile(~startsWith({figFile.name}, '._'));    % drop macOS '._' hidden files

if numel(figFile) ~= 1
    error('Expected 1 file ending in motion.fig, found %d.', numel(figFile));
end
open(fullfile(figFile.folder, figFile.name))
whiskerLS';
