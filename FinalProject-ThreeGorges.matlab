% Three Gorges Dam - LiDAR

% Paths
projectDir = '/Users/loganslavens/Documents/MATLAB/Final Project/';
file_2018 = fullfile(projectDir, 'output_hh.tif');     
file_2010 = fullfile(projectDir, 'output_AW3D30.tif'); 

% Using Load Function
[x_2018, y_2018, z_2018] = load_one_DEM(file_2018);
[x_2010, y_2010, z_2010] = load_one_DEM(file_2010);

z_2018 = double(z_2018);
z_2010 = double(z_2010);

% Alignment
% resize 2010 to match 2018
if size(z_2010) ~= size(z_2018)
    z_2010_adj = imresize(z_2010, size(z_2018));
else
    z_2010_adj = z_2010;
end

% difference Calculation

z_diff = z_2018 - z_2010_adj;

% Fig 1: 2018 
figure(1);
imagesc(x_2018, y_2018, z_2018);
axis image; colorbar; colormap(parula);
title('Figure 1: Copernicus Elevation (2018)');
set(gca,'YDir','normal'); 

% Fig  2: 2010
figure(2);
imagesc(x_2018, y_2018, z_2010_adj);
axis image; colorbar; colormap(parula);
title('Figure 2: ALOS Elevation (~2010)');
set(gca,'YDir','normal');

% Fig 3 (Difference)
figure(3);
imagesc(x_2018, y_2018, z_diff);
axis image; colorbar;
try 
    colormap(cpolar(256)); 
catch
    colormap(jet); 
end
caxis([-10 10]); 
title('Figure 3: Elevation Change (2018 minus 2010)');
set(gca,'YDir','normal');

c = colorbar;
ylabel(c, 'Elevation Change (Meters)');
caxis([-15 15]);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Function

function [x,y,a]=load_one_DEM(filename)
    % load the file
    [a,r]=readgeoraster(filename);

    % Use Geographic Limits for Lat/Lon data
    x1 = r.LongitudeLimits(1);
    x2 = r.LongitudeLimits(2);
    y1 = r.LatitudeLimits(1);
    y2 = r.LatitudeLimits(2);
    
    % Calculate the spacing (dx and dy)
    % RasterSize is [rows, columns]
    dx = (x2 - x1) / (r.RasterSize(2) - 1);
    dy = (y2 - y1) / (r.RasterSize(1) - 1);

    % Make the x (Longitude) and y (Latitude) vectors
    x = x1:dx:x2;
    y = y1:dy:y2;

    % find all the pseudo-NaNs and make them actual NaNs
    a = double(a); 
    % -9999 is standard, but some datasets use other small numbers
    iNaNs = find(a == -9999 | a < -500); 
    a(iNaNs) = NaN;

    % flip the image upside down so that it is a proper map
    % Geographic Rasters are often read in top-to-bottom
    a = flipud(a);
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% New code for the InSAR, I reran this one for each dataset

clear; clc;

projectDir = '/Users/loganslavens/Documents/MATLAB/Final Project/';
filename = [projectDir, 'S1-GUNW-A-R-011-tops-20181114_20181102-103552-00110E_00029N-PP-036d-v3_0_1.nc'];

  % Load Data
  x=ncread(filename,'/science/grids/data/longitude');
  y=ncread(filename,'/science/grids/data/latitude');
  A=ncread(filename,'/science/grids/data/amplitude')'; 
  C=ncread(filename,'/science/grids/data/coherence')'; 
  U=ncread(filename,'/science/grids/data/unwrappedPhase')'; 
  
  W=mod(U,2*pi);

  % Fig 1 Raw Unwrapped Phase
  figure(1)
  clf
  imagesc(x,y,U) 
  title('Full Scene: Raw Unwrapped Phase (Nov 2018 - June 2019)')
  axis xy
  colorbar
  colormap(jet) 

  % Fig  2: Coherence
  figure(2)
  clf
  imagesc(x,y,C)
  title('Spatial Coherence and Signal Correlation') 
  axis xy
  colorbar
  caxis([0,1])

  % Fig 3: Phase Component
  figure(3)
  clf
  
  % Subplot 1: Amplitude
  ax(1)=subplot(221);
  imagesc(x,y,A) 
  title('Context: Radar Amplitude Map') 
  axis xy
  colorbar
  caxis([0,10000])
  colormap(ax(1), gray) 
  
  % Subplot 2: Masked Wrapped
  ax(2)=subplot(222);
  h=imagesc(x,y,W); 
  set(h,'AlphaData',C>0.6) 
  title('Masked Wrapped Phase (The Fringes)') 
  axis xy
  colorbar
  
  % Subplot 3: Coherence
  ax(3)=subplot(223);
  imagesc(x,y,C)
  title('Coherence Reference') 
  axis xy
  colorbar
  caxis([0,1])
  
  % Subplot 4: Masked Unwrapped
  ax(4)=subplot(224);
  h2=imagesc(x,y,U);
  set(h2,'AlphaData',C>0.6)
  title('Masked Unwrapped Phase (Cleaned Result)') 
  axis xy
  colorbar

  colormap(jet)
  linkaxes(ax,'xy')

% AI helped to add a shapefile of the River onto my figure to help see the river

shapePath = fullfile(projectDir, 'ThreeGorgesDam.shp');

if exist(shapePath, 'file')
    S = shaperead(shapePath);
    
    for f = 1:3
        figure(f);
        if f == 3
            for s = 1:4
                subplot(2,2,s); hold on;
                % Loop through each "feature" in the shapefile
                for k = 1:length(S)
                    plot(S(k).X, S(k).Y, 'k', 'LineWidth', 1.2);
                end
                hold off;
            end
        else
            hold on;
            for k = 1:length(S)
                plot(S(k).X, S(k).Y, 'k', 'LineWidth', 1.5);
            end
            hold off;
        end
    end
else
    fprintf('Error: %s not found.\n', shapePath);
end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% InSAR differencing code

clear; clc;

projectDir = '/Users/loganslavens/Documents/MATLAB/Final Project/';
  
filenameD1 = fullfile(projectDir, 'S1-GUNW-A-R-011-tops-20181114_20181102-103552-00110E_00029N-PP-036d-v3_0_1.nc');
filenameD2 = fullfile(projectDir, 'S1-GUNW-A-R-011-tops-20190618_20190606-103553-00110E_00029N-PP-65d7-v3_0_1.nc');

% Load Data
D1.x=ncread(filenameD1,'/science/grids/data/longitude');
D1.y=flipud(ncread(filenameD1,'/science/grids/data/latitude'));
D1.u=flipud(ncread(filenameD1,'/science/grids/data/unwrappedPhase')'); 
D1.c=flipud(ncread(filenameD1,'/science/grids/data/coherence')');
D1.a=flipud(ncread(filenameD1,'/science/grids/data/amplitude')'); 

D2.x=ncread(filenameD2,'/science/grids/data/longitude');
D2.y=flipud(ncread(filenameD2,'/science/grids/data/latitude'));
D2.u=flipud(ncread(filenameD2,'/science/grids/data/unwrappedPhase')'); 
D2.c=flipud(ncread(filenameD2,'/science/grids/data/coherence')');
D2.a=flipud(ncread(filenameD2,'/science/grids/data/amplitude')');

% Rewrap Phase
D1.w=mod(D1.u, 2*pi);
D2.w=mod(D2.u, 2*pi);

% Load the Shapefile for the river outline
shapePath = fullfile(projectDir, 'ThreeGorgesDam.shp');
S = shaperead(shapePath);

x1 = 110.8; x2 = 111.2; 
y1 = 30.7;  y2 = 31.0; 

dx=1/3600*3; dy=1/3600*3; 
D1_smaller.x=[x1:dx:(x2+dx/2)]'; 
D1_smaller.y=[y1:dy:(y2+dy/2)]';
D2_smaller.x=D1_smaller.x;
D2_smaller.y=D1_smaller.y;

[~,D1.ix1]=min(abs(D1.x-x1)); [~,D1.ix2]=min(abs(D1.x-x2));
[~,D1.iy1]=min(abs(D1.y-y1)); [~,D1.iy2]=min(abs(D1.y-y2));
[~,D2.ix1]=min(abs(D2.x-x1)); [~,D2.ix2]=min(abs(D2.x-x2));
[~,D2.iy1]=min(abs(D2.y-y1)); [~,D2.iy2]=min(abs(D2.y-y2));

% Cut grids
D1_smaller.w=D1.w(D1.iy1:D1.iy2,D1.ix1:D1.ix2);
D1_smaller.u=D1.u(D1.iy1:D1.iy2,D1.ix1:D1.ix2);
D2_smaller.w=D2.w(D2.iy1:D2.iy2,D2.ix1:D2.ix2);
D2_smaller.u=D2.u(D2.iy1:D2.iy2,D2.ix1:D2.ix2);

% Stack Average Re-wrap
Stacked_u = (D1_smaller.u + D2_smaller.u) / 2;
Stacked_w = mod(Stacked_u, 2*pi);

% Difference 
Diff_June = D2_smaller.u - Stacked_u;


% Fig 1: Individual
figure(1),clf
ax(1)=subplot(2,2,1);
  imagesc(D1.x,D1.y,D1.w,'alphadata',~isnan(D1.u)),axis xy,colorbar,title('Nov 2018: Wrapped Fringes')
ax(2)=subplot(2,2,2);
  imagesc(D2.x,D2.y,D2.w,'alphadata',~isnan(D2.u)),axis xy, colorbar,title('June 2019: Wrapped Fringes')
ax(3)=subplot(2,2,3);
  imagesc(D1.x,D1.y,D1.u,'alphadata',~isnan(D1.w)),axis xy,colorbar,title('Nov 2018: Unwrapped Phase')
ax(4)=subplot(2,2,4);
  imagesc(D2.x,D2.y,D2.u,'alphadata',~isnan(D2.w)),axis xy, colorbar,title('June 2019: Unwrapped Phase')
linkaxes(ax,'xy'), colormap(jet)
for i=1:4; subplot(2,2,i); hold on; for k=1:length(S); plot(S(k).X, S(k).Y, 'k'); end; end

% FIG 2: Cropped Areas
figure(2),clf
ax2(1)=subplot(2,2,1);
  imagesc(D1_smaller.x,D1_smaller.y,D1_smaller.w,'alphadata',~isnan(D1_smaller.u)),axis xy,colorbar,title('Cropped Nov: Wrapped')
ax2(2)=subplot(2,2,2);
  imagesc(D2_smaller.x,D2_smaller.y,D2_smaller.w,'alphadata',~isnan(D2_smaller.u)),axis xy, colorbar,title('Cropped June: Wrapped')
ax2(3)=subplot(2,2,3);
  imagesc(D1_smaller.x,D1_smaller.y,D1_smaller.u,'alphadata',~isnan(D1_smaller.w)),axis xy,colorbar,title('Cropped Nov: Unwrapped')
ax2(4)=subplot(2,2,4);
  imagesc(D2_smaller.x,D2_smaller.y,D2_smaller.u,'alphadata',~isnan(D2_smaller.w)),axis xy, colorbar,title('Cropped June: Unwrapped')
linkaxes(ax2,'xy'), colormap(jet)
for i=1:4; subplot(2,2,i); hold on; for k=1:length(S); plot(S(k).X, S(k).Y, 'k', 'LineWidth', 1.2); end; end

% Fig 3
figure(3); clf;
ax3(1) = subplot(1,2,1);
imagesc([x1 x2], [y1 y2], Stacked_u); axis xy; colorbar;
title('Averaged Unwrapped Phase: Total Seasonal Stability');
ax3(2) = subplot(1,2,2);
imagesc([x1 x2], [y1 y2], Stacked_w); axis xy; colorbar;
title('Averaged Wrapped Fringes: Noise-Reduced Baseline');
colormap(jet)
for i=1:2; subplot(1,2,i); hold on; for k=1:length(S); plot(S(k).X, S(k).Y, 'k', 'LineWidth', 1.5); end; end

% Fig 4: Difference Map 
figure(4); clf;
imagesc([x1 x2], [y1 y2], Diff_June); axis xy; colorbar; colormap(jet);
title('Residual Phase: Isolated June Atmospheric Delay');
hold on; for k=1:length(S); plot(S(k).X, S(k).Y, 'k', 'LineWidth', 1.5); end; hold off;

