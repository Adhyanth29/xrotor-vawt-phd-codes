% RunFlipBookFooter.m - makes the per-page 'flip-book' footer images of the PhD thesis (A. Giri Ajay, TU Delft,
% 2026): for each animation frame, a cropped simulation snapshot with the three blade sections of an H-VAWT
% overlaid, so that flicking through the printed pages animates the rotating rotor.
% Inputs : figures/Footer_simulation_frames/Thesis_simulation_<frame>.bmp for frame = 0:2:500 (rendered
%          simulation frames), colour.mat, tud.mat (colour structs), NACA0021.csv (aerofoil x/c, y/c).
% Depends: create_HVAWT_3D_new.m.
% Output : one PDF per frame in the current folder, named %03i.pdf after the frame number (000.pdf, 002.pdf, ...),
%          300 dpi, transparent background.
% All geometry is in image pixels: radius/height/offsets were tuned to the rotor in the rendered frames.
% numBlades, theta and frot are not used.
%% Script to create a PDF with the FlipBookFooter for the thesis

clear all

%% Define blade parameters
% Rotor size in image pixels (D = 534 px) and blade height used for the overlay
radius = 267;      % Rotor radius
height = 500;      % Blade height
numBlades = 3;   % Number of blades
theta = linspace(0, 2*pi, numBlades+1); % Blade positions
theta(end) = []; % Remove last repeated value
D = 2*radius;

%%
load colour  % struct of named RGB colours
load tud  % struct of TU Delft colours

%% Read all the figures needed for the PDF

path_img = 'figures/Footer_simulation_frames/';
% Frames to process (every 2nd frame of 0..500)
frame_count = 500;
frame = 0:2:frame_count; %To cycle through all the frames
% frame = 465;

for i = 1:length(frame)
    img_bmp = imread(append(path_img, sprintf('Thesis_simulation_%g.bmp', frame(i))));
    % img_bmp = imread(append(path_img, 'test_500.bmp'));

    %% Crop image
    % Crop rows at the top and bottom of the frame (pixels)
    top_crop = 225; % Number of pixels to crop from the top
    bottom_crop = 250; % Number of pixels to crop from the bottom
    
    % Crop the image
    cropped_img = img_bmp(top_crop:end-bottom_crop, :, :);


    %% Use the cropped image setting to get image boundaries
    % Figure sized to the cropped image in pixels, no axes
    [h, w, ~] = size(cropped_img);
    VAWT_footer = figure('Units','pixels','Position',[100 100 w h]);
    % VAWT_footer = figure();
    hold on; grid off; axis off;
    daspect([1 1 1])
    % xlabel('X'); ylabel('Y'); zlabel('Z');
    xticklabels([])
    yticklabels([])
    zticklabels([])

    %% Plot airfoils on top of image
    
    % Create figure
    % nexttile(tcl)
    % VAWT_footer = figure();
    
    
    % set(gca, 'YDir', 'reverse');        
    % set(gca, 'XLim', [1 cols], 'YLim', [1 rows]);
    %Plot the airfoils
    airfoil = 'NACA0021.csv';
    % Blade sections at azimuth 60 - 2*frame [deg] (2 deg of rotor rotation per frame index, decreasing),
    % chord 50 px, span = height, pitch input 180 deg (rotates each section by 180 deg).
    geom = create_HVAWT_3D_new(0, 0, D, 60 - 2*frame(i), airfoil, 50, height, 180); %Assuming struts will be equally spaced along the blade span
    
    frot = @(phi) [cosd(phi) sind(phi); -sind(phi) cosd(phi)];  % 2-D rotation matrix (not used)
    
    % Overlay the blade outlines, shifted by (1651, 302) px to the rotor centre in the image and lifted to z = 1.5
    % so they lie above the image plane
    %Plot the airfoils on top to highlight them
    plot3(geom.blade1.x + 1651, geom.blade1.y + 302, geom.blade1.z  + 1.5, 'color', colour.pastel_blue, 'LineWidth', 2);
    plot3(geom.blade2.x + 1651, geom.blade2.y + 302, geom.blade2.z  + 1.5, 'color', colour.pastel_blue, 'LineWidth', 2);
    plot3(geom.blade3.x + 1651, geom.blade3.y + 302, geom.blade3.z  + 1.5, 'color', colour.pastel_blue, 'LineWidth', 2);

    %% Plot the image
    imshow(cropped_img);
    
    %% Remove background
    % [rows, cols, channels] = size(cropped_img);
    % 
    % % Step 1: Define black mask (with tolerance for near-black)
    % tolerance = 0;  % You can increase this if edges are not clean
    % whiteMask = all(cropped_img >= (255 -tolerance), 3);
    % 
    % % Step 3: Create alpha channel: 0 (transparent) for black, 255 (opaque) elsewhere
    % alpha = uint8(~whiteMask) * 255;
    % set(hImg, 'AlphaData', alpha)
    
    %% Save the image as PDF
    exportgraphics(VAWT_footer, sprintf('%03i.pdf', frame(i)), 'BackgroundColor', 'none', 'ContentType', 'image', 'Resolution', 300);
    % exportgraphics(VAWT_footer, sprintf('test.png'), 'BackgroundColor', 'none', 'ContentType', 'image', 'Resolution', 300);
end