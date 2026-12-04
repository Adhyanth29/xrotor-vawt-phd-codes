% animation_script.m - assembles a looping animated GIF from a numbered sequence of PNG frames.
% Used for presentation material of the full-scale X-Rotor ALM wind-turbine array case
% 'Xrotor_P10_lowerP10_0D_4D_8D' (three X-Rotors inline at X = 0, 4D, 8D; upper and lower blade pitch +10 deg,
% see plot_rotor_power.m). Not linked to a publication (presentation material).
% Input : Xrotor_P10_lowerP10_0D_4D_8D/figures/vorticity_14.png ... vorticity_49.png (frames exported beforehand,
%         e.g. from ParaView; relative paths, run from the Adhyanth_cases folder).
% Output: Xrotor_P10_lowerP10_0D_4D_8D/figures/vorticity_P10.gif (infinite loop, 0.05 s per frame).
% To reuse: change the file names and the frame range of the loop below.
clear all
% The name of the GIF file you want to create
gifFileName = 'Xrotor_P10_lowerP10_0D_4D_8D/figures/vorticity_P10.gif';

% Your directory where the PNG files are stored
% Loop over the PNG frame numbers to include (14..49 = 36 frames); j is the GIF frame counter starting at 1.
for i = 14:49
    j = i-13;
    filename = sprintf('Xrotor_P10_lowerP10_0D_4D_8D/figures/vorticity_%d.png', i); % Change this to your actual directory path

    % Read the image
    [im, map] = imread(filename);  % im: RGB (or indexed) image array, map: colormap if the PNG is indexed (empty for truecolor)
    
    % Convert indexed image to truecolor if necessary
    if isempty(map)
        [A,map] = rgb2ind(im,256);  % quantise the truecolor image to a 256-colour indexed image (GIF format limit)
    else
        A = rgb2ind(im,map);
    end
    
    % Write to the GIF File
    if j == 1
        % For the first frame, use 'LoopCount',Inf to make the GIF loop
        imwrite(A, map, gifFileName, 'gif', 'LoopCount', Inf, 'DelayTime', 0.05);  % DelayTime = time between frames [s]
    else
        imwrite(A, map, gifFileName, 'gif', 'WriteMode', 'append', 'DelayTime', 0.05);
    end
end
