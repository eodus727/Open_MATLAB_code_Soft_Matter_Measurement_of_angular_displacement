clear;
close all;
clc;

%% File name and image parameter
% File path 
path = "filename.tif";

% imposed velocity 
uuu = 60; % um/s

info = imfinfo(path);
num_frames = numel(info);
w = info.Width;
h = info.Height;
conv = 0.11; % um/px at 100× magnification
nop = 1e+3; % number of divisions along the circle perimeter
dts = 0.01; % measurement time interval (e.g., 0.1 = 100 ms for test sample)
nof_cut = 3; % number of Fourier nodes

% Circle detection parameters
r_range = [1.5 5]; % um (min radius and max radius)
r_px = round(r_range/conv); % px

% Precalculated values
theta = linspace(0, 2*pi, nop); % divide the circle perimeter into nop segments
t = (0:num_frames-1) * dts; % s

% Define the moving average window size
moving_avg_window = 5;

%% Initialization 
% first particle (probe particle, fixed)
first_circle_centers = zeros(num_frames,2);
first_circle_radii = zeros(num_frames,1);
first_circle_azi = zeros(num_frames,1);

% moving particle
moving_circle_centers = zeros(num_frames,2);

%% Particle determination
% 1st and 2nd images = reference frames
ref_img1 = imread(path, 1);
[ref_centers1, ref_radii1] = imfindcircles(ref_img1, r_px, "EdgeThreshold",0.1);
ref_img2 = imread(path,2);
[ref_centers2, ref_radii2] = imfindcircles(ref_img2, r_px, "EdgeThreshold",0.1);

%% Visualization
imshow(ref_img1);
hold on;
viscircles(ref_centers1, ref_radii1, 'EdgeColor', 'r');
plot(ref_centers1(1, 1), ref_centers1(1, 2), 'r+', 'MarkerSize', 10, 'LineWidth', 2);
plot(ref_centers1(2, 1), ref_centers1(2, 2), 'g+', 'MarkerSize', 10, 'LineWidth', 2);
hold off;

distance_vec = zeros(2,2);
for ii = [1 2]
    for kk = [1 2]
        distance_vec(ii,kk) = pdist2(ref_centers1(ii,:), ref_centers2(kk,:));
    end
end
[~, ClosetRowindex] = min(distance_vec);
p1_index = ClosetRowindex(1,1);
p1_ref_center = ref_centers1(p1_index,:);

%% Find circle centers in all frames
for ii = 1:num_frames
    disp(['Processing frame: ', num2str(ii)])
    img = imread(path, ii);
    [centers, radii] = imfindcircles(img, r_px, "EdgeThreshold", 0.1);

    % Calculate the Euclidean distance for each circle
    % Identify which circle is the fixed particle
    dd1 = zeros(1, size(centers,1));
    for kk = 1:size(centers,1)
        dd1(kk) = norm(centers(kk,:) - p1_ref_center);
    end
    [~, closestRowIndex_1] = min(dd1);

    % Save the center and radius of the fixed particle
    first_circle_centers(ii,:) = centers(closestRowIndex_1,:);
    first_circle_radii(ii) = radii(closestRowIndex_1);
        
    % Identify the moving particle
    index = [1, 2];
    moving_particle_RowIndex = index(index ~= closestRowIndex_1);
    moving_circle_centers(ii,:) = centers(moving_particle_RowIndex,:); 

    % Orientation analysis using FFT
    h1 = 55;
    w1 = 55;
    raddi_pro1 = radii(closestRowIndex_1)-5;
    cir_x1 = centers(closestRowIndex_1,1) + raddi_pro1 * cos(theta);
    cir_y1 = centers(closestRowIndex_1,2) + raddi_pro1 * sin(theta);
    pos_x1 = round(cir_x1);
    pos_y1 = round(cir_y1);
    pos1 = sub2ind([h, w], pos_y1, pos_x1);
    intensity1 = double(img(pos1)); % Ensure intensity is in double format
    
    % Apply moving average filter to the intensity profile
    smoothed_intensity1 = movmean(intensity1, moving_avg_window);
    
    % Fourier analysis
    fft_intensity1 = fft(smoothed_intensity1, length(smoothed_intensity1));
    angles1 = angle(fft_intensity1) + pi/2;
    re_fft1 = real(ifft(fft_intensity1(1:nof_cut), length(smoothed_intensity1)));
    first_circle_azi(ii) = theta(find(re_fft1 == max(re_fft1)));
  
    % Plot results
    subplot(2, 2, 1)
    plot(theta, intensity1, [first_circle_azi(ii), first_circle_azi(ii)], [min(intensity1), max(intensity1)], theta, re_fft1, 'r-');
    xlabel('Azimuthal angle1 (rad)'); ylabel('Intensity (a.u.)');
    title('Finding azimuthal angle1');

    subplot(2, 2, 2)
    plot(ii * dts, 2*pi-first_circle_azi(ii), 'k.');
    xlabel('Time (s)'); ylabel('Angular displacement (rad)');
    title('Time vs Angular displacement p2 (probe)');
    hold on;
    drawnow;
end

% Orientation vector of the probe
first_circle_ort = [cos(first_circle_azi), sin(first_circle_azi)];
first_brightest_points = first_circle_centers + first_circle_radii .* first_circle_ort;
