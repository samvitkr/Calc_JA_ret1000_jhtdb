

% Script to generate 3 sets of figures for Q2 conditional events
% Planes: y-z, x-y, x-z
% Fields: v, omega_z, v*omega_z, voz, w, omega_y, w*omega_y, woy

close all;
clear;
baseDir = '/data/geyink1/skumar67/Calc_JA_ret1000_jhtdb/data';
load(fullfile(baseDir,'bsplinedata.mat'))
%% 1. Grid and Window Parameters
Nx = 2048;
Ny = 512;
Nz = 1536;
Lx = 8*pi;
Lz = 3*pi;
dx = Lx/Nx;
dz = Lz/Nz;

% jcond=130;
% xbox=0.8;
% zbox=0.6;

% jcond=105;
% xbox=0.7;
% zbox=0.4;

jcond=71;
xbox=0.6;
zbox=0.3;

% jcond=54;
% xbox=0.5;
% zbox=0.25;

%jcond=47;
%xbox=0.5;
%zbox=0.2;

wini = round(xbox/dx);
wink = round(zbox/dz);
winiav = round(0.5*wini);
winkav = round(0.5*wink);

% Coordinate vectors for the local window
x_vec = (-winiav:winiav) * dx;
z_vec = (-winkav:winkav) * dz;
y_vec = yv(1:(Ny/2))+1;

% Center indices of the extracted window
ic = winiav + 1; % x-center
kc = winkav + 1; % z-center
jc = jcond;      % conditioning y-index
yj=1+yv(jcond);
%% 2. Load Data and Compute Derived Quantities
% Load Q2 data
file_q2 = sprintf('../../data/conditionalq4_wp_jcond_%03d.mat', jcond);
%file_q2 = sprintf('../../data/conditionalq2_w_neg_ref_jcond_%03d.mat', jcond);
q2 = load(file_q2);

% Compute vorticities and products for Q2
q2.omega_z = q2.dvdx - q2.dudy;
q2.omega_y = q2.dudz - q2.dwdx;

q2.v_omega_z = q2.v .* q2.omega_z;
q2.w_omega_y = q2.w .* q2.omega_y;

%% 3. Define Plotting Settings
fields = {'v', 'omega_z', 'v_omega_z', 'voz', 'w', 'omega_y', 'w_omega_y', 'woy'};
titles = {'$v $ ', '$\omega_z$', '$\langle v \rangle \langle \omega_z \rangle $', '$\langle v \omega_z$', ...
    '$w$', '$\omega_y$', '$\langle w \rangle  \langle \omega_y \rangle$', '$ \langle w \omega_y\rangle$'};

%% 4. Generate Figure Sets for Q2

% Set 1: y-z plane (x = ic)
plot_yz_plane(jcond,q2, fields, titles, ic, z_vec, y_vec, 'Q2 Events - y-z plane ($x = x_c$)');

% Set 2: x-y plane (z = kc)
plot_xy_plane(jcond,q2, fields, titles, kc, x_vec, y_vec, 'Q2 Events - x-y plane ($z = z_c$)');

% Set 3: x-z plane (y = jc)
plot_xz_plane(q2, fields, titles, jc, x_vec, z_vec, sprintf('Q2 Events - x-z plane ($y = %d$)', jcond));

%% Helper Plotting Functions

function plot_yz_plane(jcond,data, fields, titles, ic, z_vec, y_vec, fig_title)
    figure('Name', fig_title, 'Position', [100, 100, 1600, 800]);
    sgtitle(fig_title, 'Interpreter', 'latex', 'FontSize', 16);

    % Pre-extract slices to compute shared color limits
    slices = cell(1, length(fields));
    for i = 1:length(fields)
        % data is (z, x, y). Fixing x = ic leaves (z, y)
        slices{i} = squeeze(data.(fields{i})(:, ic, :));
    end

    % Compute symmetric shared limits for v_omega_z (3) & voz (4)
    extrema_v_oz = max(abs(slices{3}(:)));
    extrema_voz  = max(abs(slices{4}(:)));
    c_v_oz = min(extrema_v_oz, extrema_voz);
    if c_v_oz == 0, c_v_oz = 1e-6; end

    % Compute symmetric shared limits for w_omega_y (7) & woy (8)
    extrema_w_oy = max(abs(slices{7}(:)));
    extrema_woy  = max(abs(slices{8}(:)));
    c_w_oy = min(extrema_w_oy, extrema_woy);
    if c_w_oy == 0, c_w_oy = 1e-6; end

    for i = 1:length(fields)
        subplot(2, 4, i);
        % transpose slice so z is on the x-axis and y is on the y-axis
        contourf(z_vec, y_vec, slices{i}', 40, 'LineStyle', 'none');
        colorbar;

        % Apply shared, symmetric color limits
        if i == 3 || i == 4
            clim([-c_v_oz, c_v_oz]);
        elseif i == 7 || i == 8
            clim([-c_w_oy, c_w_oy]);
        end

        title(titles{i}, 'Interpreter', 'latex', 'FontSize', 14);
        xlabel('$z$', 'Interpreter', 'latex');
        ylabel('$y$', 'Interpreter', 'latex');
        axis equal
                ylim([0 2*y_vec(jcond)])

    end
    colormap jet
end

function plot_xy_plane(jcond,data, fields, titles, kc, x_vec, y_vec, fig_title)
    figure('Name', fig_title, 'Position', [150, 150, 1600, 800]);
    sgtitle(fig_title, 'Interpreter', 'latex', 'FontSize', 16);

    % Pre-extract slices to compute shared color limits
    slices = cell(1, length(fields));
    for i = 1:length(fields)
        % data is (z, x, y). Fixing z = kc leaves (x, y)
        slices{i} = squeeze(data.(fields{i})(kc, :, :));
    end

    % Compute symmetric shared limits for v_omega_z (3) & voz (4)
    extrema_v_oz = max(abs(slices{3}(:)));
    extrema_voz  = max(abs(slices{4}(:)));
    c_v_oz = min(extrema_v_oz, extrema_voz);
    if c_v_oz == 0, c_v_oz = 1e-6; end

    % Compute symmetric shared limits for w_omega_y (7) & woy (8)
    extrema_w_oy = max(abs(slices{7}(:)));
    extrema_woy  = max(abs(slices{8}(:)));
    c_w_oy = min(extrema_w_oy, extrema_woy);
    if c_w_oy == 0, c_w_oy = 1e-6; end

    for i = 1:length(fields)
        subplot(2, 4, i);
        % transpose slice so x is on the x-axis and y is on the y-axis
        contourf(x_vec, y_vec, slices{i}', 40, 'LineStyle', 'none');
        colorbar;

        % Apply shared, symmetric color limits
        if i == 3 || i == 4
            clim([-c_v_oz, c_v_oz]);
        elseif i == 7 || i == 8
            clim([-c_w_oy, c_w_oy]);
        end

        title(titles{i}, 'Interpreter', 'latex', 'FontSize', 14);
        xlabel('$x$', 'Interpreter', 'latex');
        ylabel('$y$', 'Interpreter', 'latex');
        axis equal
        ylim([0 2*y_vec(jcond)])
    end
    colormap jet
end

function plot_xz_plane(data, fields, titles, jc, x_vec, z_vec, fig_title)
    figure('Name', fig_title, 'Position', [200, 200, 1600, 800]);
    sgtitle(fig_title, 'Interpreter', 'latex', 'FontSize', 16);

    % Pre-extract slices to compute shared color limits
    slices = cell(1, length(fields));
    for i = 1:length(fields)
        % data is (z, x, y). Fixing y = jc leaves (z, x)
        slices{i} = squeeze(data.(fields{i})(:, :, jc));
    end

    % Compute symmetric shared limits for v_omega_z (3) & voz (4)
    extrema_v_oz = max(abs(slices{3}(:)));
    extrema_voz  = max(abs(slices{4}(:)));
    c_v_oz = min(extrema_v_oz, extrema_voz);
    if c_v_oz == 0, c_v_oz = 1e-6; end

    % Compute symmetric shared limits for w_omega_y (7) & woy (8)
    extrema_w_oy = max(abs(slices{7}(:)));
    extrema_woy  = max(abs(slices{8}(:)));
    c_w_oy = min(extrema_w_oy, extrema_woy);
    if c_w_oy == 0, c_w_oy = 1e-6; end

    for i = 1:length(fields)
        subplot(2, 4, i);
        % No transpose needed: x is dim 2, z is dim 1 -> maps perfectly to (x_vec, z_vec)
        contourf(x_vec, z_vec, slices{i}, 40, 'LineStyle', 'none');
        colorbar;

        % Apply shared, symmetric color limits
        if i == 3 || i == 4
            clim([-c_v_oz, c_v_oz]);
        elseif i == 7 || i == 8
            clim([-c_w_oy, c_w_oy]);
        end

        title(titles{i}, 'Interpreter', 'latex', 'FontSize', 14);
        xlabel('$x$', 'Interpreter', 'latex');
        ylabel('$z$', 'Interpreter', 'latex');
        axis equal
    end
    colormap jet
end
