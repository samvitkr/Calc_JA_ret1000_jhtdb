clear
close all
load('../../data/bsplinedata.mat')

nx=2048;
nz=1536;
Ny=256;
%Ny=175;
lx=8*pi;
lz=3*pi;
ret=1000;

xp=(lx*[0:nx-1]/nx);
yp=(yv(1:Ny)'+1);
time=5;
kslice = 100;
jend=175;

[X,Y]=meshgrid(xp,yp);
baseDir = "/vast/geyink1/skumar67/Ret_1000_data";
%%

% =========================================================================
% 1. Load Original Vorticity
% =========================================================================
fvel=sprintf("%s/vort_%03d.mat", baseDir, time);
m=matfile(fvel);
oz = single(m.omegaz(1:Ny,:,kslice));
ozm = abs(mean(oz,2));
ozp = oz - mean(oz,2);

% =========================================================================
% 2. Load 2D Gradients for Swirling Strength (x-y plane)
% =========================================================================
fprintf('Loading velocity gradients for slice...\n');
fgx = matfile(sprintf("%s/velgradx_%03d.mat", baseDir, time));
fgy = matfile(sprintf("%s/velgrady_%03d.mat", baseDir, time));

dudx = single(fgx.dudx(1:Ny, :, kslice));
dvdx = single(fgx.dvdx(1:Ny, :, kslice));

dudy = single(fgy.dudy(1:Ny, :, kslice));
dvdy = single(fgy.dvdy(1:Ny, :, kslice));

% Calculate mean profile and fluctuating dudy
dUdy_mean = mean(dudy, 2);
dudyp = dudy - dUdy_mean;

% =========================================================================
% 3. Calculate Swirling Strengths
% =========================================================================
fprintf('Calculating 2D Swirling Strengths...\n');
lci_total = calc_2d_swirling_strength(dudx, dudy, dvdx, dvdy);
lci_fluc  = calc_2d_swirling_strength(dudx, dudyp, dvdx, dvdy);
lci_total = abs(lci_total).*sign(oz);
lci_fluc = abs(lci_fluc).*sign(ozp);

save("../../data/slicey_inst_t5_k100.mat",'oz','ozp','ozm','lci_fluc','lci_total','xp','yp');
%%

% =========================================================================
% 4. Plotting (Vorticity with Swirling Strength Contours)
% =========================================================================
fprintf('Generating plots...\n');
figure('Position', [100, 100, 1000, 700]);

% --- Define Contour Levels ---
% Calculates 8 evenly spaced levels between 10% of max and the max.
% Starting slightly above 0 removes the "noise" contours from non-swirling regions.
max_lci_total = max(lci_total, [], 'all');
levels_total = linspace(0.01 * max_lci_total, max_lci_total, 2);

max_lci_fluc = max(abs(lci_fluc), [], 'all');
levels_flucp = linspace(0.01 * max_lci_fluc, max_lci_fluc, 2);
levels_flucn = -flip(levels_flucp); %linspace(0.01 * max_lci_fluc, max_lci_fluc, 2);

% =========================================================
% Plot 1: Total Swirling Strength over Vorticity
% =========================================================
%subplot(2,1,1);
% pcolor(X, Y, oz./ozm);
% shading flat; 
% hold on; axis equal;
% 
% % Overlay the contours
% contour(X, Y, lci_total, levels_total, 'k', 'LineWidth', 1.2);
% 
% xlim([0 2*pi]); ylim([0 0.5]);
% colorbar; colormap(gca, 'jet'); clim([-10 10]);
% title(sprintf('Total \\lambda_{ci} Contours over Normalized Vorticity (z-slice = %d)', kslice));
% hold off;

% =========================================================
% Plot 2: Fluctuating Swirling Strength over Vorticity
% =========================================================
%subplot(2,1,2);
pcolor(X, Y, oz./ozm);
shading interp; 
hold on; axis equal;

% Overlay the contours
contour(X, Y, lci_fluc, levels_flucp, '-.k', 'LineWidth', 1);
contour(X, Y, lci_fluc, levels_flucn, '-k', 'LineWidth', 1);


xlim([0 pi]); ylim([0 0.51]);
colorbar; colormap(gca, 'jet'); clim([-10 10]);
title(sprintf("Fluctuating \\lambda_{ci}' Contours over Normalized Vorticity (z-slice = %d)", kslice));
hold off;

% =========================================================================
% Vectorized 2D Swirling Strength Function
% =========================================================================
function lci = calc_2d_swirling_strength(dudx, dudy, dvdx, dvdy)
    % Trace (Tr) and Determinant (Det) of the 2x2 velocity gradient tensor
    Tr  = dudx + dvdy;
    Det = dudx .* dvdy - dudy .* dvdx;
    
    % Discriminant of the quadratic characteristic equation
    discriminant = Tr.^2 - 4 .* Det;
    
    % Initialize swirling strength array with zeros
    lci = zeros(size(Tr), 'single');
    
    % Imaginary eigenvalues only exist where the discriminant is strictly negative
    mask = discriminant < 0;
    
    % The imaginary part is sqrt(-discriminant) / 2
    if any(mask, 'all')
        lci(mask) = sqrt(-discriminant(mask)) ./ 2;
    end
end



