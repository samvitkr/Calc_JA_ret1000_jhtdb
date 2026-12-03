close all
clear

x1 = 100;
y1 = 100;
width = 1200;  % Increased width for 4 tiles
height = 800;  % Increased height for 4 tiles
ut = 0.0499;
dnu = 1.0006e-3;

baseDir = '/data/geyink1/skumar67/Calc_JA_ret1000_jhtdb/data';
load(fullfile(baseDir,'bsplinedata.mat'))

nx = 2048;
nz = 1536;
Ny = 256;
lx = 8*pi;
lz = 3*pi;
ret = 1000;

xp = ret*(lx*[0:nx-1]/nx - lx/2);
zp = ret*(lz*[0:nz-1]/nz - lz/2);
yp = ret*(yv(1:Ny)'+1);
itarget = nx/2 + 1;
ktarget = nz/2 + 1;

jcset = [47 54 71 105 130];
events = {'q2', 'q4'};
w_conds = {'wp', 'wn'};

xl1 = -150; xl2 = 150;
yl1 = -150; yl2 = 150;
zl1 = 10;   zl2 = 300;
cl1 = 1;

for jj = 1:length(jcset)
    jcond = jcset(jj);
    yc = yv(jcond) + 1;
    ycp = yp(jcond);
    
    l1 = -ut^2 / yc^2;
    val = 8 * l1;
    
    f = figure('OuterPosition', [x1, y1, width, height], 'Name', sprintf('Vortex Lines jcond=%03d', jcond));
    t = tiledlayout(2, 2);
    t.TileSpacing = "tight";
    t.Padding = "tight";
    
    for e = 1:length(events)
        for w = 1:length(w_conds)
            ev = events{e};
            w_cond = w_conds{w};
            
            % Load Conditional File
            file_path = fullfile(baseDir, sprintf("conditional%s_%s_jcond_%03d.mat", ev, w_cond, jcond));
            if ~isfile(file_path)
                nexttile;
                title(sprintf('%s %s (File Not Found)', upper(ev), upper(w_cond)));
                continue;
            end
            m = matfile(file_path);
            
            % Setup Local Grid
            [nzz, nxx, nyy] = size(m.lambda2);
            wzz = (nzz-1)/2;
            wxx = (nxx-1)/2;
            
            xpt = xp(itarget-wxx : itarget+wxx);
            zpt = zp(ktarget-wzz : ktarget+wzz);
            
            [X, Z, Y] = meshgrid(xpt, zpt, yp);
            x = permute(X, [2 1 3]);
            z = permute(Z, [2 1 3]);
            y = permute(Y, [2 1 3]);
            
            % Calculate TOTAL Vorticity Components (Using total dudy, not fluctuating)
            ox = permute(m.dwdy - m.dvdz, [2 1 3]);
            oy = permute(m.dudz - m.dwdx, [2 1 3]);
            oz = permute(m.dvdx - m.dudy, [2 1 3]);
            ld = permute(m.lambda2, [2 1 3]);
            
            % Define conditioning point (exact center)
            [startZ, startX, startY] = meshgrid(0, 0, ycp);
            
            % Generate forward and backward streamlines
            vertsf = stream3(z, x, y, oz, ox, oy, startZ, startX, startY);
            vertsb = stream3(z, x, y, -oz, -ox, -oy, startZ, startX, startY);
            
            nexttile;
            hold on;
            
            % Plot Forward Line
            for k = 1:length(vertsf)
                thisStream = vertsf{k};
                if isempty(thisStream), continue; end
                xs = thisStream(:,1); ys = thisStream(:,2); zs = thisStream(:,3);
                ws = interp3(z, x, y, oz, xs, ys, zs); % Color by omega_z
                surface([xs xs], [ys ys], [zs zs], [ws ws], ...
                    'FaceColor', 'none', 'EdgeColor', 'interp', 'LineWidth', 2);
            end
            
            % Plot Backward Line
            for k = 1:length(vertsb)
                thisStream = vertsb{k};
                if isempty(thisStream), continue; end
                xs = thisStream(:,1); ys = thisStream(:,2); zs = thisStream(:,3);
                ws = interp3(z, x, y, oz, xs, ys, zs); % Color by omega_z
                surface([xs xs], [ys ys], [zs zs], [ws ws], ...
                    'FaceColor', 'none', 'EdgeColor', 'interp', 'LineWidth', 2);
            end
            
            % % Isosurface Plotting
            % isosurf = isosurface(z, x, y, ld, val);
            % if ~isempty(isosurf.vertices)
            %     interpColors = interp3(z, x, y, oz./(ut./dnu), ...
            %         isosurf.vertices(:, 1), isosurf.vertices(:, 2), isosurf.vertices(:, 3));
            %     p = patch(isosurf);
            %     p.FaceColor = 'interp';
            %     p.EdgeColor = 'none';
            %     p.FaceVertexCData = interpColors;
            %     p.FaceAlpha = 0.5; % Lowered slightly so lines are visible inside
            %     p.FaceLighting = "gouraud";
            %     p.SpecularStrength = 0.2;
            %     p.AmbientStrength = 0.6;
            % end
            
            % Conditioning Point Marker
            scatter3(0, 0, ycp, 50, 'green', 'filled');
            hold off;
            
            % Formatting
            colormap jet
            axis equal
            view(45, 45)
            zlim([zl1 zl2])
            xlim([xl1 xl2])
            ylim([yl1 yl2])
            clim([-cl1 cl1])
            
            xlabel('z^+')
            ylabel('x^+')
            zlabel('y^+')
            title(sprintf('%s %s', upper(ev), upper(w_cond)))
        end
    end
    
    % Add unified colorbar for the figure
    cb = colorbar;
    cb.Layout.Tile = 'east';
    ylabel(cb, "\omega_z");
    
    % Save Figure
    fn = sprintf("vortline_4tiles_jcond_%03d.fig", jcond);
    saveas(f, fn);
    fprintf('Saved figure for jcond = %d\n', jcond);
end





