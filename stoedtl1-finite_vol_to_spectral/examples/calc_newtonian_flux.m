% © 2022 Simon Toedtli <s.toedtli@jhu.edu>, all rights reserved
clear;  clc;  close all;
sourceFolder='../';
% automatically add code modules to matlab path
functionCallStack = dbstack;
[scriptFolder, ~, ~] = fileparts(which(functionCallStack(1).file));
[sourceFolder, ~, ~] = fileparts(scriptFolder);
addpath(fullfile(sourceFolder, 'data_readers'), fullfile(sourceFolder, 'utilities'));

% user input: specify run parameters. This assumes your data is stored in a directory with full path dataFolder/runName
runName = 'canonical_4pi_2pi_5';

%fileNr = 77000;
fstart=40000;
fend=40000;
fskip=1000;
ngx = 513;  % ng{i}: grid size of restart files in coordinate i, including periodic points in x, z.
ngy = 321;  %        ghost points do not have to be included here, they are accounted for in the data reading routines
ngz = 385;
nCheb = 220;  % number of Chebyshev collocation points in y (has to be determined a priori)
Lz = 2.0 * pi;
re=4667;
%dataFolder = fullfile(getenv('HOME'), 'research_data');

% read grid and generate operators
%runFolder = fullfile(dataFolder, runName);
%runFolder='C:\Users\samvi\Dropbox\SimonsProject\Finite_Vol_data\Visco_data_sample';

%runFolder='/home/skumar67/data-geyink1/skumar67/FV_newtonian';
runFolder='/home/skumar67/data-geyink1/skumar67/FV_data_newtonian_channel';

[xGridPointsDns, yGridPointsDns, ~, ~] = read_grid(runFolder, ngx, ngy);
deltaX = xGridPointsDns(2) - xGridPointsDns(1);
deltaZ = Lz / (ngz - 1);
zGridPointsDns = 0 : deltaZ : Lz;
[yCheb, ~] = chebdif(nCheb, 1);
interpY = InterpolationOperatorY(yGridPointsDns, yCheb);
ft = SpatialFourierTransform();

for fileNr=fstart:fskip:fend
fileNr
% read DNS data: cartesian components in phyiscal domain, represented on staggered grid
fileNrString = num2str(fileNr, '%07d');
[u, v, w] = read_velocity(runFolder, fileNrString, ngx, ngy, ngz);  % these arrays still contain ghost points
[u, v, w] = remove_velocity_ghost_points(u, v, w);

% collocate data spectrally in x, z
[uFourier, kx, kz] = ft.transform_to_fourier(u, deltaX, deltaZ);
vFourier = ft.transform_to_fourier(v);  % no need to pass sampling rat  e, wavenumber object is needed only once
wFourier = ft.transform_to_fourier(w);
uFourier = interpolate_fourier_in_z(uFourier, kz, -0.5*deltaZ);
vFourier = interpolate_fourier_in_x(vFourier, kx, -0.5*deltaX);
vFourier = interpolate_fourier_in_z(vFourier, kz, -0.5*deltaZ);
wFourier = interpolate_fourier_in_x(wFourier, kx, -0.5*deltaX);
%up=ft.transform_to_physical(uFourier);
% collocate on Chebyshev grid in y using spline interpolation
uFourier = interpY.interpolate_u_to_chebyshev_grid(uFourier);
vFourier = interpY.interpolate_v_to_chebyshev_grid(vFourier);
wFourier = interpY.interpolate_w_to_chebyshev_grid(wFourier);



dx = FirstDerivativeXFourier(kx.get_radial_frequency_vector());
dz = FirstDerivativeZFourier(kz.get_radial_frequency_vector());
dy = FirstDerivativeYChebyshev(nCheb);




% the velocity fields were divergence-free w.r.t. the finite volume numerics, but not necessarily w.r.t the spectral
% numerics. We therefore project onto a divergence free subspace (note: the projected fields satisfy no-through at the
% wall, but they may have non-zero slip).
[uFourier, vFourier, wFourier] = make_field_divergence_free(uFourier, vFourier, wFourier, kx, kz, nCheb);

dudx=ft.transform_to_physical(dx.compute_derivative(uFourier));
dvdx=ft.transform_to_physical(dx.compute_derivative(vFourier));
dwdx=ft.transform_to_physical(dx.compute_derivative(wFourier));
dudy=ft.transform_to_physical(dy.compute_derivative(uFourier));
dvdy=ft.transform_to_physical(dy.compute_derivative(vFourier));
dwdy=ft.transform_to_physical(dy.compute_derivative(wFourier));
dudz=ft.transform_to_physical(dz.compute_derivative(uFourier));
dvdz=ft.transform_to_physical(dz.compute_derivative(vFourier));
dwdz=ft.transform_to_physical(dz.compute_derivative(wFourier));

omegaXFourier = dy.compute_derivative(wFourier) - dz.compute_derivative(vFourier);
omegaYFourier = dz.compute_derivative(uFourier) - dx.compute_derivative(wFourier);
omegaZFourier = dx.compute_derivative(vFourier) - dy.compute_derivative(uFourier);
omegaX = ft.transform_to_physical(omegaXFourier);
omegaY = ft.transform_to_physical(omegaYFourier);
omegaZ = ft.transform_to_physical(omegaZFourier);

viscF= 	dx.compute_derivative( dx.compute_derivative(uFourier))+...
	dy.compute_derivative( dy.compute_derivative(uFourier))+...
	dz.compute_derivative( dz.compute_derivative(uFourier));
visc=ft.transform_to_physical(viscF)./re;

ufield=ft.transform_to_physical(uFourier);
vfield=ft.transform_to_physical(vFourier);
wfield=ft.transform_to_physical(wFourier);

voz=vfield.*omegaZ;
woy=wfield.*omegaY;

vozFourier=vFourier.*conj(omegaZFourier);
woyFourier=wFourier.*conj(omegaYFourier);

%%
%dy = FirstDerivativeYChebyshev(nCheb);
%dyuFourier=dy.compute_derivative(uFourier);
%dupdy=ft.transform_to_physical(dyuFourier);

%m=matfile('velfield_test.mat','Writable',true)
%m.ufield=ft.transform_to_physical(uFourier);
%m.vfield=ft.transform_to_physical(vFourier);
%m.wfield=ft.transform_to_physical(wFourier);




%fm=sprintf("/home/skumar67/data-geyink1/skumar67/FV_newtonian/velfields_%07d.mat",fileNr)
%fm=sprintf("/home/skumar67/data-geyink1/skumar67/FV_visco/velfields_%07d.mat",fileNr)
%fm=sprintf("/home/skumar67/data-geyink1/skumar67/FV_data_newtonian_channel/velfields_%07d.mat",fileNr)
%fnm=sprintf("velfields_%07d.mat",fileNr);
%fm=fullfile(runFolder,fnm)
%m=matfile(fm,'Writable',true)
%m.uf=u;
%m.vf=v;
%m.wf=w;
%m.uFourier=uFourier;
%m.vFourier=vFourier;
%m.wFourier=wFourier;
%m.ufield=ft.transform_to_physical(uFourier);
%m.vfield=ft.transform_to_physical(vFourier);
%m.wfield=ft.transform_to_physical(wFourier);
%
%
%
%%fmo=sprintf("/home/skumar67/data-geyink1/skumar67/FV_data_newtonian_channel/vortfields_%07d.mat",fileNr)
%%fmo=sprintf("/home/skumar67/data-geyink1/skumar67/FV_visco/vortfields_%07d.mat",fileNr)
%fno=sprintf("vortfields_%07d.mat",fileNr);
%fmo=fullfile(runFolder,fno)
%mo=matfile(fmo,'Writable',true)
%mo.omegaXFourier=omegaXFourier;
%mo.omegaYFourier=omegaYFourier;
%mo.omegaZFourier=omegaXFourier;
%mo.omegaX=omegaX;
%mo.omegaY=omegaY;
%mo.omegaZ=omegaZ;
%
%
%%fmt=sprintf("/home/skumar67/data-geyink1/skumar67/FV_data_newtonian_channel/transferfields_%07d.mat",fileNr)
%%fmt=sprintf("/home/skumar67/data-geyink1/skumar67/FV_visco/transferfields_%07d.mat",fileNr)
%%fnt=sprintf("transferfields_%07d.mat",fileNr)
%%fmt=fullfile(runFolder,fnt)
%%mt=matfile(fmt,'Writable',true)
%%mt.voz=voz;
%%mt.woy=woy;
%%mt.visc=visc;
%%mt.vozF=vozFourier;
%%mt.woyF=woyFourier

fng=sprintf("velgrad_%07d.mat",fileNr)
fmg=fullfile(runFolder,fng)
mg=matfile(fmg,'Writable',true)
mg.dudx=dudx;
mg.dvdx=dvdx;
mg.dwdx=dwdx;
mg.dudy=dudy;
mg.dvdy=dvdy;
mg.dwdy=dwdy;
mg.dudz=dudz;
mg.dvdz=dvdz;
mg.dwdz=dwdz;


end




%fmy="/home/skumar67/data-geyink1/skumar67/FV_data_newtonian_channel/ygrid.mat";
%fmy="/home/skumar67/data-geyink1/skumar67/FV_visco/ygrid.mat";
%fny='ygrid.mat';
%fmy=fullfile(runFolder,fny)
%my=matfile(fmy,'Writable',true)
%my.yCheb=yCheb;
%my.yGridPointsDns=yGridPointsDns;

