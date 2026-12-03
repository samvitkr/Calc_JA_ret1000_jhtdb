close all
clear
baseDir = '/data/geyink1/skumar67/Calc_JA_ret1000_jhtdb/data';

load(fullfile(baseDir,'bsplinedata.mat'))
nx=2048;
nz=1536;
Ny=256;
lx=8*pi;
lz=3*pi;
ret=1000;
xp=(lx*[0:nx-1]/nx-lx/2);
zp=(lz*[0:nz-1]/nz-lz/2);
yp=(yv(1:Ny)'+1);
itarget=nx/2+1;
ktarget=nz/2+1;
jcond=105;
jc=jcond;
%fvgp=sprintf('../data/lsevp_field_tot_j_%03d.mat',jcond)
%fvgn=sprintf('../data/lsevn_field_tot_j_%03d.mat',jcond)
fvgp=sprintf("conditionalp_jcond_%03d.mat",jcond);
fvgn=sprintf("../data/conditionaln_jcond_%03d.mat",jcond);
m=matfile(fvgp,'Writable',true);
mu=matfile(fvgn,'Writable',true);

fc = sprintf("../data/conditionalp_bottom_split_allvars_jcond_%03d.mat", jcond);
mc = matfile(fc, 'Writable', true);

[nzz, nxx, nyy]=size(m.lambda2);
wzz=(nzz-1)/2;
wxx=(nxx-1)/2;
xp=xp(itarget-wxx:itarget+wxx);
zp=zp(ktarget-wzz:ktarget+wzz);
% [X,Z]=meshgrid(xp,zp);
[Z,X]=meshgrid(zp,xp);
islice=wxx+1;
xp(islice)
ud=  squeeze(mc.u_pos(:,:,jcond))';
vd=  squeeze(mc.v_pos(:,:,jcond))';
wd=  squeeze(mc.w_pos(:,:,jcond))';
oxd= squeeze(mc.dwdy_pos(:,:,jcond)-mc.dvdz_pos(:,:,jcond))';
ozd= squeeze(mc.dvdx_pos(:,:,jcond)-mc.dudy_pos(:,:,jcond))';
oyd= squeeze(mc.dudz_pos(:,:,jcond)-mc.dwdx_pos(:,:,jcond))';
vozdc=squeeze(mc.voz_pos(:,:,jcond))';
woydc=squeeze(mc.woy_pos(:,:,jcond))';
vozd=vd.*ozd;
woyd=wd.*oyd;

figure
subplot(1,2,1)
pcolor(X,Z,woydc)
shading interp
 %clim([-0.4 0.4])
 colorbar
 xline(0)
 yline(0)
axis equal
xlim([-0.1 0.1])
ylim([-0.1 0.1])
% 
subplot(1,2,2)
pcolor(X,Z,woyd)
shading interp
%clim([-0.4 0.4])
colorbar
xline(0)
yline(0)
axis equal
% axis tight
xlim([-0.1 0.1])
ylim([-0.1 0.1])