clear 
%close all
x1=100;
y1=100;
width=720;
height=350;
ut=0.0499;
dnu=1.0006e-3;
load('../../data/bsplinedata.mat')
load('../../data/mean_profiles.mat','dUdy');
dUdy = reshape(dUdy,[1 ,length(dUdy)]);
nx=2048;
nz=1536;
Ny=256;
lx=8*pi;
lz=3*pi;
ret=1000;
xp=ret*(lx*[0:nx-1]/nx-lx/2);
zp=ret*(lz*[0:nz-1]/nz-lz/2);
yp=ret*(yv(1:Ny)'+1);
itarget=nx/2+1;
ktarget=nz/2+1;
jcond=105;
yc=yv(jcond)+1;
ycp=yp(jcond);
%fvgp=sprintf("../../data/conditionalq2_jcond_%03d.mat",jcond);
%fvgn=sprintf("../../data/conditionalq4_jcond_%03d.mat",jcond);

fvgp=sprintf("../../data/conditionalp_jcond_%03d.mat",jcond);
fvgn=sprintf("../../data/conditionaln_jcond_%03d.mat",jcond);

m1=matfile(fvgp,'Writable',true);
m2=matfile(fvgn,'Writable',true);
m=m2;


[nzz, nxx, nyy]=size(m.lambda2);
wzz=(nzz-1)/2;
wxx=(nxx-1)/2;

xp=xp(itarget-wxx:itarget+wxx);
zp=zp(ktarget-wzz:ktarget+wzz);
[X,Y]=meshgrid(xp,yp);
lci = zeros(nxx,nyy);
lcip =zeros(nxx,nyy);

dudx  = squeeze(m.dudx(wzz,:,:));
dvdx  = squeeze(m.dvdx(wzz,:,:));
dudy  = squeeze(m.dudy(wzz,:,:));
dudyp=dudy-dUdy;
%dudyp = squeeze(m.dudy(wzz,:,:));
dvdy = squeeze(m.dvdy(wzz,:,:));
oz = dvdx-dudy;
ozp = dvdx-dudyp;
for i =1:nxx
	    for j=1:nyy
	    dd(1,1)=dudx(i,j);
	    dd(1,2)=dudyp(i,j);
	    dd(2,1)=dvdx(i,j);
	    dd(2,2)=dvdy(i,j);
	    l=max(abs(imag(eig(dd))));
	    lcip(i,j)=l;

        dd(1,1)=dudx(i,j);
	    dd(1,2)=dudy(i,j);
	    dd(2,1)=dvdx(i,j);
	    dd(2,2)=dvdy(i,j);
	    l=max(abs(imag(eig(dd))));
	    lci(i,j)=l;
	    end
	end
lcip = lcip.*sign(ozp);
lci = lci.*sign(oz);
X=X';
Y=Y';

%%
figure
pcolor(X,Y,lcip)
shading flat
ylim([100 300])
colorbar
clim([-1 1])
 colormap jet
