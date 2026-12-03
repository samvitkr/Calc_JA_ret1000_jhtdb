close all
clear
jcond=047;
fvgp=sprintf('../../data/conditionalq4_jcond_%03d.mat',jcond)
m=matfile(fvgp);
figure
subplot(1,3,1)
pcolor(m.u(:,:,jcond))
shading flat
colorbar
subplot(1,3,2)
pcolor(m.up(:,:,jcond))
shading flat
colorbar
subplot(1,3,3)
pcolor(m.v(:,:,jcond))
shading flat
colorbar

figure
subplot(1,2,1)
hold
pcolor(m.dvdx(:,:,jcond)-m.dudy(:,:,jcond))
shading flat
colorbar

subplot(1,2,2)
pcolor(m.dvdx(:,:,jcond)-m.dudyp(:,:,jcond))

shading flat
colorbar