clear
close all
baseDir = '/data/geyink1/skumar67/Calc_JA_ret1000_jhtdb/data';

ut = 0.0499;
dnu=1.006e-3;
jc=[47 54 71 105 130]
sk = jc.*0;

lt={'-','-.','--',':','-'}
pdfozp=[];
figure
hold on
for i=1:5
    jcond=jc(i);
    mn=sprintf("pdfoz_j_%03d.mat",jcond)
    m=matfile(fullfile(baseDir,mn));
    db = m.binCenters(1,5)-m.binCenters(1,4)

    sk(i)=m.sk;
ex= (sum(m.binCenters.*m.pdfoz).*db);
% bc=m.edges(1,1:endex= (sum(m.binCenters.*m.pdfoz).*db)./m.dUdy
% dbc=bc(2)-bc(1);
% pdfoz=m.pdfoz;
% pdfozn(i)=sum(pdfoz(bc<-0.025))*dbc
% pdfozp(i)=sum(pdfoz(bc>0.006))*dbc
% plot(bc,m.pdfoz,'LineStyle',lt(i),'LineWidth',2)
%figure
plot(m.binCenters./abs(ex) +1,m.pdfoz,'.','MarkerSize',1)
% set(gca,'Yscale','log')

ylabel('pdf')
xlabel('\omega_z/\Omega_z')
xline(1)
xline(-1)
xline(0)
end
%plot(-m.binCenters./m.dUdy,m.pdfoz,'.')
 hold off
 %set(gca,'Yscale','log')
% xline(0)
% legend('y_c^+=39','y_c^+=53','y_c^+=93','y_c^+=197','y_c^+=297','Location','northeast')
% legend boxoff
% ylabel('pdf(\omega_z)')
% xlabel('\omega_z')
% ycp=[39,53,93,197,297]
% %ylim([0.003 1])
% 
% subplot(1,2,2)
% plot(ycp,100*pdfozp,'-o','LineWidth',2)
% ylabel('% retrograde \omega_z')
% xlabel('y_c^+')