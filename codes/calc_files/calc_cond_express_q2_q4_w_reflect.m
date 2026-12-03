
close all
clear

Nx=2048;
Ny=512;
Nz=1536;

Lx=8*pi;
Lz=3*pi;

%jcond=71;
%xbox=0.6;
%zbox=0.3;

jcond=105;
xbox=0.7;
zbox=0.4;


%jcond=130;
%xbox=0.8;
%zbox=0.6;

%jcond=105;
%xbox=0.7;
%zbox=0.4;

jcond=71;
xbox=0.6;
zbox=0.3;

% jcond=54;
% xbox=0.5;
% zbox=0.25;

%jcond=47;
%xbox=0.5;
%zbox=0.2;

jc=Ny-jcond+1;
dx=Lx/Nx;
dz=Lz/Nz;
nf=1;

tstart=1;
tend=10;
tstep=1;
nf=(tend-tstart)/tstep+1;

Kcoord = 1:Nz;
Icoord = 1:Nx;

itarget=Nx/2+1;
ktarget=Nz/2+1;
wini=round(xbox/dx);
wink=round(zbox/dz);
winiav=round(0.5*wini);
winkav=round(0.5*wink);
nzav=2*winkav+1;
nxav=2*winiav+1;

vmul=2;
load('../../data/JHTDB_RET1000.mat')
uvav=abs((JHTDB_RET1000(:,3))./JHTDB_RET1000(end,2)^2);
vthreshold=vmul*uvav(jcond);
clear JHTDB_RET1000  

%% Initialize Q2 Variables
event_location_q2=[];
counter_q2=0;

un_q2=single(zeros(nzav,nxav,Ny/2));
vn_q2=single(zeros(nzav,nxav,Ny/2));
wn_q2=single(zeros(nzav,nxav,Ny/2));
dudxn_q2=single(zeros(nzav,nxav,Ny/2));
dvdxn_q2=single(zeros(nzav,nxav,Ny/2));
dwdxn_q2=single(zeros(nzav,nxav,Ny/2));
dudyn_q2=single(zeros(nzav,nxav,Ny/2));
dvdyn_q2=single(zeros(nzav,nxav,Ny/2));
dwdyn_q2=single(zeros(nzav,nxav,Ny/2));
dudzn_q2=single(zeros(nzav,nxav,Ny/2));
dvdzn_q2=single(zeros(nzav,nxav,Ny/2));
dwdzn_q2=single(zeros(nzav,nxav,Ny/2));
vozn_q2=single(zeros(nzav,nxav,Ny/2));
woyn_q2=single(zeros(nzav,nxav,Ny/2));

%% Initialize Q4 Variables
event_location_q4=[];
counter_q4=0;

un_q4=single(zeros(nzav,nxav,Ny/2));
vn_q4=single(zeros(nzav,nxav,Ny/2));
wn_q4=single(zeros(nzav,nxav,Ny/2));
dudxn_q4=single(zeros(nzav,nxav,Ny/2));
dvdxn_q4=single(zeros(nzav,nxav,Ny/2));
dwdxn_q4=single(zeros(nzav,nxav,Ny/2));
dudyn_q4=single(zeros(nzav,nxav,Ny/2));
dvdyn_q4=single(zeros(nzav,nxav,Ny/2));
dwdyn_q4=single(zeros(nzav,nxav,Ny/2));
dudzn_q4=single(zeros(nzav,nxav,Ny/2));
dvdzn_q4=single(zeros(nzav,nxav,Ny/2));
dwdzn_q4=single(zeros(nzav,nxav,Ny/2));
vozn_q4=single(zeros(nzav,nxav,Ny/2));
woyn_q4=single(zeros(nzav,nxav,Ny/2));

s=[Nz Nx];

tic
for time=tstart:tstep:tend
    time

    if time == 3 || time == 4
        fprintf('Skipping corrupted time step %d...\n', time);
        continue;
    end

    %% Load and Process Base Velocity Fields (Once per timestep)
    fvel=sprintf("/vast/geyink1/skumar67/Ret_1000_data/velfieldpar_%02d.mat",time);
    m=matfile(fvel);
    
    vb=permute(single(m.vfield(jcond,:,:)),[3 2 1]);
    vt=permute(single(m.vfield(jc,:,:))   ,[3 2 1]);
    vt=-flip(vt,1);

    ufieldb= single(        permute(m.ufield(1:Ny/2,:,:)    ,[3 2 1]));
    ufieldt= single(    flip(   permute(m.ufield(Ny/2+1:end,:,:),[3 2 1]),3));
    ufieldt= flip(ufieldt,1);           

    vfieldb= single(        permute(m.vfield(1:Ny/2,:,:)    ,[3 2 1]));
    vfieldt= single(    flip(   permute(m.vfield(Ny/2+1:end,:,:),[3 2 1]),3));
    vfieldt= -flip(vfieldt,1);

    wfieldb=single(     permute(m.wfield(1:Ny/2,:,:)    ,[3 2 1]));
    wfieldt=single( flip(   permute(m.wfield(Ny/2+1:end,:,:),[3 2 1]),3));
    wfieldt= -flip(wfieldt,1);

    wflag = wfieldb(:,:,jcond);
    wflagt= wfieldt(:,:,jcond);

    clear m

    upb = ufieldb(:,:,jcond)-mean(ufieldb(:,:,jcond),'all');
    upt = flip(ufieldt(:,:,jcond)-mean(ufieldt(:,:,jcond),'all'),1);
    upt = flip(upt,1);

    %% Define Q2 (Ejection) and Q4 (Sweep) Conditions
    % Q2: v > 0, uv < -threshold
    uvb_q2 = upb.*vb.*(vb>0);
    uvt_q2 = upt.*vt.*(vt>0);
    vj_q2 = uvb_q2.*(uvb_q2<-vthreshold);
    vjt_q2= uvt_q2.*(uvt_q2<-vthreshold);

    % Q4: v < 0, uv < -threshold
    uvb_q4 = upb.*vb.*(vb<0);
    uvt_q4 = upt.*vt.*(vt<0);
    vj_q4 = uvb_q4.*(uvb_q4<-vthreshold);
    vjt_q4= uvt_q4.*(uvt_q4<-vthreshold);

    %% Load and Process Gradients (Once per timestep)
    fvelgx=sprintf("/vast/geyink1/skumar67/Ret_1000_data/velgradx_%03d.mat",time);
    mgx=matfile(fvelgx);
    dudxb=single(             permute(mgx.dudx(1:Ny/2,:,:)    ,[3 2 1]));
    dudxt=single(     flip(   permute(mgx.dudx(Ny/2+1:end,:,:),[3 2 1]),3));
    dvdxb=single(             permute(mgx.dvdx(1:Ny/2,:,:)    ,[3 2 1]));
    dvdxt=single(     flip(   permute(mgx.dvdx(Ny/2+1:end,:,:),[3 2 1]),3));
    dwdxb=single(             permute(mgx.dwdx(1:Ny/2,:,:)    ,[3 2 1]));
    dwdxt=single(     flip(   permute(mgx.dwdx(Ny/2+1:end,:,:),[3 2 1]),3));
    dudxt =  flip(dudxt,1);
    dvdxt = -flip(dvdxt,1);
    dwdxt = -flip(dwdxt,1);
    clear mgx

    fvelgy=sprintf("/vast/geyink1/skumar67/Ret_1000_data/velgrady_%03d.mat",time);
    mgy=matfile(fvelgy);
    dudyb=single(             permute(mgy.dudy(1:Ny/2,:,:)    ,[3 2 1]));
    dudyt=single(     flip(   permute(mgy.dudy(Ny/2+1:end,:,:),[3 2 1]),3));
    dvdyb=single(             permute(mgy.dvdy(1:Ny/2,:,:)    ,[3 2 1]));
    dvdyt=single(     flip(   permute(mgy.dvdy(Ny/2+1:end,:,:),[3 2 1]),3));
    dwdyb=single(             permute(mgy.dwdy(1:Ny/2,:,:)    ,[3 2 1]));
    dwdyt=single(     flip(   permute(mgy.dwdy(Ny/2+1:end,:,:),[3 2 1]),3));
    dudyt = -flip(dudyt,1);
    dvdyt =  flip(dvdyt,1);
    dwdyt =  flip(dwdyt,1);
    clear mgy

    fvelgz=sprintf("/vast/geyink1/skumar67/Ret_1000_data/velgradz_%03d.mat",time);
    mgz=matfile(fvelgz);
    dudzb=single(             permute(mgz.dudz(1:Ny/2,:,:)    ,[3 2 1]));
    dudzt=single(     flip(   permute(mgz.dudz(Ny/2+1:end,:,:),[3 2 1]),3));
    dvdzb=single(             permute(mgz.dvdz(1:Ny/2,:,:)    ,[3 2 1]));
    dvdzt=single(     flip(   permute(mgz.dvdz(Ny/2+1:end,:,:),[3 2 1]),3));
    dwdzb=single(             permute(mgz.dwdz(1:Ny/2,:,:)    ,[3 2 1]));
    dwdzt=single(     flip(   permute(mgz.dwdz(Ny/2+1:end,:,:),[3 2 1]),3));
    dudzt=-flip(dudzt,1);
    dvdzt= flip(dvdzt,1);
    dwdzt= flip(dwdzt,1);
    clear mgz

    ft=sprintf("/vast/geyink1/skumar67/Ret_1000_data/Transfer_%03d.mat",time);
    mt=matfile(ft);
    vozb=single(             permute(mt.voz(1:Ny/2,:,:)    ,[3 2 1]));
    vozt=single(     flip(   permute(mt.voz(Ny/2+1:end,:,:),[3 2 1]),3));
    woyb=single(             permute(mt.woy(1:Ny/2,:,:)    ,[3 2 1]));
    woyt=single(     flip(   permute(mt.woy(Ny/2+1:end,:,:),[3 2 1]),3));
    vozt = flip(vozt,1);
    woyt = flip(woyt,1);
    clear mt


    %% =========================================================================
    %% Q2 EVENT PROCESSING
    %% =========================================================================
    
    % --- Q2 Bottom Half ---
    disp('Q2 bot')
    [M,I] = min(vj_q2(:));
    [kloc, iloc] = ind2sub(s,I);
    vjc=vj_q2;

    while(abs(M)>abs(vthreshold))
        wfl=wflag(kloc,iloc);
        event_location_q2=[event_location_q2;kloc iloc jcond time];
        counter_q2=counter_q2+1;
        kdelta=ktarget-kloc;
        idelta=itarget-iloc;

        vjc=circshift(vjc,[kdelta idelta]);
        vjc(ktarget-wink:ktarget+wink,itarget-wini:itarget+wini)=NaN;
        vjc=circshift(vjc,[-kdelta -idelta]);

        Is = circshift(Icoord,idelta);
        Ks = circshift(Kcoord,kdelta);
        Ic = Is(itarget-winiav:itarget+winiav);
        Kc = Ks(ktarget-winkav:ktarget+winkav);

        if(wfl>=0)
            un_q2=     un_q2      + ufieldb(Kc,Ic,:);
            vn_q2=     vn_q2      + vfieldb(Kc,Ic,:);
            wn_q2=     wn_q2      + wfieldb(Kc,Ic,:);
            dudxn_q2=  dudxn_q2   + dudxb(Kc,Ic,:);
            dvdxn_q2=  dvdxn_q2   + dvdxb(Kc,Ic,:);
            dwdxn_q2=  dwdxn_q2   + dwdxb(Kc,Ic,:);
            dudyn_q2=  dudyn_q2   + dudyb(Kc,Ic,:);
            dvdyn_q2=  dvdyn_q2   + dvdyb(Kc,Ic,:);
            dwdyn_q2=  dwdyn_q2   + dwdyb(Kc,Ic,:);
            dudzn_q2=  dudzn_q2   + dudzb(Kc,Ic,:);
            dvdzn_q2=  dvdzn_q2   + dvdzb(Kc,Ic,:);
            dwdzn_q2=  dwdzn_q2   + dwdzb(Kc,Ic,:);
            vozn_q2=   vozn_q2    + vozb(Kc,Ic,:);
            woyn_q2=   woyn_q2    + woyb(Kc,Ic,:);
        elseif(wfl<0)
            un_q2=     un_q2      + flip( ufieldb(Kc,Ic,:),1);
            vn_q2=     vn_q2      + flip( vfieldb(Kc,Ic,:),1);
            wn_q2=     wn_q2      - flip( wfieldb(Kc,Ic,:),1);
            dudxn_q2=  dudxn_q2   + flip( dudxb(Kc,Ic,:)  ,1);
            dvdxn_q2=  dvdxn_q2   + flip( dvdxb(Kc,Ic,:)  ,1);
            dwdxn_q2=  dwdxn_q2   - flip( dwdxb(Kc,Ic,:)  ,1);
            dudyn_q2=  dudyn_q2   + flip( dudyb(Kc,Ic,:)  ,1);
            dvdyn_q2=  dvdyn_q2   + flip( dvdyb(Kc,Ic,:)  ,1);
            dwdyn_q2=  dwdyn_q2   - flip( dwdyb(Kc,Ic,:)  ,1);
            dudzn_q2=  dudzn_q2   - flip( dudzb(Kc,Ic,:)  ,1);
            dvdzn_q2=  dvdzn_q2   - flip( dvdzb(Kc,Ic,:)  ,1);
            dwdzn_q2=  dwdzn_q2   + flip( dwdzb(Kc,Ic,:)  ,1);
            vozn_q2=   vozn_q2    + flip( vozb(Kc,Ic,:)   ,1);
            woyn_q2=   woyn_q2    + flip( woyb(Kc,Ic,:)   ,1);
        end 

        [M,I] = min(vjc(:));
        [kloc, iloc] = ind2sub(s,I);
    end

    % --- Q2 Top Half ---
    disp('Q2 top')
    [M,I] = min(vjt_q2(:));
    [kloc, iloc] = ind2sub(s,I);
    vjc=vjt_q2;

    while(abs(M)>abs(vthreshold))
        wfl = wflagt(kloc,iloc);
        event_location_q2=[event_location_q2;kloc iloc jc time];
        counter_q2=counter_q2+1;
        kdelta=ktarget-kloc;
        idelta=itarget-iloc;
        
        temp=circshift(vjc,[kdelta idelta]);
        temp(ktarget-wink:ktarget+wink,itarget-wini:itarget+wini)=NaN;
        vjc=circshift(temp,[-kdelta -idelta]);

        Is = circshift(Icoord,idelta);
        Ks = circshift(Kcoord,kdelta);
        Ic = Is(itarget-winiav:itarget+winiav);
        Kc = Ks(ktarget-winkav:ktarget+winkav);

        if(wfl>=0)
            un_q2=     un_q2    + ufieldt(Kc,Ic,:);
            vn_q2=     vn_q2    + vfieldt(Kc,Ic,:);
            wn_q2=     wn_q2    + wfieldt(Kc,Ic,:);
            dudxn_q2=  dudxn_q2 + dudxt(Kc,Ic,:);
            dvdxn_q2=  dvdxn_q2 + dvdxt(Kc,Ic,:);
            dwdxn_q2=  dwdxn_q2 + dwdxt(Kc,Ic,:);
            dudyn_q2=  dudyn_q2 + dudyt(Kc,Ic,:);
            dvdyn_q2=  dvdyn_q2 + dvdyt(Kc,Ic,:);
            dwdyn_q2=  dwdyn_q2 + dwdyt(Kc,Ic,:);
            dudzn_q2=  dudzn_q2 + dudzt(Kc,Ic,:);
            dvdzn_q2=  dvdzn_q2 + dvdzt(Kc,Ic,:);
            dwdzn_q2=  dwdzn_q2 + dwdzt(Kc,Ic,:);
            vozn_q2=   vozn_q2  + vozt(Kc,Ic,:);
            woyn_q2=   woyn_q2  + woyt(Kc,Ic,:);
        elseif(wfl<0)
            un_q2=     un_q2    + flip( ufieldt(Kc,Ic,:),1);
            vn_q2=     vn_q2    + flip( vfieldt(Kc,Ic,:),1);
            wn_q2=     wn_q2    - flip( wfieldt(Kc,Ic,:),1);
            dudxn_q2=  dudxn_q2 + flip( dudxt(Kc,Ic,:)  ,1);
            dvdxn_q2=  dvdxn_q2 + flip( dvdxt(Kc,Ic,:)  ,1);
            dwdxn_q2=  dwdxn_q2 - flip( dwdxt(Kc,Ic,:)  ,1);
            dudyn_q2=  dudyn_q2 + flip( dudyt(Kc,Ic,:)  ,1);
            dvdyn_q2=  dvdyn_q2 + flip( dvdyt(Kc,Ic,:)  ,1);
            dwdyn_q2=  dwdyn_q2 - flip( dwdyt(Kc,Ic,:)  ,1);
            dudzn_q2=  dudzn_q2 - flip( dudzt(Kc,Ic,:)  ,1);
            dvdzn_q2=  dvdzn_q2 - flip( dvdzt(Kc,Ic,:)  ,1);
            dwdzn_q2=  dwdzn_q2 + flip( dwdzt(Kc,Ic,:)  ,1);
            vozn_q2=   vozn_q2  + flip( vozt(Kc,Ic,:)   ,1);
            woyn_q2=   woyn_q2  + flip( woyt(Kc,Ic,:)   ,1);
        end

        [M,I] = min(vjc(:));
        [kloc, iloc] = ind2sub(s,I);
    end


    %% =========================================================================
    %% Q4 EVENT PROCESSING
    %% =========================================================================
    
    % --- Q4 Bottom Half ---
    disp('Q4 bot')
    [M,I] = min(vj_q4(:));
    [kloc, iloc] = ind2sub(s,I);
    vjc=vj_q4;

    while(abs(M)>abs(vthreshold))
        wfl=wflag(kloc,iloc);
        event_location_q4=[event_location_q4;kloc iloc jcond time];
        counter_q4=counter_q4+1;
        kdelta=ktarget-kloc;
        idelta=itarget-iloc;

        vjc=circshift(vjc,[kdelta idelta]);
        vjc(ktarget-wink:ktarget+wink,itarget-wini:itarget+wini)=NaN;
        vjc=circshift(vjc,[-kdelta -idelta]);

        Is = circshift(Icoord,idelta);
        Ks = circshift(Kcoord,kdelta);
        Ic = Is(itarget-winiav:itarget+winiav);
        Kc = Ks(ktarget-winkav:ktarget+winkav);

        if(wfl>=0)
            un_q4=     un_q4      + ufieldb(Kc,Ic,:);
            vn_q4=     vn_q4      + vfieldb(Kc,Ic,:);
            wn_q4=     wn_q4      + wfieldb(Kc,Ic,:);
            dudxn_q4=  dudxn_q4   + dudxb(Kc,Ic,:);
            dvdxn_q4=  dvdxn_q4   + dvdxb(Kc,Ic,:);
            dwdxn_q4=  dwdxn_q4   + dwdxb(Kc,Ic,:);
            dudyn_q4=  dudyn_q4   + dudyb(Kc,Ic,:);
            dvdyn_q4=  dvdyn_q4   + dvdyb(Kc,Ic,:);
            dwdyn_q4=  dwdyn_q4   + dwdyb(Kc,Ic,:);
            dudzn_q4=  dudzn_q4   + dudzb(Kc,Ic,:);
            dvdzn_q4=  dvdzn_q4   + dvdzb(Kc,Ic,:);
            dwdzn_q4=  dwdzn_q4   + dwdzb(Kc,Ic,:);
            vozn_q4=   vozn_q4    + vozb(Kc,Ic,:);
            woyn_q4=   woyn_q4    + woyb(Kc,Ic,:);
        elseif(wfl<0)
            un_q4=     un_q4      + flip( ufieldb(Kc,Ic,:),1);
            vn_q4=     vn_q4      + flip( vfieldb(Kc,Ic,:),1);
            wn_q4=     wn_q4      - flip( wfieldb(Kc,Ic,:),1);
            dudxn_q4=  dudxn_q4   + flip( dudxb(Kc,Ic,:)  ,1);
            dvdxn_q4=  dvdxn_q4   + flip( dvdxb(Kc,Ic,:)  ,1);
            dwdxn_q4=  dwdxn_q4   - flip( dwdxb(Kc,Ic,:)  ,1);
            dudyn_q4=  dudyn_q4   + flip( dudyb(Kc,Ic,:)  ,1);
            dvdyn_q4=  dvdyn_q4   + flip( dvdyb(Kc,Ic,:)  ,1);
            dwdyn_q4=  dwdyn_q4   - flip( dwdyb(Kc,Ic,:)  ,1);
            dudzn_q4=  dudzn_q4   - flip( dudzb(Kc,Ic,:)  ,1);
            dvdzn_q4=  dvdzn_q4   - flip( dvdzb(Kc,Ic,:)  ,1);
            dwdzn_q4=  dwdzn_q4   + flip( dwdzb(Kc,Ic,:)  ,1);
            vozn_q4=   vozn_q4    - flip( vozb(Kc,Ic,:)   ,1);
            woyn_q4=   woyn_q4    - flip( woyb(Kc,Ic,:)   ,1);
        end 

        [M,I] = min(vjc(:));
        [kloc, iloc] = ind2sub(s,I);
    end

    % --- Q4 Top Half ---
    disp('Q4 top')
    [M,I] = min(vjt_q4(:));
    [kloc, iloc] = ind2sub(s,I);
    vjc=vjt_q4;

    while(abs(M)>abs(vthreshold))
        wfl = wflagt(kloc,iloc);
        event_location_q4=[event_location_q4;kloc iloc jc time];
        counter_q4=counter_q4+1;
        kdelta=ktarget-kloc;
        idelta=itarget-iloc;
        
        temp=circshift(vjc,[kdelta idelta]);
        temp(ktarget-wink:ktarget+wink,itarget-wini:itarget+wini)=NaN;
        vjc=circshift(temp,[-kdelta -idelta]);

        Is = circshift(Icoord,idelta);
        Ks = circshift(Kcoord,kdelta);
        Ic = Is(itarget-winiav:itarget+winiav);
        Kc = Ks(ktarget-winkav:ktarget+winkav);

        if(wfl>=0)
            un_q4=     un_q4    + ufieldt(Kc,Ic,:);
            vn_q4=     vn_q4    + vfieldt(Kc,Ic,:);
            wn_q4=     wn_q4    + wfieldt(Kc,Ic,:);
            dudxn_q4=  dudxn_q4 + dudxt(Kc,Ic,:);
            dvdxn_q4=  dvdxn_q4 + dvdxt(Kc,Ic,:);
            dwdxn_q4=  dwdxn_q4 + dwdxt(Kc,Ic,:);
            dudyn_q4=  dudyn_q4 + dudyt(Kc,Ic,:);
            dvdyn_q4=  dvdyn_q4 + dvdyt(Kc,Ic,:);
            dwdyn_q4=  dwdyn_q4 + dwdyt(Kc,Ic,:);
            dudzn_q4=  dudzn_q4 + dudzt(Kc,Ic,:);
            dvdzn_q4=  dvdzn_q4 + dvdzt(Kc,Ic,:);
            dwdzn_q4=  dwdzn_q4 + dwdzt(Kc,Ic,:);
            vozn_q4=   vozn_q4  + vozt(Kc,Ic,:);
            woyn_q4=   woyn_q4  + woyt(Kc,Ic,:);
        elseif(wfl<0)
            un_q4=     un_q4    + flip( ufieldt(Kc,Ic,:),1);
            vn_q4=     vn_q4    + flip( vfieldt(Kc,Ic,:),1);
            wn_q4=     wn_q4    - flip( wfieldt(Kc,Ic,:),1);
            dudxn_q4=  dudxn_q4 + flip( dudxt(Kc,Ic,:)  ,1);
            dvdxn_q4=  dvdxn_q4 + flip( dvdxt(Kc,Ic,:)  ,1);
            dwdxn_q4=  dwdxn_q4 - flip( dwdxt(Kc,Ic,:)  ,1);
            dudyn_q4=  dudyn_q4 + flip( dudyt(Kc,Ic,:)  ,1);
            dvdyn_q4=  dvdyn_q4 + flip( dvdyt(Kc,Ic,:)  ,1);
            dwdyn_q4=  dwdyn_q4 - flip( dwdyt(Kc,Ic,:)  ,1);
            dudzn_q4=  dudzn_q4 - flip( dudzt(Kc,Ic,:)  ,1);
            dvdzn_q4=  dvdzn_q4 - flip( dvdzt(Kc,Ic,:)  ,1);
            dwdzn_q4=  dwdzn_q4 + flip( dwdzt(Kc,Ic,:)  ,1);
            vozn_q4=   vozn_q4  - flip( vozt(Kc,Ic,:)   ,1);
            woyn_q4=   woyn_q4  - flip( woyt(Kc,Ic,:)   ,1);
        end

        [M,I] = min(vjc(:));
        [kloc, iloc] = ind2sub(s,I);
    end

    %% Clear large field arrays to manage memory
    clear ufieldb vfieldb wfieldb dudxb dvdxb dwdxb dudyb dvdyb dwdyb dudzb dvdzb dwdzb vozb woyb
    clear ufieldt vfieldt wfieldt dudxt dvdxt dwdxt dudyt dvdyt dwdyt dudzt dvdzt dwdzt vozt woyt

    toc
end

%% Write Q2 Data
fc_q2=sprintf("../../data/conditionalq2_w_ref_jcond_%03d.mat",jcond);
mc_q2=matfile(fc_q2,'Writable',true);
mc_q2.event=event_location_q2;
mc_q2.u=un_q2./counter_q2;
mc_q2.v=vn_q2./counter_q2;
mc_q2.w=wn_q2./counter_q2;

mc_q2.dudx=dudxn_q2./counter_q2;
mc_q2.dvdx=dvdxn_q2./counter_q2;
mc_q2.dwdx=dwdxn_q2./counter_q2;

mc_q2.dudy=dudyn_q2./counter_q2;
mc_q2.dvdy=dvdyn_q2./counter_q2;
mc_q2.dwdy=dwdyn_q2./counter_q2;

mc_q2.dudz=dudzn_q2./counter_q2;
mc_q2.dvdz=dvdzn_q2./counter_q2;
mc_q2.dwdz=dwdzn_q2./counter_q2; 

mc_q2.voz=vozn_q2./counter_q2;
mc_q2.woy=woyn_q2./counter_q2;

%% Write Q4 Data
fc_q4=sprintf("../../data/conditionalq4_w_ref_jcond_%03d.mat",jcond);
mc_q4=matfile(fc_q4,'Writable',true);
mc_q4.event=event_location_q4;
mc_q4.u=un_q4./counter_q4;
mc_q4.v=vn_q4./counter_q4;
mc_q4.w=wn_q4./counter_q4;

mc_q4.dudx=dudxn_q4./counter_q4;
mc_q4.dvdx=dvdxn_q4./counter_q4;
mc_q4.dwdx=dwdxn_q4./counter_q4;

mc_q4.dudy=dudyn_q4./counter_q4;
mc_q4.dvdy=dvdyn_q4./counter_q4;
mc_q4.dwdy=dwdyn_q4./counter_q4;

mc_q4.dudz=dudzn_q4./counter_q4;
mc_q4.dvdz=dvdzn_q4./counter_q4;
mc_q4.dwdz=dwdzn_q4./counter_q4; 

mc_q4.voz=vozn_q4./counter_q4;
mc_q4.woy=woyn_q4./counter_q4;

