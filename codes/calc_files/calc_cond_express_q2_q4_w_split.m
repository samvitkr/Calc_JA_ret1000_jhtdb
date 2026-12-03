
close all
clear

Nx=2048;
Ny=512;
Nz=1536;

Lx=8*pi;
Lz=3*pi;

dx=Lx/Nx;
dz=Lz/Nz;

tstart=1;
tend=10;
tstep=1;

Kcoord = 1:Nz;
Icoord = 1:Nx;

itarget=Nx/2+1;
ktarget=Nz/2+1;

vmul=2;
load('../../data/JHTDB_RET1000.mat')
uvav=abs((JHTDB_RET1000(:,3))./JHTDB_RET1000(end,2)^2);
clear JHTDB_RET1000

%% Define Configurations to process simultaneously
% Columns: [jcond, xbox, zbox]
configs = [
    47,  0.5, 0.20;
    54,  0.5, 0.25;
    71,  0.6, 0.30;
    105, 0.7, 0.40;
    130, 0.8, 0.60
];
N_conf = size(configs, 1);

%% Initialize Data Structure for all jconds and combinations
% C(jidx).q2_wp, C(jidx).q2_wn, C(jidx).q4_wp, C(jidx).q4_wn
for jidx = 1:N_conf
    xbox = configs(jidx, 2);
    zbox = configs(jidx, 3);
    
    wini = round(xbox/dx);
    wink = round(zbox/dz);
    winiav = round(0.5*wini);
    winkav = round(0.5*wink);
    
    nzav = 2*winkav+1;
    nxav = 2*winiav+1;
    
    % Initialize sub-structs for wp/wn for both Q2 and Q4
    event_types = {'q2_wp', 'q2_wn', 'q4_wp', 'q4_wn'};
    for e = 1:length(event_types)
        ev = event_types{e};
        C(jidx).(ev).event = [];
        C(jidx).(ev).count = 0;
        C(jidx).(ev).un    = single(zeros(nzav, nxav, Ny/2));
        C(jidx).(ev).vn    = single(zeros(nzav, nxav, Ny/2));
        C(jidx).(ev).wn    = single(zeros(nzav, nxav, Ny/2));
        C(jidx).(ev).dudxn = single(zeros(nzav, nxav, Ny/2));
        C(jidx).(ev).dvdxn = single(zeros(nzav, nxav, Ny/2));
        C(jidx).(ev).dwdxn = single(zeros(nzav, nxav, Ny/2));
        C(jidx).(ev).dudyn = single(zeros(nzav, nxav, Ny/2));
        C(jidx).(ev).dvdyn = single(zeros(nzav, nxav, Ny/2));
        C(jidx).(ev).dwdyn = single(zeros(nzav, nxav, Ny/2));
        C(jidx).(ev).dudzn = single(zeros(nzav, nxav, Ny/2));
        C(jidx).(ev).dvdzn = single(zeros(nzav, nxav, Ny/2));
        C(jidx).(ev).dwdzn = single(zeros(nzav, nxav, Ny/2));
        C(jidx).(ev).vozn  = single(zeros(nzav, nxav, Ny/2));
        C(jidx).(ev).woyn  = single(zeros(nzav, nxav, Ny/2));
    end
end

s=[Nz Nx];

tic
for time=tstart:tstep:tend
    fprintf('Processing time step %d...\n', time);

    if time == 3 || time == 4
        fprintf('Skipping corrupted time step %d...\n', time);
        continue;
    end

    %% Load and Process Base Velocity Fields (Once per timestep)
    fvel=sprintf("/vast/geyink1/skumar67/Ret_1000_data/velfieldpar_%02d.mat",time);
    m=matfile(fvel);

    ufieldb= single(        permute(m.ufield(1:Ny/2,:,:)    ,[3 2 1]));
    ufieldt= single(    flip(   permute(m.ufield(Ny/2+1:end,:,:),[3 2 1]),3));
    ufieldt= flip(ufieldt,1);

    vfieldb= single(        permute(m.vfield(1:Ny/2,:,:)    ,[3 2 1]));
    vfieldt= single(    flip(   permute(m.vfield(Ny/2+1:end,:,:),[3 2 1]),3));
    vfieldt= -flip(vfieldt,1);

    wfieldb=single(     permute(m.wfield(1:Ny/2,:,:)    ,[3 2 1]));
    wfieldt=single( flip(   permute(m.wfield(Ny/2+1:end,:,:),[3 2 1]),3));
    wfieldt= -flip(wfieldt,1);
    clear m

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
    %% LOOP OVER JCOND CONFIGURATIONS
    %% =========================================================================
    for jidx = 1:N_conf
        jcond = configs(jidx, 1);
        xbox  = configs(jidx, 2);
        zbox  = configs(jidx, 3);
        jc    = Ny - jcond + 1;
        
        wini = round(xbox/dx);
        wink = round(zbox/dz);
        winiav = round(0.5*wini);
        winkav = round(0.5*wink);
        
        vthreshold = vmul * uvav(jcond);

        % Extract 2D slices for this specific jcond
        vb = vfieldb(:,:,jcond);
        vt = vfieldt(:,:,jcond);

        wflag = wfieldb(:,:,jcond);
        wflagt = wfieldt(:,:,jcond);

        upb = ufieldb(:,:,jcond) - mean(ufieldb(:,:,jcond),'all');
        upt = ufieldt(:,:,jcond) - mean(ufieldt(:,:,jcond),'all');

        %% Define Q2 (Ejection) and Q4 (Sweep) Conditions
        % Q2: v > 0, uv < -threshold
        uvb_q2 = upb.*vb.*(vb>0);
        uvt_q2 = upt.*vt.*(vt>0);
        vj_q2  = uvb_q2.*(uvb_q2 < -vthreshold);
        vjt_q2 = uvt_q2.*(uvt_q2 < -vthreshold);

        % Q4: v < 0, uv < -threshold
        uvb_q4 = upb.*vb.*(vb<0);
        uvt_q4 = upt.*vt.*(vt<0);
        vj_q4  = uvb_q4.*(uvb_q4 < -vthreshold);
        vjt_q4 = uvt_q4.*(uvt_q4 < -vthreshold);

        % --- Q2 Bottom Half ---
        [M,I] = min(vj_q2(:));
        [kloc, iloc] = ind2sub(s,I);
        vjc=vj_q2;

        while(abs(M)>abs(vthreshold))
            wfl=wflag(kloc,iloc);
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
                C(jidx).q2_wp.event = [C(jidx).q2_wp.event; kloc iloc jcond time];
                C(jidx).q2_wp.count = C(jidx).q2_wp.count + 1;
                C(jidx).q2_wp.un    = C(jidx).q2_wp.un + ufieldb(Kc,Ic,:);
                C(jidx).q2_wp.vn    = C(jidx).q2_wp.vn + vfieldb(Kc,Ic,:);
                C(jidx).q2_wp.wn    = C(jidx).q2_wp.wn + wfieldb(Kc,Ic,:);
                C(jidx).q2_wp.dudxn = C(jidx).q2_wp.dudxn + dudxb(Kc,Ic,:);
                C(jidx).q2_wp.dvdxn = C(jidx).q2_wp.dvdxn + dvdxb(Kc,Ic,:);
                C(jidx).q2_wp.dwdxn = C(jidx).q2_wp.dwdxn + dwdxb(Kc,Ic,:);
                C(jidx).q2_wp.dudyn = C(jidx).q2_wp.dudyn + dudyb(Kc,Ic,:);
                C(jidx).q2_wp.dvdyn = C(jidx).q2_wp.dvdyn + dvdyb(Kc,Ic,:);
                C(jidx).q2_wp.dwdyn = C(jidx).q2_wp.dwdyn + dwdyb(Kc,Ic,:);
                C(jidx).q2_wp.dudzn = C(jidx).q2_wp.dudzn + dudzb(Kc,Ic,:);
                C(jidx).q2_wp.dvdzn = C(jidx).q2_wp.dvdzn + dvdzb(Kc,Ic,:);
                C(jidx).q2_wp.dwdzn = C(jidx).q2_wp.dwdzn + dwdzb(Kc,Ic,:);
                C(jidx).q2_wp.vozn  = C(jidx).q2_wp.vozn + vozb(Kc,Ic,:);
                C(jidx).q2_wp.woyn  = C(jidx).q2_wp.woyn + woyb(Kc,Ic,:);
            elseif(wfl<0)
                C(jidx).q2_wn.event = [C(jidx).q2_wn.event; kloc iloc jcond time];
                C(jidx).q2_wn.count = C(jidx).q2_wn.count + 1;
                C(jidx).q2_wn.un    = C(jidx).q2_wn.un + ufieldb(Kc,Ic,:);
                C(jidx).q2_wn.vn    = C(jidx).q2_wn.vn + vfieldb(Kc,Ic,:);
                C(jidx).q2_wn.wn    = C(jidx).q2_wn.wn + wfieldb(Kc,Ic,:);
                C(jidx).q2_wn.dudxn = C(jidx).q2_wn.dudxn + dudxb(Kc,Ic,:);
                C(jidx).q2_wn.dvdxn = C(jidx).q2_wn.dvdxn + dvdxb(Kc,Ic,:);
                C(jidx).q2_wn.dwdxn = C(jidx).q2_wn.dwdxn + dwdxb(Kc,Ic,:);
                C(jidx).q2_wn.dudyn = C(jidx).q2_wn.dudyn + dudyb(Kc,Ic,:);
                C(jidx).q2_wn.dvdyn = C(jidx).q2_wn.dvdyn + dvdyb(Kc,Ic,:);
                C(jidx).q2_wn.dwdyn = C(jidx).q2_wn.dwdyn + dwdyb(Kc,Ic,:);
                C(jidx).q2_wn.dudzn = C(jidx).q2_wn.dudzn + dudzb(Kc,Ic,:);
                C(jidx).q2_wn.dvdzn = C(jidx).q2_wn.dvdzn + dvdzb(Kc,Ic,:);
                C(jidx).q2_wn.dwdzn = C(jidx).q2_wn.dwdzn + dwdzb(Kc,Ic,:);
                C(jidx).q2_wn.vozn  = C(jidx).q2_wn.vozn + vozb(Kc,Ic,:);
                C(jidx).q2_wn.woyn  = C(jidx).q2_wn.woyn + woyb(Kc,Ic,:);
            end

            [M,I] = min(vjc(:));
            [kloc, iloc] = ind2sub(s,I);
        end

        % --- Q2 Top Half ---
        [M,I] = min(vjt_q2(:));
        [kloc, iloc] = ind2sub(s,I);
        vjc=vjt_q2;

        while(abs(M)>abs(vthreshold))
            wfl = wflagt(kloc,iloc);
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
                C(jidx).q2_wp.event = [C(jidx).q2_wp.event; kloc iloc jc time];
                C(jidx).q2_wp.count = C(jidx).q2_wp.count + 1;
                C(jidx).q2_wp.un    = C(jidx).q2_wp.un + ufieldt(Kc,Ic,:);
                C(jidx).q2_wp.vn    = C(jidx).q2_wp.vn + vfieldt(Kc,Ic,:);
                C(jidx).q2_wp.wn    = C(jidx).q2_wp.wn + wfieldt(Kc,Ic,:);
                C(jidx).q2_wp.dudxn = C(jidx).q2_wp.dudxn + dudxt(Kc,Ic,:);
                C(jidx).q2_wp.dvdxn = C(jidx).q2_wp.dvdxn + dvdxt(Kc,Ic,:);
                C(jidx).q2_wp.dwdxn = C(jidx).q2_wp.dwdxn + dwdxt(Kc,Ic,:);
                C(jidx).q2_wp.dudyn = C(jidx).q2_wp.dudyn + dudyt(Kc,Ic,:);
                C(jidx).q2_wp.dvdyn = C(jidx).q2_wp.dvdyn + dvdyt(Kc,Ic,:);
                C(jidx).q2_wp.dwdyn = C(jidx).q2_wp.dwdyn + dwdyt(Kc,Ic,:);
                C(jidx).q2_wp.dudzn = C(jidx).q2_wp.dudzn + dudzt(Kc,Ic,:);
                C(jidx).q2_wp.dvdzn = C(jidx).q2_wp.dvdzn + dvdzt(Kc,Ic,:);
                C(jidx).q2_wp.dwdzn = C(jidx).q2_wp.dwdzn + dwdzt(Kc,Ic,:);
                C(jidx).q2_wp.vozn  = C(jidx).q2_wp.vozn + vozt(Kc,Ic,:);
                C(jidx).q2_wp.woyn  = C(jidx).q2_wp.woyn + woyt(Kc,Ic,:);
            elseif(wfl<0)
                C(jidx).q2_wn.event = [C(jidx).q2_wn.event; kloc iloc jc time];
                C(jidx).q2_wn.count = C(jidx).q2_wn.count + 1;
                C(jidx).q2_wn.un    = C(jidx).q2_wn.un + ufieldt(Kc,Ic,:);
                C(jidx).q2_wn.vn    = C(jidx).q2_wn.vn + vfieldt(Kc,Ic,:);
                C(jidx).q2_wn.wn    = C(jidx).q2_wn.wn + wfieldt(Kc,Ic,:);
                C(jidx).q2_wn.dudxn = C(jidx).q2_wn.dudxn + dudxt(Kc,Ic,:);
                C(jidx).q2_wn.dvdxn = C(jidx).q2_wn.dvdxn + dvdxt(Kc,Ic,:);
                C(jidx).q2_wn.dwdxn = C(jidx).q2_wn.dwdxn + dwdxt(Kc,Ic,:);
                C(jidx).q2_wn.dudyn = C(jidx).q2_wn.dudyn + dudyt(Kc,Ic,:);
                C(jidx).q2_wn.dvdyn = C(jidx).q2_wn.dvdyn + dvdyt(Kc,Ic,:);
                C(jidx).q2_wn.dwdyn = C(jidx).q2_wn.dwdyn + dwdyt(Kc,Ic,:);
                C(jidx).q2_wn.dudzn = C(jidx).q2_wn.dudzn + dudzt(Kc,Ic,:);
                C(jidx).q2_wn.dvdzn = C(jidx).q2_wn.dvdzn + dvdzt(Kc,Ic,:);
                C(jidx).q2_wn.dwdzn = C(jidx).q2_wn.dwdzn + dwdzt(Kc,Ic,:);
                C(jidx).q2_wn.vozn  = C(jidx).q2_wn.vozn + vozt(Kc,Ic,:);
                C(jidx).q2_wn.woyn  = C(jidx).q2_wn.woyn + woyt(Kc,Ic,:);
            end

            [M,I] = min(vjc(:));
            [kloc, iloc] = ind2sub(s,I);
        end

        % --- Q4 Bottom Half ---
        [M,I] = min(vj_q4(:));
        [kloc, iloc] = ind2sub(s,I);
        vjc=vj_q4;

        while(abs(M)>abs(vthreshold))
            wfl=wflag(kloc,iloc);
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
                C(jidx).q4_wp.event = [C(jidx).q4_wp.event; kloc iloc jcond time];
                C(jidx).q4_wp.count = C(jidx).q4_wp.count + 1;
                C(jidx).q4_wp.un    = C(jidx).q4_wp.un + ufieldb(Kc,Ic,:);
                C(jidx).q4_wp.vn    = C(jidx).q4_wp.vn + vfieldb(Kc,Ic,:);
                C(jidx).q4_wp.wn    = C(jidx).q4_wp.wn + wfieldb(Kc,Ic,:);
                C(jidx).q4_wp.dudxn = C(jidx).q4_wp.dudxn + dudxb(Kc,Ic,:);
                C(jidx).q4_wp.dvdxn = C(jidx).q4_wp.dvdxn + dvdxb(Kc,Ic,:);
                C(jidx).q4_wp.dwdxn = C(jidx).q4_wp.dwdxn + dwdxb(Kc,Ic,:);
                C(jidx).q4_wp.dudyn = C(jidx).q4_wp.dudyn + dudyb(Kc,Ic,:);
                C(jidx).q4_wp.dvdyn = C(jidx).q4_wp.dvdyn + dvdyb(Kc,Ic,:);
                C(jidx).q4_wp.dwdyn = C(jidx).q4_wp.dwdyn + dwdyb(Kc,Ic,:);
                C(jidx).q4_wp.dudzn = C(jidx).q4_wp.dudzn + dudzb(Kc,Ic,:);
                C(jidx).q4_wp.dvdzn = C(jidx).q4_wp.dvdzn + dvdzb(Kc,Ic,:);
                C(jidx).q4_wp.dwdzn = C(jidx).q4_wp.dwdzn + dwdzb(Kc,Ic,:);
                C(jidx).q4_wp.vozn  = C(jidx).q4_wp.vozn + vozb(Kc,Ic,:);
                C(jidx).q4_wp.woyn  = C(jidx).q4_wp.woyn + woyb(Kc,Ic,:);
            elseif(wfl<0)
                C(jidx).q4_wn.event = [C(jidx).q4_wn.event; kloc iloc jcond time];
                C(jidx).q4_wn.count = C(jidx).q4_wn.count + 1;
                C(jidx).q4_wn.un    = C(jidx).q4_wn.un + ufieldb(Kc,Ic,:);
                C(jidx).q4_wn.vn    = C(jidx).q4_wn.vn + vfieldb(Kc,Ic,:);
                C(jidx).q4_wn.wn    = C(jidx).q4_wn.wn + wfieldb(Kc,Ic,:);
                C(jidx).q4_wn.dudxn = C(jidx).q4_wn.dudxn + dudxb(Kc,Ic,:);
                C(jidx).q4_wn.dvdxn = C(jidx).q4_wn.dvdxn + dvdxb(Kc,Ic,:);
                C(jidx).q4_wn.dwdxn = C(jidx).q4_wn.dwdxn + dwdxb(Kc,Ic,:);
                C(jidx).q4_wn.dudyn = C(jidx).q4_wn.dudyn + dudyb(Kc,Ic,:);
                C(jidx).q4_wn.dvdyn = C(jidx).q4_wn.dvdyn + dvdyb(Kc,Ic,:);
                C(jidx).q4_wn.dwdyn = C(jidx).q4_wn.dwdyn + dwdyb(Kc,Ic,:);
                C(jidx).q4_wn.dudzn = C(jidx).q4_wn.dudzn + dudzb(Kc,Ic,:);
                C(jidx).q4_wn.dvdzn = C(jidx).q4_wn.dvdzn + dvdzb(Kc,Ic,:);
                C(jidx).q4_wn.dwdzn = C(jidx).q4_wn.dwdzn + dwdzb(Kc,Ic,:);
                C(jidx).q4_wn.vozn  = C(jidx).q4_wn.vozn + vozb(Kc,Ic,:);
                C(jidx).q4_wn.woyn  = C(jidx).q4_wn.woyn + woyb(Kc,Ic,:);
            end

            [M,I] = min(vjc(:));
            [kloc, iloc] = ind2sub(s,I);
        end

        % --- Q4 Top Half ---
        [M,I] = min(vjt_q4(:));
        [kloc, iloc] = ind2sub(s,I);
        vjc=vjt_q4;

        while(abs(M)>abs(vthreshold))
            wfl = wflagt(kloc,iloc);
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
                C(jidx).q4_wp.event = [C(jidx).q4_wp.event; kloc iloc jc time];
                C(jidx).q4_wp.count = C(jidx).q4_wp.count + 1;
                C(jidx).q4_wp.un    = C(jidx).q4_wp.un + ufieldt(Kc,Ic,:);
                C(jidx).q4_wp.vn    = C(jidx).q4_wp.vn + vfieldt(Kc,Ic,:);
                C(jidx).q4_wp.wn    = C(jidx).q4_wp.wn + wfieldt(Kc,Ic,:);
                C(jidx).q4_wp.dudxn = C(jidx).q4_wp.dudxn + dudxt(Kc,Ic,:);
                C(jidx).q4_wp.dvdxn = C(jidx).q4_wp.dvdxn + dvdxt(Kc,Ic,:);
                C(jidx).q4_wp.dwdxn = C(jidx).q4_wp.dwdxn + dwdxt(Kc,Ic,:);
                C(jidx).q4_wp.dudyn = C(jidx).q4_wp.dudyn + dudyt(Kc,Ic,:);
                C(jidx).q4_wp.dvdyn = C(jidx).q4_wp.dvdyn + dvdyt(Kc,Ic,:);
                C(jidx).q4_wp.dwdyn = C(jidx).q4_wp.dwdyn + dwdyt(Kc,Ic,:);
                C(jidx).q4_wp.dudzn = C(jidx).q4_wp.dudzn + dudzt(Kc,Ic,:);
                C(jidx).q4_wp.dvdzn = C(jidx).q4_wp.dvdzn + dvdzt(Kc,Ic,:);
                C(jidx).q4_wp.dwdzn = C(jidx).q4_wp.dwdzn + dwdzt(Kc,Ic,:);
                C(jidx).q4_wp.vozn  = C(jidx).q4_wp.vozn + vozt(Kc,Ic,:);
                C(jidx).q4_wp.woyn  = C(jidx).q4_wp.woyn + woyt(Kc,Ic,:);
            elseif(wfl<0)
                C(jidx).q4_wn.event = [C(jidx).q4_wn.event; kloc iloc jc time];
                C(jidx).q4_wn.count = C(jidx).q4_wn.count + 1;
                C(jidx).q4_wn.un    = C(jidx).q4_wn.un + ufieldt(Kc,Ic,:);
                C(jidx).q4_wn.vn    = C(jidx).q4_wn.vn + vfieldt(Kc,Ic,:);
                C(jidx).q4_wn.wn    = C(jidx).q4_wn.wn + wfieldt(Kc,Ic,:);
                C(jidx).q4_wn.dudxn = C(jidx).q4_wn.dudxn + dudxt(Kc,Ic,:);
                C(jidx).q4_wn.dvdxn = C(jidx).q4_wn.dvdxn + dvdxt(Kc,Ic,:);
                C(jidx).q4_wn.dwdxn = C(jidx).q4_wn.dwdxn + dwdxt(Kc,Ic,:);
                C(jidx).q4_wn.dudyn = C(jidx).q4_wn.dudyn + dudyt(Kc,Ic,:);
                C(jidx).q4_wn.dvdyn = C(jidx).q4_wn.dvdyn + dvdyt(Kc,Ic,:);
                C(jidx).q4_wn.dwdyn = C(jidx).q4_wn.dwdyn + dwdyt(Kc,Ic,:);
                C(jidx).q4_wn.dudzn = C(jidx).q4_wn.dudzn + dudzt(Kc,Ic,:);
                C(jidx).q4_wn.dvdzn = C(jidx).q4_wn.dvdzn + dvdzt(Kc,Ic,:);
                C(jidx).q4_wn.dwdzn = C(jidx).q4_wn.dwdzn + dwdzt(Kc,Ic,:);
                C(jidx).q4_wn.vozn  = C(jidx).q4_wn.vozn + vozt(Kc,Ic,:);
                C(jidx).q4_wn.woyn  = C(jidx).q4_wn.woyn + woyt(Kc,Ic,:);
            end

            [M,I] = min(vjc(:));
            [kloc, iloc] = ind2sub(s,I);
        end
    end

    %% Clear large field arrays for current time step
    clear ufieldb vfieldb wfieldb dudxb dvdxb dwdxb dudyb dvdyb dwdyb dudzb dvdzb dwdzb vozb woyb
    clear ufieldt vfieldt wfieldt dudxt dvdxt dwdxt dudyt dvdyt dwdyt dudzt dvdzt dwdzt vozt woyt
    toc
end

%% Write Data to Files
for jidx = 1:N_conf
    jcond = configs(jidx, 1);
    
    % --- Save Q2 WP ---
    if C(jidx).q2_wp.count > 0
        fc_q2_wp = sprintf("../../data/conditionalq2_wp_jcond_%03d.mat", jcond);
        mc = matfile(fc_q2_wp, 'Writable', true);
        mc.event = C(jidx).q2_wp.event;
        mc.u    = C(jidx).q2_wp.un ./ C(jidx).q2_wp.count;
        mc.v    = C(jidx).q2_wp.vn ./ C(jidx).q2_wp.count;
        mc.w    = C(jidx).q2_wp.wn ./ C(jidx).q2_wp.count;
        mc.dudx = C(jidx).q2_wp.dudxn ./ C(jidx).q2_wp.count;
        mc.dvdx = C(jidx).q2_wp.dvdxn ./ C(jidx).q2_wp.count;
        mc.dwdx = C(jidx).q2_wp.dwdxn ./ C(jidx).q2_wp.count;
        mc.dudy = C(jidx).q2_wp.dudyn ./ C(jidx).q2_wp.count;
        mc.dvdy = C(jidx).q2_wp.dvdyn ./ C(jidx).q2_wp.count;
        mc.dwdy = C(jidx).q2_wp.dwdyn ./ C(jidx).q2_wp.count;
        mc.dudz = C(jidx).q2_wp.dudzn ./ C(jidx).q2_wp.count;
        mc.dvdz = C(jidx).q2_wp.dvdzn ./ C(jidx).q2_wp.count;
        mc.dwdz = C(jidx).q2_wp.dwdzn ./ C(jidx).q2_wp.count;
        mc.voz  = C(jidx).q2_wp.vozn ./ C(jidx).q2_wp.count;
        mc.woy  = C(jidx).q2_wp.woyn ./ C(jidx).q2_wp.count;
    end
    
    % --- Save Q2 WN ---
    if C(jidx).q2_wn.count > 0
        fc_q2_wn = sprintf("../../data/conditionalq2_wn_jcond_%03d.mat", jcond);
        mc = matfile(fc_q2_wn, 'Writable', true);
        mc.event = C(jidx).q2_wn.event;
        mc.u    = C(jidx).q2_wn.un ./ C(jidx).q2_wn.count;
        mc.v    = C(jidx).q2_wn.vn ./ C(jidx).q2_wn.count;
        mc.w    = C(jidx).q2_wn.wn ./ C(jidx).q2_wn.count;
        mc.dudx = C(jidx).q2_wn.dudxn ./ C(jidx).q2_wn.count;
        mc.dvdx = C(jidx).q2_wn.dvdxn ./ C(jidx).q2_wn.count;
        mc.dwdx = C(jidx).q2_wn.dwdxn ./ C(jidx).q2_wn.count;
        mc.dudy = C(jidx).q2_wn.dudyn ./ C(jidx).q2_wn.count;
        mc.dvdy = C(jidx).q2_wn.dvdyn ./ C(jidx).q2_wn.count;
        mc.dwdy = C(jidx).q2_wn.dwdyn ./ C(jidx).q2_wn.count;
        mc.dudz = C(jidx).q2_wn.dudzn ./ C(jidx).q2_wn.count;
        mc.dvdz = C(jidx).q2_wn.dvdzn ./ C(jidx).q2_wn.count;
        mc.dwdz = C(jidx).q2_wn.dwdzn ./ C(jidx).q2_wn.count;
        mc.voz  = C(jidx).q2_wn.vozn ./ C(jidx).q2_wn.count;
        mc.woy  = C(jidx).q2_wn.woyn ./ C(jidx).q2_wn.count;
    end

    % --- Save Q4 WP ---
    if C(jidx).q4_wp.count > 0
        fc_q4_wp = sprintf("../../data/conditionalq4_wp_jcond_%03d.mat", jcond);
        mc = matfile(fc_q4_wp, 'Writable', true);
        mc.event = C(jidx).q4_wp.event;
        mc.u    = C(jidx).q4_wp.un ./ C(jidx).q4_wp.count;
        mc.v    = C(jidx).q4_wp.vn ./ C(jidx).q4_wp.count;
        mc.w    = C(jidx).q4_wp.wn ./ C(jidx).q4_wp.count;
        mc.dudx = C(jidx).q4_wp.dudxn ./ C(jidx).q4_wp.count;
        mc.dvdx = C(jidx).q4_wp.dvdxn ./ C(jidx).q4_wp.count;
        mc.dwdx = C(jidx).q4_wp.dwdxn ./ C(jidx).q4_wp.count;
        mc.dudy = C(jidx).q4_wp.dudyn ./ C(jidx).q4_wp.count;
        mc.dvdy = C(jidx).q4_wp.dvdyn ./ C(jidx).q4_wp.count;
        mc.dwdy = C(jidx).q4_wp.dwdyn ./ C(jidx).q4_wp.count;
        mc.dudz = C(jidx).q4_wp.dudzn ./ C(jidx).q4_wp.count;
        mc.dvdz = C(jidx).q4_wp.dvdzn ./ C(jidx).q4_wp.count;
        mc.dwdz = C(jidx).q4_wp.dwdzn ./ C(jidx).q4_wp.count;
        mc.voz  = C(jidx).q4_wp.vozn ./ C(jidx).q4_wp.count;
        mc.woy  = C(jidx).q4_wp.woyn ./ C(jidx).q4_wp.count;
    end
    
    % --- Save Q4 WN ---
    if C(jidx).q4_wn.count > 0
        fc_q4_wn = sprintf("../../data/conditionalq4_wn_jcond_%03d.mat", jcond);
        mc = matfile(fc_q4_wn, 'Writable', true);
        mc.event = C(jidx).q4_wn.event;
        mc.u    = C(jidx).q4_wn.un ./ C(jidx).q4_wn.count;
        mc.v    = C(jidx).q4_wn.vn ./ C(jidx).q4_wn.count;
        mc.w    = C(jidx).q4_wn.wn ./ C(jidx).q4_wn.count;
        mc.dudx = C(jidx).q4_wn.dudxn ./ C(jidx).q4_wn.count;
        mc.dvdx = C(jidx).q4_wn.dvdxn ./ C(jidx).q4_wn.count;
        mc.dwdx = C(jidx).q4_wn.dwdxn ./ C(jidx).q4_wn.count;
        mc.dudy = C(jidx).q4_wn.dudyn ./ C(jidx).q4_wn.count;
        mc.dvdy = C(jidx).q4_wn.dvdyn ./ C(jidx).q4_wn.count;
        mc.dwdy = C(jidx).q4_wn.dwdyn ./ C(jidx).q4_wn.count;
        mc.dudz = C(jidx).q4_wn.dudzn ./ C(jidx).q4_wn.count;
        mc.dvdz = C(jidx).q4_wn.dvdzn ./ C(jidx).q4_wn.count;
        mc.dwdz = C(jidx).q4_wn.dwdzn ./ C(jidx).q4_wn.count;
        mc.voz  = C(jidx).q4_wn.vozn ./ C(jidx).q4_wn.count;
        mc.woy  = C(jidx).q4_wn.woyn ./ C(jidx).q4_wn.count;
    end
end






