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

%% Initialize Data Structure for all jconds (Q2 and Q4 only)
for jidx = 1:N_conf
    xbox = configs(jidx, 2);
    zbox = configs(jidx, 3);
    
    wini = round(xbox/dx);
    wink = round(zbox/dz);
    winiav = round(0.5*wini);
    winkav = round(0.5*wink);
    
    nzav = 2*winkav+1;
    nxav = 2*winiav+1;
    
    event_types = {'q2', 'q4'};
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
        vjc = vj_q2;

        while(abs(M)>abs(vthreshold))
            kdelta = ktarget - kloc;
            idelta = itarget - iloc;

            vjc = circshift(vjc, [kdelta idelta]);
            vjc(ktarget-wink:ktarget+wink, itarget-wini:itarget+wini) = NaN;
            vjc = circshift(vjc, [-kdelta -idelta]);

            Is = circshift(Icoord, idelta);
            Ks = circshift(Kcoord, kdelta);
            Ic = Is(itarget-winiav : itarget+winiav);
            Kc = Ks(ktarget-winkav : ktarget+winkav);

            C(jidx).q2.event = [C(jidx).q2.event; kloc iloc jcond time];
            C(jidx).q2.count = C(jidx).q2.count + 1;
            
            C(jidx).q2.un    = C(jidx).q2.un + ufieldb(Kc,Ic,:);
            C(jidx).q2.vn    = C(jidx).q2.vn + vfieldb(Kc,Ic,:);
            C(jidx).q2.wn    = C(jidx).q2.wn + wfieldb(Kc,Ic,:);
            
            C(jidx).q2.dudxn = C(jidx).q2.dudxn + dudxb(Kc,Ic,:);
            C(jidx).q2.dvdxn = C(jidx).q2.dvdxn + dvdxb(Kc,Ic,:);
            C(jidx).q2.dwdxn = C(jidx).q2.dwdxn + dwdxb(Kc,Ic,:);
            
            C(jidx).q2.dudyn = C(jidx).q2.dudyn + dudyb(Kc,Ic,:);
            C(jidx).q2.dvdyn = C(jidx).q2.dvdyn + dvdyb(Kc,Ic,:);
            C(jidx).q2.dwdyn = C(jidx).q2.dwdyn + dwdyb(Kc,Ic,:);
            
            C(jidx).q2.dudzn = C(jidx).q2.dudzn + dudzb(Kc,Ic,:);
            C(jidx).q2.dvdzn = C(jidx).q2.dvdzn + dvdzb(Kc,Ic,:);
            C(jidx).q2.dwdzn = C(jidx).q2.dwdzn + dwdzb(Kc,Ic,:);
            
            C(jidx).q2.vozn  = C(jidx).q2.vozn + vozb(Kc,Ic,:);
            C(jidx).q2.woyn  = C(jidx).q2.woyn + woyb(Kc,Ic,:);

            [M,I] = min(vjc(:));
            [kloc, iloc] = ind2sub(s,I);
        end

        % --- Q2 Top Half ---
        [M,I] = min(vjt_q2(:));
        [kloc, iloc] = ind2sub(s,I);
        vjc = vjt_q2;

        while(abs(M)>abs(vthreshold))
            kdelta = ktarget - kloc;
            idelta = itarget - iloc;

            temp = circshift(vjc, [kdelta idelta]);
            temp(ktarget-wink:ktarget+wink, itarget-wini:itarget+wini) = NaN;
            vjc = circshift(temp, [-kdelta -idelta]);

            Is = circshift(Icoord, idelta);
            Ks = circshift(Kcoord, kdelta);
            Ic = Is(itarget-winiav : itarget+winiav);
            Kc = Ks(ktarget-winkav : ktarget+winkav);

            C(jidx).q2.event = [C(jidx).q2.event; kloc iloc jc time];
            C(jidx).q2.count = C(jidx).q2.count + 1;
            
            C(jidx).q2.un    = C(jidx).q2.un + ufieldt(Kc,Ic,:);
            C(jidx).q2.vn    = C(jidx).q2.vn + vfieldt(Kc,Ic,:);
            C(jidx).q2.wn    = C(jidx).q2.wn + wfieldt(Kc,Ic,:);
            
            C(jidx).q2.dudxn = C(jidx).q2.dudxn + dudxt(Kc,Ic,:);
            C(jidx).q2.dvdxn = C(jidx).q2.dvdxn + dvdxt(Kc,Ic,:);
            C(jidx).q2.dwdxn = C(jidx).q2.dwdxn + dwdxt(Kc,Ic,:);
            
            C(jidx).q2.dudyn = C(jidx).q2.dudyn + dudyt(Kc,Ic,:);
            C(jidx).q2.dvdyn = C(jidx).q2.dvdyn + dvdyt(Kc,Ic,:);
            C(jidx).q2.dwdyn = C(jidx).q2.dwdyn + dwdyt(Kc,Ic,:);
            
            C(jidx).q2.dudzn = C(jidx).q2.dudzn + dudzt(Kc,Ic,:);
            C(jidx).q2.dvdzn = C(jidx).q2.dvdzn + dvdzt(Kc,Ic,:);
            C(jidx).q2.dwdzn = C(jidx).q2.dwdzn + dwdzt(Kc,Ic,:);
            
            C(jidx).q2.vozn  = C(jidx).q2.vozn + vozt(Kc,Ic,:);
            C(jidx).q2.woyn  = C(jidx).q2.woyn + woyt(Kc,Ic,:);

            [M,I] = min(vjc(:));
            [kloc, iloc] = ind2sub(s,I);
        end

        % --- Q4 Bottom Half ---
        [M,I] = min(vj_q4(:));
        [kloc, iloc] = ind2sub(s,I);
        vjc = vj_q4;

        while(abs(M)>abs(vthreshold))
            kdelta = ktarget - kloc;
            idelta = itarget - iloc;

            vjc = circshift(vjc, [kdelta idelta]);
            vjc(ktarget-wink:ktarget+wink, itarget-wini:itarget+wini) = NaN;
            vjc = circshift(vjc, [-kdelta -idelta]);

            Is = circshift(Icoord, idelta);
            Ks = circshift(Kcoord, kdelta);
            Ic = Is(itarget-winiav : itarget+winiav);
            Kc = Ks(ktarget-winkav : ktarget+winkav);

            C(jidx).q4.event = [C(jidx).q4.event; kloc iloc jcond time];
            C(jidx).q4.count = C(jidx).q4.count + 1;
            
            C(jidx).q4.un    = C(jidx).q4.un + ufieldb(Kc,Ic,:);
            C(jidx).q4.vn    = C(jidx).q4.vn + vfieldb(Kc,Ic,:);
            C(jidx).q4.wn    = C(jidx).q4.wn + wfieldb(Kc,Ic,:);
            
            C(jidx).q4.dudxn = C(jidx).q4.dudxn + dudxb(Kc,Ic,:);
            C(jidx).q4.dvdxn = C(jidx).q4.dvdxn + dvdxb(Kc,Ic,:);
            C(jidx).q4.dwdxn = C(jidx).q4.dwdxn + dwdxb(Kc,Ic,:);
            
            C(jidx).q4.dudyn = C(jidx).q4.dudyn + dudyb(Kc,Ic,:);
            C(jidx).q4.dvdyn = C(jidx).q4.dvdyn + dvdyb(Kc,Ic,:);
            C(jidx).q4.dwdyn = C(jidx).q4.dwdyn + dwdyb(Kc,Ic,:);
            
            C(jidx).q4.dudzn = C(jidx).q4.dudzn + dudzb(Kc,Ic,:);
            C(jidx).q4.dvdzn = C(jidx).q4.dvdzn + dvdzb(Kc,Ic,:);
            C(jidx).q4.dwdzn = C(jidx).q4.dwdzn + dwdzb(Kc,Ic,:);
            
            C(jidx).q4.vozn  = C(jidx).q4.vozn + vozb(Kc,Ic,:);
            C(jidx).q4.woyn  = C(jidx).q4.woyn + woyb(Kc,Ic,:);

            [M,I] = min(vjc(:));
            [kloc, iloc] = ind2sub(s,I);
        end

        % --- Q4 Top Half ---
        [M,I] = min(vjt_q4(:));
        [kloc, iloc] = ind2sub(s,I);
        vjc = vjt_q4;

        while(abs(M)>abs(vthreshold))
            kdelta = ktarget - kloc;
            idelta = itarget - iloc;

            temp = circshift(vjc, [kdelta idelta]);
            temp(ktarget-wink:ktarget+wink, itarget-wini:itarget+wini) = NaN;
            vjc = circshift(temp, [-kdelta -idelta]);

            Is = circshift(Icoord, idelta);
            Ks = circshift(Kcoord, kdelta);
            Ic = Is(itarget-winiav : itarget+winiav);
            Kc = Ks(ktarget-winkav : ktarget+winkav);

            C(jidx).q4.event = [C(jidx).q4.event; kloc iloc jc time];
            C(jidx).q4.count = C(jidx).q4.count + 1;
            
            C(jidx).q4.un    = C(jidx).q4.un + ufieldt(Kc,Ic,:);
            C(jidx).q4.vn    = C(jidx).q4.vn + vfieldt(Kc,Ic,:);
            C(jidx).q4.wn    = C(jidx).q4.wn + wfieldt(Kc,Ic,:);
            
            C(jidx).q4.dudxn = C(jidx).q4.dudxn + dudxt(Kc,Ic,:);
            C(jidx).q4.dvdxn = C(jidx).q4.dvdxn + dvdxt(Kc,Ic,:);
            C(jidx).q4.dwdxn = C(jidx).q4.dwdxn + dwdxt(Kc,Ic,:);
            
            C(jidx).q4.dudyn = C(jidx).q4.dudyn + dudyt(Kc,Ic,:);
            C(jidx).q4.dvdyn = C(jidx).q4.dvdyn + dvdyt(Kc,Ic,:);
            C(jidx).q4.dwdyn = C(jidx).q4.dwdyn + dwdyt(Kc,Ic,:);
            
            C(jidx).q4.dudzn = C(jidx).q4.dudzn + dudzt(Kc,Ic,:);
            C(jidx).q4.dvdzn = C(jidx).q4.dvdzn + dvdzt(Kc,Ic,:);
            C(jidx).q4.dwdzn = C(jidx).q4.dwdzn + dwdzt(Kc,Ic,:);
            
            C(jidx).q4.vozn  = C(jidx).q4.vozn + vozt(Kc,Ic,:);
            C(jidx).q4.woyn  = C(jidx).q4.woyn + woyt(Kc,Ic,:);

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
    
    % --- Save Q2 ---
    if C(jidx).q2.count > 0
        fc_q2 = sprintf("../../data/conditionalq2_jcond_%03d.mat", jcond);
        mc = matfile(fc_q2, 'Writable', true);
        mc.event = C(jidx).q2.event;
        mc.u    = C(jidx).q2.un ./ C(jidx).q2.count;
        mc.v    = C(jidx).q2.vn ./ C(jidx).q2.count;
        mc.w    = C(jidx).q2.wn ./ C(jidx).q2.count;
        mc.dudx = C(jidx).q2.dudxn ./ C(jidx).q2.count;
        mc.dvdx = C(jidx).q2.dvdxn ./ C(jidx).q2.count;
        mc.dwdx = C(jidx).q2.dwdxn ./ C(jidx).q2.count;
        mc.dudy = C(jidx).q2.dudyn ./ C(jidx).q2.count;
        mc.dvdy = C(jidx).q2.dvdyn ./ C(jidx).q2.count;
        mc.dwdy = C(jidx).q2.dwdyn ./ C(jidx).q2.count;
        mc.dudz = C(jidx).q2.dudzn ./ C(jidx).q2.count;
        mc.dvdz = C(jidx).q2.dvdzn ./ C(jidx).q2.count;
        mc.dwdz = C(jidx).q2.dwdzn ./ C(jidx).q2.count;
        mc.voz  = C(jidx).q2.vozn ./ C(jidx).q2.count;
        mc.woy  = C(jidx).q2.woyn ./ C(jidx).q2.count;
    end
    
    % --- Save Q4 ---
    if C(jidx).q4.count > 0
        fc_q4 = sprintf("../../data/conditionalq4_jcond_%03d.mat", jcond);
        mc = matfile(fc_q4, 'Writable', true);
        mc.event = C(jidx).q4.event;
        mc.u    = C(jidx).q4.un ./ C(jidx).q4.count;
        mc.v    = C(jidx).q4.vn ./ C(jidx).q4.count;
        mc.w    = C(jidx).q4.wn ./ C(jidx).q4.count;
        mc.dudx = C(jidx).q4.dudxn ./ C(jidx).q4.count;
        mc.dvdx = C(jidx).q4.dvdxn ./ C(jidx).q4.count;
        mc.dwdx = C(jidx).q4.dwdxn ./ C(jidx).q4.count;
        mc.dudy = C(jidx).q4.dudyn ./ C(jidx).q4.count;
        mc.dvdy = C(jidx).q4.dvdyn ./ C(jidx).q4.count;
        mc.dwdy = C(jidx).q4.dwdyn ./ C(jidx).q4.count;
        mc.dudz = C(jidx).q4.dudzn ./ C(jidx).q4.count;
        mc.dvdz = C(jidx).q4.dvdzn ./ C(jidx).q4.count;
        mc.dwdz = C(jidx).q4.dwdzn ./ C(jidx).q4.count;
        mc.voz  = C(jidx).q4.vozn ./ C(jidx).q4.count;
        mc.woy  = C(jidx).q4.woyn ./ C(jidx).q4.count;
    end
end







