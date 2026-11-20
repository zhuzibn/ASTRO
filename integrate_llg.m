if rk4~=1
    error('ASTRO:UnsupportedSolver', ...
        ['Unsupported ASTRO solver mode rk4=%g. Only rk4=1 (RK4) is ' ...
        'supported. rk4=0 (Heun) and rk4=2 (predictor-corrector) are ' ...
        'disabled because they are not validated production paths.'], rk4);
end

mmx_=zeros(natomW,natomL,final_m_savestep);
mmy_=zeros(natomW,natomL,final_m_savestep);
mmz_=zeros(natomW,natomL,final_m_savestep);

BDSOT=zeros(natomW,natomL,'gpuArray');
BFSOT=zeros(natomW,natomL,'gpuArray');
BDSTT=zeros(natomW,natomL,'gpuArray');
BFSTT=zeros(natomW,natomL,'gpuArray');
muigpu=zeros(natomW,natomL,'gpuArray');
scalgpu=zeros(natomW,natomL,'gpuArray');
for ctL=1:natomL
    for ctW=1:natomW
        if atomtype_(ctW,ctL)==1%RE
            muigpu(ctW,ctL)=musRE;
            scalgpu(ctW,ctL)=gamRE/(1+alp^2);%scale parameter
            BDSOT(ctW,ctL)=BDSOTRE;
            BFSOT(ctW,ctL)=BFSOTRE;
            BDSTT(ctW,ctL)=BDSTTRE;
            BFSTT(ctW,ctL)=BFSTTRE;
        else
            muigpu(ctW,ctL)=musTM;
            scalgpu(ctW,ctL)=gamTM/(1+alp^2);%scale parameter
            BDSOT(ctW,ctL)=BDSOTTM;
            BFSOT(ctW,ctL)=BFSOTTM;
            BDSTT(ctW,ctL)=BDSTTTM;
            BFSTT(ctW,ctL)=BFSTTTM;
        end
    end
end
[AsimnextL, AsimpreviousL, AsimnextW, AsimpreviousW] = ...
    astro_exchange_neighbor_coefficients(atomtype_, bc, Jgdgd, Jfefe, Jfegd);
AsimnextL = gpuArray(AsimnextL);
AsimpreviousL = gpuArray(AsimpreviousL);
AsimnextW = gpuArray(AsimnextW);
AsimpreviousW = gpuArray(AsimpreviousW);
gamatom=scalgpu*(1+alp^2);
clear ctW ctL
if dipolemode==3 %group atoms into macrocells
    if ~mod(natomW,natom_mc_W)
        nW_group=natomW/natom_mc_W;%number of macrocells along width direction
    else
        error('natomW should be multiple integer times of natom_mc_W')
    end
    
    if ~mod(natomL,natom_mc_L)
        nL_group=natomL/natom_mc_L;%number of macrocells along length direction
    else
        error('natomL should be multiple integer times of natom_mc_L')
    end
    
    n_macrocell=nW_group*nL_group;
    volume_mc=(natom_mc_W*d)*(natom_mc_L*d)*d;
    
    pmcW_=zeros(nW_group,nL_group);
    pmcL_=zeros(nW_group,nL_group);
    pmcz_=zeros(nW_group,nL_group);

    if(0)%use simpler numbers for debug
        d=1.1;
        muigpu=[1.2,1.4,1.2,1.2;...
            1.2,1.2,1.2,1.2;...
            1.2,1.2,1.2,1.4;...
            1.2,1.2,1.2,1.2];
        mmxtmp=[0.08,-0.08,0.08,0.08;...
            0.08,0.08,0.08,0.08;...
            0.08,0.08,0.08,-0.08;...
            0.08,0.08,0.08,0.08];
        mmytmp=zeros(4,4);
        mmztmp=zeros(4,4);
        
    end
    
    [rijL_tmp,rijW_tmp]=meshgrid(1:natomL,1:natomW);
    distL_mui=rijL_tmp.*muigpu;
    distW_mui=rijW_tmp.*muigpu;
    for ctL2=1:nL_group
        for ctW2=1:nW_group
            W_start=natom_mc_W*(ctW2-1)+1;
            W_end=natom_mc_W*ctW2;
            L_start=natom_mc_L*(ctL2-1)+1;
            L_end=natom_mc_L*ctL2;
            
            sum_distL_mui=sum(sum(distL_mui(W_start:W_end,L_start:L_end)));
            sum_distW_mui=sum(sum(distW_mui(W_start:W_end,L_start:L_end)));
            sum_mui=sum(sum(muigpu(W_start:W_end,L_start:L_end)));
            pmcL_(ctW2,ctL2)=d*sum_distL_mui/sum_mui;
            pmcW_(ctW2,ctL2)=d*sum_distW_mui/sum_mui;
        end
    end
    clear ctL2 ctW2   
end

% Mode 1 has no executable pre-change reference; keep its legacy dense path.
% Verified modes retain only rolling state and a bounded sampled chunk buffer.
retain_only=dipolemode~=1;
ct3run=round((runtime)/gpusave);
ct3=1;
ctsave=0;
while ~(ct3>ct3run)
    
    state_count=gpusteps+1;if retain_only,state_count=2;end
    mmx=zeros(natomW,natomL,state_count,'gpuArray');
    mmy=zeros(natomW,natomL,state_count,'gpuArray');
    mmz=zeros(natomW,natomL,state_count,'gpuArray');
    
    if ~(ct3==1)
        mmx(:,:,1)=tmp2xn0;mmy(:,:,1)=tmp2yn0;mmz(:,:,1)=tmp2zn0;
    else
        mmx(:,:,1)=mx_init;mmy(:,:,1)=my_init;mmz(:,:,1)=mz_init;
    end
    if retain_only
        sample_capacity=gpusteps/savetstep+1;
        sampled_x=zeros(natomW,natomL,sample_capacity,'gpuArray');
        sampled_y=zeros(natomW,natomL,sample_capacity,'gpuArray');
        sampled_z=zeros(natomW,natomL,sample_capacity,'gpuArray');
        nsave=0;
        if ct3==1
            nsave=1;sampled_x(:,:,1)=mmx(:,:,1);
            sampled_y(:,:,1)=mmy(:,:,1);sampled_z(:,:,1)=mmz(:,:,1);
        end
    end
    clear tmpx tmpy tmpz
    ct1=1; %count 1
    while ct1<=gpusteps
        state_index=ct1;next_index=ct1+1;
        if retain_only,state_index=1;next_index=2;end
        mmxtmp0=mmx(:,:,state_index);
        mmytmp0=mmy(:,:,state_index);
        mmztmp0=mmz(:,:,state_index);

        if rk4==2%4th predictor-corrector
            if ct3==1 && ~(ct1>3)
                [sxx,syy,szz]=arrayfun(@atomgpurk4,mmxtmp,mmytmp,mmztmp,scalgpu,alp,...
                    tstep,hhx,hhy,hhz);
            else
                [sxx,syy,szz]=arrayfun(@atomgpupc4,tmpxn0,tmpyn0,tmpzn0,...
                    tmpxn1,tmpyn1,tmpzn1,tmpxn2,tmpyn2,tmpzn2,tmpxn3,tmpyn3,tmpzn3,...
                    scalgpu,alp,tstep,hhx,hhy,hhz);
            end
        elseif rk4==1 %rk4
            %2024.06.13: zhengde find that one should update field in each
            %step of RK4, which has been corrected below
            mmxtmp=mmxtmp0;
            mmytmp=mmytmp0;
            mmztmp=mmztmp0;

            field_calc();
            [kk1x,kk1y,kk1z]=arrayfun(@atomgpurk4,mmxtmp,mmytmp,mmztmp,psjSHEx,...
                psjSHEy,psjSHEz,psjSTTx,psjSTTy,psjSTTz,scalgpu,alp,...
                tstep,hhx,hhy,hhz,BDSOT,BFSOT,BDSTT,BFSTT);
            mmxtmp=mmxtmp0+1/2*tstep*kk1x;
            mmytmp=mmytmp0+1/2*tstep*kk1y;
            mmztmp=mmztmp0+1/2*tstep*kk1z;

            field_calc();
            [kk2x,kk2y,kk2z]=arrayfun(@atomgpurk4,mmxtmp,mmytmp,mmztmp,psjSHEx,...
                psjSHEy,psjSHEz,psjSTTx,psjSTTy,psjSTTz,scalgpu,alp,...
                tstep,hhx,hhy,hhz,BDSOT,BFSOT,BDSTT,BFSTT);
            mmxtmp=mmxtmp0+1/2*tstep*kk2x;
            mmytmp=mmytmp0+1/2*tstep*kk2y;
            mmztmp=mmztmp0+1/2*tstep*kk2z;

            field_calc();
            [kk3x,kk3y,kk3z]=arrayfun(@atomgpurk4,mmxtmp,mmytmp,mmztmp,psjSHEx,...
                psjSHEy,psjSHEz,psjSTTx,psjSTTy,psjSTTz,scalgpu,alp,...
                tstep,hhx,hhy,hhz,BDSOT,BFSOT,BDSTT,BFSTT);
            mmxtmp=mmxtmp0+kk3x*tstep;
            mmytmp=mmytmp0+kk3y*tstep;
            mmztmp=mmztmp0+kk3z*tstep;

            field_calc();
            [kk4x,kk4y,kk4z]=arrayfun(@atomgpurk4,mmxtmp,mmytmp,mmztmp,psjSHEx,...
                psjSHEy,psjSHEz,psjSTTx,psjSTTy,psjSTTz,scalgpu,alp,...
                tstep,hhx,hhy,hhz,BDSOT,BFSOT,BDSTT,BFSTT);

            snx=mmxtmp0+1/6*tstep*(kk1x+2*kk2x+2*kk3x+kk4x);
            sny=mmytmp0+1/6*tstep*(kk1y+2*kk2y+2*kk3y+kk4y);
            snz=mmztmp0+1/6*tstep*(kk1z+2*kk2z+2*kk3z+kk4z);
            normsn=sqrt(snx.^2+sny.^2+snz.^2);
            sxx=snx./normsn;
            syy=sny./normsn;
            szz=snz./normsn;

        else%heun
            [sxx,syy,szz]=arrayfun(@atomgpu,mmxtmp,mmytmp,mmztmp,scalgpu,alp,...
                tstep,hhx,hhy,hhz);%
        end
        
        mmx(:,:,next_index)=sxx; mmy(:,:,next_index)=syy; mmz(:,:,next_index)=szz;
        if enablefixedge
            mmx(:,1:fixededgeL,next_index)=mxleft;
            mmy(:,1:fixededgeL,next_index)=myleft;
            mmz(:,1:fixededgeL,next_index)=mzleft;
            
            mmx(:,natomL-fixededgeL:end,next_index)=mxright;
            mmy(:,natomL-fixededgeL:end,next_index)=myright;
            mmz(:,natomL-fixededgeL:end,next_index)=mzright;
        end
        if retain_only
            if mod(ct1,savetstep)==0
                nsave=nsave+1;
                sampled_x(:,:,nsave)=mmx(:,:,2);
                sampled_y(:,:,nsave)=mmy(:,:,2);
                sampled_z(:,:,nsave)=mmz(:,:,2);
            end
            mmx(:,:,1)=mmx(:,:,2);mmy(:,:,1)=mmy(:,:,2);mmz(:,:,1)=mmz(:,:,2);
        end
        ct1=ct1+1;
        if ~retain_only
        if ~(ct3==1 && ~(ct1>3)) && ct1>3
            tmpxn0=mmx(:,:,ct1);tmpyn0=mmy(:,:,ct1);tmpzn0=mmz(:,:,ct1);
            tmpxn1=mmx(:,:,ct1-1);tmpyn1=mmy(:,:,ct1-1);tmpzn1=mmz(:,:,ct1-1);
            tmpxn2=mmx(:,:,ct1-2);tmpyn2=mmy(:,:,ct1-2);tmpzn2=mmz(:,:,ct1-2);
            tmpxn3=mmx(:,:,ct1-3);tmpyn3=mmy(:,:,ct1-3);tmpzn3=mmz(:,:,ct1-3);
        elseif ~(ct3==1 && ~(ct1>3)) && ct1==2
            tmpxn0=mmx(:,:,ct1);tmpyn0=mmy(:,:,ct1);tmpzn0=mmz(:,:,ct1);
            tmpxn1=tmp2xn0;tmpyn1=tmp2yn0;tmpzn1=tmp2zn0;
            tmpxn2=tmp2xn1;tmpyn2=tmp2yn1;tmpzn2=tmp2zn1;
            tmpxn3=tmp2xn2;tmpyn3=tmp2yn2;tmpzn3=tmp2zn2;
        elseif ~(ct3==1 && ~(ct1>3)) && ct1==3
            tmpxn0=mmx(:,:,ct1);tmpyn0=mmy(:,:,ct1);tmpzn0=mmz(:,:,ct1);
            tmpxn1=mmx(:,:,ct1-1);tmpyn1=mmy(:,:,ct1-1);tmpzn1=mmz(:,:,ct1-1);
            tmpxn2=tmp2xn0;tmpyn2=tmp2yn0;tmpzn2=tmp2zn0;
            tmpxn3=tmp2xn1;tmpyn3=tmp2yn1;tmpzn3=tmp2zn1;
        end
        end % legacy dense history only
    end
    tmp2xn0=mmx(:,:,end);tmp2yn0=mmy(:,:,end);tmp2zn0=mmz(:,:,end);
    if retain_only
        mmx_(:,:,ctsave+1:ctsave+nsave)=gather(sampled_x(:,:,1:nsave));
        mmy_(:,:,ctsave+1:ctsave+nsave)=gather(sampled_y(:,:,1:nsave));
        mmz_(:,:,ctsave+1:ctsave+nsave)=gather(sampled_z(:,:,1:nsave));
    else
    tmp2xn1=mmx(:,:,end-1);tmp2yn1=mmy(:,:,end-1);tmp2zn1=mmz(:,:,end-1);
    tmp2xn2=mmx(:,:,end-2);tmp2yn2=mmy(:,:,end-2);tmp2zn2=mmz(:,:,end-2);
    if ct3==1
        saveindices=1:savetstep:(gpusteps+1);
    else
        saveindices=(savetstep+1):savetstep:(gpusteps+1);
    end
    nsave=numel(saveindices);
    mmx_(:,:,ctsave+1:ctsave+nsave)=gather(mmx(:,:,saveindices));
    mmy_(:,:,ctsave+1:ctsave+nsave)=gather(mmy(:,:,saveindices));
    mmz_(:,:,ctsave+1:ctsave+nsave)=gather(mmz(:,:,saveindices));
    end % retained or legacy dense output
    ctsave=ctsave+nsave;
    ct3=ct3+1;
end

if ctsave~=final_m_savestep
    error('Saved spin count does not match saved time count.')
end

clear mmx mmy mmz tmp2xn0 tmp2yn0 tmp2zn0 tmp2xn1 tmp2yn1 tmp2zn1
clear tmp2xn2 tmp2yn2 tmp2zn2 saveindices nsave ctsave
mmx=mmx_;
mmy=mmy_;
mmz=mmz_;
clear mmx_ mmy_ mmz_ sampled_x sampled_y sampled_z
