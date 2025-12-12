clear
close all
clc

addpath '/Users/ncai/OneDrive/Scripts/bin/'
addpath '/Users/ncai/OneDrive/Scripts/bin/m_map/'

path_USEC='/Users/ncai/OneDrive/Projects/USEC/tests/CH4Salt/';
path_SD='/Users/ncai/OneDrive/Projects/USEC/tests/CH4Salt_SD/';

nfontsize=22;

imethod=7; %1:linear regression; 2:random forest; 5: two-layer RF; 6: FlutStep; 7: process-based temp + salt + inundation

%ifig==1: FCH4 under salt vs. flut under SLR
%ifig==2: CC etc. for the slr scenarios with Temp sensitivity
%ifig==3: predicted CC over time based on IPCC
%ifig==4: (dumped) predicted CC over different regions
%ifig==5: (dumped) predicted CC over different regions over time based on IPCC
%ifig==6: change of salt and rInun
ifig=[1 2 3 6 ];
isave=[];

isavemat=1;

%----load RS----
nt=1460; yy=8;
infile='CH4Salt_RS.mat';
load([path_USEC,infile])
CArea=nan(nt,ncell);
CArea(1:nt,:)=repmat(area(yy,:),nt,1);

% %----load bathymetry----
% infile='CH4Salt_USEC.depth';
% Bathy=load([path_USEC,infile]); 
% Bathy=Bathy(:,4);
% Bathy(Bathy>15)=15; 
% Bathy(Bathy<-5)=-5; 
% Bathy=-Bathy; %postive upwards


%---------------------------------------------------------------------
%read in salt & elev at SD; temp at base
%---------------------------------------------------------------------
slr=[-0.4 -0.2 0 0.25 0.5 0.75 1 1.5]; s0=find(slr==0);
saltfilename='run05a_3_RSSalt_SLR_full_6hr'; srunbase='run05a_3';
inunfilename='run08a_3_RSInundation_SLR_full_6hr';
tempfilename='run05a_3_RSTemperature_SDBase_6hr'; 

%------inundation------
if exist([path_SD,inunfilename,'.mat'],'file')
    load([path_SD,inunfilename,'.mat'],'mmRSvartt')
    InunSD=mmRSvartt; clear mmRSvartt
else
    error('check */Analysis_Inundation.m')
end

%------salt------
if exist([path_SD,saltfilename,'.mat'],'file')
    load([path_SD,saltfilename,'.mat'])
else
    for ss=1:length(slr)
        if slr(ss)==0
            run=srunbase;
        else 
            run=[srunbase,'s',num2str(slr(ss))];
        end
        filename=[path_SD,run,'_salinity_CH4Salt.mat'];            
        load(filename)
        for r1=1:ncell
            var0=squeeze(var(:,r1+1));
            var1=fillmissing(var0, 'linear');
            var1=max(var1,0); var1=min(var1,36);
            SaltSD(:,r1,ss)=var1; clear var1 var0 
        end %r1::ncell        
        T_SD=squeeze(var(:,1))-365;
        clear var
    end %ss::slr    
    save([path_SD,saltfilename,'.mat'],'SaltSD','T_SD','-v7.3')
end %exist

%------temp------
if exist([path_SD,tempfilename,'.mat'],'file')
    load([path_SD,tempfilename,'.mat'])
else
    %----load schism outputs----
    infile='CH4Salt_USEC_temp.mat';
    load([path_USEC,infile])

    tstep=1/4:1/4:365;
    tpk=datenum([2008,1,1])+tstep;

    [~,ia,ib]=intersect(tpk,tT);
    Temp=Temp(ib,:);
    save([path_SD,tempfilename,'.mat'],'Temp','tpk','-v7.3')
end
%---------------------------------------------------------------------


% %---------------------------------------------------------------------
% %Flut from ElevSD, Bathy, and SLR
% %---------------------------------------------------------------------
% for ss=1:length(slr)
%     FlutSD(:,:,ss)=ElevSD(:,:,ss)-Bathy'-slr(ss);
% end %ss::slr
% %---------------------------------------------------------------------

%%
%---------------------------------------------------------------------
%RF with changing Flut & Salt, no change in temp [Base SLR]
%---------------------------------------------------------------------
DDfile='CH4Salt_FCH4_PB_SD_full';
if exist([path_USEC,DDfile,'.mat'],'file')
    load([path_USEC,DDfile,'.mat'])
else 
    if imethod==7 %PB   
        C0=0.25; k=0.085; a=-0.35; b=5;
        CTemp=exp(k*Temp);
        for ss=1:length(slr)            
            FSalt(:,:,ss)=exp(a*SaltSD(:,:,ss));
            MFlut(:,:,ss)=exp(b*(1-InunSD(:,:,ss)));
            CFlux(:,:,ss)=C0*CTemp.*FSalt(:,:,ss).*MFlut(:,:,ss);
            CC(:,:,ss)=CFlux(:,:,ss).*CArea;%unit: nanomol per second
        end %ss::slrunit
    else %RF
        if imethod==2
            load([path_USEC,'CH4Salt_rfModel_chamber_Flut2.mat']) %rf based on chamber only
        elseif imethod==6
            load([path_USEC,'CH4Salt_rfModel_FlutStep.mat'])
        end
        
        %----random forest-----
        for ss=1:length(slr)
            for r1=1:ncell
                if imethod==2
                    X(:,1)=Temp(:,r1);
                    X(:,2)=SaltSD(:,r1,ss);
                    X(:,3)=FlutSD(:,r1,ss);
                    X(:,3)=X(:,3).^2; 
                    lnCFlux(:,r1,ss)=predict(rfModel, X);
                elseif imethod==6
                    X(:,1)=dTemp(:,r1);
                    X(:,2)=Salt(:,r1);
                    X(:,3)=Flut(:,r1);
                    RJump=6; dmin=0; dmax=2.5;
                    X3=X(:,3); X3(:)=1;
                    hid=(X(:,3)>=dmin).*(X(:,3)<=dmax);
                    X3(hid==1)=RJump;
                    lnCFlux(:,r1)=predict(rfModel, X(:,1:2))+X3;
                end %imethod
            end %r1:ncell        
        end %ss::slrunit
        CFlux=exp(lnCFlux);
        CC=CFlux.*CArea; %unit: nanomol per second
    end %imethod

    if isavemat==1
        save([path_USEC,DDfile,'.mat'],'CC','CFlux','CTemp','FSalt','MFlut','lonlat0','xy0','T_SD')
    end
end %exist
%---------------------------------------------------------------------
CC=CC*16*86400/1000000000; %unit: g per day
mCC=mean(CC,1)/1000; mCC=squeeze(mCC(1,:,:)); %unit: kg per day
tmCC(:,1)=sum(mCC,1)/1000; %unit: T per day over entire area
mSalt=mean(SaltSD,1); mSalt=squeeze(mSalt(1,:,:)); mmSalt=mean(mSalt,1);
mInun=mean(InunSD,1); mInun=squeeze(mInun(1,:,:)); mmInun=mean(mInun,1);

%mFlut=mean(FlutSD,1); mFlut=squeeze(mFlut(1,:,:)); mmFlut=mean(mFlut,1);
%isInun=FlutSD>0;
% for r1=1:length(slr)
%     InunArea=isInun(:,:,r1).*CArea;
%     rInunArea=sum(InunArea,2)./sum(CArea,2);
%     mmrInunArea(r1)=mean(rInunArea);
% end



%%
%---------------------------------------------------------------------
%Salt vs. Flut at SLRs 
%---------------------------------------------------------------------
if ismember(1,ifig)||ismember(4,ifig)

    %---------------RF with changing  Salt, no change in temp&flut---------------
    DDfile='CH4Salt_FCH4_PB_SD_full_SaltOnly';
    if exist([path_USEC,DDfile,'.mat'],'file')
        load([path_USEC,DDfile,'.mat'])
    else 
        if imethod==7
            C0=0.25; k=0.085; a=-0.35; b=5;
            CTemp=exp(k*Temp);
            MFlut=exp(b*(1-InunSD(:,:,s0)));
            for ss=1:length(slr)            
                FSalt(:,:,ss)=exp(a*SaltSD(:,:,ss));
                CFlux_SO(:,:,ss)=C0*CTemp.*FSalt(:,:,ss).*MFlut;
                CC_SO(:,:,ss)=CFlux_SO(:,:,ss).*CArea;%unit: nanomol per second
            end %ss::slrunit        
        else %RF
            load([path_USEC,'CH4Salt_rfModel_chamber_Flut2.mat']) %rf based on chamber only
            %----random forest-----
            for ss=1:length(slr)
                for r1=1:ncell
                    X(:,1)=Temp(:,r1);
                    X(:,2)=SaltSD(:,r1,ss);
                    X(:,3)=FlutSD(:,r1,3);
                    X(:,3)=X(:,3).^2; 
                    lnCFlux(:,r1,ss)=predict(rfModel, X);
                end %r1:ncell        
            end %ss::slrunit
            CFlux_SO=exp(lnCFlux);
            CC_SO=CFlux_SO.*CArea; %unit: nanomol per second
        end %ismember
        if isavemat==1
            save([path_USEC,DDfile,'.mat'],'CC_SO','CFlux_SO','lonlat0','xy0')
        end
    end %exist

    %---------------RF with changing Flut , no change in temp&salt---------------
    DDfile='CH4Salt_FCH4_PB_SD_full_FlutOnly';
    if exist([path_USEC,DDfile,'.mat'],'file')
        load([path_USEC,DDfile,'.mat'])
    else 
        if imethod==7
            C0=0.25; k=0.085; a=-0.35; b=5;
            CTemp=exp(k*Temp);
            FSalt=exp(a*SaltSD(:,:,s0));
            for ss=1:length(slr)                           
                MFlut(:,:,ss)=exp(b*(1-InunSD(:,:,ss)));
                CFlux_FO(:,:,ss)=C0*CTemp.*FSalt.*MFlut(:,:,ss);
                CC_FO(:,:,ss)=CFlux_FO(:,:,ss).*CArea;%unit: nanomol per second
            end %ss::slrunit            
        else %RF
            load([path_USEC,'CH4Salt_rfModel_chamber_Flut2.mat']) %rf based on chamber only
            %----random forest-----
            for ss=1:length(slr)
                for r1=1:ncell
                    X(:,1)=Temp(:,r1);
                    X(:,2)=SaltSD(:,r1,3);
                    X(:,3)=FlutSD(:,r1,ss);
                    X(:,3)=X(:,3).^2; 
                    lnCFlux(:,r1,ss)=predict(rfModel, X);
                end %r1:ncell        
            end %ss::slrunit
            CFlux_FO=exp(lnCFlux);
            CC_FO=CFlux_FO.*CArea; %unit: nanomol per second
        end %imethod
        if isavemat==1
            save([path_USEC,DDfile,'.mat'],'CC_FO','CFlux_FO','lonlat0','xy0')
        end
    end %exist
    %---------------------------------------------------------------------

    CC_FO=CC_FO*16*86400/1000000000; %unit: g per day
    mCC_FO=mean(CC_FO,1)/1000; mCC_FO=squeeze(mCC_FO(1,:,:)); %unit: kg per day
    tmCC_FO(:,1)=sum(mCC_FO,1)/1000; %unit: T per day over entire area
    CC_SO=CC_SO*16*86400/1000000000; %unit: g per day
    mCC_SO=mean(CC_SO,1)/1000; mCC_SO=squeeze(mCC_SO(1,:,:)); %unit: kg per day
    tmCC_SO(:,1)=sum(mCC_SO,1)/1000; %unit: T per day over entire area
end %%load scenarios

if ismember(1,ifig)
    fsize=[1,1,800,350];
    figure('Position',fsize)
    plot(slr,tmCC_SO,'LineWidth',2,'Marker','o','MarkerFaceColor', [0 0.447 0.741],'Markersize',6); hold on
    plot(slr,tmCC_FO,'LineWidth',2,'Marker','o','MarkerFaceColor', [0.8500, 0.3250, 0.0980],'Markersize',6)
    plot(slr,tmCC,'LineWidth',3,'Marker','o','Color','k','MarkerFaceColor', 'k','Markersize',10)
    legend('Saltwater intrusion','Inundation','Combined','location','northwest')
    xlabel('Sea-level change (m)')
    ylabel('Methane emission (T day^-^1)')
    box on
    grid on
    set(gca,'fontsize',nfontsize);  
    if ismember(1,isave)
        outfile='CH4Salt_PB_SLR';
        set(gcf,'PaperPositionMode','auto') 
        print('-dpng',[path_USEC,outfile,'.png'],'-r300')  
    end
end %ifig
%---------------------------------------------------------------------


%---------------------------------------------------------------------
%CC etc. for the slr scenarios with Temp sensitivity
%---------------------------------------------------------------------
if ismember(2,ifig)||ismember(3,ifig)||ismember(5,ifig)
    %---------------RF with changing Flut &Salt + Temp sensitivity---------------
    TempPlus=[0.2 0.5 1 1.5 2 2.5 3 3.5  4.6  5.3];
    DDfile='CH4Salt_FCH4_PB_SD_full_TempPlus';
    for tt=1:length(TempPlus)      
        DDfileT=[DDfile,'_TP',num2str(tt)];
        if exist([path_USEC,DDfileT,'.mat'],'file')
            load([path_USEC,DDfileT,'.mat'])            
        else 
            if imethod==7
                C0=0.25; k=0.085; a=-0.35; b=5;
                CTemp=exp(k*(Temp+TempPlus(tt)));
                for ss=1:length(slr)            
                    FSalt(:,:,ss)=exp(a*SaltSD(:,:,ss));
                    MFlut(:,:,ss)=exp(b*(1-InunSD(:,:,ss)));
                    CFlux_TP(:,:,ss)=C0*CTemp.*FSalt(:,:,ss).*MFlut(:,:,ss);
                    CC_TP(:,:,ss)=CFlux_TP(:,:,ss).*CArea;%unit: nanomol per second
                end %ss::slrunit
            else
                load([path_USEC,'CH4Salt_rfModel_chamber_Flut2.mat']) %rf based on chamber only
                %----random forest-----
                for ss=1:length(slr)
                    for r1=1:ncell
                        X(:,1)=Temp(:,r1)+TempPlus(tt);
                        X(:,2)=SaltSD(:,r1,ss);
                        X(:,3)=FlutSD(:,r1,ss);
                        X(:,3)=X(:,3).^2; 
                        lnCFlux(:,r1,ss)=predict(rfModel, X);
                    end %r1:ncell        
                end %ss::slrunit
                CFlux_TP=exp(lnCFlux);
                CC_TP=CFlux_TP.*CArea; %unit: nanomol per second
            end
            if isavemat==1
                save([path_USEC,DDfileT,'.mat'],'CC_TP','CFlux_TP','lonlat0','xy0')
            end
        end %exist

        CC_TP=CC_TP*16*86400/1000000000; %unit: g per day
        mCC_TP=mean(CC_TP,1)/1000; mCC_TP=squeeze(mCC_TP(1,:,:)); %unit: kg per day
        mmCC_TP(:,:,tt)=mCC_TP; %unit: kg per day
        tmCC_TP(:,tt)=sum(mCC_TP,1)/1000; %unit: T per day over entire area
    end %tt::TempPlus 
end %load scenarios

if ismember(2,ifig)
    fsize=[1,1,800,400];
    figure('Position',fsize)
    spk=[1:length(slr)]; slrpoly=[slr(spk) slr(spk(end:-1:1)) slr(spk(1))];
    parapoly=[tmCC(spk(1:end)); tmCC_TP(spk(end:-1:1),end); tmCC(1)];
    a=fill(slrpoly,parapoly,[0.8 0.8 0.8]); hold on
    a.EdgeColor ="none";
    for tt=[4:3:10]%1:length(TempPlus)      
        plot(slr,tmCC_TP(:,tt),'LineWidth',2,'Marker','o','Color',[0.4 0.4 0.4],'MarkerFaceColor', [0.4 0.4 0.4],'Markersize',6)
        text(1.02, tmCC_TP(end-1,tt)-0.03,['T + ',num2str(TempPlus(tt)),' ^oC'],'VerticalAlignment','bottom','fontsize',16)
    end
    plot(slr,tmCC,'LineWidth',3,'Marker','o','Color','k','MarkerFaceColor', 'k','Markersize',10)

    xlabel('Sea-level change (m)')
    ylabel('Methane emission (T day^-^1)')
    box on
    grid on
    set(gca,'fontsize',nfontsize);  
    xlim([0 1.5])

    if ismember(2,isave)
        outfile='CH4Salt_PB_SLR_Temp';
        set(gcf,'PaperPositionMode','auto') 
        print('-dpng',[path_USEC,outfile,'.png'],'-r300')  
    end
end %ifig
%---------------------------------------------------------------------


%%
%---------------------------------------------------------------------
%CC etc. for the slr scenarios with Temp sensitivity
%---------------------------------------------------------------------
if ismember(3,ifig)
    path_IPCC='/Users/ncai/OneDrive/Database/IPCC/AR6/';
    delimiter=',';temp2008=0.942816;slr2008=0.162998374;
    
    %--prep tmCC--
    warm=[0 TempPlus];
    tmCC_w=[tmCC tmCC_TP]; %#slr: #warm
    [colWarm, rowSLR] = meshgrid(warm(:),slr(:));

    %scenarios
    scenarioTemp={'1_1_9','1_2_6','2_4_5','3_7_0','5_8_5'};
    scenarioSLR={'1-1.9','1-2.6','2-4.5','3-7.0','5-8.5'};
    colorvar=bluewhiteorangered(32); 
    icolor(1,:)=colorvar(4,:); %least 
    icolor(2,:)=colorvar(7,:); 
    icolor(3,:)=colorvar(22,:); 
    icolor(4,:)=colorvar(25,:); 
    icolor(5,:)=colorvar(32,:); %strongest

    for r2=1:length(scenarioTemp)
        %--------temp--------
        tempfile=['panel_a/tas_global_SSP',scenarioTemp{r2},'.csv'];
        fid=fopen([path_IPCC,tempfile],'r');
        hdline=fgetl(fid);
        var_name0=regexp(hdline,',','split');
        nvar=length(var_name0);
        fmtstring=repmat('%s',1,nvar);
        DATA_1=textscan(fid,fmtstring,'Delimiter',delimiter,'HeaderLines',1);
        fclose(fid);
        tyearTemp=str2double(DATA_1{1});
        IpccTemp=str2double(DATA_1{3}); IpccTemp=IpccTemp-temp2008;
    
        %--------slr--------
        slrfile='panel_d/global_sea_level_projected.csv';
        fid=fopen([path_IPCC,slrfile],'r');
        hdline=fgetl(fid);
        var_name0=regexp(hdline,',','split');
        nvar=length(var_name0);
        fmtstring=repmat('%s',1,nvar);
        DATA_1=textscan(fid,fmtstring,'Delimiter',delimiter,'HeaderLines',1);
        fclose(fid);
        tyearSLR=str2double(DATA_1{1});
        
        idx = contains(string(var_name0), scenarioSLR{r2});
        lidx = find(idx);
        clear IpccSLR0
        for r1=1:length(lidx)
            IpccSLR0(:,r1)=str2double(DATA_1{7+r1-1}); 
        end %low-up bound
        if length(lidx)==3
            IpccSLR0=[0.198139399	0.198139399	0.198139399;IpccSLR0];
        else
            IpccSLR0=[0.198139399;IpccSLR0];
        end
        IpccSLR0=IpccSLR0-slr2008;
        tyearSLR=[2016;tyearSLR];
    
        %--------model interp--------
        %--interp IPCC to all years--
        tyearIPCC=tyearTemp;
        for r1=1:length(lidx)
            IpccSLR(:,r1)=interp1(tyearSLR,IpccSLR0(:,r1),tyearIPCC);
        end %low-up bound
    
        for r1=1:length(lidx)
            IpccTMCC(:,r2,r1) = interp2(colWarm, rowSLR, tmCC_w,IpccTemp, IpccSLR(:,r1), 'linear');
        end %low-up bound
    end %r2::scenario

    %--plot scenarios--
    fsize=[1,1,800,400];
    figure('Position',fsize)
    hold on
    for r2=1:length(scenarioTemp)   
        tyear=[2008;tyearTemp];
        %line plot        
        tmp=sum(IpccTMCC(:,r2,2));     
        if tmp>0
            pvar=IpccTMCC(:,r2,2); pvar=[tmCC(1);pvar];
            plot(tyear, pvar,'linewidth',2.5,'Color',icolor(r2,:))
        else
            pvar=IpccTMCC(:,r2,1); pvar=[tmCC(1);pvar];
            plot(tyear, pvar,'linewidth',2.5,'Color',icolor(r2,:))
        end
        xlim([2000 2115])
        ylim([60 115])
        text(2100,pvar(end),['SSP',scenarioSLR{r2}],'VerticalAlignment','middle','fontsize',18)

        %shade plot
        %add 2008 as base
        % spk=[1:8]; slrpoly=[slr(spk) slr(spk(end:-1:1)) slr(spk(1))];
        % parapoly=[tmCC(spk(1:end)); tmCC_TP(spk(end:-1:1),end); tmCC(1)];
        % a=fill(slrpoly,parapoly,[0.8 0.8 0.8]); hold on
        % a.EdgeColor ="none";



        xlabel('Year')
        ylabel('Methane emission (T day^-^1)')
        box on
        grid on
        set(gca,'fontsize',nfontsize);  

    end %r2::scenario

    if ismember(3,isave)
        outfile='CH4Salt_PB_SLR_LPCC';
        set(gcf,'PaperPositionMode','auto') 
        print('-dpng',[path_USEC,outfile,'.png'],'-r300')  
    end
end %ifig
%---------------------------------------------------------------------

%%
%---------------------------------------------------------------------
%SLR for different regions
%---------------------------------------------------------------------
if ismember(4,ifig)
    path_grid='/Users/ncai/OneDrive/Projects/USEC/Grid_v3/';
    regions={'NEC','MAC','SAC'};
    regionsname={'New England Coast','Mid-Atlantic Coast','South-Atlantic Coast'};
    colorR = [0, 0.4470, 0.7410];     % Blue
    colorB = [0.8500, 0.3250, 0.0980]; % Red-orange
    
    fsize=[1,1,800,400];
    figure('Position',fsize)
    hold on
    for r1=1:length(regions)
        regname=['LL',regions{r1},'.area'];
        clear regplg; regplg=load([path_grid,regname]);
        inid=inpolygon(lonlat0(:,1),lonlat0(:,2),regplg(:,1),regplg(:,2));
        regmCC=mCC(inid,:); tregmCC=sum(regmCC,1); %unit: kg per day
        tregmCC=tregmCC/1000; %unit: T per day over the entire selected region
        regmCC_FO=mCC_FO(inid,:); tregmCC_FO=sum(regmCC_FO,1); %unit: kg per day
        tregmCC_FO=tregmCC_FO/1000; %unit: T per day over the entire selected region
        regmCC_SO=mCC_SO(inid,:); tregmCC_SO=sum(regmCC_SO,1); %unit: kg per day
        tregmCC_SO=tregmCC_SO/1000; %unit: T per day over the entire selected region
        plot(slr,tregmCC,'LineWidth',3,'Marker','o','Color','k','MarkerFaceColor', 'k','Markersize',10)  
        plot(slr,tregmCC_SO,'LineWidth',2,'Color',colorR,'Marker','o','MarkerFaceColor',colorR,'Markersize',6); hold on
        plot(slr,tregmCC_FO,'LineWidth',2,'Color',colorB,'Marker','o','MarkerFaceColor', colorB,'Markersize',6)
        
        text(1.5,tregmCC(end),regions{r1},'VerticalAlignment','middle','fontsize',20)

        xlabel('Sea-level change (m)')
        ylabel('Methane emission (T day^-^1)')
        box on
        grid on
        set(gca,'fontsize',nfontsize);  
    end %r1:: pick locations
    xlim([-0.5 1.8])
    ylim([15 30])
    %legend(regionsname,'Location','southwest')

    if ismember(4,isave)
        outfile='CH4Salt_SLR_region_v1';
        set(gcf,'PaperPositionMode','auto') 
        print('-dpng',[path_USEC,outfile,'.png'],'-r300')  
    end
end %ifig
%---------------------------------------------------------------------

%---------------------------------------------------------------------
%SLR for different regions
%---------------------------------------------------------------------
if ismember(5,ifig)


    if ismember(5,isave)
        outfile='CH4Salt_SLR_IPCC_region_v1';
        set(gcf,'PaperPositionMode','auto') 
        print('-dpng',[path_USEC,outfile,'.png'],'-r300')  
    end
end %ifig

%%
%---------------------------------------------------------------------
%SLR for different regions
%---------------------------------------------------------------------
if ismember(6,ifig)
    fsize=[1,1,800,350];
    figure('Position',fsize)
    yyaxis left
    plot(slr(1:end),mmSalt(1:end),'LineWidth',2,'Marker','o','MarkerFaceColor', [0 0.447 0.741],'Markersize',6)
    xlabel('Sea-level change (m)')
    ylabel('Mean salinity (PSU)')

    yyaxis right
    plot(slr(1:end),mmInun(1:end),'LineWidth',2,'Marker','o','MarkerFaceColor', [0.8500, 0.3250, 0.0980],'Markersize',6)
    xlabel('Sea-level change (m)')
    ylabel('Mean inundation (0-1)')

    box on
    grid on
    set(gca,'fontsize',nfontsize);  

    if ismember(6,isave)
        outfile='CH4Salt_PB_SLR_Inun_Salt';
        set(gcf,'PaperPositionMode','auto') 
        print('-dpng',[path_USEC,outfile,'.png'],'-r300')  
    end
end %ifig


% %--------------tmp---------------
% time=0.25:0.25:365;
% nd=1;int=1;starthour=0;keepnan=0;
% for r1=1:6109
%     [~, Rflut0(:,r1)]=Q_range(time,flut0(:,r1),nd,int,starthour,keepnan);
%     [~, Rflut1kp(:,r1)]=Q_range(time,flut1kp(:,r1),nd,int,starthour,keepnan);
% end
% mRflut0=mean(Rflut0,1);%.*area(1,:);
% mRflut1=mean(Rflut1,1);%.*area(1,:);
% mRflut1kp=mean(Rflut1kp,1);%.*area(1,:);
% 
% Aiflut0=sum(mean(iflut0,1).*area(1,:))
% Aiflut1=sum(mean(iflut1,1).*area(1,:))
% Aiflut1kp=sum(mean(iflut1kp,1).*area(1,:))


