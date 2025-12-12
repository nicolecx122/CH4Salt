clear
close all
clc

addpath '/Users/ncai/OneDrive/Scripts/bin/'
addpath '/Users/ncai/OneDrive/Scripts/bin/m_map/'
addpath '/Users/ncai/OneDrive/Scripts/bin/Mann_Kendall/'
addpath '/Users/ncai/OneDrive/Scripts/bin/Theil_Sen_Regress/'

path_USEC='/Users/ncai/OneDrive/Projects/USEC/tests/CH4Salt/';
path_grid='/Users/ncai/OneDrive/Projects/USEC/Grid_v3/';
path_Inundation='/Users/ncai/OneDrive/Projects/USEC/results/run08a/';

nyear=20; nt=1460;
nfontsize=18;

imethod=7; %1:linear regression; 2:random forest; 5: two-layer RF; 6: FlutStep; 7: process-based temp + salt + inundation

%ifig==1: spatial; 
%ifig==2: temporal
%ifig==3: spatial with zoom-in
%ifig==4: TSeries at selected region: CC vs. marsh area
%ifig==5: TSeries at selected region: CC vs. salt
%ifig==6: TSeries at selected region: CC vs. inundation
%ifig==7: TSeries at selected region: CC vs. temp
%ifig==8: TSeries at selected region: CC vs. all drivers
%ifig==9: PCA for driver analysis
%ifig==10: RF/PC for driver analysis
%[dumped] ifig==11: TSeries bar of each region
%ifig==12: Regression on drivers of seasonal pattern: 
ifig=[12 ]; 
isave=[ ];

isavemat=1; %save key info
iFar=0; %check conditions of remote cells
iSCHISM=1; %load SCHISM outputs for CH4 calc
iCH4=1; %calculate FCH4
iSalt=0; %check salinity, add zonation, estimate contribution from different zones
iFlut=0; %check inundation, tidal range, estimate contribution from different zones
iTSeries=0; %check time series at selected elem

%----load RS----
infile='CH4Salt_RS.mat';
load([path_USEC,infile])
CArea=nan(nt*20,ncell);
for yy=1:nyear
    CArea(((yy-1)*nt+1):(yy*nt),:)=repmat(area(yy,:),nt,1);
end %yy::nyear
tArea=sum(area,2);
mArea=mean(area(1:20,:),1);
tmArea=mean(tArea(1:20),1);

%----load bathymetry----
infile='CH4Salt_USEC.depth';
Bathy=load([path_USEC,infile]); 
Bathy=Bathy(:,4);
Bathy(Bathy>15)=15; 
Bathy(Bathy<-5)=-5; 
Bathy=-Bathy; %postive upwards


if iSCHISM==1
    %----load schism outputs----
    infile='CH4Salt_USEC_salt.mat';
    load([path_USEC,infile])
    infile='CH4Salt_USEC_temp.mat';
    load([path_USEC,infile])
    infile='CH4Salt_USEC_elev.mat';
    load([path_USEC,infile])     
    Flut=Elev-Bathy';
end 


%------------------------------------
%check on remote cells
%------------------------------------
if iFar==1    
    %----load surface water elevation----
    if ~exist('Elev','var')
        infile='CH4Salt_USEC_elev.mat';
        load([path_USEC,infile])   
        Flut=elev-Bathy';
    end

    %------------------------------------
    %counts:
    %～～based on distRS and fraction
    %how many cells are away from schism?
    %how many/percent wetland area is lack of sufficent schism inputs
    %------------------------------------
    critDist=prctile(distRS,90)
    farid=distRS>critDist; nfarCell=sum(farid)
    prctNCell=nfarCell/ncell;
    farArea=area(:,farid);
    prctFarArea=sum(farArea,2)./tArea;


    %------------------------------------
    %～～base on bathy
    %how many cells are likely not frequently inundated
    %------------------------------------
    farBathy=Bathy(farid);
    farFlut=Flut(:,farid); mfarFlut=mean(farFlut,1);

    %rough estimation of local tidal range
    for r1=1:nfarCell
        farTidalR(r1)=prctile(farFlut(:,r1),98)-prctile(farFlut(:,r1),2);
        if mfarFlut(r1)>-farTidalR(r1)/2
            lowhighFar{r1}='Low marsh';
        else
            lowhighFar{r1}='High marsh';
        end 
    end %r1::nfarCell
    LowFarid=mfarFlut>-farTidalR(r1)/2; nlowCell=sum(LowFarid)
    colordata=categorical(lowhighFar);
    HighFarArea=farArea(:,LowFarid==0);
    prctHighFarArea=sum(HighFarArea,2)./tArea;
    LowFarArea=farArea(:,LowFarid);
    prctLowFarArea=sum(LowFarArea,2)./tArea;

    northid=lonlat0(farid,2)>35.5; nnorthCell=sum(northid)
    NorthFarArea=farArea(:,northid);
    prctNorthFarArea=sum(NorthFarArea,2)./tArea;
    SouthFarArea=farArea(:,northid==0);
    prctSouthFarArea=sum(SouthFarArea,2)./tArea;

    fsize=[1,1,1200,1500];
    figure('Position',fsize)
    %geobubble(lonlat0(farid,2),lonlat0(farid,1),mSalt(farid),colordata)
    gb=geobubble(lonlat0(farid,2),lonlat0(farid,1),mArea(farid),colordata);
    gb.SizeLegendTitle='Marsh area';
    geobasemap satellite
    set(gca,'FontSize',nfontsize)

    if iSalt==1
        if ~exist('Salt','var')
            infile='CH4Salt_USEC_salt.mat';
            load([path_USEC,infile])    
        end 
        mSalt=mean(Salt,1);
        farSalt=Salt(:,farid);
    end %iSalt
end %iRS



%------------------------------------
%salinity zonation for further analysis
%------------------------------------
if iSalt==1
    saltdef=[ 0.5 5 18 30 50];
    dfzone={'Tidal fresh','Oligohaline','Mesohaline','Polyhaline','Saltwater'};
    dfzonesp={'F','O','M','P','S'};

    if ~exist('Salt','var')
        infile='CH4Salt_USEC_salt.mat';
        load([path_USEC,infile])    
    end 
    mSalt=mean(Salt,1);
    for r2=1:length(dfzonesp)
        eval(['Salt',dfzonesp{r2},'id=[];']);
    end %r2::dfzonesp
    for r1=1:ncell
        if mSalt(r1)<=saltdef(1)
            Saltzone{r1}=dfzone{1};
            SaltFid=[SaltFid;r1];
        elseif mSalt(r1)<=saltdef(2)
            Saltzone{r1}=dfzone{2};
            SaltOid=[SaltOid;r1];
        elseif mSalt(r1)<=saltdef(3)
            Saltzone{r1}=dfzone{3};
            SaltMid=[SaltMid;r1];
        elseif mSalt(r1)<=saltdef(4)
            Saltzone{r1}=dfzone{4};
            SaltPid=[SaltPid;r1];
        else
            Saltzone{r1}=dfzone{5};
            SaltSid=[SaltSid;r1];
        end %grouping        
    end%r1::ncell
    colordata=categorical(Saltzone);
    sizedata=mArea;

    %load color for salinity zones
    colorvar=bluewhiteorangered(32); 
    icolor(5,:)=colorvar(4,:); %fresh
    icolor(2,:)=colorvar(7,:); %oligo
    icolor(1,:)=colorvar(22,:); %meso
    icolor(3,:)=colorvar(25,:); %poly
    icolor(4,:)=colorvar(32,:); %salt

    fsize=[1,1,1200,1500];
    figure('Position',fsize)
    gb=geobubble(lonlat0(:,2),lonlat0(:,1),sizedata,colordata);
    
    %set(gca,'FontSize',nfontsize)
    geobasemap satellite
    gb.ColorLegendTitle="Salinity zones";
    gb.SizeLegendTitle="Wetland area (m^2)";
    gb.BubbleColorList = icolor;
    set(gca,'FontSize',nfontsize)

    %------calc for each zone----
    for r2=1:length(dfzonesp)
        eval(['tmArea',dfzonesp{r2},'=sum(mArea(1,Salt',dfzonesp{r2},'id),2);']);
        eval(['prctArea',dfzonesp{r2},'=tmArea',dfzonesp{r2},'/tmArea']);
    end %r2::dfzonesp
end %iSalt
%------------------------------------

%------------------------------------
%inundation patterns
%------------------------------------
if iFlut==1
    % %----load surface water elevation----
    % if ~exist('Elev','var')
    %     infile='CH4Salt_USEC_elev.mat';
    %     load([path_USEC,infile])   
    %     Flut=Elev-Bathy';
    % end
    % mFlut=mean(Flut,1);
    % 
    % %rough estimation of local tidal range
    % for r1=1:ncell
    %     TidalR(r1)=prctile(Flut(:,r1),98)-prctile(Flut(:,r1),2);
    %     if mFlut(r1)>-TidalR(r1)/2
    %         lowhigh{r1}='Low marsh';
    %     else
    %         lowhigh{r1}='High marsh';
    %     end 
    % end %r1::nfarCell
    % Lowid=mFlut>-TidalR(r1)/2; nlowCell=sum(Lowid)
    % colordata=categorical(lowhigh);
    % mHighArea=mArea(:,Lowid==0);
    % prctHighArea=sum(mHighArea,2)./tmArea
    % mLowArea=mArea(:,Lowid);
    % prctLowArea=sum(mLowArea,2)./tmArea
end %iFlut
%------------------------------------



%%
if iCH4==1
    if imethod==1    
        dTemp=Temp-25.6;
        DDfile='CH4Salt_FCH4_LR_v2';
        %----linear regression---
        %C(T)=C_0∙e^(k∙〖(T-T_0)〗^n )
        %F(S)=F_0∙e^(a∙S^n )
        %M(h)=M_0∙e^(b∙(h-H)^2 )
        if exist([path_USEC,DDfile,'.mat'],'file')
            load([path_USEC,DDfile,'.mat'])
        else        
            load([path_USEC,'CH4Salt_lrModel.mat'])
            CTemp=exp(k*dTemp);
            FSalt=exp(a*Salt);
            MFlut=exp(b*Flut.^2);

            CFlux=C_0_F_0_M_0*CTemp.*FSalt.*MFlut;
            CC=C_0_F_0_M_0*CTemp.*FSalt.*MFlut.*CArea;
            if isavemat==1
                save([path_USEC,DDfile,'.mat'],'tT','CC','CTemp','FSalt','CFlux','MFlut','CArea','lonlat0','xy0')
            end
        end %exist
    elseif imethod==7 %PB                
        load([path_Inundation,'run08a_RSInundation_6hr.mat'],'mmRSvartt')
        Inun=mmRSvartt; clear mmRSvartt                
        dTemp=Temp;
        DDfile='CH4Salt_FCH4_PB';
        if exist([path_USEC,DDfile,'.mat'],'file')
            load([path_USEC,DDfile,'.mat'])
        else    
            C0=0.25; k=0.085; a=-0.35; b=5;
            CTemp=exp(k*dTemp);
            FSalt=exp(a*Salt);
            MFlut=exp(b*(1-Inun));
            CFlux=C0*CTemp.*FSalt.*MFlut;
            CC=CFlux.*CArea;%unit: nanomol per second
            if isavemat==1
                save([path_USEC,DDfile,'.mat'],'tT','CC','CTemp','FSalt','CFlux','MFlut','CArea','lonlat0','xy0')
            end %isavemat
        end %exist            
    else %RF
        dTemp=Temp;
        if imethod==2
            DDfile='CH4Salt_FCH4_RF_order2';
        elseif imethod==5
            DDfile='CH4Salt_FCH4_RF_2layer';
        elseif imethod==6
            DDfile='CH4Salt_FCH4_RF_FlutStep';
        end

        if exist([path_USEC,DDfile,'.mat'],'file')
            load([path_USEC,DDfile,'.mat'])
        else
            if imethod==2
                load([path_USEC,'CH4Salt_rfModel_chamber_Flut2.mat']) %rf based on chamber only
            elseif imethod==3
                load([path_USEC,'CH4Salt_rfModel_chamberplus.mat']) %rf based on chamber + schism
            elseif imethod==5
                load([path_USEC,'CH4Salt_rfModel_2layer.mat'])
            elseif imethod==6
                load([path_USEC,'CH4Salt_rfModel_FlutStep.mat'])
                load([path_Inundation,'run08a_RSInundation_6hr.mat'],'mmRSvartt')
                Inun=mmRSvartt; clear mmRSvartt
            end
            
            %----random forest-----
            for r1=1:ncell
                if imethod==2
                    X(:,1)=dTemp(:,r1);
                    X(:,2)=Salt(:,r1);
                    X(:,3)=Flut(:,r1);
                    %X(:,3)=X(:,3); 
                    lnCFlux(:,r1)=predict(rfModel, X);
                elseif imethod==5
                    X(:,1)=dTemp(:,r1);
                    X(:,2)=Salt(:,r1);
                    X(:,3)=Flut(:,r1);
                    X(:,3)=predict(rfModel1, X(:,3));
                    lnCFlux(:,r1)=predict(rfModel2, X);
                elseif imethod==6
                    X(:,1)=dTemp(:,r1);
                    X(:,2)=Salt(:,r1);
                    X(:,3)=Inun(:,r1); %use inundation map products
                    RJump=6; 
                    X3=RJump*(1-X(:,3)); 
                    lnCFlux(:,r1)=predict(rfModel, X(:,1:2))+X3;
                end
            end %r1:ncell
            CFlux=exp(lnCFlux);%unit: nanomol per second per m^2
            CC=CFlux.*CArea; %unit: nanomol per second
            if isavemat==1
                save([path_USEC,DDfile,'.mat'],'tT','CC','CFlux','lonlat0','xy0')
            end
        end %exist
    end %imethod

    CC=CC*16*86400/1000000000; %unit: g per day
    mCFlux=mean(CFlux,1); %unit: nanomol per second per m^2
    mSalt=mean(Salt,1);
    mInun=mean(Inun,1);
    mTemp=mean(Temp,1);
    mCC=mean(CC,1)/1000; %unit: kg per day
    tCC=sum(CC,2); %unit: g per day over the entire area
    tCCk=tCC/1000000; %unit: T per day over the entire area
    tmCC=mean(tCC,1)/1000000 %unit: T per day over the entire area
    ttCC=sum(tCC*0.25,1)/20/1e12 %unit: tg per year
    mAreak=mArea/1000000; %unit: km^2
    tAreak=tArea/1000000; %unit: km^2

    %%
    Tselect(:,1)=2007:2020;
    if ismember(1,ifig)
        varname={'mCC','mAreak','mCFlux','mTemp','mSalt','mInun'};
        varstr={'(a) Methane emission (kg day^-^1)','(b) Wetland area (km^2)',...
            '(c) Flux rate (g m^-^2 day^-^1)','(d) Temperature (^oC)','(e) Salinity (PSU)','(f) Inundation (0-1)'};
        vmin=[0 0  0 6 0 0.1];
        vmax=[20 4 20 22 35 0.8];
        fsize=[1,1,1200,1500];
        figure('Position',fsize)
        % gb=geobubble(lonlat0(:,2),lonlat0(:,1),mCC);
        % geobasemap satellite
        % gb.SizeLegendTitle="Methane emission (g C day^-^1)";
        % set(gca,'FontSize',nfontsize)
        for r1=1:length(varname)
            subplot(2,3,r1)
            m_proj('mercator', 'long', [-81.5 -67], 'lat', [30 46]);  % projection for CONUS
            m_gshhs_l('patch', [0.85 0.85 0.85], 'edgecolor', 'none');            % coastlines
            m_grid('box', 'on', 'tickdir', 'in','xtick',3,'ytick',4,'fontsize',18);  % grid lines
            hold on;
            box on
            eval(['mvar=',varname{r1},';']);
            m_scatter(lonlat0(:,1), lonlat0(:,2), 10, mvar(:), 'filled','MarkerFaceAlpha', 0.2);          
            
            title(varstr{r1}) 
            icolor=bl2rd_scaled(80);
            icolor=icolor(1:64,:);
            colormap(icolor)
            colorbar;
            clim([vmin(r1) vmax(r1)])
            set(gca,'FontSize',nfontsize-6)
            set(gcf, 'Color', 'w')
        end %r1::varname
        if ismember(1,isave)
            outfile=['CH4Salt_spatial_v2'];
            set(gcf,'PaperPositionMode','auto') 
            print('-dpng',[path_USEC,outfile,'.png'],'-r300')  
        end
    end %ifig

    %------------------------------------------------------
    %ifig==2: temporal bars
    if ismember(2,ifig)
        TDs=datetime(tT, 'ConvertFrom', 'datenum');
        TMs=month(TDs);
        [G, month_labels] = findgroups(TMs);

        fsize=[1,1,800,600];
        figure('Position',fsize)
        subplot(2,1,1)
        boxplot(tCCk, G, 'Labels', month_labels,'Symbol','.');
        %xlabel('Month')
        title('Methane emission (T day^-^1)')
        month_names = {'Jan', 'Feb', 'Mar', 'Apr', 'May', 'Jun', 'Jul', 'Aug', 'Sep', 'Oct', 'Nov', 'Dec'};
        set(gca, 'XTick', 1:12, 'XTickLabel', month_names);
        box on
        grid on
        set(gca,'FontSize',nfontsize)


        subplot(2,1,2)
        time_left=datenum([2000,6,1]);time_right=datenum([2020,6,31]);
        [tTY, tCCkY,~]=Q_ave_annual(tT,tCCk,0.5);
        yyaxis left
        para=365*tCCkY/1000000;%unit: Tg per year          
        [p, ~, slope,~,~] = robust_MK(Tselect, para(7:end), 0.05);
        ['Total area emission trends:']
        ['p-value is ',num2str(p)]
        [num2str(slope) '(Tg/yr^2)']
        
        bar(tTY-60,para,0.35)
        ylim([0.018 0.04])
        xlim([time_left time_right])  
        ylabel('Methane emission (Tg year^-^1)')

        yyaxis right
        [p, ~, slope,~,~] = robust_MK(Tselect, tAreak(7:end-2), 0.05);
        ['Total area marsh extension trends:']
        ['p-value is ',num2str(p)]
        [num2str(slope) '(km^2/yr)']

        bar(tTY+60,tAreak(1:20),0.35)
        ylim([7075 7325])
        ylabel('Coastal marsh area (km^2)')
        xlim([time_left time_right])  
        
        datetick('x','yyyy','keeplimits')
        box on
        grid on
        set(gca,'FontSize',nfontsize-1)

        if ismember(2,isave)
            outfile=['CH4Salt_temporal_v1'];
            set(gcf,'PaperPositionMode','auto') 
            print('-dpng',[path_USEC,outfile,'.png'],'-r300')  
        end
    end %ifig


    %------------------------------------------------------
    %ifig==3: spatial with zoom-in
    if ismember(3,ifig)
        %base for total emissions
        fsize=[1,1,620,640];
        figure('Position',fsize)
        m_proj('mercator', 'long', [-82 -67], 'lat', [30 46]);  % projection for CONUS
        m_gshhs_l('patch', [0.85 0.85 0.85], 'edgecolor', 'none');            % coastlines
        m_grid('box', 'on', 'tickdir', 'in','xtick',3,'ytick',4,'fontsize',24);  % grid lines
        hold on;
        box on
        m_scatter(lonlat0(:,1), lonlat0(:,2), 25, mCC, 'filled','MarkerFaceAlpha', 0.4);                 
        title('Methane emission (kg day^-^1)') 
        icolor=bl2rd_scaled(80);
        icolor=icolor(1:64,:);
        colormap(icolor)
        colorbar;
        clim([0 25])
        set(gca,'FontSize',nfontsize+2)
        set(gcf, 'Color', 'w')
        if ismember(3,isave)
            outfile=['CH4Salt_mCC_spatial'];
            set(gcf,'PaperPositionMode','auto') 
            print('-dpng',[path_USEC,outfile,'.png'],'-r300')  
        end


        %selected 4 locations         
        sizedata=mAreak;
        mvar=mCC; %mCFlux; 
        mvar(mvar>25)=25; 
        [binIdx, binEdges] = discretize(mvar, 64);
        colordata=categorical(binIdx);
        % latlim=[42.35 43.2;37.75 39.4;35.5 36.01;32.4 33.15];
        % lonlim=[-71.35 -70.35;-77.5 -75.8;-76.31 -75.43;-80.46 -79.45];
        latlim=[39.4 38.25  35.2  32.75 42.8 ];
        lonlim=[-75.5 -76.2 -76.5  -80.1 -70.8 ];
        for r1=1:5 %PIE, DB, CB, APES, CR
            fsize=[1,1,700,1500];
            figure('Position',fsize)
    
            gb=geobubble(lonlat0(:,2),lonlat0(:,1),sizedata,colordata);
            gb.SizeLegendTitle='Marsh area';
            geobasemap satellite
            set(gca,'FontSize',nfontsize+2)
            gb.BubbleColorList = icolor;
            gb.ColorLegendTitle="Flux rate (g m^-^2 day^-^1)";
            gb.SizeLegendTitle="Wetland area (km^2)";
            %geolimits(latlim(r1,:),lonlim(r1,:)) 
            setUniformGeoWindow(latlim(r1),lonlim(r1), 80, 80);

            if ismember(3,isave)
                outfile=['CH4Salt_spatial_pk',num2str(r1)];
                set(gcf,'PaperPositionMode','auto') 
                print('-dpng',[path_USEC,outfile,'.png'],'-r300')  
            end
        end %r1:: pick locations
    end %ifig


    %------------------------------------------------------
    %ifig==4: TSeries bars at selected region: CC vs. marsh area
    if ismember(4,ifig)
        regions={'NEC','MAC','SAC'};
        regionsname={'(a) New England Coast','(b) Mid-Atlantic Coast','(c) South-Atlantic Coast'};
        time_left=datenum([2000,6,1]);time_right=datenum([2020,6,31]);

        fsize=[1,1,800,800];
        figure('Position',fsize)

        for r1=1:length(regions)
            regname=['LL',regions{r1},'.area'];
            clear regplg; regplg=load([path_grid,regname]);
            inid=inpolygon(lonlat0(:,1),lonlat0(:,2),regplg(:,1),regplg(:,2));
            regCC=CC(:,inid); tregCC=sum(regCC,2);
            tregCCk=tregCC/1000000; %unit: T per day over the entire selected region
            [tTY, tregCCkY,~]=Q_ave_annual(tT,tregCCk,0.5);
            tregAreak=sum(area(:,inid),2)/1000000; %unit: km^2
            ['mean area at ',regionsname{r1},' is ' num2str(mean(tregAreak)),' (km^2)']

            subplot(3,1,r1)
            yyaxis left
            para=365*tregCCkY/1000000; %unit: Tg per year          
            [p, ~, slope,~,~] = robust_MK(Tselect, para(7:end), 0.05);
            [regionsname{r1},' emission trends:']
            ['p-value is ',num2str(p)]
            [num2str(slope) '(Tg/yr^2)']

            bar(tTY-60,para,0.35)
            if strcmp('SAC',regions{r1})
                ylim([0.007 0.027])
            elseif strcmp('MAC',regions{r1})
                ylim([0.003 0.0155])
            elseif strcmp('NEC',regions{r1})
                ylim([0.0002 0.0013])
            end
            xlim([time_left time_right])  
            if r1==2
                ylabel('Methane emission (Tg year^-^1)')
            end

            yyaxis right
            [p, ~, slope,~,~] = robust_MK(Tselect, tregAreak(7:end-2), 0.05);
            [regionsname{r1},' marsh extension trends:']
            ['p-value is ',num2str(p)]
            [num2str(slope) '(km^2/yr)']

            bar(tTY+60,tregAreak(1:20),0.35)
            if strcmp('SAC',regions{r1})
                ylim([3650 3850])
            elseif strcmp('MAC',regions{r1})
                ylim([2575 2800])
            elseif strcmp('NEC',regions{r1})
                ylim([300 330])
            end

            if r1==2
                ylabel('Coastal marsh area (km^2)')
            end
            if r1==length(regions)
                datetick('x','yyyy','keeplimits')
            else
                xticks([])
            end
            xlim([time_left time_right])  
            title(regionsname{r1})
    
            box on
            set(gca,'FontSize',nfontsize-1)
        end %r1:: pick locations

        if ismember(4,isave)
            outfile=['CH4Salt_temporal_regions'];
            set(gcf,'PaperPositionMode','auto') 
            print('-dpng',[path_USEC,outfile,'.png'],'-r300')  
        end
    end %ifig


    %------------------------------------------------------
    %ifig==5: TSeries at selected region: CC vs. salt
    if ismember(5,ifig)
        regions={'NEC','MAC','SAC'};
        regionsname={'(a) New England Coast','(b) Mid-Atlantic Coast','(c) South-Atlantic Coast'};
        time_left=datenum([2000,6,1]);time_right=datenum([2020,6,31]);

        fsize=[1,1,800,800];
        figure('Position',fsize)

        for r1=1:length(regions)
            regname=['LL',regions{r1},'.area'];
            clear regplg; regplg=load([path_grid,regname]);
            inid=inpolygon(lonlat0(:,1),lonlat0(:,2),regplg(:,1),regplg(:,2));
            regCC=CC(:,inid); tregCC=sum(regCC,2);
            tregCCk=tregCC/1000000; %unit: T per day over the entire selected region
            [tTY, tregCCkY,~]=Q_ave_annual(tT,tregCCk,0.5);

            regSalt=Salt(:,inid); mregSalt=mean(regSalt,2);
            [~, mregSaltY,~]=Q_ave_annual(tT,mregSalt,0.5);

            subplot(3,1,r1)
            yyaxis left

            para=365*tregCCkY/1000000; %unit: Tg per year
            [p, ~, slope,~,~] = robust_MK(Tselect, para(7:end), 0.05);
            [regionsname{r1},' emission trends:']
            ['p-value is ',num2str(p)]
            [num2str(slope) '(Tg/yr^2)']

            plot(tTY,para,'-o','linewidth',2.5,...
                'MarkerSize', 8, ...
                'MarkerFaceColor',[0, 0.4470, 0.7410]);  
            % bar(tTY-60,365*tregCCkY/1000000,0.35)
            if strcmp('SAC',regions{r1})
                ylim([0.01 0.025])
            elseif strcmp('MAC',regions{r1})
                ylim([0.005 0.0155])
            elseif strcmp('NEC',regions{r1})
                ylim([0.0006 0.0013])
            end
            xlim([time_left time_right])  
            if r1==2
                ylabel('Methane emission (Tg year^-^1)')
            end

            yyaxis right
            [p, ~, slope,~,~] = robust_MK(Tselect, mregSaltY(7:end), 0.05);
            [regionsname{r1},' mean salinity trends:']
            ['p-value is ',num2str(p)]
            [num2str(slope) '(PSU/yr)']

            plot(tTY, mregSaltY, '-o', 'LineWidth', 2.5, ...
                'MarkerSize', 8, ...
                'MarkerFaceColor', [0.8500, 0.3250, 0.0980]);  % reddish-orange
            % bar(tTY+60,mregSaltY,0.35)
            if strcmp('SAC',regions{r1})
                ylim([15 22])
            elseif strcmp('MAC',regions{r1})
                ylim([10 15])
            elseif strcmp('NEC',regions{r1})
                ylim([23 28])
            end

            if r1==2
                ylabel('Regional mean salinity (PSU)')
            end
            if r1==length(regions)
                datetick('x','yyyy','keeplimits')
            else
                xticks([])
            end
            xlim([time_left time_right])  
            title(regionsname{r1})
    
            box on
            set(gca,'FontSize',nfontsize-1)
        end %r1:: pick locations

        if ismember(5,isave)
            outfile=['CH4Salt_temporal_regions_Salt'];
            set(gcf,'PaperPositionMode','auto') 
            print('-dpng',[path_USEC,outfile,'.png'],'-r300')  
        end
    end %ifig


    %------------------------------------------------------
    %ifig==6: TSeries at selected region: CC vs. inundation
    if ismember(6,ifig)
        regions={'NEC','MAC','SAC'};
        regionsname={'(a) New England Coast','(b) Mid-Atlantic Coast','(c) South-Atlantic Coast'};
        time_left=datenum([2000,6,1]);time_right=datenum([2020,6,31]);

        fsize=[1,1,800,800];
        figure('Position',fsize)

        for r1=1:length(regions)
            regname=['LL',regions{r1},'.area'];
            clear regplg; regplg=load([path_grid,regname]);
            inid=inpolygon(lonlat0(:,1),lonlat0(:,2),regplg(:,1),regplg(:,2));
            regCC=CC(:,inid); tregCC=sum(regCC,2);
            tregCCk=tregCC/1000000; %unit: T per day over the entire selected region
            [tTY, tregCCkY,~]=Q_ave_annual(tT,tregCCk,0.5);

            regInun=Inun(:,inid); mregInun=mean(regInun,2);
            [~, mregInunY,~]=Q_ave_annual(tT,mregInun,0.5);

            subplot(3,1,r1)
            yyaxis left
            para=365*tregCCkY/1000000; %unit: Tg per year
            [p, ~, slope,~,~] = robust_MK(Tselect, para(7:end), 0.05);
            [regionsname{r1},' emission trends:']
            ['p-value is ',num2str(p)]
            [num2str(slope) '(Tg/yr^2)']

            plot(tTY,para,'-o','linewidth',2.5,...
                'MarkerSize', 8, ...
                'MarkerFaceColor',[0, 0.4470, 0.7410]);  
            % bar(tTY-60,365*tregCCkY/1000000,0.35)
            if strcmp('SAC',regions{r1})
                ylim([0.01 0.025])
            elseif strcmp('MAC',regions{r1})
                ylim([0.005 0.0155])
            elseif strcmp('NEC',regions{r1})
                ylim([0.0006 0.0013])
            end
            xlim([time_left time_right])  
            if r1==2
                ylabel('Methane emission (Tg year^-^1)')
            end

            yyaxis right
            [p, ~, slope,~,~] = robust_MK(Tselect, mregInunY(7:end), 0.05);
            [regionsname{r1},' mean inundation trends:']
            ['p-value is ',num2str(p)]
            [num2str(-slope) '(/yr)']
            
            plot(tTY, mregInunY, '-o', 'LineWidth', 2.5, ...
                'MarkerSize', 8, ...
                'MarkerFaceColor', [0.8500, 0.3250, 0.0980]);  % reddish-orange
            % bar(tTY+60,mregInunY,0.35)
            if strcmp('SAC',regions{r1})
                ylim([0.3 0.4])
            elseif strcmp('MAC',regions{r1})
                ylim([0.21 0.27])
            elseif strcmp('NEC',regions{r1})
                ylim([0.15 0.2])
            end

            if r1==2
                ylabel('Regional mean inundation condition')
            end
            if r1==length(regions)
                datetick('x','yyyy','keeplimits')
            else
                xticks([])
            end
            xlim([time_left time_right])  
            title(regionsname{r1})
    
            box on
            set(gca,'FontSize',nfontsize-1)
        end %r1:: pick locations

        if ismember(6,isave)
            outfile=['CH4Salt_temporal_regions_Inundation'];
            set(gcf,'PaperPositionMode','auto') 
            print('-dpng',[path_USEC,outfile,'.png'],'-r300')  
        end
    end %ifig


    %------------------------------------------------------
    %ifig==7: TSeries at selected region: CC vs. temperature
    if ismember(7,ifig)
        regions={'NEC','MAC','SAC'};
        regionsname={'(a) New England Coast','(b) Mid-Atlantic Coast','(c) South-Atlantic Coast'};
        time_left=datenum([2000,6,1]);time_right=datenum([2020,6,31]);

        fsize=[1,1,800,800];
        figure('Position',fsize)

        for r1=1:length(regions)
            regname=['LL',regions{r1},'.area'];
            clear regplg; regplg=load([path_grid,regname]);
            inid=inpolygon(lonlat0(:,1),lonlat0(:,2),regplg(:,1),regplg(:,2));
            regCC=CC(:,inid); tregCC=sum(regCC,2);
            tregCCk=tregCC/1000000; %unit: T per day over the entire selected region
            [tTY, tregCCkY,~]=Q_ave_annual(tT,tregCCk,0.5);

            regTemp=Temp(:,inid); mregTemp=mean(regTemp,2);
            [~, mregTempY,~]=Q_ave_annual(tT,mregTemp,0.5);

            subplot(3,1,r1)
            yyaxis left
            para=365*tregCCkY/1000000; %unit: Tg per year
            [p, ~, slope,~,~] = robust_MK(Tselect, para(7:end), 0.05);
            [regionsname{r1},' emission trends:']
            ['p-value is ',num2str(p)]
            [num2str(slope) '(Tg/yr^2)']

            plot(tTY,para,'-o','linewidth',2.5,...
                'MarkerSize', 8, ...
                'MarkerFaceColor',[0, 0.4470, 0.7410]);  
            % bar(tTY-60,365*tregCCkY/1000000,0.35)
            if strcmp('SAC',regions{r1})
                ylim([0.01 0.025])
            elseif strcmp('MAC',regions{r1})
                ylim([0.005 0.0155])
            elseif strcmp('NEC',regions{r1})
                ylim([0.0006 0.0013])
            end
            xlim([time_left time_right])  
            if r1==2
                ylabel('Methane emission (Tg year^-^1)')
            end

            yyaxis right
            [p, ~, slope,~,~] = robust_MK(Tselect, mregTempY(7:end), 0.05);
            [regionsname{r1},' mean temperature trends:']
            ['p-value is ',num2str(p)]
            [num2str(slope) '(^oC/yr)']
            
            plot(tTY, mregTempY, '-o', 'LineWidth', 2.5, ...
                'MarkerSize', 8, ...
                'MarkerFaceColor', [0.8500, 0.3250, 0.0980]);  % reddish-orange
            % bar(tTY+60,mregTempY,0.35)
            if strcmp('SAC',regions{r1})
                ylim([17 20])
            elseif strcmp('MAC',regions{r1})
                ylim([11 14])
            elseif strcmp('NEC',regions{r1})
                ylim([8 11])
            end

            if r1==2
                ylabel('Regional mean temperature (^oC)')
            end
            if r1==length(regions)
                datetick('x','yyyy','keeplimits')
            else
                xticks([])
            end
            xlim([time_left time_right])  
            title(regionsname{r1})
    
            box on
            set(gca,'FontSize',nfontsize-1)
        end %r1:: pick locations

        if ismember(7,isave)
            outfile=['CH4Salt_temporal_regions_temperature'];
            set(gcf,'PaperPositionMode','auto') 
            print('-dpng',[path_USEC,outfile,'.png'],'-r300')  
        end
    end %ifig


     %------------------------------------------------------
    %ifig==8: TSeries at selected region: CC vs. all drivers
    if ismember(8,ifig)
        regions={'NEC','MAC','SAC'};
        regionsname={'(a) New England Coast','(b) Mid-Atlantic Coast','(c) South-Atlantic Coast'};
        time_left=datenum([2000,6,1]);time_right=datenum([2020,6,31]);

        fsize=[1,1,800,800];
        figure('Position',fsize)

        for r1=1:length(regions)
            regname=['LL',regions{r1},'.area'];
            clear regplg; regplg=load([path_grid,regname]);
            inid=inpolygon(lonlat0(:,1),lonlat0(:,2),regplg(:,1),regplg(:,2));
            regCC=CC(:,inid); tregCC=sum(regCC,2);
            tregCCk=tregCC/1000000; %unit: T per day over the entire selected region
            [tTY, tregCCkY,~]=Q_ave_annual(tT,tregCCk,0.5);

            regTemp=Temp(:,inid); mregTemp=mean(regTemp,2);
            [~, mregTempY,~]=Q_ave_annual(tT,mregTemp,0.5);
            regInun=Inun(:,inid); mregInun=mean(regInun,2);
            [~, mregInunY,~]=Q_ave_annual(tT,mregInun,0.5);
            regSalt=Salt(:,inid); mregSalt=mean(regSalt,2);
            [~, mregSaltY,~]=Q_ave_annual(tT,mregSalt,0.5);

            for r2=1:3
                fid=r2+3*(r1-1);
                subplot(3,3,fid)
     
                if r2==1
                    paraX=mregTempY;
                    paraY=mregInunY;
                elseif r2==2
                    paraX=mregTempY;
                    paraY=mregSaltY;
                elseif r2==3
                    paraX=mregInunY;
                    paraY=mregSaltY;
                end
                scatter(paraX,paraY,'filled')
                if r2==2
                    title(regionsname{r1})
                end
                box on
                set(gca,'FontSize',nfontsize-1)
            end %r2::drivers
        end %r1:: pick locations

        if ismember(8,isave)
            outfile=['CH4Salt_temporal_regions_allDrivers'];
            set(gcf,'PaperPositionMode','auto') 
            print('-dpng',[path_USEC,outfile,'.png'],'-r300')  
        end
    end %ifig


    %------------------------------------------------------
    %ifig==9: xx
    if ismember(9,ifig)
        regions={'NEC','MAC','SAC'};
        regionsname={'(a) New England Coast','(b) Mid-Atlantic Coast','(c) South-Atlantic Coast'};

        for r1=1:length(regions)
            regname=['LL',regions{r1},'.area'];
            clear regplg; regplg=load([path_grid,regname]);
            inid=inpolygon(lonlat0(:,1),lonlat0(:,2),regplg(:,1),regplg(:,2));
            regCC=CC(:,inid); tregCC=sum(regCC,2);
            tregCCk(:,r1)=tregCC/1000000; %unit: T per day over the entire selected region
            regTemp=Temp(:,inid); mregTemp(:,r1)=mean(regTemp,2);
            regSalt=Salt(:,inid); mregSalt(:,r1)=mean(regSalt,2);
            regInun=Inun(:,inid); mregInun(:,r1)=mean(regInun,2);
            tregAreak(:,r1)=sum(CArea(:,inid),2)/1000000; %unit: km^2
        end %r1::regions
        X = [mregTemp mregInun mregSalt ];    
        Xz = zscore(X,0,1);   
        [coeff, score, latent, ~, explained] = pca(Xz);
        pc1TSeries = score(:,1);  pc2TSeries=score(:,2); pc3TSeries=score(:,3);  
        pc1Loading = coeff(:,1);  pc2Loading=coeff(:,2); pc3Loading=coeff(:,3);  
        for r2=1:3 %load2PC(region,driver,PC)
            tstr=['load2PC(:,1,r2)=pc',num2str(r2),'Loading(1:length(regions));'];
            eval(tstr)
            tstr=['load2PC(:,2,r2)=pc',num2str(r2),'Loading((1+length(regions)):(2*length(regions)));'];
            eval(tstr)
            tstr=['load2PC(:,3,r2)=pc',num2str(r2),'Loading((2*length(regions)+1):(3*length(regions)));'];
            eval(tstr)            
        end
        scale = sqrt(latent(1:3));

        %----
        fsize=[1,1,800,600];
        figure('Position',fsize)
        scatter3(score(:,1), score(:,2),score(:,3), 8, 'filled', 'MarkerFaceAlpha', 0.18); hold on
        sc=3;
        quiver3(0,0,0, sc*coeff(1,1)*scale(1), sc*coeff(2,1)*scale(1), sc*coeff(3,1)*scale(1), 'Color',[0.85 0.33 0.10], 'LineWidth',4) % PC1
        quiver3(0,0,0, sc*coeff(1,2)*scale(2), sc*coeff(2,2)*scale(2), sc*coeff(3,2)*scale(2), 'Color',[0.00 0.45 0.74], 'LineWidth',4) % PC2
        quiver3(0,0,0, sc*coeff(1,3)*scale(3), sc*coeff(2,3)*scale(3), sc*coeff(3,3)*scale(3), 'Color',[0.9290 0.6940 0.1250], 'LineWidth',4) % PC3
        
        grid on; axis vis3d equal
        xlabel(sprintf('PC1 (%.1f%%)', explained(1)))
        ylabel(sprintf('PC2 (%.1f%%)', explained(2)))
        zlabel(sprintf('PC3 (%.1f%%)', explained(3)))
        title('PC1–PC2–PC3 scatter with principal axes')
        view(20,25)    
        box on
        legend('Data','PC1','PC2','PC3');    
        set(gca,'FontSize',nfontsize-4)

        %----regression plot----
        fsize=[1,1,1200,1200];
        figure('Position',fsize)   
        for r2=1:3            
            for r1=1:length(regions)
                fid=(r1-1)*3+r2;
                subplot(3,3,fid)
                if r2==1
                    mdl = fitlm(pc1TSeries, tregCCk(:,r1));     
                elseif r2==2
                    mdl = fitlm(pc2TSeries, tregCCk(:,r1));  
                elseif r2==3
                    mdl = fitlm(pc3TSeries, tregCCk(:,r1));     
                end %r2

                R2(r1)   = mdl.Rsquared.Ordinary;
                pval(r1) = mdl.Coefficients.pValue(2);
                h = plot(mdl);% h(1) = data; h(2) = fitted line; h(3) = lower CI; h(4) = upper CI
                set(h(2), 'Color', 'k', 'LineWidth', 2.5);
                delete(h(3)); %delete(h(1))
    
                if r1==2&&r2==1
                    ylabel('Methane emissions (T per day)');
                else
                    ylabel([])
                end
                if r1<length(regions)
                    xticks([])
                    xlabel([])
                else
                    if r2==1
                        xlabel('PC1 score');
                    elseif r2==2
                        xlabel('PC2 score');
                    elseif r2==3
                        xlabel('PC3 score');
                    end %r2
                end %xticks/xlabel
                xlim([-10 11])
                if r1==1
                    ytmp=12;
                    ylim([0 12.5])
                elseif r1==2
                    ytmp=95;
                    ylim([0 100])
                elseif r1==3
                    ytmp=150;
                    ylim([0 155])
                end
                tstr=sprintf('R^2 = %.4f \np < 0.001',... %= %.3f', ...
                              mdl.Rsquared.Ordinary); %, mdl.Coefficients.pValue(2));
                text(-9,ytmp,tstr,'HorizontalAlignment','left','VerticalAlignment','top','FontSize',nfontsize-4)
                if r2==2
                    title(regionsname{r1});
                else 
                    title([])
                end
                if fid==3
                    legend('Data','Fit','Location','northeast');
                else
                    legend off
                end
                box on
                set(gca,'FontSize',nfontsize-6)
            end %r1::regions
        end %r2::PC1-3
        if ismember(9,isave)
            outfile=['CH4Salt_PCA_regions_regression'];
            set(gcf,'PaperPositionMode','auto') 
            print('-dpng',[path_USEC,outfile,'.png'],'-r300')  
        end

        %----load plot----
        fsize=[1,1,500,1200];
        figure('Position',fsize)   
        for r1=1:length(regions)
            subplot(3,1,r1)
            paraload=squeeze(load2PC(r1,:,:));%load2PC(region,driver,PC)
            bar(paraload')
            % if r1==3
            %     xticklabels({'Temperature','Inundation','Salinity'})
            % else
            %     xticks([])
            % end
            xticklabels({'Temperature','Inundation','Salinity'})
            
            if r1==2
                
                ylabel('Loadings')
            else
                ylabel([])
            end
            if r1==3
                legend('PC1 = 45.36%','PC2 = 18.69%','PC3 = 12.67%','Location','southeast','fontsize',16)
            end
            ylim([-0.5 0.8])
            title(regionsname{r1})
            box on
            grid on
            set(gca,'FontSize',nfontsize-6)
        end %r1::regions
        if ismember(9,isave)
            outfile=['CH4Salt_PCA_regions_contribution'];
            set(gcf,'PaperPositionMode','auto') 
            print('-dpng',[path_USEC,outfile,'.png'],'-r300')  
        end
        
    end %ifig


    %------------------------------------------------------
    %ifig==10: xx
    if ismember(10,ifig)
        time_left=datenum([2000,6,1]);time_right=datenum([2020,6,31]);

        fsize=[1,1,650,800];
        figure('Position',fsize)

        regions={'NEC','MAC','SAC'};
        regionsname={'New England Coast','Mid-Atlantic Coast','South-Atlantic Coast'};

        for r1=1:length(regions)
            regname=['LL',regions{r1},'.area'];
            clear regplg; regplg=load([path_grid,regname]);
            inid=inpolygon(lonlat0(:,1),lonlat0(:,2),regplg(:,1),regplg(:,2));
            regCC=CC(:,inid); tregCC=sum(regCC,2);
            tregCCk(:,r1)=tregCC/1000000; %unit: T per day over the entire selected region
            regTemp=Temp(:,inid); mregTemp(:,r1)=mean(regTemp,2);
            regSalt=Salt(:,inid); mregSalt(:,r1)=mean(regSalt,2);
            regInun=Inun(:,inid); mregInun(:,r1)=mean(regInun,2);
            tregAreak(:,r1)=sum(CArea(:,inid),2)/1000000; %unit: km^2

            X = [mregTemp(:,r1) mregInun(:,r1) mregSalt(:,r1) ];    
            Y = tregCCk(:,r1);
            nTrees = 100;
            rfModel = TreeBagger(nTrees, X, Y, ...
                'Method', 'regression', ...
                'OOBPrediction', 'On', ...
                'OOBPredictorImportance', 'on');
            importance = rfModel.OOBPermutedPredictorDeltaError;
            RFimp(:,r1) = importance / sum(importance);

            [pcR, pcP]= partialcorr([Y X]); %backup analysis from PC

        end %r1::regions
        
        %plot OOB 
        b = bar(RFimp','stacked');
        for r1=1:length(regionsname)
            b(r1).Labels = compose('%.2f', b(r1).YData);
            b(r1).FontSize = nfontsize-1;
            b(r1).BarWidth=0.6;
        end %regions
        
        ylabel('Normalized out-of-bag (OOB) predictor importance');
        grid on
        box on
        legend({'Temperature','Inundation','Salinity'},'Location','southeast')
        xticklabels(regions)
        ylim([0 1.0001])
        set(gca,'FontSize',nfontsize+0.5)

        if ismember(10,isave)
            outfile=['CH4Salt_OOB_regions'];
            set(gcf,'PaperPositionMode','auto') 
            print('-dpng',[path_USEC,outfile,'.png'],'-r300')  
        end
    end %ifig


    %------------------------------------------------------
    %ifig==11: TSeries bars at selected region: CC vs. marsh area
    if ismember(11,ifig)
        regions={'NEC','MAC','SAC'};
        regionsname={'New England Coast','Mid-Atlantic Coast','South-Atlantic Coast'};
        time_left=datenum([2000,6,1]);time_right=datenum([2020,6,31]);

        fsize=[1,1,800,300];
        figure('Position',fsize)

        for r1=1:length(regions)
            regname=['LL',regions{r1},'.area'];
            clear regplg; regplg=load([path_grid,regname]);
            inid=inpolygon(lonlat0(:,1),lonlat0(:,2),regplg(:,1),regplg(:,2));
            regCC=CC(:,inid); tregCC=sum(regCC,2);
            tregCCk=tregCC/1000000; %unit: T per day over the entire selected region
            [tTY, tregCCkY,~]=Q_ave_annual(tT,tregCCk,0.5);
            tregAreak=sum(area(:,inid),2)/1000000; %unit: km^2
            ttregCCkY(r1,:)=365*tregCCkY/1000000;
            ttregAreak(r1,:)=tregAreak(1:20);
        end %r1:: pick locations

            yyaxis left
            bar(tTY-60,ttregCCkY,0.35,'stacked')
            if strcmp('SAC',regions{r1})
                ylim([0.007 0.027])
            elseif strcmp('MAC',regions{r1})
                ylim([0.003 0.0155])
            elseif strcmp('NEC',regions{r1})
                ylim([0.0002 0.0013])
            end
            xlim([time_left time_right])  
            if r1==2
                ylabel('Methane emission (Tg year^-^1)')
            end

            yyaxis right
            bar(tTY+60,ttregAreak,0.35,'stacked')
            if strcmp('SAC',regions{r1})
                ylim([3650 3850])
            elseif strcmp('MAC',regions{r1})
                ylim([2575 2800])
            elseif strcmp('NEC',regions{r1})
                ylim([300 330])
            end

            if r1==2
                ylabel('Coastal marsh area (km^2)')
            end
            if r1==length(regions)
                datetick('x','yyyy','keeplimits')
            else
                xticks([])
            end
            xlim([time_left time_right])  
            title(regionsname{r1})
    
            box on
            set(gca,'FontSize',nfontsize-1)

        if ismember(4,isave)
            outfile=['CH4Salt_temporal_regions'];
            set(gcf,'PaperPositionMode','auto') 
            print('-dpng',[path_USEC,outfile,'.png'],'-r300')  
        end
    end %ifig


    %------------------------------------------------------
    %ifig==12: xx
    if ismember(12,ifig)
        TDs=datetime(tT, 'ConvertFrom', 'datenum');
        TMs=month(TDs);
        [G, month_labels] = findgroups(TMs);

        fsize=[1,1,1600,600];
        figure('Position',fsize)

        varpk={'salinity','inundation'};
        cdpk={'Low','Moderate','High'};

        for r2=1:2
            if r2==1
                mCho=mInun; %group CFlux based on mInun
            elseif r2==2
                mCho=mSalt; %group CFlux based on mSalt
            end            
            v1=prctile(mCho, 33.333); v2=prctile(mCho, 66.667); 

            for r1=1:3
                subplot(2,3,(r2-1)*3+r1)
                if strcmp(varpk{r2},'salinity')
                    if r1==1
                        vid=mCho<=v1;
                    elseif r1==3
                        vid=mCho>v2;
                    else
                        vid=(mCho>v1).*(mCho<=v2); vid=vid==1;
                    end
                elseif strcmp(varpk{r2},'inundation')
                    if r1==1
                        vid=mCho>v2;
                    elseif r1==3
                        vid=mCho<=v1;
                    else
                        vid=(mCho>v1).*(mCho<=v2); vid=vid==1;
                    end
                end
                vtmp=CFlux(:,vid).*CArea(:,vid); 
                vout=sum(vtmp,2)./sum(CArea(:,vid),2);
                boxplot(vout, G, 'Labels', month_labels,'Symbol','.');hold on
                box on
                grid on
                set(gca,'FontSize',nfontsize-2)
    
                if r1==1
                    ylabel('Flux rate (gm^-^2day^-^1)')
                end
                title([cdpk{r1},' ',varpk{r2}])

                month_names = {'Jan', 'Feb', 'Mar', 'Apr', 'May', 'Jun', 'Jul', 'Aug', 'Sep', 'Oct', 'Nov', 'Dec'};
                set(gca, 'XTick', 1:12, 'XTickLabel', month_names);

            end %r1::3 sub-groups withing one way
        end %r2:: 2 ways to view

        if ismember(12,isave)
            outfile=['CH4Salt_season_zones'];
            set(gcf,'PaperPositionMode','auto') 
            print('-dpng',[path_USEC,outfile,'.png'],'-r300')  
        end
    end %ifig

    %------------------------------------------------------
    %ifig==13: xx
    if ismember(2,ifig)

        time_left=datenum([2000,6,1]);time_right=datenum([2020,6,31]);

        fsize=[1,1,800,700];
        figure('Position',fsize)

    end %ifig



    % if iFar==1
    %     tFarCC=sum(CC(:,farid),2);
    %     prctFarCC=mean(tFarCC,1)/mean(tCC,1)
    % end
    % 
    % if iTSeries==1
    %     var={'tCC'}; %{'tCC','CTemp','FSalt','MFlut'};
    %     varname={'CH4 flux (g day^-^1)'};%{'CH4 flux (g day^-^1)','Temperature impact','Salinity control','Flooding impact'};
    % 
    %     pkid=1435;
    % 
    %     fsize=[1,1,1200,1500];
    %     figure('Position',fsize)
    %     for r1=1:length(varname)
    %         %subplot(4,1,r1)
    %         if r1==1
    %             eval(['plot(tT,',var{r1},')']);
    %         else
    %             eval(['plot(tT,',var{r1},'(:,pkid))']);
    %         end
    %         title(varname{r1})
    % 
    %         xlim([datenum([2010,6,1]),datenum([2010,7,1])])
    % 
    %         if r1==length(varname)
    %             datetick('x','mm/dd/yyyy','keeplimits')
    %         else
    %             datetick('x','','keeplimits')
    %         end
    %         set(gca,'fontsize',nfontsize);  
    %     end
    % end %r1
    % 
    % if iSalt==1
    %     %------calc for each zone----
    %     for r2=1:length(dfzonesp)
    %         eval(['tmCC',dfzonesp{r2},'=sum(mCC(1,Salt',dfzonesp{r2},'id),2);']);
    %         eval(['prctCC',dfzonesp{r2},'=tmCC',dfzonesp{r2},'/tmCC']);
    %     end %r2::dfzonesp
    % end %iSalt
end %iCH4













