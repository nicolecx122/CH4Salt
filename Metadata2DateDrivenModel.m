clear
close all
clc
addpath '/Users/ncai/OneDrive/Scripts/bin/'
path_CH4Salt='/Users/ncai/OneDrive/Projects/USEC/tests/CH4Salt/';

%1: linear regression; 
%2: random forest from chamber, 2nd order for training; 
%3: random forest from EC + schism salt
%4: random forest from chamber + schism salt/inundation
%5: RF for temp + salt; additional layer of inundation
%6: RF for temp + salt; a step function for inundation
%7: process-based temp + salt + inundation
imethod=7; 

isave=0; %store DD model info
isavemat=0;

%1-3: predictor vs. CH4 flux at chambers
%4: Sal + Temp > CH4 flux
%5: predictor vs. CH4 fluxe at chambers with schism predictors
ifig =[ ]; 
nfontsize=18;    


%------------------------------------------
%load chamber data
%------------------------------------------
if imethod==1 ||imethod==2||imethod==4||imethod==5||imethod==6
%------------------------------------------
path_meta='/Users/ncai/OneDrive/Literature/ref_Biogeochemistry/ref_Elements/ref_C/ref_CH4/Arias-Ortiz_2024GCB_CH4Fluxes_TidalMarshes_ConternimousUS/';
filenameC='MWG_chamber_timeseries.csv';

%--read in head--
fid=fopen([path_meta,filenameC],'r');
paraC_str=fgetl(fid);
fclose(fid);
paraC_str=deblank(paraC_str);
paraC_array=split(paraC_str,','); clear paraC_str
ncol=length(paraC_array); %# of columns in the raw data

%--read in raw data--
fmtstring = repmat('%s', 1, ncol);   
fid=fopen([path_meta,filenameC],'r');
RAWC= textscan(fid, fmtstring ,'Delimiter',',','headerlines',1);
fclose(fid);

%--pick station--
site_id=RAWC{2}; 

%--pick time--
paraC_pk={'sample_year','sample_month','sample_day'};
for k=1:length(paraC_pk)
    pid=find(strcmp(paraC_pk{k},paraC_array));
    time(:,k)=str2double(RAWC{pid}); 
end %k::para_pk

%--pick needed info--
paraC_pk={'ch4_flux','salinity','soil_temperature','water_table_depth','biomass_above','height','co2_flux','n2o_flux'};
paraC_name={'CH_4 flux','Salinity','Soil temperature','Water table depth','Aboveground dry plant mass','Average plant height','CO_2 flux','N_2O flux'};
paraC_unit={'nmol m ^-^2 s^-^1','PSU','^oC','m','g m ^-^2','m','μM m ^-^2 s^-^1','nmol m ^-^2 s^-^1'};
for k=1:length(paraC_pk)
    pid=find(strcmp(paraC_pk{k},paraC_array));
    dataC(:,k)=str2double(RAWC{pid}); 
end %k::para_pk

%--pick predictors from chamber data--
%paraC_:: 1: ch4_flux; 2: salinity; 3: soil_temperature; 4: water_table_depth 5: biomass_above; 6: height; 7: co2_flux; 8: n2o_flux
S0=dataC(:,2);T0=dataC(:,3);AA0=dataC(:,1); h0=dataC(:,4);
aid=find((AA0>0).*(~isnan(h0)));
AA_data1=AA0(aid);h_data1=h0(aid);
vid=find((~isnan(S0)).*(~isnan(T0)).*(AA0>0).*(~isnan(h0)));
%vid=find((~isnan(S0)).*(~isnan(T0)).*(~isnan(AA0)).*(~isnan(h0)));
S_data=S0(vid);T_data=T0(vid);AA_data=AA0(vid);h_data=h0(vid);
vid=find((~isnan(S0)).*(~isnan(T0)).*(AA0>0));
S_data2=S0(vid);T_data2=T0(vid);AA_data2=AA0(vid);

%------------------------------------------
end %imethod==1

%------------------------------------------
%Show major predictors at chamber data
%------------------------------------------
%major predictors vs. FCH4 at chamber data
if ismember(1,ifig)
    vpk=[2 3 4 5 6 7 ];

    fsize=[1,1,1100,1000];
    nfontsize=18;    
    figure('Position',fsize) 

    for vid=vpk
        r2=find(vpk==vid);
        subplot(3,2,r2)
        scatter(dataC(:,vid),dataC(:,1),'.')
        if strcmp('biomass_above',paraC_pk{vid})
            ylim([-1000 1000])
            xlim([0 1000])
        else
            ylim([0 800])
        end
        if r2==3
            ylabel([paraC_name{1},' (',paraC_unit{1},')'])
        end
        title([paraC_name{vid},' (',paraC_unit{vid},')'])
        set(gca,'fontsize',nfontsize); 
    end %r1::vpk
end %ifig

%------------------------------------------
%Bin plots major predictors at chamber data
if ismember(2,ifig)
    vpk=[2 3 4 ];

    fsize=[1,1,600,1000];
    nfontsize=18;    
    figure('Position',fsize) 

    for vid=vpk
        r2=find(vpk==vid);
        subplot(3,1,r2)
        xdata=dataC(:,vid);
        ydata=dataC(:,1);
        
        %grouping
        if r2<3
            xgrp=3:6:33;
            dx=3;
        else
            xgrp=-2.2:0.8:1;
            dx=0.4;
        end
        yydata=nan(length(ydata),length(xgrp));

        %bin
        for r3=1:length(xgrp)
            x1=xgrp(r3)-dx; x2=xgrp(r3)+dx;
            fid=find((xdata>=x1).*(xdata<x2));
            yydata(1:length(fid),r3)=ydata(fid);         
        end %xid::xgrp

        boxplot(yydata,xgrp); 
        ylim([-20 60])
        title([paraC_name{vid},' (',paraC_unit{vid},')'])
        if r2==2
            ylabel([paraC_name{1},' (',paraC_unit{1},')'])
        end
        set(gca,'fontsize',nfontsize);  
    end %r1::vpk
end %ifig

%------------------------------------------
%Bin plots major predictors at chamber data
if ismember(3,ifig)
    
    vpk=[2 3 4 ];

    fsize=[1,1,600,1000];
    nfontsize=18;    
    figure('Position',fsize) 

    for vid=vpk
        r2=find(vpk==vid);
        subplot(3,1,r2)
        xdata=dataC(:,vid);
        ydata=dataC(:,1);
        
        %grouping
        if r2<3
            xgrp=3:6:33;
            dx=3;
        else
            xgrp=-2.2:0.8:1;
            dx=0.4;
        end
        yydata=nan(length(xgrp),1);

        %bin
        for r3=1:length(xgrp)
            x1=xgrp(r3)-dx; x2=xgrp(r3)+dx;
            fid=find((xdata>=x1).*(xdata<x2));
            yydata(r3)=max(ydata(fid),[],'omitnan');         
        end %xid::xgrp

        plot(xgrp,yydata,'-o'); 
        title([paraC_name{vid},' (',paraC_unit{vid},')'])
        if r2==2
            ylabel([paraC_name{1},' (',paraC_unit{1},')'])
        end
        set(gca,'fontsize',nfontsize);  
    end %r1::vpk
end %ifig

%------------------------------------------
%Bin plots major predictors at chamber data
if ismember(4,ifig)    
    vpk=[2 3 ];

    fsize=[1,1,800,700];
    nfontsize=18;    
    figure('Position',fsize) 

    % Create a grid for interpolation
    [Xq, Yq] = meshgrid(linspace(min(S_data), max(S_data), 50), linspace(min(T_data), max(T_data), 50));
    
    % Interpolate z values on the grid
    Zq = griddata(S_data, T_data, AA_data, Xq, Yq, 'cubic');
    
    % Plot contour
    contourf(Xq, Yq, Zq);
    colorbar;
    xlabel([paraC_name{vpk(1)},' (',paraC_unit{vpk(1)},')'])
    ylabel([paraC_name{vpk(2)},' (',paraC_unit{vpk(2)},')'])
    title([paraC_name{1},' (',paraC_unit{1},')'])
    grid on;
    caxis([-20 600]);
    set(gca,'fontsize',nfontsize);      
end %ifig
%------------------------------------------


%%
%------------------------------------------
%load Eddy Covariance data
%------------------------------------------
if imethod==3
%------------------------------------------
path_EC='/Users/ncai/OneDrive/Database/AmeriFlux/';
csvfiles = dir([path_EC, 'AMF*']);

%----read in EC station info----
StationEC={''};

% filenameE='US-Mrm_HH_201201010000_201401010000.csv';
% 
% %--read in head--
% fid=fopen([path_EC,filenameE],'r');
% paraE_str=fgetl(fid);
% fclose(fid);
% paraE_str=deblank(paraE_str);
% paraE_array=split(paraE_str,','); clear paraE_str
% ncol=length(paraE_array); %# of columns in the raw data
% 
% %--read in raw data--
% fmtstring = repmat('%s', 1, ncol);   
% fid=fopen([path_EC,filenameE],'r');
% RAWE= textscan(fid, fmtstring ,'Delimiter',',','headerlines',1);
% fclose(fid);
% 
% %--pick needed info--
% paraE_pk={'FCH4','WTD'};
% 
% for k=1:length(paraE_pk)
%     pid=find(strcmp(paraE_pk{k},paraE_array));
%     dataE(:,k)=str2double(RAWE{pid}); 
% end %k::para_pk
%------------------------------------------
end %imethod==3


%%
%------------------------------------------
%load schism data to fulfill chamber
%------------------------------------------
if imethod==4
%------------------------------------------
%--pick sites within SCHISM_USEC domain--
filenameC='MWG_site_level_pk.csv';

%--read in head--
fid=fopen([path_meta,filenameC],'r');
paraC_str=fgetl(fid);
fclose(fid);
paraC_str=deblank(paraC_str);
paraC_array=split(paraC_str,','); clear paraC_str
ncol=length(paraC_array); %# of columns in the raw data

%--read in raw data--
fmtstring = repmat('%s', 1, ncol);   
fid=fopen([path_meta,filenameC],'r');
RAWC= textscan(fid, fmtstring ,'Delimiter',',','headerlines',1);
fclose(fid);

site_id0=RAWC{1}; [site_uid,ia,~]=unique(site_id0);
site_lonlat(:,1)=str2double(RAWC{2});
site_lonlat(:,2)=str2double(RAWC{3});
site_ulonlat=site_lonlat(ia,:);
bid=find(site_ulonlat(:,1)>-100);
site_pklonlat=site_ulonlat(bid,:);
site_pkid=site_uid(bid);
clear site_uid bid site_ulonlat site_lonlat aid site_id0
utmZone18N = projcrs(26918);
[site_pkxy(:,1), site_pkxy(:,2)] = projfwd(utmZone18N, site_pklonlat(:,2), site_pklonlat(:,1));

%----load xy----
infile='CH4Salt_RS.mat';
load([path_CH4Salt,infile],'xy0')

%----pick nearest  cell for validation----
[site_link, ~] = knnsearch(xy0, site_pkxy, 'K', 1);

%----load bathymetry----
infile='CH4Salt_USEC.depth';
Bathy=load([path_CH4Salt,infile]); 
Bathy=Bathy(:,4);
Bathy(Bathy>15)=15; 
Bathy(Bathy<-5)=-5; 
Bathy=-Bathy; %postive upwards

%----load schism outputs----
infile='CH4Salt_USEC_salt.mat';
load([path_CH4Salt,infile])
infile='CH4Salt_USEC_temp.mat';
load([path_CH4Salt,infile])
infile='CH4Salt_USEC_elev.mat';
load([path_CH4Salt,infile])     
Flut=Elev-Bathy';

var={'Salt','Temp','Flut'}; %{'CC','CTemp','FSalt','MFlut','CArea','CFlux'};
for r1=1:length(var)
    for r2=1:length(site_pkid)
        eval([var{r1},'_pk(:,r2)=',var{r1},'(:,site_link(r2));']);
    end %r2::site_pkid
end %r1::var

%%
%----find coresponding value over time----
FCH4_obs=[];Salt_cb=[]; Temp_cb=[]; Flut_cb=[];Salt_obs=[]; Temp_obs=[]; Flut_obs=[];
for r2=1:length(site_pkid)
    %locating obs at this site
    sid=find(strcmp(site_id,site_pkid{r2}));
    stime=time(sid,:);
    %paraC_:: 1: ch4_flux; 2: salinity; 3: soil_temperature; 4: water_table_depth 5: biomass_above; 6: height; 7: co2_flux; 8: n2o_flux
    sdataC=dataC(sid,1:4);
    %locating model results at obs times
    for r3=1:length(stime)
        FCH4_obs=[FCH4_obs;sdataC(r3,1)];
        for r1=1:length(var)
            eval([var{r1},'_obs=[',var{r1},'_obs; sdataC(r3,r1+1)];']);
        end %r1::var
        ttime=datenum(stime(r3,:)); buffd=0;
        tid=find((tT>=ttime-buffd) &(tT<=ttime+buffd));
        if isempty(tid)
            for r1=1:length(var)
                eval([var{r1},'_cb=[',var{r1},'_cb; nan];']);
            end %r1::var
        else
            for r1=1:length(var)
                eval(['mdata0=mean(',var{r1},'_pk(tid,r2),1);']);
                eval([var{r1},'_cb=[',var{r1},'_cb; mdata0];']);
            end %r1::var
        end %time range       
    end %r3::stime
    clear sid stime sdataC mdata0 
end %r2::site_pkid    
vid=find((~isnan(FCH4_obs)).*(~isnan(Salt_cb)).*(~isnan(Flut_cb)).*(~isnan(Temp_cb)));
FCH4_obs=FCH4_obs(vid);Salt_cb=Salt_cb(vid); Temp_cb=Temp_cb(vid); Flut_cb=Flut(vid);Salt_obs=Salt_obs(vid); Temp_obs=Temp_obs(vid); Flut_obs=Flut_obs(vid);
%------------------------------------------
end %RF for chamber + schism
if ismember(5,ifig)
    fsize=[1,1,600,1000];
    nfontsize=18;    
    figure('Position',fsize) 
    for r1=1:3
        subplot(3,1,r1)
        eval(strcat('scatter(',var{r1},"_cb,FCH4_obs,'.')"))
        xlabel(var{r1})
        ylabel('FCH_4')
        ylim([0 800])
        set(gca,'fontsize',nfontsize); 
    end %r1::vpk
end %ifig

%%
%------------------------------------------
%------------------------------------------
%build Data-driven models
%------------------------------------------
%----linear regression----
if imethod==1 
    % Define an initial guess for T_0 (use mean or median of T_data)
    T_0_guess = 25.6;
    
    % Transform the data for linear regression
    X1 = (T_data - T_0_guess); %.^2;  % (T - T_0)^2
    X2 = S_data;%.^2;  % S^2
    X3 = h_data.^2;  % h^2
    Y = log(AA_data); % Natural log of AA
    
    % Construct design matrix for linear regression
    X = [ones(size(T_data)), X1, X2, X3];
    
    % Perform linear regression using least squares
    b_est = X \ Y; % Solve for parameters
    
    % Extract estimated parameters
    A_0_fit = b_est(1); % A_0 = ln(C_0 * F_0 * M_0)
    k_fit = b_est(2);
    a_fit = b_est(3);
    b_fit = b_est(4);
    
    % Compute individual components
    C_0_F_0_M_0 = exp(A_0_fit); % Since A_0 = ln(C_0 * F_0 * M_0)
    
    % Display results
    fprintf('Estimated Parameters:\n');
    fprintf('k = %.4f\n', k_fit);
    fprintf('a = %.4f\n', a_fit);
    fprintf('b = %.4f\n', b_fit);
    fprintf('C_0 * F_0 * M_0 = %.4f\n', C_0_F_0_M_0);
    
    % Compute predicted log(AA)
    Y_pred = X * b_est;
    
    % Plot comparison
    figure;
    scatter(Y, Y_pred, 'filled');
    hold on;
    plot([-5, 7], [-5, 7], '-', 'Color','k','LineWidth', 2);
    xlabel('Observed ln(FCH_4)');
    ylabel('Predicted ln(FCH_4)');
    title('1^s^t order Linear Regression Fit');
    grid on;
    hold off;
    set(gca,'fontsize',nfontsize);      
    
    % Compute residuals
    residuals = Y - Y_pred;
    
    % Compute R-squared
    SST = sum((Y - mean(Y)).^2);  % Total sum of squares
    SSR = sum(residuals.^2);       % Residual sum of squares
    R2 = 1 - (SSR / SST);          % R-squared
    
    % Compute RMSE (Root Mean Squared Error)
    RMSE = sqrt(mean(residuals.^2));
    
    % Compute MAE (Mean Absolute Error)
    MAE = mean(abs(residuals));
    
    % Compute covariance matrix
    n = length(Y); % Number of data points
    p = size(X, 2); % Number of parameters (including intercept)
    sigma2 = SSR / (n - p); % Estimate of variance
    CovB = sigma2 * inv(X' * X); % Covariance matrix of parameters
    
    % Compute standard errors of estimated coefficients
    SE = sqrt(diag(CovB));
    
    % Compute confidence intervals (95% CI)
    alpha = 0.05; % 95% confidence level
    t_value = tinv(1 - alpha/2, n - p); % t-critical value
    
    CI_lower = b_est - t_value * SE;
    CI_upper = b_est + t_value * SE;
    
    % Display parameter estimates and confidence intervals
    disp('Parameter Estimates with Confidence Intervals:');
    for i = 1:length(b_est)
        fprintf('Param %d: %.4f (95%% CI: %.4f to %.4f)\n', i, b_est(i), CI_lower(i), CI_upper(i));
    end
    
    % Compute t-values
    t_values = b_est ./ SE;
    
    % Compute p-values
    p_values = 2 * (1 - tcdf(abs(t_values), n - p));
    
    % Display t-values and p-values
    disp('Parameter Significance Test:');
    for i = 1:length(b_est)
        fprintf('Param %d: t-value = %.4f, p-value = %.4f\n', i, t_values(i), p_values(i));
    end
    
    % Display fit statistics
    Str=sprintf('R^2 = %.4f\nRMSE = %.4f\nMAE = %.4f',R2,RMSE,MAE);
    text(min(Y)+0.1,7.8,Str,'VerticalAlignment', 'top','HorizontalAlignment','left','FontSize',16)

    % Plot final comparison
    
    CTemp=exp(0.1064*X1);
    FSalt=exp(-0.0192*X2);
    MFlut=exp(-1.2240*X3.^2);
    
    CFlux=2.0561*CTemp.*FSalt.*MFlut;
    figure;
    scatter(AA_data,CFlux, 'filled');
    hold on;

    if isave==1
        save([path_CH4Salt,'CH4Salt_lrModel.mat'],'C_0_F_0_M_0','k','a','b')
    end %isave    
end %imethod==1

%------------------------------------------
%----ramdom forest with chamber----
if imethod>1&&imethod<5
    % === Step 1: Prepare predictors and response ===
    if imethod==2
        X1 = T_data;     % Temperature
        X2 = S_data;                   % Salinity
        X3 = h_data.^2;                % Squared depth
        Y = log(AA_data);%AA_data;% Log-transformed response
    elseif imethod==3

    elseif imethod==4

    end %training data source

    % Combine predictors into a matrix
    X = [X1, X2, X3];  % No intercept column needed for tree models
    
    % === Step 2: Train Random Forest Regressor ===
    rng(1);  % For reproducibility
    nTrees =180;  % Number of trees, for tuning
    rfModel = TreeBagger(nTrees, X, Y, ...
        'Method', 'regression', ...
        'OOBPrediction', 'On', ...
        'MinLeafSize', 1);  % for tuning
    
    % === Step 3: Predict using the trained model ===
    X(:,3) = h_data;
    Y_pred = predict(rfModel, X);
    
    % === Step 4: Evaluate model performance ===
    R2 = 1 - sum((Y - Y_pred).^2) / sum((Y - mean(Y)).^2);
    RMSE = sqrt(mean((Y - Y_pred).^2));
    MAE = mean(abs(Y - Y_pred));
    
    fprintf('Random Forest R² = %.4f\n', R2);
    fprintf('RMSE = %.4f\n', RMSE);
    fprintf('MAE = %.4f\n', MAE);
    
    % === Step 5: Visualization ===
    figure;
    scatter(Y, Y_pred, 25, 'filled');
    hold on;
    plot([-5 10], [-5 10], 'k-','LineWidth',2);  % 1:1 line
    xlabel('Observed ln(FCH_4)');
    ylabel('Predicted ln(FCH_4)');
    title('Random Forest Regression');
    text(-3, 9, sprintf('R^2 = %.3f\nRMSE = %.3f\nMAE = %.3f', R2, RMSE, MAE), ...
        'VerticalAlignment', 'top', 'FontSize', 16);
    %axis tight;
    box on;
    grid on;
    set(gca,'fontsize',nfontsize); 

    figure
    scatter(exp(Y), exp(Y_pred), 25, 'filled');
    xlabel('Observed FCH_4');
    ylabel('Predicted FCH_4');
    box on;
    grid on;
    set(gca,'fontsize',nfontsize);

    oobErrorBaggedEnsemble = oobError(rfModel);
    plot(oobErrorBaggedEnsemble);
    xlabel('Number of grown trees');
    ylabel('Out-of-bag Mean Squared Error');

    % === Step 6: sensitivity tests ===
    X(1:35*32,1)=12;
    for r1=1:35
        X((32*r1-31):32*r1,2)=r1;
        X((32*r1-31):32*r1,3)=-3:0.2:3.2;
    end %1:35
    %X(:,3)=X(:,3).^2;
    lnY=predict(rfModel, X);
    if isavemat==1
        save([path_CH4Salt,'RF_sensitivity.mat'],'X','lnY')
    end
    Y=exp(lnY); Y_matrix=reshape(Y, [32, 35]);
    x_axis = 1:35;              % salt
    y_axis = -3:0.2:3.2;   % flut
    figure
    pcolor(x_axis, y_axis, Y_matrix);
    %shading interp;  % Smooth color shading
    colorbar;
    xlabel('Salinity (PSU)');
    ylabel('Inundation (m)');


    if isave==1
        if imethod==2
            save([path_CH4Salt,'CH4Salt_rfModel_chamber_Flut2.mat'],'rfModel')
        elseif imethod==3
            save([path_CH4Salt,'CH4Salt_rfModel_EC.mat'],'rfModel')
        elseif imethod==4
            save([path_CH4Salt,'CH4Salt_rfModel_chamberplus.mat'],'rfModel')
        end %training data sources
    end %isave
end %imethod==2


%------------------------------------------
%----ramdom forest with chamber----
if imethod==5

    %------------------------------------
    %RF layer 1
    %------------------------------------
    X = h_data1;                % 
    Y = log(AA_data1);%AA_data1; %log(AA_data1);%AA_data;% Log-transformed response

    % === Train Random Forest Regressor ===
    rng(1);  % For reproducibility
    nTrees =280;  % Number of trees, for tuning
    rfModel1 = TreeBagger(nTrees, X, Y, ...
        'Method', 'regression', ...
        'OOBPrediction', 'On', ...
        'MinLeafSize', 1);  % for tuning
    
    % === Predict using the trained model ===
    Y_pred = predict(rfModel1, X);
    
    % === Evaluate model performance ===
    R2 = 1 - sum((Y - Y_pred).^2) / sum((Y - mean(Y)).^2);
    RMSE = sqrt(mean((Y - Y_pred).^2));
    MAE = mean(abs(Y - Y_pred));
    
    fprintf('Random Forest R² = %.4f\n', R2);
    fprintf('RMSE = %.4f\n', RMSE);
    fprintf('MAE = %.4f\n', MAE);
    
    % === Visualization ===
    figure;
    scatter(Y, Y_pred, 25, 'filled');
    hold on;
    plot([-5 10], [-5 10], 'k-','LineWidth',2);  % 1:1 line
    xlabel('Observed ln(FCH_4)');
    ylabel('Predicted ln(FCH_4)');
    title('Random Forest Regression');
    text(-3, 8, sprintf('R^2 = %.3f\nRMSE = %.3f\nMAE = %.3f', R2, RMSE, MAE), ...
        'VerticalAlignment', 'top', 'FontSize', 16);
    %axis tight;
    box on;
    grid on;
    set(gca,'fontsize',nfontsize); 

    figure
    oobErrorBaggedEnsemble = oobError(rfModel1);
    plot(oobErrorBaggedEnsemble);
    xlabel('Number of grown trees');
    ylabel('Out-of-bag Mean Squared Error');
    box on;
    grid on;
    set(gca,'fontsize',nfontsize);

    figure
    scatter(X,Y);hold on
    scatter(X,Y_pred)
    legend('data','prediction')
    xlabel('x'); ylabel('y')
    box on;
    grid on;
    set(gca,'fontsize',nfontsize);


    %------------------------------------
    %RF layer 2
    %------------------------------------
    X1 = T_data;     % Temperature
    X2 = S_data;                   % Salinity
    X3 = predict(rfModel1, h_data);
    Y = log(AA_data);%AA_data;% Log-transformed response    

     % Combine predictors into a matrix
    X = [X1, X2, X3];  % No intercept column needed for tree models

    % === Train Random Forest Regressor ===
    rng(1);  % For reproducibility
    nTrees =280;  % Number of trees, for tuning
    rfModel2 = TreeBagger(nTrees, X, Y, ...
        'Method', 'regression', ...
        'OOBPrediction', 'On', ...
        'MinLeafSize', 1);  % for tuning
    
    % === Predict using the trained model ===
    Y_pred = predict(rfModel2, X);
    
    % === Evaluate model performance ===
    R2 = 1 - sum((Y - Y_pred).^2) / sum((Y - mean(Y)).^2);
    RMSE = sqrt(mean((Y - Y_pred).^2));
    MAE = mean(abs(Y - Y_pred));
    
    fprintf('Random Forest R² = %.4f\n', R2);
    fprintf('RMSE = %.4f\n', RMSE);
    fprintf('MAE = %.4f\n', MAE);

    % === Visualization ===
    figure;
    scatter(Y, Y_pred, 25, 'filled');
    hold on;
    plot([-5 10], [-5 10], 'k-','LineWidth',2);  % 1:1 line
    xlabel('Observed ln(FCH_4)');
    ylabel('Predicted ln(FCH_4)');
    title('Random Forest Regression');
    text(-3, 8, sprintf('R^2 = %.3f\nRMSE = %.3f\nMAE = %.3f', R2, RMSE, MAE), ...
        'VerticalAlignment', 'top', 'FontSize', 16);
    %axis tight;
    box on;
    grid on;
    set(gca,'fontsize',nfontsize); 

    figure
    oobErrorBaggedEnsemble = oobError(rfModel1);
    plot(oobErrorBaggedEnsemble);
    xlabel('Number of grown trees');
    ylabel('Out-of-bag Mean Squared Error');
    box on;
    grid on;
    set(gca,'fontsize',nfontsize);

    figure
    clear X Y
    X(1:35*32,1)=12;
    for r1=1:35
        X((32*r1-31):32*r1,2)=r1;
        X((32*r1-31):32*r1,3)=-3:0.2:3.2;
    end %1:35    
    X(:,3)=predict(rfModel1, X(:,3));
    lnY=predict(rfModel2, X);
    Y=exp(lnY); Y_matrix=reshape(Y, [32, 35]);
    x_axis = 1:35;              % salt
    y_axis = -3:0.2:3.2;   % flut
    pcolor(x_axis, y_axis, Y_matrix);
    %shading interp;  % Smooth color shading
    colorbar;
    xlabel('Salinity (PSU)');
    ylabel('Inundation (m)');

    if isave==1
        save([path_CH4Salt,'CH4Salt_rfModel_2layer.mat'],'rfModel1','rfModel2')
    end %isave
end %imethod==5


%------------------------------------------
%----ramdom forest with chamber----
if imethod==6

    RJump=6; dmin=0; dmax=2.5;

    % === Step 1: Prepare predictors and response ===
    h_data0=h_data; h_data0(:)=1;
    hid=(h_data>=dmin).*(h_data<=dmax);
    h_data0(hid==1)=RJump;

    X1 = T_data;     % Temperature
    X2 = S_data;                   % Salinity
    Y = log(AA_data)-h_data0;


    % Combine predictors into a matrix
    X = [X1, X2];  % No intercept column needed for tree models
    
    % === Step 2: Train Random Forest Regressor ===
    rng(1);  % For reproducibility
    nTrees =280;  % Number of trees, for tuning
    rfModel = TreeBagger(nTrees, X, Y, ...
        'Method', 'regression', ...
        'OOBPrediction', 'On', ...
        'MinLeafSize', 1);  % for tuning
    
    % === Step 3: Predict using the trained model ===
    Y=AA_data;
    Y_pred = predict(rfModel, X);
    Y_pred = exp(Y_pred+h_data0);

    % === Step 4: Evaluate model performance ===
    R2 = 1 - sum((Y - Y_pred).^2) / sum((Y - mean(Y)).^2);
    RMSE = sqrt(mean((Y - Y_pred).^2));
    MAE = mean(abs(Y - Y_pred));
    
    fprintf('Random Forest R² = %.4f\n', R2);
    fprintf('RMSE = %.4f\n', RMSE);
    fprintf('MAE = %.4f\n', MAE);
    
    % === Step 5: Visualization ===
    figure;
    scatter(Y, Y_pred, 25, 'filled');
    hold on;
    plot([0 300], [0 300], 'k-','LineWidth',2);  % 1:1 line
    xlabel('Observed FCH_4');
    ylabel('Predicted FCH_4');
    title('Random Forest Regression');
    text(-3, 9, sprintf('R^2 = %.3f\nRMSE = %.3f\nMAE = %.3f', R2, RMSE, MAE), ...
        'VerticalAlignment', 'top', 'FontSize', 16);
    %axis tight;
    box on;
    grid on;
    set(gca,'fontsize',nfontsize); 

    figure
    oobErrorBaggedEnsemble = oobError(rfModel);
    plot(oobErrorBaggedEnsemble);
    xlabel('Number of grown trees');
    ylabel('Out-of-bag Mean Squared Error');
    box on;
    grid on;
    set(gca,'fontsize',nfontsize);

    % === Step 6: sensitivity tests ===
    fsize=[1,1,1600,1500];
    for ff=1
        figure('Position',fsize)
        for tt=1:30
            ftemp=(ff-1)*6+tt;
            X(1:35*32,1)=ftemp;
            for r1=1:35
                X((32*r1-31):32*r1,2)=r1;
                X((32*r1-31):32*r1,3)=0:1/31:1;
            end %1:35
            X3=RJump*(1-X(:,3)); 
            Y0=predict(rfModel, X(:,1:2));
            Y1=exp(Y0+X3); Y_matrix=reshape(Y1, [32, 35]);
            x_axis = 1:35;              % salt
            y_axis = 0:1/31:1;   % inundation
            subplot(6,5,tt)
            pcolor(x_axis, y_axis, Y_matrix);
            shading interp;  % Smooth color shading
            clim([0 25])
            if tt>25
                xlabel('Salinity (PSU)');
            else
                xticks([])
            end
            if tt==2*5+1
                ylabel('Dry/wet criteria');
            end
            if mod(tt,2)~=1
                yticks([])
            end
            %colorbar
            set(gca,'fontsize',20);        
            title(['Temperature = ',num2str(ftemp),'^oC'],'FontSize',16)
            
        end %tt::subplots
    end %ff::figures
    if isave==1
        save([path_CH4Salt,'CH4Salt_rfModel_FlutStep.mat'],'rfModel')
    end %isave
end %imethod==6



