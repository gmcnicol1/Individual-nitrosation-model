clc
clear all
close all
format long

%% Parameters

% eating
tmbs=480; % breakfast start time (min)
tmbe=500; % breakfast end time (min)
tmls=720; % lunch start time (min)
tmle=745; % lunch end time (min)
tmds=1080; % dinner start time (min)
tmde=1120; % dinner end time (min)
qmb=0.0126; % breakfast flux rate (L/min)
qml=0.0129; % lunch flux rate (L/min) 
qmd=0.012; % dinner flux rate (L/min)
cEna=1; % nitrate concentration in food (mmol/L) 
cEni=0.025; % nitrite concentration in food (mmol/L)
cEasc=0.5; % ascorbic acid concentration in food (mmol/L)
cEam=0.1; % amines concentration in food (mmol/L)

% drinking
td1s=630; % first beverage start time (min)
td1e=640; % first beverage end time (min) 
td2s=960; % second beverage start time (min)
td2e=970; % second beverage end time (min)
td3s=1320; % third beverage start time (min)
td3e=1330; % third beverage end time (min)
qd1=0.0198; % beverage drinking rate  (L/min)
qdb=0.0126; % breakfast drinking flux rate (L/min)
qdl=0.0129; % lunch drinking flux rate (L/min) 
qdd=0.012; % dinner drinking flux rate (L/min)
cDna=0.25; % nitrate concentration in drinking water (mmol/L) 
cDni=0.01; % nitrite concentration in drinking water (mmol/L) 
cDasc=0; % ascorbic acid concentration in drinking water (mmol/L)
cDam=0; % amines concentration in drinking water (mmol/L)

% vitamin C intake
tasc=[1170]; % time of ascorbic acid supplementation (min) -- lengthen vector to include other supplementation during the day
masc=5.68; % total mass of ascorbic acid supplementation (mmol)

% rates
Rend=0.0007; % endogonous synthesis (mmol/min)

% volumes
VSI=0.8; % volume of small intestine (L)
VP=15; % combined volume of plasma/tissue (L)

% salivary nitrate flux
QSG=0.00084; % salivary secretion rate (L/min)
fret=0.8; % fraction of plasma nitrate retained as nitrate
fSG=0.25; % fraction of nitrate from plasma abosrbed into salivary glands 

% diffusion terms
pSIna=0.1; % transport of nitrate across the small intestinal wall (L/min)
Qc=0.05; % transport of nitrate into the kidneys and into large intestine (L/min) 

%% modified reaction rates functions
% kG
kG0=2.5e-2; % gastric emptying rate (1/min)
VGlp=0.15;   % start of plateau
VGup=0.5;  % end of plateau
kG_left_min=0;     
kG_right_min=0.015; 
steep_left=20;     
steep_right=20;    

% kn, ka
% Parameters
kn0=5e-1; % rate of conversion of nitrite into n-nitroso compounds in stomach (1/mmol/min)
ka0=2.5e-2; % proportional to rate of competitive inhibition by ascorbic acid (1/mmol/min)
Vdecays=0.1; % start of decay
Vdecaye=0.5; % approximate volume where kn, ka approx 0
tau=0.1; % controls rate of exponential decay
steep=5; % controls smoothness of transition

%% simulations 

% Initial conditions [VG; cGna; cGni; cGam; cGnn; cGasc; cSIna; cPna]
VG0=0.1; % initial stomach volume (L)
cGna0=0;
cGni0=0;
cGam0=0;
cGnn0=0;
cGasc0=0;
cSIna0=0;
cPna0=0;
y0=[VG0; cGna0; cGni0; cGam0; cGnn0; cGasc0; cSIna0; cPna0];

tstart=0;
tend=2*1440;              
tspan_total=tend-tstart;
n_intervals=100;
dt=tspan_total/n_intervals;

t=[]; 
y=[];

opts=odeset('Mass',@(t,y) mass_matrix(t,y,VSI,VP),'RelTol',1e-6,'AbsTol',1e-9);

for i=0:n_intervals-1 % solve differential equations, broken into n_intervals
    tspan=[i*dt,(i+1)*dt];
    [tsol,ysol]=ode15s(@(t,y) nitrate_differential_equations(t,y,kG0,cEna,QSG,fret,fSG,pSIna,Qc,kn0,...
        VSI,VP,cEni,cDna,cDni,cEam,cDam,cEasc,cDasc,ka0,tmbs,tmbe,tmls,tmle,tmds,tmde,qmb,qml,qmd,qdb,qdl,qdd,...
        tasc,masc,td1s,td1e,td2s,td2e,td3s,td3e,qd1,Rend,VGlp,VGup,kG_left_min,kG_right_min,steep_left,steep_right,...
        Vdecays,Vdecaye,tau,steep),tspan,y0,opts);

    t=[t;tsol];
    y=[y;ysol];
    y0=ysol(end,:);
end

t=t(:);

kn_all=zeros(size(t));
for k=1:numel(t)
    VG=y(k,1); 
    transition=0.5*(1+tanh(steep*(VG-Vdecays)));
    kn_all(k)=kn0.*exp(-transition.*(VG-Vdecays)/tau);
end

%% remove spin-up
idx=t>=1440;         % keep only post-spin-up
t_plot=t(idx);
y_plot=y(idx,:);
t_rel=t_plot-1440;     % shift to 0-based after spin-up
kn_all_plot=kn_all(idx);
t_hours=t_rel/60;

VG=y_plot(:,1);

QE_vec=zeros(size(t_rel));
QD_vec=zeros(size(t_rel));
for ii=1:length(t_plot)
    QE_vec(ii)=meals(t_rel(ii),tmbs,tmbe,tmls,tmle,tmds,tmde,qmb,qml,qmd);
    QD_vec(ii)=drinks(t_rel(ii),td1s,td1e,td2s,td2e,td3s,td3e,qd1,tmbs,tmbe,tmls,tmle,tmds,tmde,qdb,qdl,qdd);
end

%% figure 1
figure(1);
set(gcf,'Position',[100 0 900 900]);

tlo=tiledlayout(3,2,'Padding','compact','TileSpacing','compact');

% top row
ax1=nexttile(tlo, [1 2]);
plot(t_hours,QE_vec,'-','LineWidth',2); hold on;
plot(t_hours,QD_vec,':','LineWidth',2);
plot(t_hours,QSG*ones(size(t_rel)),'-','LineWidth',1.5);
plot(t_hours,QE_vec+QD_vec+QSG,'color',[0.2 0.2 0.2 0.5],'Linestyle',':','LineWidth',1.5);
xticks(0:4:24); 
xticklabels({'0:00','4:00','8:00','12:00','16:00','20:00','24:00'});
set(ax1,'FontSize',22);
ylabel('$Q$ (L min$^{-1}$)','Interpreter','Latex','FontSize',24);
L=legend({'Meals $Q_E$','Drinks $Q_D$','Saliva $Q_{SG}$','$Q_{E}+Q_{D}+Q_{SG}$'},'Interpreter','latex','Location','northwest','FontSize',16,'Box','on');

set(L,'Units','normalized'); 
pos=get(L,'Position');              
pos(3)=pos(3)*1.05;                 
set(L,'Position',pos);              
grid off;
xlim([min(t_hours) max(t_hours)]);
text(0.92,0.88,'(a)','Units','normalized','Interpreter','latex','FontSize',24);

% middle row
ax2 = nexttile(tlo, [1 2]);
plot(t_hours,VG,'k','LineWidth',1.5);
xticks(0:4:24); 
xticklabels({'0:00','4:00','8:00','12:00','16:00','20:00','24:00'});
set(ax2,'FontSize',22);
xlabel('Time of day','Interpreter','Latex','FontSize',24);
ylabel('$V_{G}$ (L)','Interpreter','Latex','FontSize',24);
grid off; xlim([min(t_hours) max(t_hours)]);
text(0.92,0.88,'(b)','Units','normalized','Interpreter','latex','FontSize',24);

% bottom left
ax3=nexttile(tlo,5); 

Vmin=0;
Vmax=1;
V=linspace(Vmin,Vmax,100);
kG_left=kG_left_min +(kG0-kG_left_min).*0.5.*(1+tanh(steep_left*(V-VGlp)));
kG_right=kG_right_min+(kG0-kG_right_min).*0.5.*(1-tanh(steep_right*(V-VGup)));
kG=min(kG_left,kG_right);

plot(V,kG,'LineWidth',2)
set(gca,'Fontsize',22)
xlabel('$V_{G}$ (L)','Interpreter','Latex','Fontsize',24)
ylabel('$k_{G}$ (mmol L$^{-1}$)','Interpreter','Latex','Fontsize',24)
xlim([Vmin Vmax])
ylim([0 0.04])
grid off
text(0.87,0.88,'(c)','Units','normalized','Interpreter','latex','FontSize',24);

% bottom right
ax4=nexttile(tlo,6); 

transition=0.5*(1+tanh(steep*(V-Vdecays)));
kn=kn0.*exp(-transition.*(V-Vdecays)/tau);
ka=ka0.*exp(-transition.*(V-Vdecays)/tau);

plot(V,kn,'r-','LineWidth',2)
set(gca,'Fontsize',22)
xlabel('$V_{G}$ (L)','Interpreter','Latex','Fontsize',24)
ylabel('$k_{n}$ (mmol L$^{-1}$)','Interpreter','Latex','Fontsize',24)
xlim([Vmin Vmax])
grid off
text(0.87,0.88,'(d)','Units','normalized','Interpreter','latex','FontSize',24);

%% figure 2
figure(2);
set(gcf,'Position',[25 25 900 600]);
tiledlayout(2,2,'Padding','compact','TileSpacing','compact');

pastelcolors=[0.8 0.4 0.4; 0.4 0.6 0.8; 0.4 0.8 0.6; 0.9 0.7 0.4; 0.7 0.5 0.8; 0.8 0.8 0.4];

nexttile(1) % Panel 1: gastric concentrations
yyaxis left
ax=gca;
ax.YColor='k'; 
plot(t_hours,y_plot(:,2).*y_plot(:,1),'-','LineWidth',1.5,'color',pastelcolors(1,:)); hold on; % NO3
plot(t_hours,y_plot(:,4).*y_plot(:,1),'-','LineWidth',1.5,'color',pastelcolors(3,:));          % AAs
plot(t_hours,y_plot(:,6).*y_plot(:,1),'-','LineWidth',1.5,'color',pastelcolors(5,:));          % ASC
ylabel('$m^{(G)}$ (mmol)','Interpreter','Latex','FontSize',24);
xticks(0:6:24); 
xticklabels({'0:00','6:00','12:00','18:00','24:00'});
yyaxis right
ax=gca;
ax.YColor='k'; 
plot(t_hours,y_plot(:,3).*y_plot(:,1),'-','LineWidth',1.5,'color',pastelcolors(2,:));          % NO2
ylabel('$m^{(G)}_{NO_{2}}$ (mmol)','Interpreter','Latex','FontSize',26);
set(gca,'Fontsize',22)
title('(a)','Interpreter','Latex','FontSize',24);
legend({'$m^{(G)}_{NO_{3}}$','$m^{(G)}_{AA}$','$m^{(G)}_{vC}$','$m^{(G)}_{NO_{2}}$'}, ...
    'Interpreter','Latex','FontSize',20,'Location','northwest');
xlim([min(t_hours) max(t_hours)]);

nexttile(2) % Panel 2: nitrate concentration in SI and plasma
plot(t_hours,y_plot(:,7),'LineWidth',1.5); hold on;    % cSIna
plot(t_hours,y_plot(:,8),'LineWidth',1.5);              % cPna
xticks(0:6:24); 
xticklabels({'0:00','6:00','12:00','18:00','24:00'});
set(gca,'Fontsize',22)
ylabel('$c_{NO_{3}}$ (mmol L$^{-1}$)','Interpreter','Latex','FontSize',26);
title('(b)','Interpreter','Latex','FontSize',26);
legend('$c_{NO_{3}}^{(SI)}$','$c_{NO_{3}}^{(P)}$','Interpreter','Latex','Location','northwest','Fontsize',20);
xlim([min(t_hours) max(t_hours)]); grid off;

nexttile(3) % Panel 3: nitrosome formation rate
plot(t_hours,kn_all_plot(:).*y_plot(:,1).*y_plot(:,3).*y_plot(:,4),'k','linewidth',1.5)
xticks(0:6:24); 
xticklabels({'0:00','6:00','12:00','18:00','24:00'});
set(gca,'Fontsize',22)
xlabel('Time of day','Interpreter','Latex','Fontsize',26);
ylabel('$dm^{(G)}_{NN}/dt$ (mmol min$^{-1}$)','Interpreter','Latex','Fontsize',26);
title('(c)','Interpreter','Latex','Fontsize',26);
xlim([min(t_hours) max(t_hours)]); grid off;

nexttile(4) % Panel 4: cumulative nitrosome formation (relative)
plot(t_hours,y_plot(:,5).*y_plot(:,1)-y_plot(1,5).*y_plot(1,1),'k-','linewidth',1.5)
xticks(0:6:24); 
xticklabels({'0:00','6:00','12:00','18:00','24:00'});
set(gca,'Fontsize',22)
xlabel('Time of day','Interpreter','Latex','Fontsize',26);
ylabel('$m_{(G)}^{NN}$ (mmol)','Interpreter','Latex','Fontsize',26);
title('(d)','Interpreter','Latex','Fontsize',26);
xlim([min(t_hours) max(t_hours)]); grid off;

fig=gcf;
fig.Units = 'inches';
fig.Position = [0 0 12.5 8.5];    
fig.PaperUnits = 'inches';
fig.PaperSize = [12.5 8.5];          
fig.PaperPosition = [0 0 12.5 8.5];


