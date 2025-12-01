clc;
clear all;
close all;
format long;
beep off;

%% unperturbed parameters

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
tasc=1180; % time of ascorbic acid dose (min)
masc=0*5.68; % mass of ascorbic acid does (mmol)

% salivary nitrate flux
QSG=0.00084; % salivary secretion rate (L/min)

%% modified reaction rates functions
% kG
VGlp=0.15;   % start of plateau
VGup=0.5;  % end of plateau
kG_left_min=0;     
kG_right_min=0.015; 
steep_left=20;     
steep_right=20;    

% kn, ka
% Parameters
Vdecays=0.1; % start of decay
Vdecaye=0.5; % approximate volume where kn, ka approx 0
tau=0.1; % controls rate of exponential decay
steep=5; % controls smoothness of transition
%% Morris method set up

p=100; 
values=linspace(0,1,p); 
delta=1/(p-1); % Morris step in normalized space
num_trajectories=50; % number of trajectories
num_params=10; % number of variables

% Generate unique baseline points
row_baseline=zeros(0,num_params); 
while size(row_baseline,1)<num_trajectories
    new_row=values(randi(p,1,num_params)); 
    if ~ismember(new_row,row_baseline,'rows')
        row_baseline = [row_baseline; new_row];
    end
end

X_baseline=row_baseline;

% Preallocate matrices
X_new=zeros(num_trajectories*(num_params+1), num_params);
perms_all=zeros(num_trajectories, num_params);

% Generate Morris trajectories
for t=1:num_trajectories
    base_sample=X_baseline(t,:);
    X_new((t-1)*(num_params+1)+1,:)=base_sample;
    current_point=base_sample;

    perm=randperm(num_params);       
    perms_all(t,:)=perm;

    for i=1:num_params
        j=perm(i);
        new_point=current_point;

        % Determine step direction: +delta or -delta
        if current_point(j)+delta<=1
            step=delta;           % can step up safely
        elseif current_point(j)-delta>=0
            step=-delta;        % step down if near upper bound
        end

        new_point(j)=current_point(j)+step;
        current_point=new_point;

        X_new((t-1)*(num_params+1)+i+1,:)=current_point;
    end
end
 
%% Sensitivity analysis
 
EE=zeros(num_trajectories,num_params); % elementary effects
EErel=zeros(num_trajectories,num_params); % elementary effects

% parameter bounds [fSG,fR,KG,Kn,Ka,pNASI,sigmaNAP,Qc,VSI,VP]
 
p0=[0.25,0.8,2.5e-2,5e-1,2.5e-2,0.1,0.0007,0.05,0.8,15];
lb=0.75*p0;
ub=1.25*p0;

delta_rescale=(ub-lb)*delta;
 
for t=1:num_trajectories

    base_index=(t-1)*(num_params+1)+1;
    current_params=X_new(base_index,:);
    current_params_rescale=current_params.*(ub-lb)+lb;

    current_output=run_model(current_params_rescale,cEna,QSG,cEni,cDna,cDni,cEam,cDam,cEasc,cDasc,tmbs,tmbe,tmls,tmle,tmds,tmde,qmb,qml,qmd,qdb,qdl,qdd,...
        tasc,masc,td1s,td1e,td2s,td2e,td3s,td3e,qd1,VGlp,VGup,kG_left_min,kG_right_min,steep_left,steep_right,...
        Vdecays,Vdecaye,tau,steep);

    perm=perms_all(t,:); % use the stored permutation

    for i=1:num_params

        j=perm(i); % index of the parameter changed
        next_index=base_index+i;
        next_params=X_new(next_index,:);
        next_params_rescale=next_params.*(ub-lb)+lb;

        next_output=run_model(next_params_rescale,cEna,QSG,cEni,cDna,cDni,cEam,cDam,cEasc,cDasc,tmbs,tmbe,tmls,tmle,tmds,tmde,qmb,qml,qmd,qdb,qdl,qdd,...
            tasc,masc,td1s,td1e,td2s,td2e,td3s,td3e,qd1,VGlp,VGup,kG_left_min,kG_right_min,steep_left,steep_right,...
            Vdecays,Vdecaye,tau,steep);

        delta_real=delta_rescale(j);
        EE(t,j)=(next_output-current_output)/delta_real;
        EErel(t,j)=((next_output-current_output)/current_output)/((next_params_rescale(j)-current_params_rescale(j))/current_params_rescale(j));

        current_params=next_params;
        current_output=next_output;
    end
end

% Compute sensitivity indices
mu=mean(EE,1)'; % mean effect (importance)
muabs=mean(abs(EE),1)'; % absolute mean effect (importance)
sigma=std(EE,1)'; % standard deviation of effect (interactions/non-linearity)
MI=sqrt(sigma.^2+mu.^2); % Morris index

% Compute rel sensitivity indices
murel=mean(EErel,1)'; % mean effect (importance)
muabsrel=mean(abs(EErel),1)'; % absolute mean effect (importance)
sigmarel=std(EErel,1)'; % standard deviation of effect (interactions/non-linearity)
MIrel=sqrt(sigmarel.^2+murel.^2); % Morris index

save('Morris_strength_NNC_formation.mat','mu','muabs','sigma','MI','murel','muabsrel','sigmarel','MIrel','num_params');

%% Model functions

function NNC_formation=run_model(params,cEna,QSG,cEni,cDna,cDni,cEam,cDam,cEasc,cDasc,tmbs,tmbe,tmls,tmle,tmds,tmde,qmb,qml,qmd,qdb,qdl,qdd,...
    tasc,masc,td1s,td1e,td2s,td2e,td3s,td3e,qd1,VGlp,VGup,kG_left_min,kG_right_min,steep_left,steep_right,...
    Vdecays,Vdecaye,tau,steep)
fSG=params(1);
fret=params(2);
kG0=params(3);
kn0=params(4);
ka0=params(5);
pSIna=params(6);
Rend=params(7);
Qc=params(8);
VSI=params(9);
VP=params(10);

y0=[0.1,zeros(1,7)];

tstart=0;
tend=2*1440;
tspan_total=tend-tstart;
n_intervals=250;
dt=tspan_total/n_intervals;

t=[];
y=[];

opts=odeset('Mass',@(t,y) mass_matrix(t,y,VSI,VP),'RelTol',1e-6,'AbsTol',1e-6);

for i=0:n_intervals-1
    tspan=[i*dt,(i+1)*dt];
    [tsol,ysol]=ode15s(@(t,y) nitrate_differential_equations(t,y,kG0,cEna,QSG,fret,fSG,pSIna,Qc,kn0,...
        VSI,VP,cEni,cDna,cDni,cEam,cDam,cEasc,cDasc,ka0,tmbs,tmbe,tmls,tmle,tmds,tmde,qmb,qml,qmd,qdb,qdl,qdd,...
        tasc,masc,td1s,td1e,td2s,td2e,td3s,td3e,qd1,Rend,VGlp,VGup,kG_left_min,kG_right_min,steep_left,steep_right,...
        Vdecays,Vdecaye,tau,steep), ...
        tspan, y0, opts);

    t=[t;tsol];
    y=[y;ysol];
    y0=ysol(end,:);
end

%% remove spin-up
idx=t>=1440;         % keep only post-spin-up
t2=t(idx);
y2=y(idx,:);

NNC_formation=y2(end,5).*y2(end,1)-y2(1,5).*y2(1,1);

end


