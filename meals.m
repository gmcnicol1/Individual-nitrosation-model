function qm=meals(t,tm1s,tm1e,tm2s,tm2e,tm3s,tm3e,qmb,qml,qmd)

t=mod(t,1440); % make time periodic

% meal (eating) flux
qm=0;

if (t>=tm1s && t<=tm1e) 
    qm=qmb;  % Breakfast
elseif (t>=tm2s && t<=tm2e) 
    qm=qml;  % Lunch
elseif (t>=tm3s && t<=tm3e) 
    qm=qmd;  % Dinner
end
end