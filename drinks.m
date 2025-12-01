function qd=drinks(t,td1s,td1e,td2s,td2e,td3s,td3e,qd1,tmbs,tmbe,tmls,tmle,tmds,tmde,qdb,qdl,qdd);

t=mod(t,1440); % make time periodic

% drinking flux
qd=0;

if (t>=td1s && t<=td1e)
    qd=qd1; % late morning
elseif (t>=td2s && t<=td2e)
    qd=qd1;  % late afternoon
elseif (t>=td3s && t<=td3e)
    qd=qd1;  % late evening
elseif (t>=tmbs && t<=tmbe)
    qd=qdb; % late morning
elseif (t>=tmls && t<=tmle)
    qd=qdl;  % late afternoon
elseif (t>=tmds && t<=tmde)
    qd=qdd;  % late evening
end

end