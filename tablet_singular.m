function mt=tablet_singular(t,tasc,masc)

t=mod(t,1440);

pulse_duration=1.0;    % duration of pulse (min)

if t>=tasc && t<tasc+pulse_duration
    mt=masc/pulse_duration; % (mmol/min)
else
    mt=0;
end
end