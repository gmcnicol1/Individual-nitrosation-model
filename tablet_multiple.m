function mt_total=tablet_multiple(t,tasc_vec,masc_total)
    % Split total mass equally among dose times
    n_doses=length(tasc_vec);
    masc_each=masc_total/n_doses;
    mt_total=0;
    for i=1:n_doses
        mt_total=mt_total+tablet_singular(t,tasc_vec(i),masc_each);
    end
end

