function dydt=nitrate_differential_equations(t,y,kG0,cEna,QSG,fret,fSG,pSIna,Qc,kn0,...
        VSI,VP,cEni,cDna,cDni,cEam,cDam,cEasc,cDasc,ka0,tmbs,tmbe,tmls,tmle,tmds,tmde,qmb,qml,qmd,qdb,qdl,qdd,...
        tasc,masc,td1s,td1e,td2s,td2e,td3s,td3e,qd1,Rend,VGlp,VGup,kG_left_min,kG_right_min,steep_left,steep_right,...
        Vdecays,Vdecaye,tau,steep)
VG=y(1);
cGna=y(2); 
cGni=y(3); 
cGam=y(4);
cGnn=y(5);
cGasc=y(6);
cSIna=y(7);
cPna=y(8); 

QE=meals(t,tmbs,tmbe,tmls,tmle,tmds,tmde,qmb,qml,qmd);
QD=drinks(t,td1s,td1e,td2s,td2e,td3s,td3e,qd1,tmbs,tmbe,tmls,tmle,tmds,tmde,qdb,qdl,qdd);
if numel(tasc)>1
    MT=tablet_multiple(t,tasc,masc);
else
    MT=tablet_singular(t,tasc,masc);
end

%% variable reaction rates

kG_left=kG_left_min+(kG0-kG_left_min).*0.5.*(1+tanh(steep_left*(VG-VGlp)));
kG_right=kG_right_min+(kG0-kG_right_min).*0.5.*(1-tanh(steep_right*(VG-VGup)));
kG=min(kG_left,kG_right);

transition=0.5*(1+tanh(steep*(VG-Vdecays)));
kn=kn0.*exp(-transition.*(VG-Vdecays)/tau);
ka=ka0.*exp(-transition.*(VG-Vdecays)/tau);

%% stomach
dVGdt=-kG*VG+QE+QD+QSG; % volume

dcGnadt=-kG*VG*cGna+QE*cEna+QD*cDna+QSG*fSG*fret*cPna-cGna.*dVGdt; % nitrate

dcGnidt=-kG*VG*cGni+QE*cEni+QD*cDni+QSG*fSG*(1-fret)*cPna-kn*VG*cGni*cGam-ka*VG*cGasc*cGni-cGni.*dVGdt; % nitrite

dcGamdt=-kG*VG*cGam+QE*cEam+QD*cDam-kn*VG*cGni*cGam-cGam.*dVGdt; % amines

dcGnndt=kn*VG*cGni*cGam-cGnn.*dVGdt; % n-nitrosome

dcGascdt=-kG*VG*cGasc+QE*cEasc+QD*cDasc-ka*VG*cGasc*cGni+MT-cGasc.*dVGdt; % ascorbic acid

%% small intestine

dcSInadt=kG*VG*cGna-pSIna*(cSIna-cPna); % nitrate

%% plasma/tissues

dcPnadt=pSIna*(cSIna-cPna)-Qc*cPna-QSG*fSG*cPna+Rend; % nitrate

dydt=[dVGdt;dcGnadt;dcGnidt;dcGamdt;dcGnndt;dcGascdt;dcSInadt;dcPnadt];
end
