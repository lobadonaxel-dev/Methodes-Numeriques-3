// Chaleur: profils, convergence stable et contre-exemple instable.
Tch=.1; xh=(0:20)'/20; profilsH=[xh,sin(%pi*xh)];
for Tprofil=[.025 .05 .1]
    [xh,Uh,rh,Hh,dth]=chaleurFTCS(20,Tprofil,.4,0);
    profilsH=[profilsH,Uh];
end
refH=exp(-%pi^2*Tch)*sin(%pi*xh);
profilsH=[profilsH,refH];
csvWrite(profilsH,sortie+"chaleur_profils.csv");
scf(2); clf(); plot(profilsH(:,1),profilsH(:,2:6));
xtitle("Diffusion de la chaleur par FTCS","x","u(x,t)");
legend("t=0","t=0.025","t=0.05","t=0.1","Exact a t=0.1"); xgrid();
xs2png(2,sortie+"02_chaleur_profils.png");

tabH=zeros(3,5);
for j=1:3
    N=Ns(j); [xh,Uh,rh,Hh,dth]=chaleurFTCS(N,Tch,.4,0);
    eh=norm(Uh-exp(-%pi^2*Tch)*sin(%pi*xh),%inf);
    tabH(j,1:4)=[N,rh,dth,eh];
end
tabH(1:2,5)=log(tabH(1:2,4)./tabH(2:3,4))/log(2); tabH(3,5)=%nan;
csvWrite(tabH,sortie+"chaleur_convergence.csv");
// Valeur du premier pas Q5 et verification de la mise a jour simultanee Q6.
[xq5,Uq5,rq5,Hq5,dtq5]=chaleurFTCS(4,.4/16,.4,0);
V=[0;0;1;0;0]; V1=V;
V1(2:4)=V(2:4)+.4*(V(1:3)-2*V(2:4)+V(3:5));
V2=V1; V2(2:4)=V1(2:4)+.4*(V1(1:3)-2*V1(2:4)+V1(3:5));
validationH=[Uq5(3),V1(3),V2(3)];
csvWrite(validationH,sortie+"chaleur_controles_pas.csv");
[xs,Us,rs,Hstable,ds]=chaleurFTCS(20,.1,.4,1d-6);
[xi,Ui,ri,Hunstable,di]=chaleurFTCS(20,.1,.6,1d-6);
G19=1-4*ri*sin(19*%pi/40)^2;
csvWrite(Hstable,sortie+"FTCS_norme_stable.csv");
csvWrite(Hunstable,sortie+"FTCS_norme_instable.csv");
csvWrite([rs,ds;ri,di],sortie+"FTCS_pas_de_temps.csv");
scf(3); clf();
plot2d("nl",Hstable(:,1),Hstable(:,2),2);
plot2d("nl",Hunstable(:,1),Hunstable(:,2),5);
xtitle("Stabilite de FTCS","Temps","Norme maximale");
legend("Stable, r cible=0.4","Instable, r cible=0.6"); xgrid();
xs2png(3,sortie+"03_chaleur_stabilite.png");
