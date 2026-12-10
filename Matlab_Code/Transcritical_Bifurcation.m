clear; clc; close all;

p.muB=1.3699e-4; p.LB=.411; p.muBV=6.22043e-4;
p.tauB0=1e-6; p.re=.5; p.rd=.1;
p.LP=300.3; p.muP=.002747; p.muPV=.000374955;
p.lP=1.20377e-7; p.lB=1.67739e-6; p.lV=5e-7;
p.LH=6.69852; p.muH=3.79e-5; p.sigma=1/8.34; p.eta=1;
p.deltaI=.04; p.deltaH=.06; p.rI=.02; p.rH=.04;
p.theta=1/1.71; 
p.betaV=2e-11; p.betaB=3.7756e-7; p.betaP=4.52495e-6;
p.betaI=5.93e-7; p.betaD=5.08e-7;
p.qL=.7; p.qU=.3; p.kI=.5; p.kD=.3; p.M=1;
p.rhoNL=.2; p.rhoLN=.2; p.rhoLU=.1; p.rhoUL=.1;
p.xiN=.01; p.xiL=.01; p.xiU=.01;


p.lP_baseline=p.lP;
uP=0.80; 
p.lP=(1-uP)*p.lP_baseline; 
fullLocal=false;
localWidth=5e-7; 
localScale=1e6; 

p.SB=p.LB/p.muB; p.SP=p.LP/p.muP; p.SH=p.LH/p.muH;
p.dB=p.muB+p.muBV; p.dP=p.muP+p.muPV;
p.dE=p.muH+p.sigma; p.dI=p.eta+p.deltaI+p.rI;
p.dH=p.deltaH+p.rH; p.dR=p.xiN+p.xiL+p.xiU+p.muH;
p.cH=p.eta/p.dH; p.cD=(p.deltaI+p.deltaH*p.cH)/p.theta;
p.cR=(p.rI+p.rH*p.cH)/p.dR;
p.K=p.dE*p.dI/p.sigma; p.b=p.betaI+p.betaD*p.cD;
p.tauc=p.dB*p.rd/(p.SB*p.re);
RP=p.lP*p.SP/p.dP; RH=p.b*p.SH/p.K;
RP0=p.lP_baseline*p.SP/p.dP; RB0=p.tauB0/p.tauc;
fprintf('Baseline R_P = %.8g; controlled lambda_P = %.8g; reduction = %.1f%%\n',RP0,p.lP,100*uP);
fprintf('tau_B^c = %.8g; baseline R_B = %.8g\n',p.tauc,p.tauB0/p.tauc);
fprintf('R_P = %.8g; R_H = %.8g\n',RP,RH);

if fullLocal
    RB=linspace(1-localWidth,1+localWidth,401);
else

    RBzoom=1+linspace(0,1e-4,401);
    RB=unique([linspace(.8,1.2,401), RBzoom, 1+logspace(-10,-3,240), ...
        linspace(1-localWidth,1+localWidth,401), 1]);
end
if fullLocal, RB(201)=1; end 
n=numel(RB);
E0=[p.SB;0;0;p.SP;0;p.SH;zeros(7,1)];
Xstar=nan(13,n); alpha0=nan(1,n); alphaStar=nan(1,n);
critical0=nan(1,n);
for j=1:n
    tau=RB(j)*p.tauc;
    J0=jacobianCS(E0,tau,p);
    alpha0(j)=max(real(eig(J0)));
    if RB(j)>=1-localWidth
        if RB(j)==1
            X=E0;
        else
            X=equilibrium(RB(j),p,RP,RH);
        end
        Xstar(:,j)=X;
        alphaStar(j)=max(real(eig(jacobianCS(X,tau,p))));
    end
    if RB(j)==1
        alpha0(j)=0; alphaStar(j)=0;
    end
   
    critical0(j)=(-(p.dB+p.rd)+sqrt((p.dB-p.rd)^2+4*tau*p.SB*p.re))/2;
end

fprintf('Maximum EE residual: %.3g\n',max(arrayfun(@(j) norm(rhs(Xstar(:,j),RB(j)*p.tauc,p),inf),find(isfinite(alphaStar)))));

fig=figure('Color','w','Position',[80 60 1200 900]);
ids=[2 5 11]; labels={'$B_i^*$','$P_i^*$','$H_i^*$','$\alpha(J)$'};
tol=1e-14; c0=[0 .32 .68]; cE=[.78 .25 .10]; xL=[.8 1.2];
loc=RB>=1-localWidth & RB<=1+localWidth & isfinite(alphaStar);
r=RB(loc); z=localScale*(r-1); zL=localScale*localWidth;
a0=alpha0(loc); aE=alphaStar(loc); XX=Xstar(:,loc);

positions=[.085 .58 .38 .36; .58 .58 .38 .36; ...
           .085 .105 .38 .36; .58 .105 .38 .36];
for k=1:4
    pos=positions(k,:);
    ax=axes('Parent',fig,'Units','normalized','Position',pos);
    hold(ax,'on'); box(ax,'on');
    if k<=3
        y0=zeros(1,n); yE=Xstar(ids(k),:);
        yz0=zeros(size(z)); yzE=XX(ids(k),:);
    else
        y0=alpha0; yE=alphaStar; yz0=a0; yzE=aE;
    end
    vals=[y0(:);yE(:);0]; vals=vals(isfinite(vals));
    pad=.10*max(max(vals)-min(vals),1e-15);
    yl=[min(vals)-pad,max(vals)+pad];
    if k==4
        shadeRegions(ax,xL,yl);
    end
    axes(ax);
    h0=plotBranch(RB,y0,alpha0,c0,tol,'DFE');
    hE=plotBranch(RB,yE,alphaStar,cE,tol,'EE');
    xline(ax,1,'--k','HandleVisibility','off');
    if k==4, yline(ax,0,'-k','HandleVisibility','off'); end
    plot(ax,1,0,'ko','MarkerFaceColor','k','MarkerSize',4,'HandleVisibility','off');
    xlim(ax,xL); ylim(ax,yl); xticks(ax,.8:.1:1.2);
    xlabel(ax,{'$R_B$',sprintf('(%c)',char('a'+k-1))},'Interpreter','latex');
    ylabel(ax,labels{k},'Interpreter','latex');
    legend(ax,[h0 hE],{'DFE','EE'},'Location','northwest','AutoUpdate','off');
    set(ax,'FontSize',11,'Layer','top');
    if k==4
        text(ax,1.07,.86*yl(2),'Unstable','HorizontalAlignment','center', ...
            'Color',[.55 0 0],'FontSize',12,'HandleVisibility','off');
        text(ax,.91,.81*yl(1),'Stable','HorizontalAlignment','center', ...
            'Color',[0 .45 0],'FontSize',12,'HandleVisibility','off');
        % Above the zero line and left of R_B=1; below the legend.
        insetPos=[pos(1)+.12*pos(3),pos(2)+.53*pos(4),.31*pos(3),.26*pos(4)];
    else
        % Empty left half, above the DFE and below the legend.
        insetPos=[pos(1)+.12*pos(3),pos(2)+.38*pos(4),.31*pos(3),.34*pos(4)];
    end
    axI=axes('Parent',fig,'Units','normalized','Position',insetPos, ...
        'Color','w','FontSize',8,'Box','on','Layer','top');
    hold(axI,'on');
    zv=[yz0(:);yzE(:);0]; zp=.12*max(max(zv)-min(zv),1e-15);
    zyl=[min(zv)-zp,max(zv)+zp];
    if k==4, shadeRegions(axI,[-zL zL],zyl); end
    plotSigned(axI,z,yz0,a0,c0,'DFE');
    plotSigned(axI,z,yzE,aE,cE,'EE');
    xline(axI,0,'--k','HandleVisibility','off');
    if k==4, yline(axI,0,'-k','HandleVisibility','off'); end
    plot(axI,0,0,'ko','MarkerFaceColor','k','MarkerSize',3,'HandleVisibility','off');
    xlim(axI,[-zL zL]); ylim(axI,zyl); xticks(axI,[-zL 0 zL]);
    yticks(axI,[min(zv),0,max(zv)]);
    ytickformat(axI,'%.2g');
    xlabel(axI,'$10^6(R_B-1)$','Interpreter','latex','FontSize',8);
  
end
prefix='nipah_control80_one_figure';
drawnow;
exportgraphics(fig,[prefix '.png'],'Resolution',300);
exportgraphics(fig,[prefix '.pdf'],'ContentType','vector');
T=array2table([RB(:),(RB(:)*p.tauc),Xstar([2 5 11],:).',alpha0(:),alphaStar(:),critical0(:)], ...
    'VariableNames',{'RB','tauB','Bi_star','Pi_star','Hi_star','alpha_DFE','alpha_EE','lambda_critical_DFE'});
writetable(T,[prefix '_data.csv']);


function X=equilibrium(RB,p,RP,RH)
    tau=RB*p.tauc;
    Bs=p.SB/RB; V=p.muB/tau*(RB-1); Bi=p.rd/p.re*V;
    AP=p.lB*Bi+p.lV*V;
   
    B=p.muP*(1-RP)-AP;
    disc=B^2+4*p.muP*AP;
    phi=2*p.muP*AP/(B+sqrt(disc));
    Ps=p.LP/(p.muP+phi); Pi=phi*Ps/p.dP;
    AH=p.betaB*Bi+p.betaV*V+p.betaP*Pi;
   
    scale=p.SH*AH/(p.K*(1-RH));
    if scale==0
        x=0;
    elseif AH>0
      
        gap=p.K-(p.xiN+p.xiL+p.xiU)*p.cR;
        upper=2*p.LH/gap;
        x=fzero(@(x) humanResidual(x,AH,p),[0 upper],optimset('TolX',1e-13));
    else
        
        weight=p.kI*p.cH+p.kD*p.cD;
        lo=2*scale;
        if weight>0
            lo=max(lo,-0.95*p.M/weight);
        end
        fun=@(x) humanResidual(x,AH,p);
        x=fzero(fun,[lo 0],optimset('TolX',1e-13));
    end
    [~,S]=humanResidual(x,AH,p);
    X=[Bs;Bi;V;Ps;Pi;S;p.cR*x;p.dI*x/p.sigma;x;p.cD*x;p.cH*x];
end

function [G,S]=humanResidual(x,AH,p)
    force=AH+p.b*x;
    m=(p.kI*p.cH*x+p.kD*p.cD*x)/(p.M+p.kI*p.cH*x+p.kD*p.cD*x);
    g1=p.rhoNL*m; g2=p.rhoLN*(1-m);
    g3=p.rhoLU*m; g4=p.rhoUL*(1-m);
    A=[p.muH+force+g1, -g2, 0; ...
       -g1, p.muH+p.qL*force+g2+g3, -g4; ...
       0, -g3, p.muH+p.qU*force+g4];
    S=A\([p.LH;0;0]+[p.xiN;p.xiL;p.xiU]*p.cR*x);
    G=force*[1 p.qL p.qU]*S-p.K*x;
end

function F=rhs(X,tau,p)
  

    Bs=X(1); Bi=X(2); V=X(3); Ps=X(4); Pi=X(5);
    HN=X(6); HL=X(7); HU=X(8); Hr=X(9);
    E=X(10); Hi=X(11); Hd=X(12); Hh=X(13);
    phi=p.lP*Pi+p.lB*Bi+p.lV*V;
    force=p.betaV*V+p.betaB*Bi+p.betaP*Pi+p.betaI*Hi+p.betaD*Hd;
    m=(p.kI*Hh+p.kD*Hd)/(p.M+p.kI*Hh+p.kD*Hd);
    g1=p.rhoNL*m; g2=p.rhoLN*(1-m);
    g3=p.rhoLU*m; g4=p.rhoUL*(1-m);
    F=[p.LB-tau*V*Bs-p.muB*Bs;
       tau*V*Bs-p.dB*Bi;
       p.re*Bi-p.rd*V;
       p.LP-(p.muP+phi)*Ps;
       phi*Ps-p.dP*Pi;
       p.LH+p.xiN*Hr+g2*HL-(p.muH+force+g1)*HN;
       g1*HN+g4*HU+p.xiL*Hr-(g2+g3+p.muH+p.qL*force)*HL;
       g3*HL+p.xiU*Hr-(g4+p.qU*force+p.muH)*HU;
       p.rI*Hi+p.rH*Hh-p.dR*Hr;
       force*(HN+p.qL*HL+p.qU*HU)-p.dE*E;
       p.sigma*E-p.dI*Hi;
       p.deltaI*Hi+p.deltaH*Hh-p.theta*Hd;
       p.eta*Hi-p.dH*Hh];
end

function J=jacobianCS(X,tau,p)
 
    h=1e-20; n=numel(X); J=zeros(n);
    for j=1:n
        Z=complex(X); Z(j)=Z(j)+1i*h;
        J(:,j)=imag(rhs(Z,tau,p))/h;
    end
end

function h=plotBranch(RB,y,alpha,c,tol,name)
    stable=y; unstable=y;
    stable(alpha>=-tol | ~isfinite(alpha))=nan; unstable(alpha<=tol | ~isfinite(alpha))=nan;
  
    stable(RB==1)=y(RB==1); unstable(RB==1)=y(RB==1);
    plot(RB,stable,'-','Color',c,'LineWidth',2,'HandleVisibility','off');
    plot(RB,unstable,'--','Color',c,'LineWidth',2,'HandleVisibility','off');
 
    h=plot(nan,nan,'-','Color',c,'LineWidth',2,'DisplayName',name);
end

function h=plotSigned(ax,z,y,alpha,c,name)
    ys=y; yu=y;
    ys(alpha>=0)=nan; yu(alpha<=0)=nan;
    ys(z==0)=y(z==0); yu(z==0)=y(z==0);
    plot(ax,z,ys,'-','Color',c,'LineWidth',2,'HandleVisibility','off');
    plot(ax,z,yu,'--','Color',c,'LineWidth',2,'HandleVisibility','off');
    h=plot(ax,nan,nan,'-','Color',c,'LineWidth',2,'DisplayName',name);
end


function shadeRegions(ax,xl,yl)
    patch(ax,[xl(1) xl(2) xl(2) xl(1)],[0 0 yl(2) yl(2)], ...
        [1 .94 .94],'EdgeColor','none','HandleVisibility','off');
    patch(ax,[xl(1) xl(2) xl(2) xl(1)],[yl(1) yl(1) 0 0], ...
        [.94 1 .94],'EdgeColor','none','HandleVisibility','off');
end