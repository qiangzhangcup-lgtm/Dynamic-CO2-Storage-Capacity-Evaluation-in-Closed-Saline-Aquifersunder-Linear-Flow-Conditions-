clc
clear all

t_g=xlsread('gasPTA.xlsx','sheet2','A2:A5060'); 
t_w=xlsread('waterPTA.xlsx','sheet2','A2:A8705'); 
qg_ECL=xlsread('waterPTA.xlsx','sheet2','E2:E8705');  %注入
qw_ECL=xlsread('waterPTA.xlsx','sheet2','E2:E8705'); 
Gp=xlsread('gasPTA.xlsx','sheet2','F2:F8705');  % ft3
Wp=xlsread('waterPTA.xlsx','sheet2','F2:F8705'); % bbl
pwin_ECL_g=xlsread('gasPTA.xlsx','sheet2','D2:D8705'); % ECL pave
Pwfin=xlsread('waterPTA.xlsx','sheet2','D2:D8705'); % ECL pave
pbar_ecl_w=xlsread('waterPTA.xlsx','sheet2','B2:B8705'); % ECL pave 
pbar_ecl_g=xlsread('gasPTA.xlsx','sheet2','B2:B8705'); % ECL pave
Sw_ECL_g=xlsread('gasPTA.xlsx','sheet2','C2:C8705'); 
Sw_ECL_w=xlsread('waterPTA.xlsx','sheet2','C2:C8705'); 
Sw_ECL_w=Sw_ECL_w./100;
% 1 means gas, 2 means water
   t=t_w;
   Control=2    %2为定压，1为定产  
   Q1=8000; %max(Q,Q_g)
   P_con=2100; %临界值
   Pi=pbar_ecl_w(1); % (in put) psi initial condition 
   Swi= Sw_ECL_w(1); 
   
    Cw=1E-7; 
    Cp=1E-6;%1e-8
    Cgi=(Pi)^-1;   % for7 g10as model
    k=6;
    wf=150;%9.8E-5; % m, 1ft=0.3048m  井筒面积 0.0017   
    h=400; % m, 1ft=0.3048m
    xm=1000;
    fai=0.07; % fracture porosity
    Bwi=1.02*(1-Cw.*(Pi-1450)); %^1.03;
    ga=0.00003;
    uw=1;  
    ug(1)=0.045628.*(log(Pi)-6.44);       
    Krg(1)=(1-Swi).^1.3; 
    Krw(1)=(Swi).^3;  
     %%     物质平衡法求平均裂缝压力
   tp_MBE(Q1)=0;  tp_MBEa(Q1)=0; 
    Sw_MBE(1)=Swi;  
    Sw_MBEa(1)=Swi;
    Sg_MBE(1)=1-Swi;
    dSw(1)=0;
    pbar_MBE(1)=Pi;
    pbar_MBEa(1)=Pi;
    Cgefmi=(1-Swi).*(Cgi+Cp)-dSw(1);
    Bgi=0.3933.*exp(-5.91E-04.*Pi);
 %%%%%%%%%%%%%%%%%%%平均压力
           error=0.001;
           tspt_MBE(Q1,1)=0;
            bisec=10; % 用二分法时parf的隔根区间为[a,b],其中a=pbarf(i-1)*bisec,b=pbar_MBE(i-1)              
   for i=2:Q1 
            Sw_MBE(i)=Sw_MBE(i-1)-0.001;              
            Sw_MBEa(i)=Sw_MBEa(i-1)-0.001; 
            a=pbar_MBE(i-1)*1.4; x=pbar_MBE(i-1); 
         
          for kk=1:500
            Cg=(x)^-1;    
            Winf_short(i)=Wp(i);          %导入产量数据
            Ginf_short(i)=0;              %注入
          
           Krg(i)=(1-Sw_MBE(i)).^1.3; 
           Bg(i)=0.3933.*exp(-5.91E-04.*x);
           ugx(i)=0.045628.*(log(x)-6.44); 
            % dSw_MBE(i)=-abs((Sw_MBE(i)-Sw_MBE(i-1))./(x-pbar_MBE(i-1)));
            dSw_MBE(i)=0;
            Ce(i)=(1-Sw_MBE(i)).*(Cp+Cg)+dSw_MBE(i);
            innerint_MBE(i)=Krg(i)./ugx(i)./exp(-(ga-Cp).*(Pi-x))./Ce(i);
            tp_MBE1(i,1)=ug(1).*Cgefmi.*trapz(t(1:i),innerint_MBE(1:i));
         
           ywx(i,1)=real(0.194.*sqrt((k./fai./ugx(1)./Cgefmi).*tp_MBE1(i,1)));%求解气相探测半径 
           ywx(i,1)=min(ywx(i,1),xm); 
           Vwinvx(i,1)=ywx(i,1).*wf.*h.*fai;
           Vfi=Vwinvx(i,1);                  
            
           Wfi=Swi*Vfi/Bwi; 
           Gfi=(1-Swi)*Vfi/Bgi;   
            Sg_MBE(i)=(Gfi+Wp(i)).*Bg(i)./(Vfi.*(1-(Cp+Cw).*(Pi-x))); % (3a)
            Sw_MBE(i)=1-Sg_MBE(i);
            pbar_MBE(i)=Pi-(Vfi-(Gfi+Wp(i)).*Bg(i)-Wfi*Bwi)./Vfi./(Cp+Cw); 
            Fx(i)=x-pbar_MBE(i);
             
            Krga(i)=(1-Sw_MBEa(i)).^1.3; 
            Bga(i)=0.3933.*exp(-5.91E-04.*a);
            Cga=a^-1;
            uga(i)=0.045628.*(log(a)-6.44);
           % dSw_MBEa(i)=-abs((Sw_MBEa(i)-Sw_MBEa(i-1))./(a-pbar_MBEa(i-1)));
            dSw_MBEa(i)=0;
            Cea(i)=(1-Sw_MBEa(i)).*(Cp+Cga)+dSw_MBEa(i);
            innerint_MBEa(i)=Krga(i)./uga(i)./exp(-(ga-Cp).*(Pi-a))./Cea(i);
            tp_MBEa(i,1)=ug(1).*Cgefmi.*trapz(t(1:i),innerint_MBEa(1:i));
            ywa(i,1)=real(0.194.*sqrt((k./fai./uga(1)./Cgefmi).*tp_MBEa(i,1)));
            ywa(i,1)=min(ywa(i,1),xm);
          
            Vwinva(i,1)=ywa(i,1).*wf.*h.*fai;
            Vfia=Vwinva(i,1); 
%             Vwinva(i,1)=ywa(i,1).* wf.*h.*fai;
            Wfai=Swi*Vfia/Bwi; 
            Gfai=(1-Swi)*Vfia/Bgi;  
           
            Sg_MBEa(i)=(Gfai+Wp(i)).*Bga(i)./(Vfia.*(1-(Cp+Cw).*(Pi-a)));  
            Sw_MBEa(i)=1-Sg_MBEa(i);
            pbar_MBEa(i)=Pi-(Vfia-(Gfai+Wp(i)).*Bga(i)-Wfai*Bwi)./Vfia./(Cp+Cw);
            Fa(i)=a-pbar_MBEa(i);
                   
            if (Fx==0 | abs(x-a)<(error))
            number_fracture(i)=kk;
            break;
            end

          xs=a-(a-x)*Fa/(Fa-Fx);     
       if abs(x-a)>0.00001
            x=a;
            a=xs;
        else break
        end
          end
           pbar_MBE(i)=x;
   end  
          hold on
            figure (1)
            plot(t(1:Q1),pbar_ecl_w(1:Q1),'+g',t(1:Q1),Pwfin(1:Q1),'.b',t(1:Q1),pbar_MBE(1:Q1),'-m')
            title('three methods to calculate pbar')
            xlabel('time, day');
            ylabel('Pavg, psi');
            legend('pbar ecl','pwin ECL');
            hold on
            figure (2)
            plot(t(1:Q1),Sw_ECL_w(1:Q1),'+g',t(1:Q1), Sw_MBE(1:Q1),'.b')
            title('含水饱和度')
            xlabel('time, day');
            ylabel('Sw');
            legend('Sw ECL','Sw MBE');
    
   %% 特征曲线 
       tspt_MBE(Q1)=0;   tp_MBE(Q1)=0; fg(Q1)=0; 
   for i=2:Q1 
%pbar_MBE(i)=pbar_ecl_w(i);
%Sw_MBE(i)=Sw_ECL_w(i);
%pbar_MBE(i)=pwin_ECL_w(i);
        ug(i)=0.045628.*(log(pbar_MBE(i))-6.44);
        Cg(i)=1./pbar_MBE(i);

        Krg(i)=(1-Sw_MBE(i)).^1.3;%0.16^2.*(1-Sw_MBE(i));%3.67.*Sw_MBE(i).^2-5.3.*Sw_MBE(i)+1.87; 
        Krw(i)=(Sw_MBE(i)).^3;
        Bg(i)=0.3933.*exp(-5.91E-04.*pbar_MBE(i));     
        M(i)=Krw(i)./uw+Krg(i)./ug(i);
        Mi=Krw(1)./uw+0.3.*Krg(1)./ug(1);         
     end
  
     %% 
   %%定压
   if Control==2   
       for i=2:Q1 
        dSw_MBE1(i)=-(Sw_MBE(i)-Sw_MBE(i-1))./(pbar_MBE(i)-pbar_MBE(i-1));
        dSw_MBE1(1)=-(Sw_MBE(2)-Sw_MBE(1))./(pbar_MBE(2)-pbar_MBE(1));
        Ce(i)=(1-Sw_MBE(i)).*(Cp+Cg(i))+dSw_MBE1(i);
        Cei=(1-Swi).*(Cp+Cgi)+dSw_MBE1(1);
       
        innerint_MBE(i)=Krg(i)./ug(i).*exp(-(ga-Cp).*(Pi-pbar_MBE(i)))./Ce(i);       
        tp_MBE(i)=ug(1).*Cei.*trapz(t(1:i),innerint_MBE(1:i));%
  %下面计算变压条件下线性流阶段拟压力 
  %叠加项下标
    Pi=1450;
    NN=1:1000;
    pi_con=Pi+(P_con-Pi)/(length(NN)).*NN;
    Sw_1=-2.8E-06.*pi_con+ 0.79;%-3E-06.*pdiscrete+0.7042;%=-0.00065.*pdiscrete+1.642;%-2E-5.*pdiscrete+0.4234;%=-2E-13.*pdiscretexp3+3E-10.*pdiscretexp2+3E-07.*pdiscrete+0.3992;%-5.91E-15.*pdiscretexp4 + 6E-11.*pdiscretexp3 - 2E-07.*pdiscretexp2 + 0.0003.*pdiscrete + 0.2273;%-2E-05.*pdiscrete+0.4231(平均压力);
    Bg_d1=0.3933.*exp(-5.91E-04.*pi_con);
    ug_d1=0.045628.*(log(pi_con)-6.44);
    Krg_d1=(1-Sw_1).^1.3;%3.6621.*S
    innerppg_CON=exp(-ga.*(Pi-pi_con)).*Krg_d1./ug_d1./Bg_d1;%innerppwi=uw.*Bwi./kmi.*km.*krj,m./uw./Bw,m
    ppi_con=Bgi.*ug(1).*trapz(pi_con,innerppg_CON);    

    N0=1:1000;
    pi_dis0=Pi+(Pwfin(i)-Pi)/(length(N0)).*N0; % discreticize pressure from pbarf to pi
    Sw_2=-3E-06.*pi_dis0+ 0.79;%-3E-06.*pdiscrete+0.7042;%=-0.00065.*pdiscrete+1.642;%-2E-5.*pdiscrete+0.4234;%=-2E-13.*pdiscretexp3+3E-10.*pdiscretexp2+3E-07.*pdiscrete+0.3992;%-5.91E-15.*pdiscretexp4 + 6E-11.*pdiscretexp3 - 2E-07.*pdiscretexp2 + 0.0003.*pdiscrete + 0.2273;%-2E-05.*pdiscrete+0.4231(平均压力);
    Bg_d2=0.3933.*exp(-5.91E-04.*pi_dis0);
    ug_d2=0.045628.*(log(pi_dis0)-6.44);
    Krg_d2=(1-Sw_2).^1.3;%3.6621.*Sw_discretexp2-5.2586.*Sw_discrete+1.8692;
    innerppwf=Krg_d2./ug_d2./Bg_d2.*exp(-(ga).*(Pi-pi_dis0));
    fg(i)=ug(1).*Bgi.*trapz(pi_dis0,innerppwf)./ppi_con;
  
    deltafg(i)=fg(i)-fg(i-1);%鍏紡14
    sumg_ILAF(i)=0;
    for k0=1:(i-1)
        sumg_ILAF(i)=sumg_ILAF(i)+deltafg(k0+1)./sqrt(tp_MBE(i)-tp_MBE(k0));
    end
    intg_ILAF(i)=trapz(t(1:i),sumg_ILAF(1:i));
    %31.3=5.575*5.61458
    gg=k/fai/Cei/ug(1);
    qg_ILAF(i)=0.1605.*ppi_con.*k.*wf.*h./ug(1)./Bgi./(3.1415.*(gg)).^0.5.*sumg_ILAF(i); % qginf_ANA(i)=ppgi.*xf_set.*h.*sqrt(km.*fai_m.*ug(1).*Cg,efm(i))./delta_g./ug(1)./Bgi.*sumg_NR(i)
    Gg_ILAF(i)=0.1605.*ppi_con.*k.*wf.*h./ug(1)./Bgi./(3.1415.*(gg)).^0.5.*intg_ILAF(i);
 %下面计算变压条件下边界控制流阶段拟压力 
    
    CC=k/fai/Cei/ug(1)/xm^2;
    if i==3000
        disp(i);
    end
    sumg_BDF(i)=0;
       for k1=1:(i-1) 
        summ2w(i)=0; 
        for n=1:100
        summ2w(i)=summ2w(i)+exp(-0.0065.*((2*n-1)*3.1416/2)^2.*CC.*(tp_MBE(i)-tp_MBE(k1)));
        end 
      sumg_BDF(i)=sumg_BDF(i)+deltafg(k1+1).*summ2w(i);
    end
     qg_BDF(i)=0.0128.*ppi_con.*wf.*h.*k/xm/Bgi./ug(1).*sumg_BDF(i);   
     intg(i)=trapz(t(1:i),sumg_BDF(1:i));
     Gg_BDF(i)=0.0128.*ppi_con.*wf.*h.*k/xm/Bgi./ug(1).*intg(i);
     
%      tspt_MBE(i,1)=sumg_BDF(i);
     
    %下面是变产量的叠加拟时间
    for j1=2:i
    tspt_MBE(i,1)=tspt_MBE(i,1)+(qg_ECL(j1)-qg_ECL(j1-1))*(tp_MBE(i)-tp_MBE(j1-1))/(qg_ECL(i));
    % TR(i,1)=TR(i,1)+(qw_CMG(j1)-qw_CMG(j1-1))*1773.85/2*xf_set/pi^2/kf_set/wf/h*exp(-pi^2*0.00870599*kf_set/fai/xf_set^2*(tp_CMG(i)-tp_CMG(j1-1)))/qw_CMG(i);
    end  
      RNP(i)=fg(i).*ppi_con./qg_ECL(i);
                            DRNP(i,1)=(RNP(i)- RNP(i-1))./(log(tspt_MBE(i))-log(tspt_MBE(i-1)));         
    end
%        tp_MBE=tspt_MBE;
    hold on  
      figure (3) % disgnostic plot to see half slope
      loglog(tspt_MBE(2:Q1),DRNP(2:Q1),'.b')
      xlabel('等效拟时间');
      ylabel('DRNPw');
      legend('lntspt vs  lnq')%,'gas tp ANA MBE   vs  RNP gas');
      title('lnq~lntspt');   
      figure (4) % specialty plot
      semilogy(t(2:Q1),qg_ILAF(2:Q1),'.r',t(2:Q1),qg_ECL(2:Q1),'-b',t(2:Q1),qg_BDF(2:Q1),'.g')
      xlabel('时间');
      ylabel('产量/(ft3/d)');
      legend('qg ILAF','qg ECL','qg BDF');
      title('产量对比');
      figure (5) % specialty plot
      semilogy(t(2:Q1),Gg_ILAF(2:Q1),'.r',t(2:Q1),Wp(2:Q1),'-b',t(2:Q1),Gg_BDF(2:Q1),'.g')
      xlabel('时间');
      ylabel('产量/(ft3/d)');
      legend('qg ILAF','qg ECL','qg BDF');
      title('产量对比');
   
   end
   
%% 拟合直线 做判断曲线
  RL=1000; % for variable q 
     Q=Q1;
     Flow=2
     
      tspt_MBE=tspt_MBE';%tspt_MBE;
    %%%for IALF
   if Flow==0
    trp=tspt_MBE.^0.5;  
    co_IALF=polyfit(trp(RL:Q),RNP(RL:Q),1);        % for gas model
    slope_IALF=co_IALF(1);                                  % for gas model
    intercept_IALF=co_IALF(2);                                 % for gas model
    for i=2:Q1
        regress_IALF(i)=slope_IALF.*trp(i)+ intercept_IALF;    % for gas model  拟合判断直线？？？
    end
    k_IALF=(14.18*Bgi*ug(1).^0.5/wf/h/fai^0.5/Cei^0.5/slope_IALF)^2
    hold on
      figure (6) % specialty plot
      plot(trp(2:Q1),RNP(2:Q1),'.r',trp(2:Q1),regress_IALF(2:Q1),'-b')
      xlabel('拟时间^0.5');
      ylabel('RNPg');
      legend('tp ANA MBE  vs  RNP','straight line');
      title('线性流气相特征曲线');
   else 
                co_BDF=polyfit(tspt_MBE(RL:Q),RNP(RL:Q),1);        % for gas model
                slope_BDF=co_BDF(1);                                  % for gas model
                intercept_BDF=co_BDF(2);                              % for gas model
                for i=2:Q1
                regress_BDF(i)=slope_BDF.* tspt_MBE(i)+intercept_BDF;    % for gas model  拟合判断直线？？？
                end    
                xf=Bgi/fai/wf/h/Cei/slope_BDF % for gas model
                kf_BDF=52.65*Bgi*xf*ug(1)/wf/h/intercept_BDF
% 
                hold on
                figure (7) % specialty plot
                plot((tspt_MBE(RL:Q1)),RNP(RL:Q1),'.r',(tspt_MBE(2:Q1)),regress_BDF(2:Q1),'-b')
                xlabel('拟时间');
                ylabel('RNPg');
                legend('tp ANA MBE  vs  RNP','straight line');
                title('边界流气相特征曲线');
   end 
            
                

 




