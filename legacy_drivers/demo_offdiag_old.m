
% 
% c=parcluster('local');
% c.NumWorkers= 45;
% parpool(45);
% clear;
% demo(2,1);



%function EstInfo = demo(M,Lorder)                                
            
M = 4; Lorder = 10; snr  = 10;             
                                  
addpath([pwd '/BasicFunctions']);
addpath([pwd '/TuningMethods']);

n = 70;
Nmax = 2500;
Maxrepi = 90;
%
for repi = 1:Maxrepi
    data_generation(Nmax, n, M, Lorder, snr, {'uniform',[0,1]}, 'gauss', repi);
end

Efits_OPT_bd = [];Efits_DC_bd = [];Efits_DC_opt= []; Efits_DC_opt_dc= []; Efits_OPT_opt= [];
Costs_OPT_bd = [];Costs_DC_bd = [];Costs_DC_opt = []; Costs_DC_opt_dc = []; Costs_OPT_opt = [];
N = 350;


    
fprintf('-----------------N = %i-----------------\n',N);
Efit_OPT_bd = [];Efit_DC_bd = [];Efit_DC_opt= []; Efit_DC_opt_dc= []; Efit_OPT_opt= [];
Pfit_OPT_bd = [];Pfit_DC_bd = [];Pfit_DC_opt= []; Pfit_DC_opt_dc= []; Pfit_OPT_opt= [];
Cost_OPT_bd = [];Cost_DC_bd = [];Cost_DC_opt = []; Cost_DC_opt_dc = []; Cost_OPT_opt = [];
Hp_OPT_bd = [];Hp_DC_bd = [];Hp_DC_opt = []; Hp_DC_opt_dc = []; Hp_OPT_opt = [];

parfor repi = 1:Maxrepi

d = load(['Databank/data_N' int2str(Nmax) '_repi=' int2str(repi) '.mat']);
data_tmp = d.datainfo.data(1:N,:);
gtrue = d.datainfo.LinearSystemImpulseResponse(1:N);
pc = d.datainfo.PolyCoefficients;
data = [data_tmp gtrue [pc;zeros(N-length(pc),1)]];
gp = data(:,3:4);
Nv_start = N; dN = 5*N;
datav = d.datainfo.data(Nv_start+1:Nv_start+dN,:);
uv = datav(:,1); yv_true = d.datainfo.ytrue(Nv_start+n:Nv_start+dN);

%--------------------------------training----------------------------------%
%kernel = {'OPT_wiener_bd','DC_wiener_bd', 'DC_wiener_opt', 'DC_wiener_opt_dc', 'OPT_wiener_opt'}; 
%kernel = {'OPT_wiener_bd','DC_wiener_bd_pc', 'DC_wiener_opt_pc', 'DC_wiener_opt_dc_pc', 'OPT_wiener_opt'}; 
%kernel = {'DC_wiener_bd_pc', 'DC_wiener_opt_pc', 'DC_wiener_opt_dc_pc', 'Sumc_wiener_bd_pc', 'Sumc_wiener_sumc_pc'}; 
%kernel = {'DC_wiener_bd', 'DC_wiener_opt', 'DC_wiener_opt_dc', 'Sumc_wiener_bd', 'Sumc_wiener_sumc'}; 
kernel = {'DC_2nd', 'NEW_2nd'};
method = 'svd';

fprintf('repi = %i: \n',repi);
tic;
% EstInfo_OPT_bd = rvs_ml(data,  n, M, kernel{1}, method);
EstInfo_DC_bd = rvs_ml(data, n, M, kernel{1}, method);
EstInfo_DC_opt = rvs_ml(data, n, M, kernel{2}, method);
% EstInfo_DC_opt_dc = rvs_ml(data, n, M, kernel{4}, method);
% EstInfo_OPT_opt = rvs_ml(data, n, M, kernel{5}, method);
EstInfo = [];
toc;
fprintf('Completed\n');

ytrue = d.datainfo.ytrue(n:N);

% hyper_OPT_bd = EstInfo_OPT_bd.hp;
% ye_OPT_bd = EstInfo_OPT_bd.yhat;
% W_OPT_bd  = EstInfo_OPT_bd.W;
% cost_OPT_bd = EstInfo_OPT_bd.cost; 
% Psi_OPT_bd = EstInfo_OPT_bd.Psi;
% efit_OPT_bd = gof(ytrue,ye_OPT_bd);
% Efit_OPT_bd = [Efit_OPT_bd;efit_OPT_bd];
% Cost_OPT_bd = [Cost_OPT_bd;cost_OPT_bd];
% Ov_OPT_bd = CalculateOutputKernel(CalculatePsi(uv,n),Psi_OPT_bd, gp,  M, kernel{1}, hyper_OPT_bd, 0);
% yp_OPT_bd = Ov_OPT_bd*W_OPT_bd + hyper_OPT_bd(end);
% % yp_OPT_bd = Ov_OPT_bd*W_OPT_bd + gp(1,2);
% pfit_OPT_bd = gof(yv_true,yp_OPT_bd);
% Pfit_OPT_bd = [Pfit_OPT_bd;pfit_OPT_bd];
% Hp_OPT_bd = [Hp_OPT_bd hyper_OPT_bd];
% % 
hyper_DC_bd = EstInfo_DC_bd.hp;
ye_DC_bd = EstInfo_DC_bd.yhat;
W_DC_bd  = EstInfo_DC_bd.W;
cost_DC_bd = EstInfo_DC_bd.cost; 
Psi_DC_bd = EstInfo_DC_bd.Psi;
efit_DC_bd = gof(ytrue,ye_DC_bd);
Efit_DC_bd = [Efit_DC_bd;efit_DC_bd];
Cost_DC_bd = [Cost_DC_bd;cost_DC_bd];
Ov_DC_bd = CalculateOutputKernel(CalculatePsi(uv,n),Psi_DC_bd, gp, M, kernel{1}, hyper_DC_bd, 0);
yp_DC_bd = Ov_DC_bd*W_DC_bd + hyper_DC_bd(end);
%yp_DC_bd = Ov_DC_bd*W_DC_bd + gp(1,2);
pfit_DC_bd = gof(yv_true,yp_DC_bd);
Pfit_DC_bd = [Pfit_DC_bd;pfit_DC_bd];
Hp_DC_bd = [Hp_DC_bd hyper_DC_bd];
% 

hyper_DC_opt = EstInfo_DC_opt.hp;
ye_DC_opt = EstInfo_DC_opt.yhat;
W_DC_opt  = EstInfo_DC_opt.W;
cost_DC_opt = EstInfo_DC_opt.cost;
Psi_DC_opt = EstInfo_DC_opt.Psi;
efit_DC_opt = gof(ytrue,ye_DC_opt);
Efit_DC_opt = [Efit_DC_opt;efit_DC_opt];
Cost_DC_opt= [Cost_DC_opt;cost_DC_opt];
Ov_DC_opt = CalculateOutputKernel(CalculatePsi(uv,n),Psi_DC_opt, gp, M, kernel{2}, hyper_DC_opt, 0);
yp_DC_opt = Ov_DC_opt*W_DC_opt + hyper_DC_opt(end);
%yp_DC_opt = Ov_DC_opt*W_DC_opt + gp(1,2);
pfit_DC_opt = gof(yv_true,yp_DC_opt);
Pfit_DC_opt = [Pfit_DC_opt;pfit_DC_opt];
Hp_DC_opt = [Hp_DC_opt hyper_DC_opt];

% hyper_DC_opt_dc = EstInfo_DC_opt_dc.hp;
% ye_DC_opt_dc = EstInfo_DC_opt_dc.yhat;
% W_DC_opt_dc  = EstInfo_DC_opt_dc.W;
% cost_DC_opt_dc = EstInfo_DC_opt_dc.cost;
% Psi_DC_opt_dc = EstInfo_DC_opt_dc.Psi;
% efit_DC_opt_dc = gof(ytrue,ye_DC_opt_dc);
% Efit_DC_opt_dc = [Efit_DC_opt_dc;efit_DC_opt_dc];
% Cost_DC_opt_dc= [Cost_DC_opt_dc;cost_DC_opt_dc];
% Ov_DC_opt_dc = CalculateOutputKernel(CalculatePsi(uv,n),Psi_DC_opt_dc, gp, M, kernel{4}, hyper_DC_opt_dc, 0);
% yp_DC_opt_dc = Ov_DC_opt_dc*W_DC_opt_dc + hyper_DC_opt_dc(end);
% %yp_DC_opt_dc = Ov_DC_opt_dc*W_DC_opt_dc + gp(1,2);
% pfit_DC_opt_dc = gof(yv_true,yp_DC_opt_dc);
% Pfit_DC_opt_dc = [Pfit_DC_opt_dc;pfit_DC_opt_dc];
% Hp_DC_opt_dc = [Hp_DC_opt_dc hyper_DC_opt_dc];
% 
% hyper_OPT_opt = EstInfo_OPT_opt.hp;
% ye_OPT_opt = EstInfo_OPT_opt.yhat;
% W_OPT_opt  = EstInfo_OPT_opt.W;
% cost_OPT_opt = EstInfo_OPT_opt.cost;
% Psi_OPT_opt = EstInfo_OPT_opt.Psi;
% efit_OPT_opt = gof(ytrue,ye_OPT_opt);
% Efit_OPT_opt = [Efit_OPT_opt;efit_OPT_opt];
% Cost_OPT_opt= [Cost_OPT_opt;cost_OPT_opt];
% Ov_OPT_opt = CalculateOutputKernel(CalculatePsi(uv,n),Psi_OPT_opt, gp, M, kernel{5}, hyper_OPT_opt, 0);
% yp_OPT_opt = Ov_OPT_opt*W_OPT_opt +  hyper_OPT_opt(end);
% %yp_OPT_opt = Ov_OPT_opt*W_OPT_opt +  gp(1,2);
% pfit_OPT_opt = gof(yv_true,yp_OPT_opt);
% Pfit_OPT_opt = [Pfit_OPT_opt;pfit_OPT_opt];
% Hp_OPT_opt = [Hp_OPT_opt hyper_OPT_opt];
end

% p_boxplot([Efit_DC_bd Efit_DC_opt_dc],0,100,{'DC_bd', 'DC_dc'},'','');
% 
% p_boxplot([Pfit_DC_bd Pfit_DC_opt_dc],0,100,{'DC_bd', 'DC_dc'},'','');



% save(['Results/Efit_OPT_bd' '_M' int2str(M) '_Lorder' int2str(Lorder) '.mat'], 'Efit_OPT_bd');
% save(['Results/Pfit_OPT_bd' '_M' int2str(M) '_Lorder' int2str(Lorder) '.mat'], 'Pfit_OPT_bd');
% save(['Results/Cost_OPT_bd' '_M' int2str(M) '_Lorder' int2str(Lorder) '.mat'], 'Cost_OPT_bd');
% 
% 
save(['Results/Efit_DC_bd' '_M' int2str(M) '_Lorder' int2str(Lorder) '.mat'], 'Efit_DC_bd');
save(['Results/Pfit_DC_bd' '_M' int2str(M) '_Lorder' int2str(Lorder) '.mat'], 'Pfit_DC_bd');
save(['Results/Cost_DC_bd' '_M' int2str(M) '_Lorder' int2str(Lorder) '.mat'], 'Cost_DC_bd');
save(['Results/Hp_DC_bd' '_M' int2str(M) '_Lorder' int2str(Lorder) '.mat'], 'Hp_DC_bd');

save(['Results/Efit_DC_opt' '_M' int2str(M) '_Lorder' int2str(Lorder) '.mat'], 'Efit_DC_opt');
save(['Results/Pfit_DC_opt' '_M' int2str(M) '_Lorder' int2str(Lorder) '.mat'], 'Pfit_DC_opt');
save(['Results/Cost_DC_opt' '_M' int2str(M) '_Lorder' int2str(Lorder) '.mat'], 'Cost_DC_opt');
save(['Results/Hp_DC_opt' '_M' int2str(M) '_Lorder' int2str(Lorder) '.mat'], 'Hp_DC_opt');
% 
% save(['Results/Efit_DC_opt_dc' '_M' int2str(M) '_Lorder' int2str(Lorder) '.mat'], 'Efit_DC_opt_dc');
% save(['Results/Pfit_DC_opt_dc' '_M' int2str(M) '_Lorder' int2str(Lorder) '.mat'], 'Pfit_DC_opt_dc');
% save(['Results/Cost_DC_opt_dc' '_M' int2str(M) '_Lorder' int2str(Lorder) '.mat'], 'Cost_DC_opt_dc');
% 
% save(['Results/Efit_OPT_opt' '_M' int2str(M) '_Lorder' int2str(Lorder) '.mat'], 'Efit_OPT_opt');
% save(['Results/Pfit_OPT_opt' '_M' int2str(M) '_Lorder' int2str(Lorder) '.mat'], 'Pfit_OPT_opt');
% save(['Results/Cost_OPT_opt' '_M' int2str(M) '_Lorder' int2str(Lorder) '.mat'], 'Cost_OPT_opt');
% 
% % 

% p_boxplot([Efit_OPT_bd Efit_DC_bd Efit_DC_opt Efit_DC_opt_dc Efit_OPT_opt],0,100,{'OPT_bd','DC_bd','DC_opt', 'DC_dc', 'OPT_opt'},'','');
% 
% p_boxplot([Pfit_OPT_bd Pfit_DC_bd Pfit_DC_opt Pfit_DC_opt_dc Pfit_OPT_opt],0,100,{'OPT_bd','DC_bd','DC_opt', 'DC_dc','OPT_opt'},'','');

p_boxplot([Efit_DC_bd Efit_DC_opt],0,100,{'DC_2nd','NEW_2nd'},'efit','fit');

p_boxplot([Pfit_DC_bd Pfit_DC_opt],0,100,{'DC_2nd','NEW_2nd'},'pfit','fit');


% mean([Efit_OPT_bd Efit_DC_bd Efit_DC_opt Efit_DC_opt_dc Efit_OPT_opt])
% mean([Pfit_OPT_bd Pfit_DC_bd Pfit_DC_opt Pfit_DC_opt_dc Pfit_OPT_opt])
% 
figure(4)
% plot(1:Maxrepi,Cost_OPT_bd); hold on;
plot(1:Maxrepi,Cost_DC_bd); hold on;
plot(1:Maxrepi,Cost_DC_opt); hold on;
% plot(1:Maxrepi,Cost_DC_opt_dc); hold on;
% plot(1:Maxrepi,Cost_OPT_opt);
grid on; 
legend('DC-bd', 'DC-opt');
% legend('OPT-bd', 'DC-bd', 'DC-opt', 'DC-dc', 'OPT-opt');
title('cost');
% 
figure(5)
plot(1:Maxrepi,Efit_OPT_bd); hold on;
plot(1:Maxrepi,Efit_DC_bd); hold on;
plot(1:Maxrepi,Efit_DC_opt); hold on;
plot(1:Maxrepi,Efit_DC_opt_dc);hold on;
plot(1:Maxrepi,Efit_OPT_opt);
grid on; legend('OPT-bd', 'DC-bd', 'DC-opt', 'DC-dc', 'OPT-opt');
title('estimation fit');

figure(6)
plot(1:Maxrepi,Pfit_OPT_bd); hold on;
plot(1:Maxrepi,Pfit_DC_bd); hold on;
plot(1:Maxrepi,Pfit_DC_opt); hold on;
plot(1:Maxrepi,Pfit_DC_opt_dc); hold on;
plot(1:Maxrepi,Pfit_OPT_opt);
grid on; legend('OPT-bd', 'DC-bd', 'DC-opt', 'DC-dc', 'OPT-opt');
title('prediction fit');
% end