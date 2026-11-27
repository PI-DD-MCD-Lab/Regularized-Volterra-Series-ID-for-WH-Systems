%
% c=parcluster('local');
% c.NumWorkers= 45;
% parpool(45);
clear;

addpath([pwd '/BasicFunctions']);
addpath([pwd '/TuningMethods']);

M = 2; Lorder = 1; snr  = 10;

n = 10;
Nmax = 1000;
Maxrepi = 1;
%
for repi = 1:Maxrepi
    data_generation(Nmax, n, M, Lorder, snr, {'white',[0,1]}, 'gauss', repi);
end

N = 100;
fprintf('-----------------N = %i-----------------\n',N);

Hp = [];Poly = [];
EFIT = [];
PFIT = [];
COST = [];


kernel = {'DC_wh_bd'};
method = 'chol';

for repi =1:Maxrepi
    fprintf('repi = %i: \n',repi);
    d = load(['Databank/data_N' int2str(Nmax) '_repi=' int2str(repi) '.mat']);
    data_tmp = d.datainfo.data(1:N,:);
    u = data_tmp(:,1);
    gtrue = d.datainfo.LinearSystemImpulseResponse1(1:N);
    pc = d.datainfo.PolyCoefficients;
    data = [data_tmp gtrue [pc;zeros(N-length(pc),1)]];
    gp = data(:,3:4);
    Nv_start = N; dN = 5*N;
    datav = d.datainfo.data(Nv_start+1:Nv_start+dN,:);
    uv = datav(:,1); yv_true = d.datainfo.ytrue(Nv_start+2*n:Nv_start+dN);

    ytrue = d.datainfo.ytrue(2*n:N);

    Efit = [];
    Pfit = [];
    Cost = [];
    tic;
    for kk = 1:length(kernel)
        EstInfo = rvs_ml(data, n, M, kernel{kk}, method);
        hyper = EstInfo.hp;
        ye = EstInfo.yhat;
        W  = EstInfo.W;
        cost = EstInfo.cost;
        Psi = EstInfo.Psi;
        efit = gof(ytrue,ye);
        Efit = [Efit;efit];
        Cost = [Cost;cost];
        Ov = CalculateOutputKernel(uv,u,n, gp, M, kernel{kk}, hyper, 0);
        yp = Ov*W + hyper(end);
        pfit = gof(yv_true,yp);
    end
    fprintf('Completed\n');
    toc;
    EFIT = [EFIT Efit];
    PFIT = [PFIT Pfit];
    COST = [COST Cost];
end



