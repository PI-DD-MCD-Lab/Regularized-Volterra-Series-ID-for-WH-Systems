function [EstInfo] = rvs_ml(data, n, M, kernel, method)
%Error model: mode = {'error', wc, ph}.
%Full model: mode = {'full',[],[]}.


[lb,ub] = lubounds(kernel, M);

u = data(:,1); 
ygp = data(:,2:4); 
N = length(u);
y = ygp(2*n:N,1);
Psi = CalculatePsi(u, n, 0);

hpini = ini_rvs(M, Psi,u, ygp, kernel, method);
ff = @(x)nglglklhd(x, Psi, u, ygp, kernel, M, method);
options = optimoptions('fmincon', 'Display', 'off');

hp = fmincon(ff,hpini,[],[],[],[],lb,ub,[],options);

% options = optimset('Display', 'off');
% hp = fminsearch(ff,hpini,options);

[cost, Mx1, Mx2] = nglglklhd(hp, Psi, u, ygp, kernel, M, method);

if strcmp(kernel, 'OPT_wiener_opt') || strcmp(kernel, 'OPT_wiener_bd')
    Oiinv =  Mx1;
    h0 = ygp(1,3);
else
    if strcmp(kernel, 'DC_wiener_bd_pc') || strcmp(kernel, 'DC_wiener_opt_pc') || strcmp(kernel, 'DC_wiener_opt_dc_pc')...
            || strcmp(kernel, 'DC_wiener_ch_pc') || strcmp(kernel, 'Sumc_wiener_sumc_pc') || strcmp(kernel, 'Sumc_wiener_bd_pc')
        h0 = ygp(1,3);
    else
        h0 = hp(end);
    end
    switch method
        case 'chol'
            Oiinv =  Mx1'*Mx1;
        case 'svd'
            Oiinv =  Mx1*Mx2*Mx1';
        case 'combined'
            if Mx2(2,1) == 0
                Oiinv =  Mx1*Mx2*Mx1';
            else
                Oiinv =  Mx1'*Mx1;
            end
    end
    
end

W = Oiinv*(y-h0);
O = CalculateOutputKernel(u, u,n, ygp(1:n,2:3), M, kernel, hp, 1);
yhat = O*W + h0;

% EstInfo.K = K;
EstInfo.hpini = hpini;
EstInfo.hp = hp;
EstInfo.kernel = kernel;
EstInfo.method = method;
EstInfo.yhat = yhat;
%EstInfo.efit = gof(y,yhat);
EstInfo.W = W;
EstInfo.OutputKernel = O;
EstInfo.Psi = Psi;
EstInfo.cost = cost;
end

function [hpini] = ini_rvs(M, Psi,u, ygp, kernel, method)

if strcmp(kernel, 'TC_poly')
    % hp = [c1 c2 ... cM lam1 lam2 ... lamM sig^2 h0]
    c = [-20:5:10]; Lc = length(c);
    lam = [0.5:0.1:0.9 0.95]; Llam = length(lam);
    sigsqr = [0.1:0.1:0.5]; Lsigsqr = length(sigsqr);
    h0 = [-4:2:4]; Lh0 = length(h0);

    hpini = [zeros(1,M);0.5*ones(M,1);0.1;0];

    for i = 1:M
        obj = zeros(Lc,Llam);

        for nc = 1:Lc
            hpini(i) = c(nc);
            for nlam = 1:Llam
                hpini(M+i) = lam(nlam);
                obj(nc,nlam) = nglglklhd(hpini, Psi, u, ygp, kernel, M, method);
            end
        end
        [~, indx] = min(obj(:));
        [indc, indlam] = ind2sub([nc nlam],indx);
        hpini(i) = c(indc); hpini(M+i) = lam(indlam);

    end

    obj = zeros(Lsigsqr, Lh0);
    for nsigsqr = 1:Lsigsqr
        for nh0 = 1:Lh0
            hpini(end-1) = sigsqr(nsigsqr); hpini(end) = h0(nh0);
            obj(nsigsqr, nh0) = nglglklhd(hpini, Psi,u, ygp, kernel, M, method);
        end
    end
    [~, indx] = min(obj(:));
    [indsigsqr, indh0] = ind2sub([nsigsqr, nh0],indx);
    hpini(end-1) = sigsqr(indsigsqr); hpini(end) = h0(indh0);
end

if strcmp(kernel, 'DC_poly')
    % hp = [c1 c2 ... cM lam1 lam2 ... lamM rho1 rho2 ... rhoM sig^2 h0]
    %     c = [-20:1:5]; Lc = length(c);
    %     lam = [0.2 0.5:0.2:0.9 0.95]; Llam = length(lam);
    %     rho = [0.05 0.1:0.2:0.5 0.7 0.9]; Lrho = length(rho);
    %
    %     C = [c; repmat(c,M-1,1)];
    %
    %     hpini = [ones(M,1);0.7*ones(M,1);0.3*ones(M,1);0.2;0];
    %
    %
    %     for i = 1:M
    %         c = C(i,:);
    %         obj = zeros(Lc, Llam, Lrho);
    %         for nc = 1:Lc
    %             hpini(i) = c(nc);
    %             for nlam = 1:Llam
    %                 hpini(M+i) = lam(nlam);
    %                 for nrho = 1:Lrho
    %                     hpini(2*M+i) = rho(nrho);
    %                     obj(nc, nlam,nrho) = nglglklhd(hpini, Psi, y, kernel, M, method);
    %                 end
    %             end
    %         end
    %
    %         [~, indx] = min(obj(:));
    %         [indc, indlam, indrho] = ind2sub([nc, nlam, nrho], indx);
    %         hpini(i) = c(indc); hpini(M+i) = lam(indlam); hpini(2*M+i) = rho(indrho);
    %     end


    ratio = 3000;
    lb = [-25*ones(M,1); 0.05*ones(M,1); 0.05*ones(M,1)];
    ub = [10*ones(M,1); 0.95*ones(M,1); 0.95*ones(M,1)];
    fun = @(x)nglglklhd([x;0.1;2], Psi, u, ygp, kernel, M, method);
    ms = MultiStart('FunctionTolerance',2e-4,'UseParallel',true);
    ms.StartPointsToRun='bounds';
    ms.Display='off';
    problem = createOptimProblem('fmincon','x0',lb+(ub-lb).*0.3, 'objective',fun,'lb',lb,'ub',ub);
    hpini = run(ms,problem,ratio*length(ub));

    hpini = [hpini;0.1;2];

    sigsqr = 10.^[-5 -4 -3 -2 -1 0 1]; Lsigsqr = length(sigsqr);
    h0 = [0:1:4]; Lh0 = length(h0);

    obj = zeros(Lsigsqr, Lh0);
    for nsigsqr = 1:Lsigsqr
        for nh0 = 1:Lh0
            hpini(end-1) = sigsqr(nsigsqr); hpini(end) = h0(nh0);
            obj(nsigsqr, nh0) = nglglklhd(hpini, Psi,u, ygp, kernel, M, method);
        end
    end
    [~, indx] = min(obj(:));
    [indsigsqr, indh0] = ind2sub([nsigsqr, nh0],indx);
    hpini(end-1) = sigsqr(indsigsqr); hpini(end) = h0(indh0);

end

if strcmp(kernel, 'DC_mpoly')
    % hp = [c1 c2 ... cM lam1 lam21 lam22 ... lamM1 ...lamMM rho1 rho21 rho22 ... rhoM1 ...rhoMM sig^2 h0]

    ratio = 15;
    lb = [-25*ones(M,1); 0.05*ones(M*(M+1)/2,1); 0.05*ones(M*(M+1)/2,1)];
    ub = [10*ones(M,1); 0.95*ones(M*(M+1)/2,1); 0.95*ones(M*(M+1)/2,1)];
    fun = @(x)nglglklhd([x;0.01;0], Psi,u, ygp, kernel, M, method);
    ms = MultiStart('FunctionTolerance',2e-4,'UseParallel',false);
    ms.StartPointsToRun='bounds';
    ms.Display='off';
    problem = createOptimProblem('fmincon','x0',lb+(ub-lb).*0.5, 'objective',fun,'lb',lb,'ub',ub);
    hpini = run(ms,problem,ratio*length(ub));

    hpini = [hpini;0.1;0];
    sigsqr = 10.^[-4 -3 -2 -1 0 1]; Lsigsqr = length(sigsqr);
    h0 = [0:2:4]; Lh0 = length(h0);
    
    obj = zeros(Lsigsqr, Lh0);
    for nsigsqr = 1:Lsigsqr
        for nh0 = 1:Lh0
            hpini(end-1) = sigsqr(nsigsqr); hpini(end) = h0(nh0);
            obj(nsigsqr, nh0) = nglglklhd(hpini, Psi,u, ygp, kernel, M, method);
        end
    end
    [~, indx] = min(obj(:));
    [indsigsqr, indh0] = ind2sub([nsigsqr, nh0],indx);
    hpini(end-1) = sigsqr(indsigsqr); hpini(end) = h0(indh0);
end

if strcmp(kernel, 'DC_LNL')
    % hp = [c1 c2 ... cM lam1 lam21 lam22 ... lamM1 ...lamMM rho1 rho21 rho22 ... rhoM1 ...rhoMM sig^2 h0]

    ratio = 15;
    lb = [-25*ones(M,1); 0.05*ones(2*M-1,1); 0.05*ones(2*M-1,1)];
    ub = [10*ones(M,1); 0.95*ones(2*M-1,1); 0.95*ones(2*M-1,1)];
    fun = @(x)nglglklhd([x;0.01;0], Psi, u,ygp, kernel, M, method);
    ms = MultiStart('FunctionTolerance',2e-4,'UseParallel',false);
    ms.StartPointsToRun='bounds';
    ms.Display='off';
    problem = createOptimProblem('fmincon','x0',lb+(ub-lb).*0.5, 'objective',fun,'lb',lb,'ub',ub);
    hpini = run(ms,problem,ratio*length(ub));

    hpini = [hpini;0.1;0];
    sigsqr = 10.^[-5 -4 -3 -2 -1 0 1]; Lsigsqr = length(sigsqr);
    h0 = [0:2:4]; Lh0 = length(h0);
    
    obj = zeros(Lsigsqr, Lh0);
    for nsigsqr = 1:Lsigsqr
        for nh0 = 1:Lh0
            hpini(end-1) = sigsqr(nsigsqr); hpini(end) = h0(nh0);
            obj(nsigsqr, nh0) = nglglklhd(hpini, Psi,u, ygp, kernel, M, method);
        end
    end
    [~, indx] = min(obj(:));
    [indsigsqr, indh0] = ind2sub([nsigsqr, nh0],indx);
    hpini(end-1) = sigsqr(indsigsqr); hpini(end) = h0(indh0);
end

if strcmp(kernel, 'TC_wiener_bd') || strcmp(kernel, 'TC_wiener_opt')
    % hp = [a1 a2 ... aM c lam  sig^2 a0]
%     ratio = 30;
%     lb = [-6*ones(M,1); -25; 0.01];
%     ub = [6*ones(M,1); 15; 0.99];
%     fun = @(x)nglglklhd([x;0.01;2], Psi, y, kernel, M, method);
%     ms = MultiStart('FunctionTolerance',2e-4,'UseParallel',false);
%     ms.StartPointsToRun='bounds';
%     ms.Display='off';
%     problem = createOptimProblem('fmincon','x0',lb+(ub-lb).*0.3, 'objective',fun,'lb',lb,'ub',ub);
%     hpini = run(ms,problem,ratio*length(ub));


    a = [-5:0.5:5]; La = length(a);
    c = [-5:0.5:5]; Lc = length(c);
    lam = [0.05 0.1:0.1:0.9 0.95]; Llam = length(lam);

    hpini = [ones(M,1); 0; 0.5; 0.01;2];
    
    obj1 = zeros(Llam,Lc);
    
    for nlam = 1:Llam
        for nc = 1:Lc
            hpini(M+1) = c(nc); hpini(M+2) = lam(nlam);
            
            for repi = 1:2
                for i = 1:M
                    obj2 = zeros(La,1);
                    for na = 1:La
                        hpini(i) = a(na);
                        obj2(na) = nglglklhd(hpini, Psi,u, ygp, kernel, M, method);
                    end
                    [~, inda] = min(obj2(:));
                    hpini(i) = a(inda);
                end
            end
%             ratio = 5;
%             lb = [-5*ones(M,1)];
%             ub = [5*ones(M,1)];
%             fun = @(x)nglglklhd([x;hpini(M+1);hpini(M+2);0.01;2], Psi, yg, kernel, M, method);
%             ms = MultiStart('FunctionTolerance',2e-4,'UseParallel',false);
%             ms.StartPointsToRun='bounds';
%             ms.Display='off';
%             problem = createOptimProblem('fmincon','x0',lb+(ub-lb).*0.3, 'objective',fun,'lb',lb,'ub',ub);
%             hpini(1:M) = run(ms,problem,ratio*length(ub));
            
            obj1(nlam,nc) = nglglklhd(hpini, Psi, u,ygp, kernel, M, method);
        end
    end
    [~, indx] = min(obj1(:)); [indlam, indc] = ind2sub([nlam, nc],indx);
    hpini(M+2) = lam(indlam); hpini(M+1) = c(indc);
    

    sigsqr = 10.^[-5 -4 -3 -2 -1 0]; Lsigsqr = length(sigsqr);
    h0 = [-2:1:2]; Lh0 = length(h0);

    obj = zeros(Lsigsqr, Lh0);
    for nsigsqr = 1:Lsigsqr
        for nh0 = 1:Lh0
            hpini(end-1) = sigsqr(nsigsqr); hpini(end) = h0(nh0);
            obj(nsigsqr, nh0) = nglglklhd(hpini, Psi,u, ygp, kernel, M, method);
        end
    end
    [~, indx] = min(obj(:));
    [indsigsqr, indh0] = ind2sub([nsigsqr, nh0],indx);
    hpini(end-1) = sigsqr(indsigsqr); hpini(end) = h0(indh0);

end

if strcmp(kernel, 'DC_wiener_bd') || strcmp(kernel, 'DC_wiener_opt') || strcmp(kernel, 'DC_wiener_opt_dc')...
        || strcmp(kernel, 'Sumc_wiener_sumc') || strcmp(kernel, 'Sumc_wiener_bd')
        
    % hp = [a1 a2 ... aM c lam rho sig^2 a0]
    ratio = 10;
    lb = [-1*ones(M,1); -15;  0.01; -1; -5; 1];
    ub = [ones(M,1); 15; 0.99; 1; 3; 3];
    fun = @(x)nglglklhd(x, Psi,u, ygp, kernel, M, method);
    ms = MultiStart('FunctionTolerance',1e-5,'UseParallel',false);
    ms.StartPointsToRun='bounds';
    ms.Display='off';
    problem = createOptimProblem('fmincon','x0',lb+(ub-lb).*0.4, 'objective',fun,'lb',lb,'ub',ub);
    hpini = run(ms,problem,ratio*length(ub));


%     a = [-1:0.2:1]; La = length(a);
%     c = [-15:5:5]; Lc = length(c);
%     lam = [0.05 0.1:0.2:0.9 0.95]; Llam = length(lam);
%     rho = [0.05 0.1:0.2:0.9 0.95]; Lrho = length(rho);
% 
%     hpini = [ones(M,1); 0; 0.5; 0.5; 0.01; 2];
%     
%     obj1 = zeros(Llam,Lrho,Lc);
%     
%     for nlam = 1:Llam
%         for nrho = 1:Lrho
%             for nc = 1:Lc
%                 hpini(M+1) = c(nc); hpini(M+2) = lam(nlam); hpini(M+3) = rho(nrho);
%                 
%                 for repi = 1:2
%                     for i = 1:M
%                         obj2 = zeros(La,1);
%                         for na = 1:La
%                             hpini(i) = a(na);
%                             obj2(na) = nglglklhd(hpini, Psi, yg, kernel, M, method);
%                         end
%                         [~, inda] = min(obj2(:));
%                         hpini(i) = a(inda);
%                     end
%                 end
%                 obj1(nlam,nrho,nc) = nglglklhd(hpini, Psi, ygp, kernel, M, method);
%             end
%         end
%     end
%     [~, indx] = min(obj1(:)); [indlam, indrho, indc] = ind2sub([nlam, nrho, nc],indx);
%     hpini(M+3) = rho(indrho); hpini(M+2) = lam(indlam); hpini(M+1) = c(indc);
%     
%     sigsqr = 10.^[-5 -4 -3 -2 -1 0 1 2]; Lsigsqr = length(sigsqr);
%     h0 = [1:1:3]; Lh0 = length(h0);
% 
%     obj = zeros(Lsigsqr, Lh0);
%     for nsigsqr = 1:Lsigsqr
%         for nh0 = 1:Lh0
%             hpini(end-1) = sigsqr(nsigsqr); hpini(end) = h0(nh0);
%             obj(nsigsqr, nh0) = nglglklhd(hpini, Psi, ygp, kernel, M, method);
%         end
%     end
%     [~, indx] = min(obj(:));
%     [indsigsqr, indh0] = ind2sub([nsigsqr, nh0],indx);
%     hpini(end-1) = sigsqr(indsigsqr); hpini(end) = h0(indh0);

end

if strcmp(kernel, 'DC_wh_bd')
% hp = [c1 c2 ... cM lam1 rho1 lam2 rho2 sig^2 a0]
    ratio = 5;
    lb = [ -10*ones(M,1);  0.01; -1; 0.01; -1; -3; -5];
    ub = [ 10*ones(M,1); 0.99; 1; 0.99; 1; 5; 5];
    fun = @(x)nglglklhd(x, Psi, u, ygp,  kernel, M, method);
    ms = MultiStart('FunctionTolerance',1e-5,'UseParallel',false);
    ms.StartPointsToRun='bounds';
    ms.Display='off';
    problem = createOptimProblem('fmincon','x0',lb+(ub-lb).*0.33, 'objective',fun,'lb',lb,'ub',ub);
    hpini = run(ms,problem,ratio*length(ub));
end

if strcmp(kernel, 'DC_wh_opt') || strcmp(kernel, 'DC_wh_dc')
% hp = [c1 c2 ... cM lam1 rho1 lam2 rho2 sig^2 a0]
    ratio = 5;
    lb = [ -1*ones(M,1); -10;  0.01; -1; 0.01; -1; -3; -5];
    ub = [ 1*ones(M,1); 10; 0.99; 1; 0.99; 1; 5; 5];
    fun = @(x)nglglklhd(x, Psi, u, ygp,  kernel, M, method);
    ms = MultiStart('FunctionTolerance',1e-5,'UseParallel',false);
    ms.StartPointsToRun='bounds';
    ms.Display='off';
    problem = createOptimProblem('fmincon','x0',lb+(ub-lb).*0.33, 'objective',fun,'lb',lb,'ub',ub);
    hpini = run(ms,problem,ratio*length(ub));
end

if strcmp(kernel, 'DC_wiener_bd_pc') || strcmp(kernel, 'DC_wiener_opt_pc') || strcmp(kernel, 'DC_wiener_opt_dc_pc') ...
        || strcmp(kernel, 'Sumc_wiener_sumc_pc') || strcmp(kernel, 'Sumc_wiener_bd_pc')
        
    % hp = [c lam rho sig^2]
    ratio = 5;
    lb = [-15; 0.01; -1; -5];
    ub = [15; 0.99; 1; 5];
    fun = @(x)nglglklhd(x, Psi,u, ygp, kernel, M, method);
    ms = MultiStart('FunctionTolerance',1e-5,'UseParallel',false);
    ms.StartPointsToRun='bounds';
    ms.Display='off';
    problem = createOptimProblem('fmincon','x0',lb+(ub-lb).*0.4, 'objective',fun,'lb',lb,'ub',ub);
    hpini = run(ms,problem,ratio*length(ub));
end

if strcmp(kernel, 'DC_wiener_ch_pc')
        % hp = [c lam rho sig^2]
    ratio = 5;
    lb = [-10;  0.02; -1; -5];
    ub = [10; 0.98; 1; 5];
    fun = @(x)nglglklhd(x, Psi,u, ygp, kernel, M, method);
    ms = MultiStart('FunctionTolerance',1e-5,'UseParallel',false);
    ms.StartPointsToRun='bounds';
    ms.Display='off';
    problem = createOptimProblem('fmincon','x0',lb+(ub-lb).*0.4, 'objective',fun,'lb',lb,'ub',ub);
    hpini = run(ms,problem,ratio*length(ub));
end


if strcmp(kernel, 'DC_2nd') || strcmp(kernel, 'NEW_2nd')
        % hp = [c lam rho sig^2 a0]
    ratio = 10;
    lb = [-20;  0.01; -1; -10; -1];
    ub = [20; 0.99; 1; 6; 1];
    fun = @(x)nglglklhd(x, Psi,u, ygp, kernel, M, method);
    ms = MultiStart('FunctionTolerance',1e-5,'UseParallel',false);
    ms.StartPointsToRun='bounds';
    ms.Display='off';
    problem = createOptimProblem('fmincon','x0',lb+(ub-lb).*0.4, 'objective',fun,'lb',lb,'ub',ub);
    hpini = run(ms,problem,ratio*length(ub));
end

if  strcmp(kernel, 'OPT_wiener_opt') || strcmp(kernel, 'OPT_wiener_bd')
    % hp = [sig^2]
    sigsqr = [-2:0.1:2]; Lsigsqr = length(sigsqr);
    hpini = 0;
    
    obj = zeros(Lsigsqr,1);
    for nsigsqr = 1:Lsigsqr    
        hpini(end) = sigsqr(nsigsqr);
        obj(nsigsqr) = nglglklhd(hpini, Psi,u, ygp, kernel, M, method);       
    end
    [~, indx] = min(obj(:));
    hpini(end) = sigsqr(indx);
end

if strcmp(kernel, 'DI_wiener')
    % hp = [a1 a2 ... aM c1 c2 ... cM sig^2 a0]
    ratio = 10;
    lb = [-5*ones(M,1); -25*ones(M,1)];
    ub = [5*ones(M,1); 15*ones(M,1)];
    fun = @(x)nglglklhd([x;0.01;2], Psi,u, ygp, kernel, M, method);
    ms = MultiStart('FunctionTolerance',2e-4,'UseParallel',false);
    ms.StartPointsToRun='bounds';
    ms.Display='off';
    problem = createOptimProblem('fmincon','x0',lb+(ub-lb).*0.3, 'objective',fun,'lb',lb,'ub',ub);
    hpini = run(ms,problem,ratio*length(ub));

    hpini = [hpini;0.01;2];

    sigsqr = 10.^[-5 -4 -3 -2 -1 0]; Lsigsqr = length(sigsqr);
    h0 = [-5:1:5]; Lh0 = length(h0);

    obj = zeros(Lsigsqr, Lh0);
    for nsigsqr = 1:Lsigsqr
        for nh0 = 1:Lh0
            hpini(end-1) = sigsqr(nsigsqr); hpini(end) = h0(nh0);
            obj(nsigsqr, nh0) = nglglklhd(hpini, Psi,u, ygp, kernel, M, method);
        end
    end
    [~, indx] = min(obj(:));
    [indsigsqr, indh0] = ind2sub([nsigsqr, nh0],indx);
    hpini(end-1) = sigsqr(indsigsqr); hpini(end) = h0(indh0);

end

end

function [obj, Mx1, Mx2] = nglglklhd(hyper, Psi, u, Ygp, kernel, M, method)
warning('off', 'MATLAB:nearlySingularMatrix');


[Nd, n] = size(Psi);
Y = Ygp(n:n+Nd-1,1);






if strcmp(kernel, 'OPT_wiener_opt') || strcmp(kernel, 'OPT_wiener_bd')
    pc = Ygp(1:M+1,3);
    h0 = pc(1);
    sigsqr = exp(hyper(end));
    Y = Y - h0;
    [~,XI1,XI2,~] = CalculateOutputKernel(u,u,n, Ygp(1:n,2:3), M, kernel, hyper, 1);
    [~, dd] = size(XI1);
    
    Pi = XI2'*XI1; A = sigsqr*eye(dd)+Pi;
    
    
    Po = XI1/A*XI2';
    
    Oiinv = (eye(Nd)-Po)/sigsqr;
    
    obj = Y'*Oiinv *Y + log(det(sigsqr*eye(Nd)+XI1*XI2'));%log(det(A));
    %obj = sumsqr((eye(Nd)-Po)*Y)/(1-(trace(Pi)-trace(XI2'*Po*XI1))/Nd/sigsqr)^2;
    Mx1 = Oiinv; Mx2 = [];
    
else
    if strcmp(kernel, 'DC_wiener_bd_pc') || strcmp(kernel, 'DC_wiener_opt_pc') || strcmp(kernel, 'DC_wiener_opt_dc_pc')...
            || strcmp(kernel, 'DC_wiener_ch_pc') || strcmp(kernel, 'Sumc_wiener_sumc_pc')  || strcmp(kernel, 'Sumc_wiener_bd_pc')
        sigsqr = exp(hyper(end)); 
        pc = Ygp(1:M+1,3); h0 = pc(1); 
    else
        sigsqr = exp(hyper(end-1)); h0 = hyper(end);   
    end
    Y = Y - h0;
    O = CalculateOutputKernel(u,u, n,Ygp(1:n,2:3), M, kernel, hyper, 1);
    Oi = O+sigsqr*eye(Nd);
    
    cond_flag = 1; chol_flag = 1;
    try
        if cond(Oi)>  1e+100
            cond_flag = 0;
        end
    catch
        cond_flag = 0;
    end
    
    switch method
        case 'chol'
            try
                L = chol(Oi)';
            catch
                %fprintf('chol problem!\n');
                chol_flag = 0;
            end
            
            
            if  cond_flag ~= 1 || chol_flag ~= 1
                obj = 1/eps;
            else
                Linv = eye(Nd)/L;
                obj = sumsqr(Linv*Y)+2*sum(log(abs(diag(L))));
                %obj = Nd^2*sumsqr(Linv'*Linv*Y)/sumsqr(Linv)^2;
                Mx1 = Linv; Mx2 = L;
            end
            
        case 'svd'
            if  cond_flag ~= 1
                obj = 1/eps;
            else
                [U,S,~] = svd(Oi);
                Sinv = diag(1./diag(S));
                %obj = Nd^2*sumsqr(Sinv*U'*Y)/sum(diag(Sinv))^2;
                obj = sumsqr(sqrt(Sinv)*U'*Y)+sum(log(abs(diag(S))));
                Mx1 = U; Mx2 = Sinv;
            end
            
        case 'combined'
            
            if  cond_flag ~= 1
                obj = 1/eps;
            else
                try
                    L = chol(Oi)';
                    Linv = eye(Nd)/L;
                    %obj = Nd^2*sumsqr(Linv'*Linv*Y)/sumsqr(Linv)^2;
                    obj = sumsqr(Linv*Y)+2*sum(log(abs(diag(L))));
                    Mx1 = Linv; Mx2 = L;
                catch
                    [U,S,~] = svd(Oi);
                    Sinv = diag(1./diag(S));
                    %obj = Nd^2*sumsqr(Sinv*U'*Y)/sum(diag(Sinv))^2;
                    obj = sumsqr(sqrt(Sinv)*U'*Y)+sum(log(abs(diag(S))));
                    Mx1 = U; Mx2 = Sinv;
                end
            end
    end
end

end

