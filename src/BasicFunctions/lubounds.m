function [lb,ub] = lubounds(kernel, M)
tol = sqrt(eps);

if strcmp(kernel, 'DC_2nd')
    % hp = [c lam rho sig^2 h0]
    lb = [-inf; tol; -1; -inf; -inf];
    ub = [inf; 1-tol; 1; inf; inf];
end

if strcmp(kernel, 'NEW_2nd')
    % hp = [c lam rho sig^2 h0]
    lb = [-inf; tol; -1; -inf; -inf];
    ub = [inf; 1-tol; 1; inf; inf];
end

if strcmp(kernel, 'TC_poly')
    % hp = [c1 c2 ... cM lam1 lam2 ... lamM sig^2 h0]
    lb = [-inf*ones(M,1); tol*ones(M,1);  -inf; -inf];
    ub = [inf*ones(M,1); ones(M,1)-tol;  inf; inf];
end

if strcmp(kernel, 'DC_poly')
    % hp = [c1 c2 ... cM lam1 lam2 ... lamM rho1 rho2 ... rhoM sig^2 h0]
    lb = [-inf*ones(M,1); tol*ones(M,1); tol*ones(M,1); -inf; -inf];
    ub = [inf*ones(M,1); ones(M,1)-tol; ones(M,1)-tol; inf; inf];
end

if strcmp(kernel, 'DC_mpoly')
    % hp = [c1 c2 ... cM lam1 lam21 lam22 ... lamM1 ...lamMM rho1 rho21 rho22 ... rhoM1 ...rhoMM sig^2 h0]
    % number: M^2 + 2M + 4
    lb = [-inf*ones(M,1); tol*ones(M*(M+1)/2,1); tol*ones(M*(M+1)/2,1); -inf; -inf];
    ub = [inf*ones(M,1); ones(M*(M+1)/2,1)-tol; ones(M*(M+1)/2,1)-tol; inf; inf];
end

if strcmp(kernel, 'DC_LNL')
    % hp = [c1 c2 ... cM lam1 lam21 lam22 ... lamM1 lamM2 rho1 rho21 rho22 ... rhoM1 rhoM2 sig^2 h0]
    lb = [-inf*ones(M,1); tol*ones(2*M-1,1); tol*ones(2*M-1,1); -inf; -inf];
    ub = [inf*ones(M,1); ones(2*M-1,1)-tol; ones(2*M-1,1)-tol; inf; inf];
end


if strcmp(kernel, 'TC_wiener_bd')
    % hp = [a1 a2 ... aM c lam  sig^2 a0]
    lb = [-inf*ones(M,1); -inf; tol;   -inf; -inf];
    ub = [ inf*ones(M,1);  inf; 1-tol; inf; inf];
end

if strcmp(kernel, 'TC_wiener_opt')
    % hp = [a1 a2 ... aM c lam  sig^2 a0]
    lb = [-inf*ones(M,1); -inf; tol;   -inf; -inf];
    ub = [ inf*ones(M,1);  inf; 1-tol; inf; inf];
end

if strcmp(kernel, 'DC_wiener_bd')
%     % hp = [a1 a2 ... aM c lam rho sig^2 a0]
%     %lb = [-inf*ones(M,1); -inf; tol; tol;  tol; -inf];
    lb = [-inf*ones(M,1); -inf; tol;  -1; -inf; -inf];
    ub = [ inf*ones(M,1);  inf; 1-tol; 1; inf; inf];

end

if strcmp(kernel, 'DC_wh_bd')
% hp = [c1 c2 ... cM lam1 rho1 lam2 rho2 sig^2 a0]
    lb = [-inf*ones(M,1); tol;  -1; tol;  -1; -inf; -inf];
    ub = [ inf*ones(M,1); 1-tol; 1; 1-tol; 1; inf; inf];

end

if strcmp(kernel, 'DC_wh_opt')
% hp = [a1 a2 ... aM c lam1 rho1 lam2 rho2 sig^2 a0]
    lb = [-inf*ones(M,1); -inf; tol;  -1; tol;  -1; -inf; -inf];
    ub = [ inf*ones(M,1); inf; 1-tol; 1; 1-tol; 1; inf; inf];

end

if strcmp(kernel, 'DC_wh_dc')
% hp = [a1 a2 ... aM c lam1 rho1 lam2 rho2 sig^2 a0]
    lb = [-inf*ones(M,1); -inf; tol;  -1; tol;  -1; -inf; -inf];
    ub = [ inf*ones(M,1); inf; 1-tol; 1; 1-tol; 1; inf; inf];

end

if strcmp(kernel, 'DC_wiener_bd_pc')

    % hp = [c lam rho sig^2]
    lb = [-inf;  tol;  -1; -inf];
    ub = [ inf; 1-tol; 1; inf];
end

if strcmp(kernel, 'DC_wiener_ch_pc')

    % hp = [c lam rho sig^2]
    lb = [-inf;  tol;  -1; -inf];
    ub = [ inf; 1-tol; 1; inf];
end

if strcmp(kernel, 'Sumc_wiener_sumc_pc')

    % hp = [c lam rho sig^2]
    lb = [-inf;  tol;  -1; -inf];
    ub = [ inf; 1-tol; 1; inf];
end

if strcmp(kernel, 'Sumc_wiener_bd_pc')

    % hp = [c lam rho sig^2]
    lb = [-inf;  tol;  -1; -inf];
    ub = [ inf; 1-tol; 1; inf];
end

if strcmp(kernel, 'Sumc_wiener_sumc')
%     % hp = [a1 a2 ... aM c lam rho sig^2 a0]
%     %lb = [-inf*ones(M,1); -inf; tol; tol;  tol; -inf];
    lb = [-inf*ones(M,1); -inf; tol;  -1; -inf; -inf];
    ub = [ inf*ones(M,1);  inf; 1-tol; 1; inf; inf];
end

if strcmp(kernel, 'Sumc_wiener_bd')
%     % hp = [a1 a2 ... aM c lam rho sig^2 a0]
%     %lb = [-inf*ones(M,1); -inf; tol; tol;  tol; -inf];
    lb = [-inf*ones(M,1); -inf; tol;  -1; -inf; -inf];
    ub = [ inf*ones(M,1);  inf; 1-tol; 1; inf; inf];
end


if strcmp(kernel, 'OPT_wiener_bd')
    % hp = [sig^2]
    lb = [-inf];
    ub = [inf];
end

if strcmp(kernel, 'OPT_wiener_opt')
    % hp = [sig^2]
    lb = [-inf];
    ub = [inf];
end

if strcmp(kernel, 'DC_wiener_opt')
%     % hp = [a1 a2 ... aM c lam rho sig^2 a0]
%     %lb = [-inf*ones(M,1); -inf; tol;  tol; tol; -inf];
    lb = [-inf*ones(M,1); -inf; tol;  -1; -inf; -inf];
    ub = [ inf*ones(M,1);  inf; 1-tol; 1; inf; inf];


end

if strcmp(kernel, 'DC_wiener_opt_pc')

    % hp = [c lam rho sig^2]
    lb = [-inf;  tol;  -1; -inf];
    ub = [ inf; 1-tol; 1; inf];
end

if strcmp(kernel, 'DC_wiener_opt_dc')
%     % hp = [a1 a2 ... aM c lam rho sig^2 a0]
%     %lb = [-inf*ones(M,1); -inf; tol;  tol; tol; -inf];
    lb = [-inf*ones(M,1); -inf; tol;  -1; -inf; -inf];
    ub = [ inf*ones(M,1);  inf; 1-tol; 1; inf; inf];

end

if strcmp(kernel, 'DC_wiener_opt_dc_pc')

    % hp = [c lam rho sig^2]
    lb = [-inf;  tol;  -1; -inf];
    ub = [ inf; 1-tol; 1; inf];
end


if strcmp(kernel, 'DI_wiener')
    % hp = [a1 a2 ... aM c1 c2 ... cM sig^2 a0]
    lb = [-inf*ones(M,1); -inf*ones(M,1);   -inf; -inf];
    ub = [ inf*ones(M,1); inf*ones(M,1); inf; inf];
end
end
