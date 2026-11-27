function [O, XI1, XI2, K] = CalculateOutputKernel(uv,u, n, gp, M, kernel, hyper, issym)
%issym: use chol or svd to enforce the Output kernel to be symmetric (1) or
%not (0).
% in this case, Psi1 = Psi2
%O: N1 x N2 matrix
% [N1, ~] = size(Psi1);
% [N2, n] = size(Psi2);

gtrue = gp(1:n,1);
pc = gp(1:M+1,2);
Psi1 = CalculatePsi(uv,n);
Psi2 = CalculatePsi(u,n);
N1 = length(uv)-n+1;
N2 = length(uv)-n+1;
O = zeros(N1,N2);
switch kernel

    case 'DC_2nd'

        % hp = [c lam rho sig^2 a0]
        % DC_wiener_bd:  c (Psi Kdc Psi').^2
        ts = 1:n;
        c = exp(hyper(1));
        lam = hyper(2); rho = hyper(3);

        U = (lam*rho).^(ts)';
        V = (lam/rho).^(ts)';
        K = tril(U*V')+triu(V*U',1);

        if issym == 1
            try
                Kc = chol(K)';
                tmp = Psi2*Kc;
            catch
                [Uk,Sk,~] = svd(K);
                tmp = Psi2*Uk*sqrt(Sk);
            end
            Otmp = tmp*tmp';
        else
            Otmp = Psi1*K*Psi2';
        end


        O = c*Otmp.^2;

        XI1 = []; XI2 = [];


    case 'NEW_2nd'
        % hp = [c lam rho sig^2 a0]
        % NEW_2nd: c (Psi K Psi').^2

        c = exp(hyper(1));
        lam = hyper(2); rho = hyper(3);

        ts = 1:n;
        U = (lam*rho).^(ts)';
        V = (lam/rho).^(ts)';
        K = tril(U*V')+triu(V*U',1);

        [TI,TJ] = meshgrid(1:n, 1:n);
        indxi = zeros(n*(n+1)/2,1);
        indxj = zeros(n*(n+1)/2,1);
        for i = 1:n
            ii = (2*n+1-i)*i/2;
            indxi(ii-n+i:ii) = diag(TI,i-1);
            indxj(ii-n+i:ii) = diag(TJ,i-1);
        end

        indx = [indxj,indxi];

        P2 = zeros(n*(n+1)/2,n*(n+1)/2);
        for i = 1:n*(n+1)/2
            for j = 1:n*(n+1)/2
                t = indx(i,:);
                s = indx(j,:);
                P2(i,j) = lam^(t(1)+t(2)+s(1)+s(2))*rho^(abs(t(1)+t(2)-s(1)-s(2)));
            end
        end
        P2 = c*P2;


        Phi21 = zeros(N2,n*(n+1)/2);
        Phi22 = zeros(N2,n*(n+1)/2);
        for i = 1:n
            ii = (2*n+1-i)*i/2;
            Phi21(:,ii-n+i:ii) = Psi2(:,1:n-i+1);
            if i == 1
                Phi22(:,ii-n+i:ii) = Psi2;
            else
                Phi22(:,ii-n+i:ii) = 2*Psi2(:,i:n);
            end
        end
        Phi2 = Phi21.*Phi22;

        if issym == 1
            O2 = Phi2*P2*Phi2';
        else
            Phi11 = zeros(N1,n*(n+1)/2);
            Phi12 = zeros(N1,n*(n+1)/2);
            for i = 1:n
                ii = (2*n+1-i)*i/2;
                Phi11(:,ii-n+i:ii) = Psi1(:,1:n-i+1);
                if i == 1
                    Phi12(:,ii-n+i:ii) = Psi1;
                else
                    Phi12(:,ii-n+i:ii) = 2*Psi1(:,i:n);
                end
            end
            Phi1 = Phi11.*Phi12;
            O2 = Phi1*P2*Phi2';
        end

        O = O2;

        XI1 = []; XI2 = [];

    case 'TC_poly'
        %[c1 c2 ... cM lam1 lam2 ... lamM sig^2 h0]
        %TC_poly: c1 (Psi Ktc1 Psi') + c2 (Psi Ktc2 Psi').^2 + ... + cM (Psi KtcM Psi').^M
        for i = 1:M
            t=hyper(M+i).^(1:n);
            triuP = triu(repmat(t,n,1),1);
            K = triuP + triuP' + diag(t);
            if issym == 1
                try
                    Kc = chol(K)';
                    tmp = Psi2*Kc;
                catch
                    [Uk,Sk,~] = svd(K);
                    tmp = Psi2*Uk*sqrt(Sk);
                end
                Otmp = tmp*tmp';
            else
                Otmp = Psi1*K*Psi2';
            end
            O = O + exp(hyper(i))*(Otmp).^i;
        end
        XI1 = []; XI2 = [];

    case 'DC_poly'
        %[c1 c2 ... cM lam1 lam2 ... lamM rho1 rho2 ... rhoM sig^2 h0]
        %TC_poly: c1 (Psi Kdc1 Psi') + c2 (Psi Kdc2 Psi').^2 + ... + cM (Psi KdcM Psi').^M
        for i = 1:M
            U = (hyper(M+i)*hyper(2*M+i)).^(1:n)';
            V = (hyper(M+i)/hyper(2*M+i)).^(1:n)';
            K = tril(U*V')+triu(V*U',1);
            if issym == 1
                try
                    Kc = chol(K)';
                    tmp = Psi2*Kc;
                catch
                    [Uk,Sk,~] = svd(K);
                    tmp = Psi2*Uk*sqrt(Sk);
                end
                Otmp = tmp*tmp';
            else
                Otmp = Psi1*K*Psi2';
            end
            O = O + exp(hyper(i))*(Otmp).^i;
        end
        XI1 = []; XI2 = [];

    case 'DC_mpoly'
        % hp = [c1 c2 ... cM lam1 lam21 lam22 ... lamM1 ...lamMM rho1 rho21 rho22 ... rhoM1 ...rhoMM  sig^2 h0]
        % DC_mpoly: c1 (Psi Kdc1 Psi') + c2 (Psi Kdc21 Psi').*(Psi Kdc22 Psi') + ... + cM (Psi KdcM1 Psi').*(Psi KdcM2 Psi').*....*(Psi KdcMM Psi')
        for i = 1:M
            Ot = ones(N1,N2);
            for mi = 1:i
                idlam = M+i*(i-1)/2+mi;
                idrho = M+M*(M+1)/2+i*(i-1)/2+mi;
                U = (hyper(idlam)*hyper(idrho)).^(0:n-1)';
                V = (hyper(idlam)/hyper(idrho)).^(0:n-1)';
                K = tril(U*V')+triu(V*U',1);
                if issym == 1
                    try
                        Kc = chol(K)';
                        tmp = Psi2*Kc;
                    catch
                        [Uk,Sk,~] = svd(K);
                        tmp = Psi2*Uk*sqrt(Sk);
                    end
                    Otmp = tmp*tmp';
                else
                    Otmp = Psi1*K*Psi2';
                end

                Ot = Ot.*Otmp;
            end
            O = O + exp(hyper(i))*Ot;
        end
        XI1 = []; XI2 = [];

    case 'DC_LNL'
        %[c1 c2 ... cM lam1 lam21 lam22 ... lamM1 lamM2 rho1 rho21 rho22 ... rhoM1 rhoM2 sig^2 h0]
        for i = 1:M
            if i == 1
                U = (hyper(M+1)*hyper(3*M)).^(1:n)';
                V = (hyper(M+1)/hyper(3*M)).^(1:n)';
                K = tril(U*V')+triu(V*U',1);
                if issym == 1
                    try
                        Kc = chol(K)';
                        tmp = Psi2*Kc;
                    catch
                        [Uk,Sk,~] = svd(K);
                        tmp = Psi2*Uk*sqrt(Sk);
                    end
                    Otmp = tmp*tmp';
                else
                    Otmp = Psi1*K*Psi2';
                end
                O = O + exp(hyper(1))*(Otmp).^1;

            else
                U1 = (hyper(2*i+M-2)*hyper(3*M+2*i-3)).^(1:n)';
                V1 = (hyper(2*i+M-2)/hyper(3*M+2*i-3)).^(1:n)';
                K1 = tril(U1*V1')+triu(V1*U1',1);


                Ot = zeros(N1,N2);
                for di=1:n
                    for dj=1:n
                        K2 = zeros(n,n);
                        for ii = 1:n
                            for jj = 1:n
                                if ii >= di && jj >= dj
                                    K2(ii,jj)=hyper(2*i+M-1)^(ii-di+jj-dj)*hyper(3*M+2*i-2)^(abs(ii-di-jj+dj));
                                end
                            end
                        end
                        Ot = Ot + K1(di,dj)*(Psi1*K2*Psi2').^i;

                    end
                end
                O = O + exp(hyper(i))*Ot;
            end
        end
        XI1 = []; XI2 = [];



    case 'TC_wiener_bd'
        % hp = [a1 a2 ... aM c lam  sig^2 a0]
        % TC_wiener_bd: a1^2 (Psi Ktc Psi') + a2^2 (Psi Ktc Psi').^2 + ... + aM^2 (Psi Ktc Psi').^M
        t=hyper(M+2).^(0:n-1);
        triuP = triu(repmat(t,n,1),1);
        K = triuP + triuP' + diag(t);
        if issym == 1
            try
                Kc = chol(K)';
                tmp = Psi2*Kc;
            catch
                [Uk,Sk,~] = svd(K);
                tmp = Psi2*Uk*sqrt(Sk);
            end
            Otmp = tmp*tmp';
        else
            Otmp = Psi1*K*Psi2';
        end

        for i = 1:M
            O = O + hyper(i)^2*(exp(hyper(M+1))*Otmp).^i;
        end
        XI1 = []; XI2 = [];


    case 'TC_wiener_opt'
        % hp = [a1 a2 ... aM c lam  sig^2 a0]
        % TC_wiener_full: a1^2 (Psi Ktc Psi') + a2^2 (Psi Ktc Psi').^2 + ... +
        % aM^2 (Psi Ktc Psi').^M + off-diagonal blocks
        t=hyper(M+2).^(0:n-1);
        triuP = triu(repmat(t,n,1),1);
        K = triuP + triuP' + diag(t);
        if issym == 1
            xi = Psi2*t';
            try
                Kc = chol(K)';
                tmp = Psi2*Kc;
            catch
                [Uk,Sk,~] = svd(K);
                tmp = Psi2*Uk*sqrt(Sk);
            end
            Otmp = tmp*tmp';

        else
            xi1 = Psi1*t';
            xi2 = Psi2*t';
            Otmp = Psi1*K*Psi2';
        end

        for i = 1:M
            O = O + hyper(i)^2*(exp(hyper(M+1))*Otmp).^i;
        end



        for i = 1:M
            for j = i+1:M
                if issym == 1
                    tmpp = (xi.^i)*(xi.^j)';
                    O = O + hyper(i)*hyper(j)*exp(hyper(M+1)*(i+j)/2)*(tmpp+tmpp');
                else
                    O = O + hyper(i)*hyper(j)*exp(hyper(M+1)*(i+j)/2)*((xi1.^i)*(xi2.^j)'+(xi1.^j)*(xi2.^i)');
                end
            end
        end
        XI1 = []; XI2 = [];


    case 'OPT_wiener_bd'
        % hp = [a1 a2 ... aM c lam rho sig^2 a0]
        % TC_wiener_bd: a1^2 (Psi Kopt Psi') + a2^2 (Psi Kopt Psi').^2 + ... + aM^2 (Psi Kopt Psi').^M

        t=gtrue';
        K = t'*t;
        if issym == 1
            xi = Psi2*t';
        else
            xi1 = Psi1*t';
            xi2 = Psi2*t';
        end

        XI1 = zeros(N2,M);
        %         for i = 1:M
        %             if issym == 1
        %                 XI1(:,i) = hyper(i)*exp(hyper(M+1)*i/2)*xi.^i;
        %                 O = O + hyper(i)^2*exp(hyper(M+1)*i)*(xi.^i)*(xi.^i)';
        %             else
        %                 O = O + hyper(i)^2*exp(hyper(M+1)*i)*(xi1.^i)*(xi2.^i)';
        %             end
        %
        %         end
        for i = 1:M
            if issym == 1
                XI1(:,i) = pc(i+1)*xi.^i;
                O = O + pc(i+1)^2*(xi.^i)*(xi.^i)';
            else
                O = O + pc(i+1)^2*(xi1.^i)*(xi2.^i)';
            end

        end

        XI2 = XI1;




    case 'OPT_wiener_opt'
        % hp = [a1 a2 ... aM c lam rho  sig^2 a0]
        % TC_wiener_full: a1^2 (Psi Kopt Psi') + a2^2 (Psi Kopt Psi').^2 + ... +
        % aM^2 (Psi Kopt Psi').^M + off-diagonal blocks

        t=gtrue';
        K = t'*t;
        if issym == 1
            xi = Psi2*t';

        else
            xi1 = Psi1*t';
            xi2 = Psi2*t';
        end

        Xi = zeros(N2,M);
        XI2 = zeros(N2,M^2);
        %         for i = 1:M
        %             if issym == 1
        %                 Xi(:,i) = hyper(i)*exp(hyper(M+1)*i/2)*xi.^i;
        %                 XI2(:,(i-1)*M+1:i*M) = repmat(hyper(i)*exp(hyper(M+1)*i/2)*xi.^i,1,M);
        %             end
        %             for j = i:M
        %                 if issym == 1
        %                     tmpp = (xi.^i)*(xi.^j)';
        %                     if j > i
        %                         O = O + hyper(i)*hyper(j)*exp(hyper(M+1)*(i+j)/2)*(tmpp+tmpp');
        %                     else
        %                         O = O + hyper(i)^2*exp(hyper(M+1)*i)*tmpp;
        %                     end
        %                 else
        %                     if j > i
        %                         O = O + hyper(i)*hyper(j)*exp(hyper(M+1)*(i+j)/2)*((xi1.^i)*(xi2.^j)'+(xi1.^j)*(xi2.^i)');
        %                     else
        %                         O = O + hyper(i)^2*exp(hyper(M+1)*i)*(xi1.^i)*(xi2.^i)';
        %                     end
        %                 end
        %             end
        %         end

        for i = 1:M
            if issym == 1
                Xi(:,i) = pc(i+1)*xi.^i;
                XI2(:,(i-1)*M+1:i*M) = repmat(pc(i+1)*xi.^i,1,M);
            end
            for j = i:M
                if issym == 1
                    tmpp = (xi.^i)*(xi.^j)';
                    if j > i
                        O = O + pc(i+1)*pc(j+1)*(tmpp+tmpp');
                    else
                        O = O + pc(i+1)^2*tmpp;
                    end
                else
                    if j > i
                        O = O + pc(i+1)*pc(j+1)*((xi1.^i)*(xi2.^j)'+(xi1.^j)*(xi2.^i)');
                    else
                        O = O + pc(i+1)^2*(xi1.^i)*(xi2.^i)';
                    end
                end
            end
        end

        XI1 = repmat(Xi,1,M);


    case 'DC_wiener_bd_pc'
        % hp = [c lam rho sig^2]
        % DC_wiener_bd: c1 (Psi Kdc Psi') + c2 (Psi Kdc Psi').^2 + ... + cM (Psi Kdc Psi').^M
        ts = 1:n;
        U = (hyper(2)*hyper(3)).^(ts)';
        V = (hyper(2)/hyper(3)).^(ts)';
        K = tril(U*V')+triu(V*U',1);

        c = hyper(1)^3;
        if issym == 1
            try
                Kc = chol(K)';
                tmp = Psi2*Kc;
            catch
                [Uk,Sk,~] = svd(K);
                tmp = Psi2*Uk*sqrt(Sk);
            end
            Otmp = tmp*tmp';
        else
            Otmp = Psi1*K*Psi2';
        end

        for i = 1:M
            O = O + pc(i+1)^2*(c^2*Otmp).^i;
        end
        XI1 = []; XI2 = [];

    case 'DC_wiener_ch_pc'
        % hp = [c lam rho sig^2]
        % DC_wiener_bd: c1 (Psi Kdc Psi') + c2 (Psi Kdc Psi').^2 + ... + cM (Psi Kdc Psi').^M
        ts = 1:n;
        U = (hyper(2)*hyper(3)).^(ts)';
        V = (hyper(2)/hyper(3)).^(ts)';
        K = tril(U*V')+triu(V*U',1);


        if issym == 1
            try
                Kc = chol(K)';
                tmp = Psi2*Kc;
            catch
                [Uk,Sk,~] = svd(K);
                tmp = Psi2*Uk*sqrt(Sk);
            end
            Otmp = tmp*tmp';
        else
            Otmp = Psi1*K*Psi2';
        end

        Nu = min(N1,N2);
        H1 = zeros(N1, M^2*Nu);
        H2 = zeros(N2, M*Nu);
        for i = 1:M

            Ot = Otmp.^i;
            if issym == 1
                [U,S,~] = svd(Ot);
                Us = pc(i+1)*hyper(1)^i*U*sqrt(S);
                Uv = Us;
            else

                [U,S,V] = svd(Ot,'econ');
                Us = pc(i+1)*hyper(1)^i*U*sqrt(S);
                Uv = pc(i+1)*hyper(1)^i*V*sqrt(S);
            end
            H1(:,(i-1)*M*Nu+1:i*M*Nu) = repmat(Us,1,M);
            H2(:,(i-1)*Nu+1:i*Nu) = Uv;
            %O = O + pc(i+1)^2*(exp(hyper(1))*Otmp).^i;
        end

        H2 = repmat(H2,1,M);
        O = H1*H2';
        %         if issym == 1
        %             [Ut,St,~] = svd(O);
        %             tmp = Ut*sqrt(St);
        %             O = tmp*tmp';
        %         end




        XI1 = []; XI2 = [];



    case 'Sumc_wiener_sumc'
        % hp = [a1 a2 c lam rho sig^2 a0]
        % Sumc_wiener_sumc_pc: c1 (Psi K Psi') + c2 (Psi K Psi').^2 + offdiag

        c = hyper(M+1);

        [TI,TJ] = meshgrid(1:n, 1:n);
        indxi = zeros(n*(n+1)/2,1);
        indxj = zeros(n*(n+1)/2,1);
        for i = 1:n
            ii = (2*n+1-i)*i/2;
            indxi(ii-n+i:ii) = diag(TI,i-1);
            indxj(ii-n+i:ii) = diag(TJ,i-1);
        end

        indx = [indxj,indxi];

        ts = 1:n;
        U = (hyper(M+2)*hyper(M+3)).^(ts)';
        V = (hyper(M+2)/hyper(M+3)).^(ts)';
        K = (tril(U*V')+triu(V*U',1));
        P1 = c^2*K;
        O1 = Psi1*P1*Psi2';

        P2 = zeros(n*(n+1)/2,n*(n+1)/2);
        for i = 1:n*(n+1)/2
            for j = 1:n*(n+1)/2
                t = indx(i,:);
                s = indx(j,:);
                P2(i,j) = hyper(M+2)^(t(1)+t(2)+s(1)+s(2))*hyper(M+3)^(abs(t(1)+t(2)-s(1)-s(2)));
            end
        end
        P2 = c^4*P2;

        P12 = zeros(n,n*(n+1)/2);
        for i = 1:n
            for j = 1:n*(n+1)/2
                t = i;
                s = indx(j,:);
                P12(i,j) = hyper(M+2)^(t+s(1)+s(2))*hyper(M+3)^(abs(t-s(1)-s(2)));
            end
        end
        P12 = c^3*P12;



        Phi21 = zeros(N2,n*(n+1)/2);
        Phi22 = zeros(N2,n*(n+1)/2);
        for i = 1:n
            ii = (2*n+1-i)*i/2;
            Phi21(:,ii-n+i:ii) = Psi2(:,1:n-i+1);
            if i == 1
                Phi22(:,ii-n+i:ii) = Psi2;
            else
                Phi22(:,ii-n+i:ii) = 2*Psi2(:,i:n);
            end
        end
        Phi2 = Phi21.*Phi22;

        if issym == 1
            O2 = Phi2*P2*Phi2';
            O12 = Psi2*P12*Phi2';
            O21 = O12';
        else
            Phi11 = zeros(N1,n*(n+1)/2);
            Phi12 = zeros(N1,n*(n+1)/2);
            for i = 1:n
                ii = (2*n+1-i)*i/2;
                Phi11(:,ii-n+i:ii) = Psi1(:,1:n-i+1);
                if i == 1
                    Phi12(:,ii-n+i:ii) = Psi1;
                else
                    Phi12(:,ii-n+i:ii) = 2*Psi1(:,i:n);
                end
            end
            Phi1 = Phi11.*Phi12;
            O2 = Phi1*P2*Phi2';
            O12 = Phi1*P12'*Psi2';
            O21 = Psi1*P12*Phi2';
        end

        O = hyper(1)^2*O1 + hyper(2)^2*O2 + hyper(1)*hyper(2)*(O12 + O21);

        XI1 = []; XI2 = [];

    case 'Sumc_wiener_bd'
        % hp = [c lam rho sig^2]
        % Sumc_wiener_sumc_pc: c1 (Psi K Psi') + c2 (Psi K Psi').^2

        c = hyper(M+1);

        [TI,TJ] = meshgrid(1:n, 1:n);
        indxi = zeros(n*(n+1)/2,1);
        indxj = zeros(n*(n+1)/2,1);
        for i = 1:n
            ii = (2*n+1-i)*i/2;
            indxi(ii-n+i:ii) = diag(TI,i-1);
            indxj(ii-n+i:ii) = diag(TJ,i-1);
        end

        indx = [indxj,indxi];

        ts = 1:n;
        U = (hyper(M+2)*hyper(M+3)).^(ts)';
        V = (hyper(M+2)/hyper(M+3)).^(ts)';
        K = (tril(U*V')+triu(V*U',1));
        P1 = c^2*K;
        O1 = Psi1*P1*Psi2';

        P2 = zeros(n*(n+1)/2,n*(n+1)/2);
        for i = 1:n*(n+1)/2
            for j = 1:n*(n+1)/2
                t = indx(i,:);
                s = indx(j,:);
                P2(i,j) = hyper(M+2)^(t(1)+t(2)+s(1)+s(2))*hyper(M+3)^(abs(t(1)+t(2)-s(1)-s(2)));
            end
        end
        P2 = c^4*P2;


        Phi21 = zeros(N2,n*(n+1)/2);
        Phi22 = zeros(N2,n*(n+1)/2);
        for i = 1:n
            ii = (2*n+1-i)*i/2;
            Phi21(:,ii-n+i:ii) = Psi2(:,1:n-i+1);
            if i == 1
                Phi22(:,ii-n+i:ii) = Psi2;
            else
                Phi22(:,ii-n+i:ii) = 2*Psi2(:,i:n);
            end
        end
        Phi2 = Phi21.*Phi22;

        if issym == 1
            O2 = Phi2*P2*Phi2';
        else
            Phi11 = zeros(N1,n*(n+1)/2);
            Phi12 = zeros(N1,n*(n+1)/2);
            for i = 1:n
                ii = (2*n+1-i)*i/2;
                Phi11(:,ii-n+i:ii) = Psi1(:,1:n-i+1);
                if i == 1
                    Phi12(:,ii-n+i:ii) = Psi1;
                else
                    Phi12(:,ii-n+i:ii) = 2*Psi1(:,i:n);
                end
            end
            Phi1 = Phi11.*Phi12;
            O2 = Phi1*P2*Phi2';
        end

        O = hyper(1)^2*O1 + hyper(2)^2*O2;

        XI1 = []; XI2 = [];

    case 'Sumc_wiener_sumc_pc'
        % hp = [c lam rho sig^2]
        % Sumc_wiener_sumc_pc: c1 (Psi K Psi') + c2 (Psi K Psi').^2 + offdiag

        c = hyper(1)^3;

        [TI,TJ] = meshgrid(1:n, 1:n);
        indxi = zeros(n*(n+1)/2,1);
        indxj = zeros(n*(n+1)/2,1);
        for i = 1:n
            ii = (2*n+1-i)*i/2;
            indxi(ii-n+i:ii) = diag(TI,i-1);
            indxj(ii-n+i:ii) = diag(TJ,i-1);
        end

        indx = [indxj,indxi];

        ts = 1:n;
        U = (hyper(2)*hyper(3)).^(ts)';
        V = (hyper(2)/hyper(3)).^(ts)';
        K = (tril(U*V')+triu(V*U',1));
        P1 = c^2*K;
        O1 = Psi1*P1*Psi2';

        P2 = zeros(n*(n+1)/2,n*(n+1)/2);
        for i = 1:n*(n+1)/2
            for j = 1:n*(n+1)/2
                t = indx(i,:);
                s = indx(j,:);
                P2(i,j) = hyper(2)^(t(1)+t(2)+s(1)+s(2))*hyper(3)^(abs(t(1)+t(2)-s(1)-s(2)));
            end
        end
        P2 = c^4*P2;

        P12 = zeros(n,n*(n+1)/2);
        for i = 1:n
            for j = 1:n*(n+1)/2
                t = i;
                s = indx(j,:);
                P12(i,j) = hyper(2)^(t+s(1)+s(2))*hyper(3)^(abs(t-s(1)-s(2)));
            end
        end
        P12 = c^3*P12;



        Phi21 = zeros(N2,n*(n+1)/2);
        Phi22 = zeros(N2,n*(n+1)/2);
        for i = 1:n
            ii = (2*n+1-i)*i/2;
            Phi21(:,ii-n+i:ii) = Psi2(:,1:n-i+1);
            if i == 1
                Phi22(:,ii-n+i:ii) = Psi2;
            else
                Phi22(:,ii-n+i:ii) = 2*Psi2(:,i:n);
            end
        end
        Phi2 = Phi21.*Phi22;

        if issym == 1
            O2 = Phi2*P2*Phi2';
            O12 = Psi2*P12*Phi2';
            O21 = O12';
        else
            Phi11 = zeros(N1,n*(n+1)/2);
            Phi12 = zeros(N1,n*(n+1)/2);
            for i = 1:n
                ii = (2*n+1-i)*i/2;
                Phi11(:,ii-n+i:ii) = Psi1(:,1:n-i+1);
                if i == 1
                    Phi12(:,ii-n+i:ii) = Psi1;
                else
                    Phi12(:,ii-n+i:ii) = 2*Psi1(:,i:n);
                end
            end
            Phi1 = Phi11.*Phi12;
            O2 = Phi1*P2*Phi2';
            O12 = Phi1*P12'*Psi2';
            O21 = Psi1*P12*Phi2';
        end

        O = pc(2)^2*O1 + pc(3)^2*O2 + pc(2)*pc(3)*(O12 + O21);

        XI1 = []; XI2 = [];


    case 'Sumc_wiener_bd_pc'
        % hp = [c lam rho sig^2]
        % Sumc_wiener_sumc_pc: c1 (Psi K Psi') + c2 (Psi K Psi').^2

        c = hyper(1)^3;

        [TI,TJ] = meshgrid(1:n, 1:n);
        indxi = zeros(n*(n+1)/2,1);
        indxj = zeros(n*(n+1)/2,1);
        for i = 1:n
            ii = (2*n+1-i)*i/2;
            indxi(ii-n+i:ii) = diag(TI,i-1);
            indxj(ii-n+i:ii) = diag(TJ,i-1);
        end

        indx = [indxj,indxi];

        ts = 1:n;
        U = (hyper(2)*hyper(3)).^(ts)';
        V = (hyper(2)/hyper(3)).^(ts)';
        K = (tril(U*V')+triu(V*U',1));
        P1 = c^2*K;
        O1 = Psi1*P1*Psi2';

        P2 = zeros(n*(n+1)/2,n*(n+1)/2);
        for i = 1:n*(n+1)/2
            for j = 1:n*(n+1)/2
                t = indx(i,:);
                s = indx(j,:);
                P2(i,j) = hyper(2)^(t(1)+t(2)+s(1)+s(2))*hyper(3)^(abs(t(1)+t(2)-s(1)-s(2)));
                %P2(i,j) = hyper(2)^(t(1)+t(2)+s(1)+s(2))*hyper(3)^(abs(t(1)-s(1))+abs(t(2)-s(2)));
            end
        end
        P2 = c^4*P2;


        Phi21 = zeros(N2,n*(n+1)/2);
        Phi22 = zeros(N2,n*(n+1)/2);
        for i = 1:n
            ii = (2*n+1-i)*i/2;
            Phi21(:,ii-n+i:ii) = Psi2(:,1:n-i+1);
            if i == 1
                Phi22(:,ii-n+i:ii) = Psi2;
            else
                Phi22(:,ii-n+i:ii) = 2*Psi2(:,i:n);
            end
        end
        Phi2 = Phi21.*Phi22;

        if issym == 1
            O2 = Phi2*P2*Phi2';
        else
            Phi11 = zeros(N1,n*(n+1)/2);
            Phi12 = zeros(N1,n*(n+1)/2);
            for i = 1:n
                ii = (2*n+1-i)*i/2;
                Phi11(:,ii-n+i:ii) = Psi1(:,1:n-i+1);
                if i == 1
                    Phi12(:,ii-n+i:ii) = Psi1;
                else
                    Phi12(:,ii-n+i:ii) = 2*Psi1(:,i:n);
                end
            end
            Phi1 = Phi11.*Phi12;
            O2 = Phi1*P2*Phi2';
        end

        O = pc(2)^2*O1 + pc(3)^2*O2;

        XI1 = []; XI2 = [];




    case 'DC_wiener_opt_pc'
        % hp = [c lam rho  sig^2]
        % DC_wiener_full: c1 (Psi Kdc Psi') + c2 (Psi Kdc Psi').^2 + ... +
        % cM (Psi Kdc Psi').^M + off-diagonal blocks

        c = hyper(1)^3;

        ts = 1:n;
        U = (hyper(2)*hyper(3)).^(ts)';
        V = (hyper(2)/hyper(3)).^(ts)';
        K = tril(U*V')+triu(V*U',1);
        t=(hyper(2)*hyper(3)).^(ts);

        if issym == 1
            xi = Psi2*t';
            try
                Kc = chol(K)';
                tmp = Psi2*Kc;
            catch
                [Uk,Sk,~] = svd(K);
                tmp = Psi2*Uk*sqrt(Sk);
            end
            Otmp = tmp*tmp';

        else
            xi1 = Psi1*t';
            xi2 = Psi2*t';
            Otmp = Psi1*K*Psi2';
        end

        for i = 1:M
            O = O + pc(i+1)^2*(c^2*Otmp).^i;
        end


        for i = 1:M
            for j = i+1:M
                if issym == 1
                    tmpp = (xi.^i)*(xi.^j)';
                    O = O +  pc(i+1)*pc(j+1)*c^(i+j)*(tmpp+tmpp');
                else
                    O = O +  pc(i+1)*pc(j+1)*c^(i+j)*((xi1.^i)*(xi2.^j)'+(xi1.^j)*(xi2.^i)');
                end
            end
        end
        XI1 = []; XI2 = [];


    case 'DC_wiener_opt_dc_pc'
        % hp = [c lam rho  sig^2 a0]
        % TC_wiener_full: c1 (Psi Kdc Psi') + c2 (Psi Kdc Psi').^2 + ... +
        % cM (Psi Kdc Psi').^M + off-diagonal blocks
        c = hyper(1)^3;
        ts = 1:n;
        U = (hyper(2)*hyper(3)).^(ts)';
        V = (hyper(2)/hyper(3)).^(ts)';
        K = tril(U*V')+triu(V*U',1);
        %t=(hyper(2)*hyper(3)).^(ts);
        t=(hyper(2)*hyper(3)).^(ts)/hyper(3);
        %t = sum(K)/n;
        %t = K(1,:);
        if issym == 1
            xi = Psi2*t';
            XI = repmat(xi,1,N2);
            try
                Kc = chol(K)';
                tmp = Psi2*Kc;
            catch
                [Uk,Sk,~] = svd(K);
                tmp = Psi2*Uk*sqrt(Sk);
            end
            Otmp = tmp*tmp';

        else
            xi1 = Psi1*t';
            xi2 = Psi2*t';
            XI1 = repmat(xi1,1,N2);
            XI2 = repmat(xi2,1,N1);
            Otmp = Psi1*K*Psi2';
        end

        for i = 1:M
            O = O + pc(i+1)^2*(c^2*Otmp).^i;
        end


        for i = 1:M
            for j = i+1:M
                if issym == 1
                    TMP = (Otmp.^i).*(XI.^(j-i));
                    O = O + pc(i+1)*pc(j+1)*c^(i+j)*(TMP+TMP');
                else
                    O = O + pc(i+1)*pc(j+1)*c^(i+j)*((Otmp.^i).*(XI2.^(j-i))'+(Otmp.^i).*(XI1.^(j-i)));
                end
            end
        end
        XI1 = []; XI2 = [];




    case 'DC_wiener_bd'
        % hp = [a1 a2 ... aM c lam rho sig^2 a0]
        % DC_wiener_bd: c1 (Psi Kdc Psi') + c2 (Psi Kdc Psi').^2 + ... + cM (Psi Kdc Psi').^M
        ts = 1:n;
        U = (hyper(M+2)*hyper(M+3)).^(ts)';
        V = (hyper(M+2)/hyper(M+3)).^(ts)';
        K = tril(U*V')+triu(V*U',1);

        if issym == 1
            try
                Kc = chol(K)';
                tmp = Psi2*Kc;
            catch
                [Uk,Sk,~] = svd(K);
                tmp = Psi2*Uk*sqrt(Sk);
            end
            Otmp = tmp*tmp';
        else
            Otmp = Psi1*K*Psi2';
        end

        for i = 1:M
            O = O + hyper(i)^2*(hyper(M+1)^2*Otmp).^i;
        end
        XI1 = []; XI2 = [];


    case 'DC_wh_bd'
        % hp = [c1 c2 ... cM lam1 rho1 lam2 rho2 sig^2 a0]

        if issym == 1
            N2 = length(u)-2*n+1;
            N1 = N2;
        else
            N1 = length(uv)-2*n+1;
            N2 = length(u)-2*n+1;
        end

        O = zeros(N1,N2);
        ts = 1:n;
        c = hyper(1:M).^3;
        lam1 = hyper(M+1); rho1 = hyper(M+2);
        lam2 = hyper(M+3); rho2 = hyper(M+4);
        U1 = (lam1*rho1).^(ts)';
        V1 = (lam1/rho1).^(ts)';
        K1 = tril(U1*V1')+triu(V1*U1',1);


        for tau = 1:n
            for sigma = 1:n

                %                 U1a = (lam1*rho1).^(ts-tau+1)';
                %                 V1a = (lam1/rho1).^(ts-sigma+1)';
                %
                %                 U1b = (lam1*rho1).^(ts-sigma+1)';
                %                 V1b = (lam1/rho1).^(ts-tau+1)';
                %
                %                 K1 = tril(U1a*V1a',sigma-tau)+triu(V1b*U1b',sigma-tau+1);

                if issym == 1
                    Psi1 = CalculatePsi(u, n, tau);
                    Psi2 = CalculatePsi(u, n, sigma);
                else
                    Psi1 = CalculatePsi(uv, n, tau);
                    Psi2 = CalculatePsi(u, n, sigma);
                end
                Otmp = Psi1*K1*Psi2';



                Ot = zeros(N1,N2);
                for i = 1:M
                    Ot = Ot + c(i)^2*Otmp.^i;
                end

                O = O + lam2^(sigma+tau)*rho2^abs(sigma-tau)*Ot;
            end
        end
        XI1 = []; XI2 = [];




    case 'DC_wiener_opt'
        %hp = [a1 a2 ... aM c lam rho sig^2 a0]
        % DC_wiener_full: c1 (Psi Kdc Psi') + c2 (Psi Kdc Psi').^2 + ... +
        % cM (Psi Kdc Psi').^M + off-diagonal blocks

        ts = 1:n;
        U = (hyper(M+2)*hyper(M+3)).^(ts)';
        V = (hyper(M+2)/hyper(M+3)).^(ts)';
        K = tril(U*V')+triu(V*U',1);
        t=(hyper(M+2)*hyper(M+3)).^(ts);
        if issym == 1
            xi = Psi2*t';
            try
                Kc = chol(K)';
                tmp = Psi2*Kc;
            catch
                [Uk,Sk,~] = svd(K);
                tmp = Psi2*Uk*sqrt(Sk);
            end
            Otmp = tmp*tmp';

        else
            xi1 = Psi1*t';
            xi2 = Psi2*t';
            Otmp = Psi1*K*Psi2';
        end

        for i = 1:M
            O = O + hyper(i)^2*(hyper(M+1)^2*Otmp).^i;
        end


        for i = 1:M
            for j = i+1:M
                if issym == 1
                    tmpp = (xi.^i)*(xi.^j)';
                    O = O + hyper(i)*hyper(j)*hyper(M+1)^(i+j)*(tmpp+tmpp');
                else
                    O = O + hyper(i)*hyper(j)*hyper(M+1)^(i+j)*((xi1.^i)*(xi2.^j)'+(xi1.^j)*(xi2.^i)');
                end
            end
        end


        XI1 = []; XI2 = [];

    case 'DC_wh_opt'
        % hp = [a1 a2 ... aM c lam1 rho1 lam2 rho2 sig^2 a0]

        if issym == 1
            N2 = length(u)-2*n+1;
            N1 = N2;
        else
            N1 = length(uv)-2*n+1;
            N2 = length(u)-2*n+1;
        end

        O = zeros(N1,N2);
        ts = 1:n;
        pc = hyper(1:M);
        c = hyper(M+1).^3;
        lam1 = hyper(M+2); rho1 = hyper(M+3);
        lam2 = hyper(M+4); rho2 = hyper(M+5);
        U1 = (lam1*rho1).^(ts)';
        V1 = (lam1/rho1).^(ts)';
        K1 = tril(U1*V1')+triu(V1*U1',1);

        t=(lam1*rho1).^(1:n);

        for tau = 1:n
            for sigma = 1:n
                if issym == 1
                    Psi1 = CalculatePsi(u, n, tau);
                    Psi2 = CalculatePsi(u, n, sigma);
                else
                    Psi1 = CalculatePsi(uv, n, tau);
                    Psi2 = CalculatePsi(u, n, sigma);
                end
                Otmp = Psi1*K1*Psi2';
                xi1 = Psi1*t';
                xi2 = Psi2*t';

                Ot = zeros(N1,N2);
                for i = 1:M
                    Ot = Ot + pc(i)^2*(c^2*Otmp).^i;
                end

                for i = 1:M
                    for j = i+1:M
                        Ot = Ot + pc(i)*pc(j)*c^(i+j)*((xi1.^i)*(xi2.^j)'+(xi1.^j)*(xi2.^i)');
                    end
                end

                O = O + lam2^(sigma+tau)*rho2^abs(sigma-tau)*Ot;
            end
        end
        XI1 = []; XI2 = [];


    case 'DC_wiener_opt_dc'
        % hp = [a1 a2 ... aM c lam rho sig^2 a0]
        % TC_wiener_full: c1 (Psi Kdc Psi') + c2 (Psi Kdc Psi').^2 + ... +
        % cM (Psi Kdc Psi').^M + off-diagonal blocks

        ts = 1:n;
        U = (hyper(M+2)*hyper(M+3)).^(ts)';
        V = (hyper(M+2)/hyper(M+3)).^(ts)';
        K = tril(U*V')+triu(V*U',1);
        t=(hyper(M+2)*hyper(M+3)).^(ts);

        if issym == 1
            xi = Psi2*t';
            XI = repmat(xi,1,N2);
            try
                Kc = chol(K)';
                tmp = Psi2*Kc;
            catch
                [Uk,Sk,~] = svd(K);
                tmp = Psi2*Uk*sqrt(Sk);
            end
            Otmp = tmp*tmp';

        else
            xi1 = Psi1*t';
            xi2 = Psi2*t';
            XI1 = repmat(xi1,1,N2);
            XI2 = repmat(xi2,1,N1);
            Otmp = Psi1*K*Psi2';
        end

        for i = 1:M
            O = O + hyper(i)^2*(hyper(M+1)^2*Otmp).^i;
        end


        for i = 1:M
            for j = i+1:M
                if issym == 1
                    TMP = (Otmp.^i).*(XI.^(j-i));
                    O = O + hyper(i)*hyper(j)*hyper(M+1)^(i+j)*(TMP+TMP');
                else
                    O = O + hyper(i)*hyper(j)*hyper(M+1)^(i+j)*((Otmp.^i).*(XI2.^(j-i))'+(Otmp.^i).*(XI1.^(j-i)));
                end
            end
        end


        XI1 = []; XI2 = [];

    case 'DC_wh_dc'
        % hp = [c1 c2 ... cM lam1 rho1 lam2 rho2 sig^2 a0]

        if issym == 1
            N2 = length(u)-2*n+1;
            N1 = N2;
        else
            N1 = length(uv)-2*n+1;
            N2 = length(u)-2*n+1;
        end

        O = zeros(N1,N2);
        ts = 1:n;
        pc = hyper(1:M);
        c = hyper(M+1).^3;
        lam1 = hyper(M+2); rho1 = hyper(M+3);
        lam2 = hyper(M+4); rho2 = hyper(M+5);
        U1 = (lam1*rho1).^(ts)';
        V1 = (lam1/rho1).^(ts)';
        K1 = tril(U1*V1')+triu(V1*U1',1);

        t=(lam1*rho1).^(1:n);

        for tau = 1:n
            for sigma = 1:n
                if issym == 1
                    Psi1 = CalculatePsi(u, n, tau);
                    Psi2 = CalculatePsi(u, n, sigma);
                else
                    Psi1 = CalculatePsi(uv, n, tau);
                    Psi2 = CalculatePsi(u, n, sigma);
                end
                Otmp = Psi1*K1*Psi2';
                xi1 = Psi1*t';
                xi2 = Psi2*t';
                XI1 = repmat(xi1,1,N2);
                XI2 = repmat(xi2,1,N1);

                Ot = zeros(N1,N2);
                for i = 1:M
                    Ot = Ot + pc(i)^2*(c^2*Otmp).^i;
                end

                for i = 1:M
                    for j = i+1:M
                        Ot = Ot + pc(i)*pc(j)*c^(i+j)*((Otmp.^i).*(XI2.^(j-i))'+(Otmp.^i).*(XI1.^(j-i)));
                    end
                end

                O = O + lam2^(sigma+tau)*rho2^abs(sigma-tau)*Ot;
            end
        end
        XI1 = []; XI2 = [];


    case 'DI_wiener'
        % hp = [a1 a2 ... aM c1 c2 ... cM sig^2 a0]
        % DI_wiener: a1^2 (c1 Psi Psi') + a2^2 (c2 Psi Psi').^2 + ... + aM^2 (cM Psi Psi').^M

        Otmp = Psi1*Psi2';
        K = eye(n);

        for i = 1:M
            O = O + hyper(i)^2*(exp(hyper(M+i))*Otmp).^i;
        end
        XI1 = []; XI2 = [];
end

end