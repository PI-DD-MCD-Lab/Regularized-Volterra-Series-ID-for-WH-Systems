function [Psi] = CalculatePsi_u(x, n, lag)
%Input: x --> input, n --> memory length
% N= length(x);
% Psi = zeros(N-n,n);
% for j = 1:n
%     Psi(:,j) = x(n-j+1:N-j);
% end

N= length(x);

if nargin < 3    
    Psi = zeros(N-n+1,n);
    for j=1:n
        Psi(:,j) = x(n-j+1:N-j+1);
    end
else
    %lag is from 0 -> n
    Psi = zeros(N-2*n+2,n);
    for j=1:n
        Psi(:,j) = x(2*n-j-lag:N-j+1-lag);
    end
end
end