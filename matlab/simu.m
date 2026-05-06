function [res]= simu(p,N)
% simu - draw N samples from a finite-support categorical distribution
% with probability vector p (p(k) is the probability of value k).
if nargin < 2
    N=1;
end
q = reshape(cumsum(p),1,length(p));
u = rand(1,N);
res = ones(1,N);
while (sum(u>q(res))>0)
    res = res + (u>q(res));
end
end
