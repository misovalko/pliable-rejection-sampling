function [res,M] = targ_sin(x,a)
% targ_sin - 1D oscillating target sin(a*pi*x - pi/2) + 1, used as an
% alternative target for some of the experiments.
%M = 1/integral(@(z) sin(a*z-pi/2)+1,0,1);
M=1;
res = M*(sin(a*pi*x-pi/2)+1);
end