function [res] = targ(x, a)
% targ - 1D peaky target density f(x) = exp(-x) / (1 + x)^a, used in the
% peakiness experiments of erraqabi2016pliable.
res = exp(-x) ./ ((1 + x).^a);
end
