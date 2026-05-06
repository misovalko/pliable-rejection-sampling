% ksreg - kernel-smoothing regression / pliable proposal estimator used
% by PRS (Pliable Rejection Sampling). Stores datapoints X and target
% evaluations Y, exposes evaluation (kEval) and sampling (kSampl).
classdef ksreg<handle
    properties
        X % datapoints
        Y % f(datapoints)
        h % bandwidth
        dim % dimension
        n % num of datapoints
        A % width of the interval where X lives
        offset % the offset (wrt 0) the intervel where X lives
               % X \in [offset,offset+A]
        normaliz % normalization constant estimate
    end
    methods
        function self = ksreg(X,Y,h,A,offset)
            self.X = X;
            self.Y = Y;
            self.h = h;
            [self.n, self.dim] = size(X);
            if(nargin < 4)
                A = ones(1,self.dim);
                offset = zeros(1,self.dim);
            elseif(nargin < 5)
                offset = zeros(1,self.dim);
            end
            self.A = A;
            self.offset = offset;
            self.normaliz = mean(Y)*prod(A);
        end
        
        function res = kEval_single(self,data)
            % data here is a single datapoint of dimension dim
            res = sum(prod(normpdf((ones(self.n,1)*data-self.X)./(ones(self.n,1)*self.h)),2).*self.Y)/(self.n*prod(self.h./self.A));
        end
        
        function res = kEval(self,data)
            % data here is N datapoints of dimension dim
            res = arrayfun(@(s) self.kEval_single(data(s,:)),1:size(data,1))';
        end
        
        function samples = kSampl(self,N,shift)
            samples = zeros(N,self.dim);
            idx = rand(N,1)< 1/(1+shift);
            n_idx = sum(idx);
            p = self.Y/sum(self.Y);
            samp_idx = simu(p,n_idx)';
            samples(idx,:) = normrnd(self.X(samp_idx,:),ones(n_idx,1)*self.h);
            %samples(idx,:) = abs(normrnd(self.X(samp_idx,:),ones(n_idx,1)*self.h));
            samples(idx==0,:) = ones(N-n_idx,1)*self.offset +rand(N-n_idx,self.dim).*(ones(N-n_idx,1)*self.A);
        end
    end
end