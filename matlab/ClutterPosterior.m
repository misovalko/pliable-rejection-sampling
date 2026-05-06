% ClutterPosterior - posterior of the clutter problem (Minka 2001),
% used as a non-trivial multimodal target in the PRS clutter experiments.
classdef ClutterPosterior<handle
    properties
        p % probability that a point is not an outlier
        sigma % variance -- covariance
        data % datapoints n*dim
        dim % dimension
        n % number of points
    end
    methods
        function self = ClutterPosterior(sigma,p,data)
            self.p = p;
            self.sigma = sigma;
            self.data = data;
            [self.n, self.dim] = size(data);
        end
        
        function res = logeval(self,theta)
            % evaluates log(target) at the single point theta
            prior = -0.5*sum(theta.^2 ./self.sigma.^2)- 0.5*self.dim*log(2*pi)-sum(log(self.sigma));
            model = -0.5*sum((self.data-ones(self.n,1)*theta).^2,2) - self.dim*0.5*log(2*pi) + log(self.p);
            noise = -0.5*sum(self.data.^2/100^2,2) - self.dim*0.5*log(2*pi) - self.dim*log(100) + log(1-self.p);
            a_max = max([model,noise],[],2);
            %fprintf('prior=%d , likelihoods= %d', prior, sum(log(exp(model-a_max) + exp(noise - a_max)) + a_max));
            res = prior + sum(log(exp(model-a_max) + exp(noise - a_max)) + a_max);
        end
        
        function res = eval(self,thetas)
            res = arrayfun(@(s) exp(self.logeval(thetas(s,:))),1:size(thetas,1))';
        end
        
    end
end