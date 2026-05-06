"""PRS_clutter - Python clutter-problem experiment for PRS in higher dim.

Builds a ClutterPosterior in dim=3 and runs a kernel-smoothing PRS pass
against it. Originally written for Python 2.7 + an older sklearn API
(see Archival notes in README.md); not actively maintained.
"""
from __future__ import division
import matplotlib.pyplot as plt
import numpy as np
import numpy.random as npr
from scipy.integrate import quad, nquad
from scipy.optimize import fmin
from mpl_toolkits.mplot3d import Axes3D
from sklearn.neighbors.kde import KernelDensity

def logaddexp(loga, logb):
    '''Compute log(exp(loga) + exp(logb)) while minimizing the possibility of
    over/underflow.'''

    m = np.maximum(loga, logb)
    return np.log(np.exp(loga - m) + np.exp(logb - m)) + m


class Clutter(object):
    """
    The clutter problem model.
    """

    def __init__(self, sigma, pi):
        assert isinstance(sigma, np.ndarray)
        self.pi = pi
        self.sigma = sigma
        self.dim = len(sigma)

    def sample(self, m):
        theta = npr.randn(self.dim) * self.sigma
        x = []
        for i in range(m):

            if npr.rand() < self.pi:
                x.append(theta + npr.randn(self.dim))
            else:
                x.append(npr.randn(self.dim) * 100)

        return theta, np.array(x)

    def posterior(self, data):
        assert data.shape[1] == (self.dim)
        return ClutterPosterior(self.sigma, self.pi, data)

class ClutterPosterior(object):
    """
    A distribution object for the posterior of the clutter problem.
    """

    def __init__(self, sigma, pi, data):

        self.pi = pi
        self.data = data
        self.num_points, self.dim = data.shape
        self.sigma = sigma
        self.zstore = None

    def dimensions(self):
        return self.dim

    def state_space(self):
        return (-np.inf * np.ones(self.dim), np.inf * np.ones(self.dim))

    def log_prior(self, theta):
        return -0.5 * (theta ** 2 / self.sigma ** 2).sum() - self.dim * 0.5 * np.log(2 * np.pi) - np.log(self.sigma).sum()

    def log_likelihoods(self, theta):
        e = 0
        for i in range(self.num_points):
            e += self.log_likelihood(theta, i)
        return e

    def log_likelihood(self, theta, i):
        model = -0.5 * ((self.data[i, :] - theta) ** 2).sum() - self.dim * 0.5 * np.log(2 * np.pi)
        noise = -0.5 * (self.data[i, :] ** 2 / 100. ** 2).sum() - self.dim * 0.5 * np.log(2 * np.pi) - self.dim * np.log(100)
        return float(logaddexp(model + np.log(self.pi), noise + np.log(1 - self.pi)))

    def negative_energy(self, theta):
        if self.dim == 1 and isinstance(theta, float):
            theta = np.array([theta])
        prior = self.log_prior(theta)
        likelihoods = self.log_likelihoods(theta)
        return float(prior + likelihoods)

    def log_density(self, theta):
        return self.negative_energy(theta) - np.log(self.z())

    def flexible_negative_energy(self,*arg):
        dim = len(arg)
        theta = np.array([arg[k] for k in range(dim)])
        return np.exp(self.negative_energy(theta))

    def opposite_log_density(self, *arg):
        dim = len(arg)
        theta = np.array([arg[k] for k in range(dim)])
        return -self.log_density(theta)

    def z(self):
        if self.zstore is not None:
            return self.zstore
        #elif self.dim == 1:
        #    self.zstore, err = quad(lambda theta: float(np.exp(self.negative_energy(np.array([theta])))), -np.inf, np.inf)
        #    return self.zstore
        else:
            spc = [[-np.inf,np.inf] for _ in range(self.dimensions())]
            self.zstore, err = nquad(self.flexible_negative_energy,spc)
            return self.zstore
        #    raise Exception("Can only compute partition function for 1D.")

class Bounder(object):
    def __init__(self):
        self.counter = 0

    def __call__(self, distribution, box):
        bottom, top = box
        total = 0
        self.counter += 1
        #max_prior = 0
        for i in range(distribution.num_points):

            point = distribution.data[i, :]
            argmax = np.zeros(len(point))

            for d in range(len(point)):

                if point[d] < bottom[d]:
                    argmax[d] = bottom[d]

                elif point[d] > top[d]:
                    argmax[d] = top[d]

                else:
                    argmax[d] = point[d]
            #max_prior = max(distribution.log_prior(argmax),max_prior)
            total += distribution.log_likelihood(argmax, i)

        return float(total)

def construct_estimate(target, log_up_bound, Ts, dim , box, bdw):
    gap = box[1,:] - box[0,:]
    # Rejection sampling form (unif*upperbound)
    Ts_draws = np.dot(npr.uniform(size=(Ts,dim)),np.diag(gap)) + np.dot(np.ones((Ts,1)),np.matrix(box[0,:]))
    neg_ener = np.apply_along_axis(target.log_density,1,Ts_draws)
    samples_idx = npr.uniform(size=Ts) < np.exp(neg_ener - log_up_bound)
    # Estimation
    estim_samples=Ts_draws[samples_idx,:]
    kde = KernelDensity(kernel='gaussian', bandwidth=bdw).fit(estim_samples)
    return kde

def generate_PRS_final_samples(target, kde, M, Ts, rN, box):
    pn = rN/(1+rN)
    gap = box[1,:] - box[0,:]
    rnd_select = npr.uniform(size=(M-Ts))>pn
    remain_draws = np.zeros((M-Ts,dim))
    remain_draws[rnd_select==1,:] = kde.sample(sum(rnd_select))
    remain_draws[rnd_select==0,:] = np.dot(npr.uniform(size=(M-Ts-sum(rnd_select),dim)),np.diag(gap)) + \
                    np.dot(np.ones((M-Ts-sum(rnd_select),1)),np.matrix(box[0,:]))
    final_samp_idx = npr.uniform(size=M-Ts) < np.exp( np.apply_along_axis(target.log_density,1,remain_draws) - logaddexp(kde.score_samples(remain_draws),np.log(rN)) )
    final_samp = remain_draws[final_samp_idx,:]
    return final_samp.shape[0]/M, final_samp

def is_upperbound(target, kde, rN, box, points_by_dim):
    dim = target.dimensions()
    test_lines = [np.linspace(box[0,k],box[1,k], points_by_dim).flatten() for k in range(dim)]
    test_grid = np.meshgrid(*test_lines)
    coord_grid = np.array([test_grid[k].flatten() for k in range(dim)]).T
    Z = np.exp(np.apply_along_axis(target.log_density,1,coord_grid))
    Z_estim = np.exp(kde.score_samples(coord_grid))
    Z_estim_offset = Z_estim +rN
    return sum(Z_estim_offset < Z)==0, sum(Z_estim_offset < Z), min (Z_estim_offset - Z)

def approx_upperbound(target, box, points_by_dim):
    dim = target.dimensions()
    test_lines = [np.linspace(box[0,k],box[1,k], points_by_dim).flatten() for k in range(dim)]
    test_grid = np.meshgrid(*test_lines)
    coord_grid = np.array([test_grid[k].flatten() for k in range(dim)]).T
    Z = np.exp(np.apply_along_axis(target.log_density,1,coord_grid))
    return max(Z)

# def PLS_clutter(distribution, M):
#     # Some algorithm parameters
#     s = 2
#     dim = distribution.dimensions
#     delta = 0.05
#     v = 2
#     const_upperbound = -dim*0.5 * np.log(2 * np.pi) - np.log(distribution.sigma).sum()
#     Ts = np.floor(np.power(M,((2*s+d)/(3*s+d))))
#     low,high = distribution.state_space()
#     Ts_samples = npr.uniform(low,high,(Ts,dim))
#     samples_select = npr.uniform(size=(Ts,dim))<np.exp(distribution.negative_energy(Ts_samples)
#
#       f_hat = kernel_estim(distribution,samples)

def main():

    dim = 3
    sigma = 2 * np.ones(dim)
    pi = 0.5
    num_points = 10
    points = np.concatenate((np.linspace(-5, -3, num_points), np.linspace(2, 4, num_points)))
    data = np.zeros((len(points), dim))
    for k in range(dim):
        data[:, k] = points

    # box to sample over uniformly
    box = np.zeros((2,dim))
    for k in range(dim):
        box[0,k], box[1,k] = data[:,k].min(), data[:,k].max()
    #gap = box[1,:] - box[0,:]

    target = ClutterPosterior(sigma, pi, data)
    init_guess = [0 for _ in range(dim)]
    #max_x = fmin(target.opposite_log_density, init_guess)
    #up_bound = -target.opposite_log_density(max_x)
    up_bound = approx_upperbound(target, box, 100)
    print up_bound

if __name__ == '__main__':
    main()