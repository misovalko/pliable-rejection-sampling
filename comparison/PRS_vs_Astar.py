"""PRS_vs_Astar - 1D PRS vs A* Sampling comparison on synthetic targets.

Targets used: ExpPeak (peaky exponential) and NegExp (negative exponential).
Imports `astar` from the Maddison/Tarlow/Minka A* Sampling library, which
must be on PYTHONPATH separately (see README.md).
"""
import numpy as np
import pandas as pd
from itertools import cycle
import matplotlib.pyplot as plt

import astar


class ExpPeak(object):
    def __init__(self, peakiness):
        self.peakiness = peakiness

    def dimensions(self):
        return 1

    def negative_energy(self, sample):
        return -sample - self.peakiness * np.log(1 + sample)

    def state_space(self):
        return (0, 1)


class NegExp(object):
    def log_volume(self, subset):
        left, right = subset
        res = (np.exp(-left) - np.exp(-right)) / (1 - np.exp(-1))
        return np.log(res)

    def negative_energy(self, sample):
        return -sample

    def sample(self, subset):
        left, right = subset
        return -np.log(1 - (1 - np.exp(-1)) * np.random.rand())


def bounder(distribution, proposal, subset):
    left, right = subset
    return distribution.negative_energy(left)


def splitter(subset, sample):
    left, right = subset
    if left < sample < right:
        return [(left, sample), (sample, right)]
    else:
        return [(left, right)]


def main():
    num_experim = 3
    acceptance_rate = np.zeros((num_experim, 6))
    std_acc_rate = np.zeros((num_experim, 6))
    a_list = [2, 5, 10, 15,20]
    # col=['r--','bs','g^',]
    lines = ["-", "--", "-.", ":"]
    linecycler = cycle(lines)
    num_rounds = 10
    temp = np.zeros((1, num_rounds))
    for n in range(3, 3 + num_experim):
        l = 0
        print 'M = 10^', n
        for a in a_list:
            print 'peakiness = ', a
            target = ExpPeak(a)
            proposal = NegExp()
            M = np.power(10, n)
            N = 1
            # print 'Sampling ...'
            for round in range(num_rounds):
                print 'round = ', round, '/', num_rounds
                samples, gumbels, nb_access_used, num_samp = astar.astar_sampling(target, proposal, bounder, splitter,
                                                                                  limit_access=M, M=M, N=N)
                # print 'Sampling Done ! Acceptance rate = ', num_samp/float(nb_access_used)
                acceptance_rate[n - 3, l] += num_samp / float(nb_access_used)
                temp[0,round]= num_samp / float(nb_access_used)
            std_acc_rate[n-3 , l]=np.std(temp)
            l += 1
    acceptance_rate = acceptance_rate / num_rounds
# print(acceptance_rate[0,:])
# for k in range(0,num_experim):
#     plt.plot(a_list,acceptance_rate[k,:],next(linecycler),label='n=10^'+str(k+3))
# plt.xlabel('Peakiness')
# plt.ylabel('Acceptance Rate')
# plt.title('Acceptance Rate vs Peakiness for A* Sampling')
# plt.legend(loc='upper right')
# plt.show()
# print 'number of samples: ',num_samp
# print 'number access used:', nb_access_used
# print 'samples-access rate: ', num_samp/float(nb_access_used)
    return acceptance_rate,std_acc_rate


def main_sin():
    num_experim = 2
    acceptance_rate = np.empty((num_experim, 5))
    a_list = [2, 5, 10, 15,20]
    # col=['r--','bs','g^',]
    lines = ["-", "--", "-.", ":"]
    linecycler = cycle(lines)
    for n in range(3, 3 + num_experim):
        l = 0
        print 'M = 10^', n
        for a in a_list:
            print 'peakiness = ', a
            target = Sin(a)
            proposal = NegExp()
            M = np.power(10, n)
            N = 1
            print 'Sampling ...'
            samples, gumbels, nb_access_used, num_samp = astar.astar_sampling(target, proposal, bounder, splitter,
                                                                              limit_access=M, M=M, N=N)
            print 'Sampling Done ! Acceptance rate = ', num_samp / float(nb_access_used)
            acceptance_rate[n - 3, l] = num_samp / float(nb_access_used)
            l += 1
    # print(acceptance_rate[0,:])
    for k in range(0, num_experim):
        plt.plot(a_list, acceptance_rate[k, :], next(linecycler), label='n=10^' + str(k + 3))
    plt.xlabel('Peakiness')
    plt.ylabel('Acceptance Rate')
    plt.title('Acceptance Rate vs Peakiness for A* Sampling')
    plt.legend(loc='upper right')

# if __name__ == '__main__':
#    main()
