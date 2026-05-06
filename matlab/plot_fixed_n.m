% plot_fixed_n - regenerates the fixed-n peakiness comparison plots from
% saved acceptance-rate .mat files. Sweeps the peakiness parameter a and
% writes acc_rate_RS_*.mat outputs.
%% Parameters
clc
clear;
s = 2;
M = 3;
h = 0.2;
d = 1;
delta = 0.05;
v = 2 ;

a_list = [2 5 10 15 20];
%C_list = [[0.6 0 0 0 0]; [0.7 0.8 0 0 0]; [0.8 1 1.1 1.5 0]];
C_list = [[0.6 0 0 0 0]; [0.7 0.8 0 0 0]; [1 1.3 1.8 2.15 2.55]];

% which peakiness can we try according to n ?
% n = 10^3;
% Ts = floor(n^((2*s+d)/(3*s+d)));
% for aa = 1 : 100
% a = aa;
% [~,M] = targ(0,1);
% N_(aa) = max(0,Ts/M - 2*sqrt(Ts*log(1/delta)));
% end
% plot(N_);

% Comparing PRS to SRS
accept_rate_simple = zeros(3,5);
accept_rate = zeros(3,5);
acc_std = zeros(3,5);
acc_std_2 = zeros(3,5);


num_rounds = 10;
tmp = zeros(1,num_rounds);
tmp_2 = zeros(1,num_rounds);

for n_idx=3:3
n = 10^(3+n_idx);
Ts = floor(n^((2*s+d)/(3*s+d)));

for l = 1:5
fprintf('l=%d \n',l);
a = a_list(l);
[~,M] = targ(0,a);
N = max(0,Ts/M - 2*sqrt(Ts*log(1/delta)));

if (N > 0)
    C = C_list(n_idx,l);
    rN = d*(1+v)*C^2*(log(N/delta)/N)^((s)/(2*s+d));
    pn = rN/(1+rN);
end

for round=1:num_rounds
%% Simple Rejection Sampling
fprintf('round = %d ... \n',round);
draws = rand(d,n);
eval_f_draws_0 = targ(draws,a);
accept_samples_0 = rand(1,n) < eval_f_draws_0/M;
hat_f_samples_0 = draws(accept_samples_0 > 0);
accept_rate_simple(n_idx,l) = accept_rate_simple(n_idx,l) + length(hat_f_samples_0)/n;    
tmp_2(round) = length(hat_f_samples_0)/n;    
%% Apply PRS if N > 0
if (N > 0)
%% Estimating \hat(f) , f=3 * exp(-x)/(1+x)^a 
Ts_draws = draws(:,1:Ts); % d=1
%eval_f_draws_1 = eval_f_draws_0(1:Ts);
accept_samples_1 = accept_samples_0(1:Ts);
hat_f_samples_1 = Ts_draws(accept_samples_1);
hat_f_samp_sym = [hat_f_samples_1,-hat_f_samples_1];
% choice of the optimal window for gaussian kernels
[~,~,h] = ksdensity(hat_f_samp_sym); 
if(n_idx>1)
h = h/2.5;
else
h = h/1.7;
end

% plot f and \hat(f)
% figure,
% xx = linspace(0,1,100);
% xx_f = targ(xx,a(l)); 
% plot(xx,xx_f); hold on
% xx_pdf = 2*arrayfun(@(k) sum(arrayfun(@(i) normpdf(xx(k),hat_f_samp_sym(i),h),1:length(hat_f_samp_sym)))/length(hat_f_samp_sym),1:100);
% mix = xx_pdf + rN;
% plot(xx , xx_pdf,xx,mix); hold on;
% plot((1:100)/100,M*ones(1,100));

%% Generating the sample
% generate the remaining n-Ts draws
remain_draws = zeros(1,n-Ts);
rd = rand(1,n-Ts);
nb_gauss_sampl = sum(rd > pn);
idx = randi([1 length(hat_f_samples_1)],1,nb_gauss_sampl);
remain_draws(rd>pn) = hat_f_samples_1(idx) + h*randn(1,nb_gauss_sampl);
remain_draws(rd<pn) = rand(1,n-Ts-nb_gauss_sampl);
% evaluate \hat(f) on remain_draws (heavy computation !)
remain_draws_pdf=zeros(1,n-Ts);
for k = 1:n-Ts
remain_draws_pdf(k)=  2*sum(normpdf(abs(remain_draws(k)),hat_f_samp_sym,h))/length(hat_f_samp_sym);
end
% then perform Rejection sampling
remain_eval_f_draws = targ(remain_draws,a);
accept_samples_2 = rand(1,n-Ts) < remain_eval_f_draws/(rN + remain_draws_pdf);
hat_f_samples = remain_draws(accept_samples_2);
accept_rate(n_idx,l) = accept_rate(n_idx,l)+length(hat_f_samples)/n;
tmp(round) = length(hat_f_samples)/n;
else % otherwise Perform simple RS
accept_rate(n_idx,l) = accept_rate(n_idx,l)+length(hat_f_samples_0)/n;
tmp(round) = length(hat_f_samples_0)/n;
end
end
acc_std(n_idx,l)=std(tmp);
acc_std_2(n_idx,l)=std(tmp_2);
% % Print figure
% figure;
% plot(a_list, accept_rate(n_idx,:), a_list, accept_rate_simple(n_idx,:));
% title(sprintf('Acceptance rate vs. Peakiness for n=10^%d',n_idx+2));
% legend('ARS acceptance rate', 'Simple RS acceptance rate');
% xlabel('peakiness'), ylabel('acceptance rate');
% print(sprintf('Acc_Peak_2_n_10_%d',n_idx+2),'-depsc');
% accept_rate_n_5=accept_rate;
end
end
accept_rate = accept_rate / num_rounds;
accept_rate_simple = accept_rate_simple / num_rounds;
%
save('acc_rate_RS_std_6_attempt2','acc_std','acc_std_2');
save('acc_rate_RS_6_attempt2','accept_rate','accept_rate_simple');
