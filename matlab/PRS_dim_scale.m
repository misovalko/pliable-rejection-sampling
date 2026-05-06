% PRS_dim_scale - dimension-scaling experiment for PRS vs SRS using the
% targ_d 2D target. Saves PRS_rate / SRS_rate / std to n_10_6_attempt_2.mat.
%% Parameters
clear;
s = 2;
d = 2;
delta = 0.05;
v = 2 ;

a = 4;
n = 10^6;
Ts = floor(n^((2*s+d)/(3*s+d)));
%[~,M] = targ_d([0;0],2);
M = 4;
%N = max(0,Ts/M - 2*sqrt(Ts*log(1/delta)));
%C = 0.95;
%rN = d*(1+v)*C^2*(log(N/delta)/N)^((s)/(2*s+d));
%pn = rN/(1+rN);

PRS_rate = 0;
SRS_rate = 0;
num_rounds = 10;
experim = sprintf('n_10_6_attempt_2');
%%
for round=1:num_rounds
fprintf('round = %d \n',round);
%% SRS
draws = rand(d,n);
eval_f_draws_0 = targ_d(draws',a)'; 
accept_samples_0 = rand(1,n) < eval_f_draws_0/M;
hat_f_samples_0 = draws(:,accept_samples_0 > 0);
SRS_rate = SRS_rate+size(hat_f_samples_0,2)/n; 
SRS_tmp(round) = size(hat_f_samples_0,2)/n;
%SRS_rate = size(hat_f_samples_0,2)/n;

% PRS
% Estimate f
Ts_draws = draws(:,1:Ts)'; 
eval_f_draws = eval_f_draws_0(1:Ts)';
hx=median(abs(Ts_draws(:,1)-median(Ts_draws(:,1))))/0.6745*(1/Ts)^(1/6);
hy=median(abs(Ts_draws(:,2)-median(Ts_draws(:,2))))/0.6745*(1/Ts)^(1/6);
%hz=median(abs(eval_f_draws-median(eval_f_draws)))/0.6745*(4/3/Ts)^0.2;
h=((hy*hx)^0.5)*ones(1,d)/2.1;
hat_f = ksreg(Ts_draws,eval_f_draws,h);
%% Generate Samples
%shift = shift_list(round);
tic
shift = 0.5;
proposal_samp = hat_f.kSampl(n-Ts,shift);
accept_samp_idx = rand(n-Ts,1) < targ_d(proposal_samp,a)./(hat_f.kEval(proposal_samp)+shift*hat_f.normaliz);
accept_samp = proposal_samp(accept_samp_idx > 0 ,:);
%PRS_rate = sum(accept_samp_idx)/n;
PRS_rate = PRS_rate + sum(accept_samp_idx)/n;
PRS_tmp(round) = sum(accept_samp_idx)/n;
toc
%% 2D plot
figure,
%shift = 0.85;%uncomment for n = 10^5
shift = 0.5; %uncomment for n = 10^6
[X,Y] = meshgrid(0:.02:1,0:.02:1);
Z = hat_f.kEval([X(:) Y(:)]);
Z_target = targ_d([X(:) Y(:)],a);
s1 = surf(X,Y,reshape(Z_target,size(X)));hold on,
set(s1,'FaceColor',[0.89, 0.5, 0.04],'FaceAlpha',0.75);
s2 = surf(X,Y,reshape(Z+shift*hat_f.normaliz,size(X)));
set(s2,'FaceColor',[0.1, 0.4,0.82],'FaceAlpha',0.5);
end
PRS_rate = PRS_rate/num_rounds; PRS_std = std(PRS_tmp);
SRS_rate = SRS_rate/num_rounds; SRS_std = std(PRS_tmp);

save(experim,'PRS_rate','PRS_std','SRS_rate','SRS_std');