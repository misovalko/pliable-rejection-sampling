% PRS_clutter_scale - clutter-problem scaling experiment for PRS vs SRS.
% Runs num_rounds repetitions in d=2 with n samples each and saves the
% resulting acceptance rates to clutter_n_10_4.mat.
%% Parameters
clear;
s = 2;
d = 2;
delta = 0.05;
sigma = 2*ones(1,d);
p = 0.5;
n = 10^5;
Ts = floor(n^((2*s+d)/(3*s+d)));
num_points = 5;
points = [linspace(-5,-3,num_points), linspace(2,4,num_points)]';
data = repmat(points,1,d);
num_rounds = 10;

target = ClutterPosterior(sigma,p,data);
SRS_rate = 0;
PRS_rate = 0;
%% plot target
%z = 3.4968*10^-19;
%xx = linspace(-5,5,1000)';
%yy = target.eval(xx);
%max_yy = max(yy);
%plot(xx,yy/hat_f.normaliz); hold on,
[X,Y] = meshgrid(-5:.1:4,-5:.1:4);
Z_target = target.eval([X(:) Y(:)]);
max_yy = max(Z_target);
%%
for round=1:num_rounds
    fprintf('.');
    % SRS
    draws = rand(n,d)*9 - 5;
    eval_f_draws_0 = target.eval(draws);
    accept_samples_0 = rand(n,1) < eval_f_draws_0/max_yy;
    hat_f_samples_0 = draws(accept_samples_0 > 0,:);
    tmp_simple(round) = size(hat_f_samples_0,2)/n;
    %SRS_rate = SRS_rate+size(hat_f_samples_0,2)/n; 
    SRS_rate = size(hat_f_samples_0,2)/n;
end
    %% temp_simple(round) = size(hat_f_samples_0,2)/n;
    % PRS
    % Estimate f
    Ts_draws = draws(1:Ts,:); % d=1
    eval_f_draws = eval_f_draws_0(1:Ts);

    % optimal h
%     hx=median(abs(Ts_draws-median(Ts_draws)))/0.6745*(4/3/Ts)^0.2;
%     hy=median(abs(eval_f_draws-median(eval_f_draws)))/0.6745*(4/3/Ts)^0.2;
%     h=sqrt(hy*hx);
%%
    h = 0.14*ones(1,d);
    hat_f = ksreg(Ts_draws,eval_f_draws,h,9*ones(1,d),-5*ones(1,d));
    % 1D plot
    % shift = shift_mat(n_idx,l);
    %shift = 0.09;
    %xx = linspace(-5,5,1000)';
    %plot(xx,hat_f.kEval(xx) + shift*hat_f.normaliz,xx,target.eval(xx)); hold on,
    %legend('estimate','target')
    %% 2D plot
    figure,
    shift = 0.05;
    [X,Y] = meshgrid(-5:.15:4,-5:.15:4);
    Z_target = target.eval([X(:) Y(:)]);
    s1 = surf(X,Y,reshape(Z_target,size(X)));hold on,
    set(s1,'FaceColor',[0.89, 0.5, 0.04],'FaceAlpha',0.75);
    Z = hat_f.kEval([X(:) Y(:)]);
    s2 = surf(X,Y,reshape(Z+shift*hat_f.normaliz,size(X)));
    set(s2,'FaceColor',[0.1, 0.4,0.82],'FaceAlpha',0.5);
    %% Generate Samples
    %shift = 0.3*10^-19;
    proposal_samp = hat_f.kSampl(n-Ts,shift);
    accept_samp_idx = rand(n-Ts,1) < target.eval(proposal_samp)./(hat_f.kEval(proposal_samp)+shift*hat_f.normaliz);
    accept_samp = proposal_samp(accept_samp_idx > 0 ,:);
    %PRS_rate = sum(accept_samp_idx)/n;
    tmp_prs(round) = sum(accept_samp_idx)/n;
    %PRS_rate = PRS_rate + sum(accept_samp_idx)/n;
end
PRS_rate = mean(tmp_prs);
SRS_rate = mean(tmp_simple);
PRS_std = std(tmp_prs);
SRS_std = std(tmp_simple);
save('clutter_n_10_4')