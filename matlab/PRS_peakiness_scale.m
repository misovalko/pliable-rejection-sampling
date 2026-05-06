% PRS_peakiness_scale - peakiness-scaling experiment for PRS vs SRS in 1D
% (uses the targ peaky_fun target). Sweeps a in {2, 5, 10, 15, 20} for
% n in {10^4, 10^5}; saves PRS_rate_n_10_*.mat and PRS_std_n_10_*.mat.
%% Parameters
clear;
s = 2;
d = 1;
delta = 0.05;
v = 2 ;

a_list = [2 5 10 15 20];
shift_mat = [0.15,0.4,0.68,1,2;0.165,0.6,1.6,2.25,2.75];
h_list = [0.05, 0.03, 0.02,0.01,0.009; 0.035, 0.02, 0.01, 0.007,0.004];
n = 10^5;
%Ts = floor(n^((2*s+d)/(3*s+d)));
%[~,M] = targ_d([0;0],2);
M = 1;
%N = max(0,Ts/M - 2*sqrt(Ts*log(1/delta)));
%C = 0.95;
%rN = d*(1+v)*C^2*(log(N/delta)/N)^((s)/(2*s+d));
%pn = rN/(1+rN);
num_rounds = 10;

%%
for n_idx=1:2
    fprintf('n = 10^%d \n',3+n_idx);
    n = 10^(3+n_idx);
    Ts = floor(n^((2*s+d)/(3*s+d)));
    experim = sprintf('n_10_%d',3+n_idx);
    SRS_rate = zeros(1,5);
    PRS_rate = zeros(1,5);
    for l = 1:5
        fprintf('l=%d \t',l);
        a = a_list(l);
        for round=1:num_rounds
            % plot normalized target
            xx = linspace(0,1,1000)';
            plot(xx,targ(xx,a)); hold on,
            %% SRS
            fprintf('.');
            draws = rand(d,n);
            eval_f_draws_0 = targ(draws',a);
            accept_samples_0 = rand(n,1) < eval_f_draws_0/M;
            hat_f_samples_0 = draws(:,accept_samples_0 > 0);
            tmp_simple(round) = size(hat_f_samples_0,2)/n;
            SRS_rate(l) = SRS_rate(l)+size(hat_f_samples_0,2)/n; 
            %accept_rate_simple = size(hat_f_samples_0,2)/n;
            %temp_simple(round) = size(hat_f_samples_0,2)/n;
            % PRS
            % Estimate f
            Ts_draws = draws(:,1:Ts)'; % d=1
            eval_f_draws = eval_f_draws_0(1:Ts);
            
            % optimal h
            %hx=median(abs([Ts_draws; -Ts_draws]-median([Ts_draws; -Ts_draws])))/0.6745*(4/3/Ts)^0.2;
            %hy=median(abs(repmat(eval_f_draws,2,1)-median(repmat(eval_f_draws,2,1))))/0.6745*(4/3/Ts)^0.2;
            %h=sqrt(hy*hx)/2;

            h = h_list(n_idx,l);
            hat_f = ksreg([Ts_draws; -Ts_draws],repmat(eval_f_draws,2,1),h);
            % 1D plot
            shift = shift_mat(n_idx,l);
            %shift = 2.7;
            %xx = linspace(0,1,1000)';
            %plot(xx,2*hat_f.kEval(xx)+shift*hat_f.normaliz),hold on,
            %plot(xx,targ(xx,a),xx,2*hat_f.kEval(xx)+shift),hold on
            %% Generate Samples
            %shift = shift_mat(n_idx,l);
            %shift = 1.5;
            proposal_samp = hat_f.kSampl(n-Ts,shift);
            accept_samp_idx = rand(n-Ts,1) < targ(proposal_samp,a)./(2*hat_f.kEval(proposal_samp)+shift*hat_f.normaliz);
            accept_samp = proposal_samp(accept_samp_idx > 0 ,:);
            tmp_prs(round) = sum(accept_samp_idx)/n;
            PRS_rate(l) = PRS_rate(l) + sum(accept_samp_idx)/n;
        end
        SRS_rate_std(l) = std(tmp_simple);
        PRS_rate_std(l) = std(tmp_prs);
        fprintf('\n');
    end
    PRS_rate = PRS_rate/num_rounds;
    SRS_rate = SRS_rate/num_rounds;
    save(strcat('PRS_rate_',experim),'PRS_rate','SRS_rate');
    save(strcat('PRS_std_',experim),'PRS_rate_std','SRS_rate_std');
end