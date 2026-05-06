% plot_peakiness - draws the PRS vs A* vs SRS acceptance-rate-vs-peakiness
% figures used in the paper, from saved .mat data. Writes one .svg per
% sample size into the current dir; convert to PDF/EPS via consvg.sh.
%
% Requires plot2svg/ on the MATLAB path (third-party, fetch separately).
addpath plot2svg/
%%
clear;
stylem = {'-','--','-.','-.','-','.-','-.','-.'};
colorm =  [[.7 .1 .8];[0.91 0.41 0.17]; [0.3 1 1];0.9*[1 0.2 0.3];[0.3 1 1];0.7*[0.8 1 0.5];0.9*[1 0.2 0.3];0.7*[0.8 1 0.5];[.7 .1 .8]];

method = {'PRS','Astar','SRS'};
a_list = [2 5 10 15 20];
load('peakiness_data.mat')
load('Astar_acc_rate.mat')
load('astar_rate_std.mat')
%%


for i =1:2
    figure,
    plot(a_list,PRS(i,:),stylem{1},'Color',colorm(1,:),'LineWidth',3,'MarkerFaceColor','auto','MarkerSize',3);
    hold on,
    plot(a_list,Astar_acc_rate(i+1,1:5),stylem{2},'Color',colorm(2,:),'LineWidth',3,'MarkerFaceColor','auto','MarkerSize',3);
    hold on,
    plot(a_list,SRS(i,:),stylem{3},'Color',colorm(3,:),'LineWidth',3,'MarkerFaceColor','auto','MarkerSize',3);

    legend(method,'fontsize',17,'Location','NorthEast');
    legend('boxoff')

    shadedErrorBar(a_list,PRS(i,:),PRS_std(i,:)*1.96/sqrt(10),{stylem{1},'Color',colorm(1,:),'LineWidth',3,'MarkerFaceColor','auto','MarkerSize',3},1);
    hold on,
    shadedErrorBar(a_list,Astar_acc_rate(i+1,1:5),Astar_std(i+1,1:5)*1.96/sqrt(10),{stylem{2},'Color',colorm(2,:),'LineWidth',3,'MarkerFaceColor','auto','MarkerSize',3},1);
    hold on,
    shadedErrorBar(a_list,SRS(i,:),SRS_std(i,:)*1.96/sqrt(10),{stylem{3},'Color',colorm(3,:),'LineWidth',3,'MarkerFaceColor','auto','MarkerSize',3},1);    
    grid on
    ylim([0,1]);
    xlabel('Peakiness','fontsize',14);
    ylabel('Acceptance Rate','fontsize',14);
    make_this_figure_tight
    plot_name = sprintf('peakiness_10_%d',i+3);
    plot2svg(strcat(plot_name,'.svg'))
%     saveas(gcf,strcat('figures/',plot_name,'.fig'))
%     system(strcat('inkscape figures/',plot_name,...
%      '.svg --export-pdf=figures/',plot_name,'.pdf'));
end
