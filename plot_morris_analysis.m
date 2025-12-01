clear all
close all
format long
clc
beep off

figure;
set(gcf,'Position', [100, 20, 1200, 900]);
t=tiledlayout(2,2,'TileSpacing','Compact','Padding','Compact'); 

load('Morris_strength_NNC_formation.mat')
colors=colorcube(num_params);

colors(10,:)=[0.2 0.5 0.2];
%% Panel (a) Absolute: mu* vs sigma
nexttile(1);
hold on;
for i=1:num_params
    scatter(muabs(i), sigma(i), 200, 'filled', 'MarkerFaceColor', colors(i,:), 'MarkerEdgeColor', 'k');
end
set(gca,'FontSize',16);
xlabel('$\mu^{*}$', 'Interpreter', 'Latex', 'FontSize', 24);
ylabel('$\sigma$', 'Interpreter', 'Latex', 'FontSize', 24);
title('(a)', 'Interpreter', 'Latex', 'FontSize', 24);
grid off
box on
legend('$f_{SG}$','$f_{R}$','$K_{G}$','$K_{n}$','$K_{a}$','$p_{NO_{3}}^{(SI)}$',...
    '$\sigma_{NO_{3}}^{(P)}$','$Q_{c}$','$V_{SI}$','$V_{P}$','Interpreter','Latex','FontSize',16,'Location','northwest','NumColumns',3);

%% Panel (b) Absolute: Morris index
nexttile(2);
hold on;
for i=1:num_params
    plot(i, MI(i), 'o', 'MarkerSize', 16, 'MarkerFaceColor', colors(i,:), 'MarkerEdgeColor', 'k');
end
set(gca,'FontSize',20);
xtick_labels={'$f_{SG}$','$f_{R}$','$K_{G}$','$K_{n}$','$K_{a}$','$p_{NO_{3}}^{(SI)}$',...
    '$\sigma_{NO_{3}}^{(P)}$','$Q_{c}$','$V_{SI}$','$V_{P}$'};  
set(gca,'XTick',1:num_params,'XTickLabel',xtick_labels,'TickLabelInterpreter','latex','FontSize',16);  
grid off
box on
xlabel('Parameter','Interpreter','Latex','FontSize',24);
ylabel('$M$','Interpreter','Latex','FontSize',24);
title('(b)', 'Interpreter','Latex','FontSize',24);

%% Panel (c) Relative: mu* vs sigma
nexttile(3);
hold on;
for i=1:num_params
    scatter(muabsrel(i), sigmarel(i), 200, 'filled', 'MarkerFaceColor', colors(i,:), 'MarkerEdgeColor', 'k');
end
set(gca,'FontSize',16);
xlabel('$\mu^{*}_{r}$', 'Interpreter', 'Latex', 'FontSize', 24);
ylabel('$\sigma_{r}$', 'Interpreter', 'Latex', 'FontSize', 24);
title('(c)', 'Interpreter', 'Latex', 'FontSize', 24);
grid off
box on

%% Panel (d) Relative: Morris index
nexttile(4);
hold on;
for i=1:num_params
    plot(i, MIrel(i), 'o', 'MarkerSize', 16, 'MarkerFaceColor', colors(i,:), 'MarkerEdgeColor', 'k');
end
set(gca,'FontSize',20);
set(gca,'XTick',1:num_params,'XTickLabel',xtick_labels,'TickLabelInterpreter','latex','FontSize',16);  
grid off
box on
xlabel('Parameter','Interpreter','Latex','FontSize',24);
ylabel('$M_{r}$','Interpreter','Latex','FontSize',24);
title('(d)', 'Interpreter','Latex','FontSize',24);

