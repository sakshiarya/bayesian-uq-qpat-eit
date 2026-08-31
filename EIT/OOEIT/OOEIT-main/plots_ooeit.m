%% plot_ooeit_publication_figures_from_saved.m
clear; clc; close all;

rootdir = '/home/sxa1351/QPATEITcode/EIT/OOEIT/OOEIT-main';
cd(rootdir);
addpath(genpath(rootdir));

figdir = fullfile(rootdir,'figures');
if ~exist(figdir,'dir')
    mkdir(figdir);
end

load('ooeit_posterior_reconstruction.mat');

%% ---------------- Settings ----------------
x0 = -0.06;     % vertical slice
y0 = 0.00;      % horizontal slice

line_tol_h = 0.0025;
line_tol_v = 0.0015;

map_fig_pos   = [100 100 820 700];
slice_fig_pos = [100 100 820 520];

% Use the same crop for all OOEIT map panels
xplot_min = -0.115;
xplot_max =  0.115;
yplot_min = -0.115;
yplot_max =  0.115;

%% ---------------- Recompute summaries if needed ----------------
if ~exist('sigma_reco_mean','var')
    sigma_reco_mean = mean(Sigma_reco,2);
end
if ~exist('sigma_reco_q025','var')
    sigma_reco_q025 = quantile(Sigma_reco',0.025)';
end
if ~exist('sigma_reco_q975','var')
    sigma_reco_q975 = quantile(Sigma_reco',0.975)';
end

%% ================================================================
%  1. Posterior summary maps
%% ================================================================

save_plotter_figure(g,H,sigma_reco_mean, ...
    'Posterior mean of \sigma', ...
    figdir,'OOEIT_posterior_mean_sigma', ...
    xplot_min,xplot_max,yplot_min,yplot_max,map_fig_pos);

save_plotter_figure(g,H,sigma_reco_q025, ...
    'Lower 2.5% posterior quantile of \sigma', ...
    figdir,'OOEIT_sigma_q025', ...
    xplot_min,xplot_max,yplot_min,yplot_max,map_fig_pos);

save_plotter_figure(g,H,sigma_reco_q975, ...
    'Upper 97.5% posterior quantile of \sigma', ...
    figdir,'OOEIT_sigma_q975', ...
    xplot_min,xplot_max,yplot_min,yplot_max,map_fig_pos);





%% ================================================================
%  2. True conductivity with selected slices
%% ================================================================

p = Plotter(g,H);
p.plot(sigma_true);

fig = gcf;
set(fig,'Color','w','Position',map_fig_pos);

% Find the real plotting axes, not the colorbar/blank axes
axs = findall(fig,'Type','axes');
ax = [];

for j = 1:numel(axs)
    kids = get(axs(j),'Children');
    if ~isempty(kids)
        ax = axs(j);
        break;
    end
end

if isempty(ax)
    error('Could not find plotting axes.');
end

axes(ax);
hold(ax,'on');

xlim(ax,[xplot_min xplot_max]);
ylim(ax,[yplot_min yplot_max]);
axis(ax,'equal');

xl = [xplot_min xplot_max];
yl = [yplot_min yplot_max];

z_top = 1e6;

line(ax, [-1.115,1.115], [y0 y0], [z_top z_top], ...
    'Color','w','LineStyle','-','LineWidth',2.5);

line(ax, [x0 x0], [-1.115,1.115], [z_top z_top], ...
    'Color','k','LineStyle','--','LineWidth',2.5);

title(ax,'True conductivity with selected slices', ...
    'Interpreter','tex','FontSize',20,'FontWeight','bold');

xlabel(ax,'x','FontSize',17);
ylabel(ax,'y','FontSize',17);

set(ax,'FontSize',17,'LineWidth',1.3,'Box','on','TickDir','out');

view(ax,2);

% Important: reset limits AFTER line objects are added
xlim(ax,[xplot_min xplot_max]);
ylim(ax,[yplot_min yplot_max]);
axis(ax,'equal');

set(ax,'XLimMode','manual','YLimMode','manual','ZLimMode','manual');

drawnow;

exportgraphics(fig, ...
    fullfile(figdir,'OOEIT_true_conductivity_with_slices.png'), ...
    'Resolution',450);

% line(ax, xl, [y0 y0], [z_top z_top], ...
%     'Color','w','LineStyle','-','LineWidth',2.5);
% 
% line(ax, [x0 x0], yl, [z_top z_top], ...
%     'Color','w','LineStyle','--','LineWidth',2.5);
% 
% title(ax,'True conductivity with selected slices', ...
%     'Interpreter','tex','FontSize',20,'FontWeight','bold');
% 
% xlabel(ax,'x','FontSize',17);
% ylabel(ax,'y','FontSize',17);
% 
% set(ax,'FontSize',17,'LineWidth',1.3,'Box','on','TickDir','out');
% 
% view(ax,2);
% drawnow;
% 
% exportgraphics(fig, ...
%     fullfile(figdir,'OOEIT_true_conductivity_with_slices.png'), ...
%     'Resolution',450);
%% ================================================================
%  3. Horizontal profile at y = 0
%% ================================================================

[xline, truth_h, mean_h, q025_h, q975_h] = ...
    local_horizontal_profile(g, sigma_true, sigma_reco_mean, ...
        sigma_reco_q025, sigma_reco_q975, y0, line_tol_h);

dist_h = xline - min(xline);

plot_slice_ooeit_pub(dist_h, truth_h, mean_h, q025_h, q975_h, ...
    'Distance along slice from left to right', ...
    '\sigma', ...
    sprintf('Horizontal conductivity profile at y = %.2f', y0), ...
    fullfile(figdir,'OOEIT_horizontal_profile_y0.png'), ...
    slice_fig_pos);

%% ================================================================
%  4. Vertical profile at x = -0.06
%% ================================================================

[yline, truth_v, mean_v, q025_v, q975_v] = ...
    local_vertical_profile(g, sigma_true, sigma_reco_mean, ...
        sigma_reco_q025, sigma_reco_q975, x0, line_tol_v);

dist_v = yline - min(yline);

plot_slice_ooeit_pub(dist_v, truth_v, mean_v, q025_v, q975_v, ...
    'Distance along slice from bottom to top', ...
    '\sigma', ...
    sprintf('Vertical conductivity profile at x = %.2f', x0), ...
    fullfile(figdir,'OOEIT_vertical_profile_x_minus_0p06.png'), ...
    slice_fig_pos);

fprintf('\nDone. Figures saved in:\n%s\n', figdir);

%% ========================================================================
%                               HELPERS
%% ========================================================================

function save_plotter_figure(g,H,field,ttl,figdir,filename,xmin,xmax,ymin,ymax,figpos)

    p = Plotter(g,H);
    p.plot(field);

    fig = gcf;
    set(fig,'Color','w','Position',figpos);

    ax = gca;
    axis(ax,'equal');
    xlim(ax,[xmin xmax]);
    ylim(ax,[ymin ymax]);

    title(ax,ttl, ...
        'Interpreter','tex', ...
        'FontSize',20, ...
        'FontWeight','bold');

    xlabel(ax,'x','FontSize',17);
    ylabel(ax,'y','FontSize',17);

    set(ax, ...
        'FontSize',17, ...
        'LineWidth',1.3, ...
        'TickDir','out', ...
        'Box','on');

    drawnow;
    exportgraphics(fig,fullfile(figdir,[filename '.png']),'Resolution',450);
end

function plot_slice_ooeit_pub(coord,truth,post_mean,q025,q975,xlab,ylab,ttl,fname,figpos)

    fig = figure('Position',figpos,'Color','w');
    hold on;

    h_truth = plot(coord,truth,     'k-',  'LineWidth',2.2);
    h_mean  = plot(coord,post_mean, 'b-',  'LineWidth',2.0);
    h_low   = plot(coord,q025,      'b--', 'LineWidth',1.4);
    plot(coord,q975, 'b--', 'LineWidth',1.4);

    legend([h_truth,h_mean,h_low], ...
        {'Truth','Posterior mean','2.5% and 97.5% quantiles'}, ...
        'Location','best', ...
        'Box','on', ...
        'FontSize',13, ...
        'Interpreter','tex');

    xlabel(xlab,'FontSize',17,'Interpreter','tex');
    ylabel(ylab,'FontSize',17,'Interpreter','tex');

    title(ttl, ...
        'Interpreter','tex', ...
        'FontWeight','bold', ...
        'FontSize',20);

    grid on;
    box on;

    set(gca, ...
        'FontSize',17, ...
        'LineWidth',1.3, ...
        'TickDir','out');

    exportgraphics(fig,fname,'Resolution',450);
end

function [xline, truth_line, mean_line, q025_line, q975_line] = ...
    local_horizontal_profile(g, sigma_true, sigma_mean, sigma_q025, sigma_q975, y0, tol)

    x = g(:,1);
    y = g(:,2);

    idx = abs(y-y0) < tol;

    while nnz(idx) < 20
        tol = 1.5*tol;
        idx = abs(y-y0) < tol;
    end

    xline = x(idx);
    [xline,ord] = sort(xline);

    tmp = sigma_true(idx);
    truth_line = tmp(ord);

    tmp = sigma_mean(idx);
    mean_line = tmp(ord);

    tmp = sigma_q025(idx);
    q025_line = tmp(ord);

    tmp = sigma_q975(idx);
    q975_line = tmp(ord);
end

function [yline, truth_line, mean_line, q025_line, q975_line] = ...
    local_vertical_profile(g, sigma_true, sigma_mean, sigma_q025, sigma_q975, x0, tol)

    x = g(:,1);
    y = g(:,2);

    idx = abs(x-x0) < tol;

    while nnz(idx) < 20
        tol = 1.5*tol;
        idx = abs(x-x0) < tol;
    end

    yline = y(idx);
    [yline,ord] = sort(yline);

    tmp = sigma_true(idx);
    truth_line = tmp(ord);

    tmp = sigma_mean(idx);
    mean_line = tmp(ord);

    tmp = sigma_q025(idx);
    q025_line = tmp(ord);

    tmp = sigma_q975(idx);
    q975_line = tmp(ord);
end