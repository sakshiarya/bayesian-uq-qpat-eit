clear; clc; close all;

outdir = '/home/sxa1351/QPATEITcode/EIT/Dbar_continuum/figures/noise_4percent';
load(fullfile(outdir,'EIT_posterior_for_figures.mat'),'posterior');

xvec = posterior.x_recon;
yvec = posterior.y_recon;

meanR = posterior.recon_sample_mean;
q025  = posterior.recon_q025;
q975  = posterior.recon_q975;

% Make sure y-grid is increasing for interp2
if yvec(1) > yvec(end)
    yvec  = flipud(yvec);
    meanR = flipud(meanR);
    q025  = flipud(q025);
    q975  = flipud(q975);
end

x0 = -0.1;
y0 = -0.1;

%% Horizontal slice: y = -0.2
xline = xvec;
yline = y0 * ones(size(xline));
zline = xline + 1i*yline;

truth_h = heartNlungs(zline);
truth_h(abs(zline)>1) = NaN;

mean_h = interp2(xvec,yvec,meanR,xline,yline,'linear',NaN);
low_h  = interp2(xvec,yvec,q025, xline,yline,'linear',NaN);
high_h = interp2(xvec,yvec,q975, xline,yline,'linear',NaN);

plot_slice(xline,truth_h,mean_h,low_h,high_h, ...
    'x', sprintf('\\sigma(x,y=%.2f)',y0), ...
    sprintf('Horizontal conductivity profile at y = %.2f',y0), ...
    fullfile(outdir,'EIT_horizontal_profile_y_minus_0p1.png'));

%% Vertical slice: x = -0.25
yline = yvec;
xline = x0 * ones(size(yline));
zline = xline + 1i*yline;

truth_v = heartNlungs(zline);
truth_v(abs(zline)>1) = NaN;

mean_v = interp2(xvec,yvec,meanR,xline,yline,'linear',NaN);
low_v  = interp2(xvec,yvec,q025, xline,yline,'linear',NaN);
high_v = interp2(xvec,yvec,q975, xline,yline,'linear',NaN);

plot_slice(yline,truth_v,mean_v,low_v,high_v, ...
    'y', sprintf('\\sigma(x=%.2f,y)',x0), ...
    sprintf('Vertical conductivity profile at x = %.2f',x0), ...
    fullfile(outdir,'EIT_vertical_profile_x_minus_0p1.png'));

%%
%%
%% plot_EIT_posterior_mean_with_slices_from_saved.m
clear; clc; close all;

outdir = '/home/sxa1351/QPATEITcode/EIT/Dbar_continuum/figures/noise_4percent';
load(fullfile(outdir,'EIT_posterior_for_figures.mat'),'posterior');

x0 = -0.1;
y0 = -0.1;

xvec = posterior.x_recon;
yvec = posterior.y_recon;

sigma_mean = posterior.recon_sample_mean;
sigma_true = posterior.sigma_truth_recon_grid;
clims = posterior.cond_clims;

% Ensure increasing y-grid for plotting/interpolation
if yvec(1) > yvec(end)
    yvec = flipud(yvec);
    sigma_mean = flipud(sigma_mean);
    sigma_true = flipud(sigma_true);
end

%% Posterior mean with selected slices
fig = figure('Position',[100 100 760 620],'Color','w');

ax = axes(fig);
ax.Units = 'normalized';
ax.Position = [0.11 0.13 0.70 0.76];

imagesc(xvec,yvec,sigma_mean);
set(gca,'YDir','normal');
axis equal tight;
colormap(jet);
caxis(clims);

cb = colorbar(ax);
cb.Units = 'normalized';
cb.Position = [0.84 0.15 0.045 0.72];
cb.Label.String = 'Posterior mean of \sigma';
cb.Label.Interpreter = 'tex';
cb.Label.FontSize = 14;

hold on;
plot([-1 1],[y0 y0],'w-','LineWidth',2.4);
plot([x0 x0],[-1 1],'k--','LineWidth',2.4);

text(0.62,y0+0.04,sprintf('y = %.1f',y0), ...
    'Color','w','FontSize',14,'FontWeight','bold');

text(x0+0.03,-0.88,sprintf('x = %.1f',x0), ...
    'Color','k','FontSize',14,'FontWeight','bold');

title('Posterior mean of \sigma with selected slices');
xlabel('x');
ylabel('y');
set(gca,'FontSize',14,'LineWidth',1.1,'Box','on','TickDir','out');

exportgraphics(fig,fullfile(outdir,'EIT_posterior_mean_with_slices_xm0p1_ym0p1.png'), ...
    'Resolution',450);

%% True phantom with selected slices
fig = figure('Position',[100 100 760 620],'Color','w');

ax = axes(fig);
ax.Units = 'normalized';
ax.Position = [0.11 0.13 0.70 0.76];

imagesc(xvec,yvec,sigma_true);
set(gca,'YDir','normal');
axis equal tight;
colormap(jet);
caxis(clims);

cb = colorbar(ax);
cb.Units = 'normalized';
cb.Position = [0.84 0.15 0.045 0.72];
cb.Label.String = 'True conductivity \sigma';
cb.Label.Interpreter = 'tex';
cb.Label.FontSize = 14;

hold on;
plot([-1 1],[y0 y0],'w-','LineWidth',2.4);
plot([x0 x0],[-1 1],'k--','LineWidth',2.4);

text(0.62,y0+0.04,sprintf('y = %.1f',y0), ...
    'Color','w','FontSize',14,'FontWeight','bold');

text(x0+0.03,-0.88,sprintf('x = %.1f',x0), ...
    'Color','k','FontSize',14,'FontWeight','bold');

title('True conductivity with selected slices');
xlabel('x');
ylabel('y');
set(gca,'FontSize',14,'LineWidth',1.1,'Box','on','TickDir','out');

exportgraphics(fig,fullfile(outdir,'EIT_true_conductivity_with_slices_xm0p1_ym0p1.png'), ...
    'Resolution',450);
%%
%% Posterior summary maps with selected slices

x0 = -0.1;
y0 = -0.1;

fields = { ...
    posterior.recon_sample_mean,...
    posterior.recon_q025,...
    posterior.recon_q975};

titles = { ...
    'Posterior mean of \sigma with selected slices',...
    'Lower 2.5% posterior quantile of \sigma',...
    'Upper 97.5% posterior quantile of \sigma'};

cbtitles = { ...
    'Posterior mean of \sigma',...
    'Lower 2.5% posterior quantile',...
    'Upper 97.5% posterior quantile'};

filenames = { ...
    'EIT_posterior_mean_with_slices',...
    'EIT_q025_with_slices',...
    'EIT_q975_with_slices'};

xvec = posterior.x_recon;
yvec = posterior.y_recon;

for k = 1:3

    img = fields{k};

    % Make sure y-axis increases upward
    if yvec(1) > yvec(end)
        yplot = flipud(yvec);
        img = flipud(img);
    else
        yplot = yvec;
    end

    fig = figure('Position',[100 100 760 620],...
                 'Color','w');

    ax = axes(fig);
    ax.Units = 'normalized';
    ax.Position = [0.11 0.13 0.70 0.76];

    imagesc(xvec,yplot,img);

    set(gca,'YDir','normal');
    axis equal tight

    colormap(jet)
    caxis(posterior.cond_clims)

    cb = colorbar(ax);
    cb.Units = 'normalized';
    cb.Position = [0.84 0.15 0.045 0.72];
    cb.Label.String = cbtitles{k};
    cb.Label.Interpreter = 'tex';
    cb.Label.FontSize = 14;
    cb.FontSize = 13;

    hold on

    % horizontal slice
    plot([-1 1],[y0 y0],'w-','LineWidth',2.5)

    % vertical slice
    plot([x0 x0],[-1 1],'k--','LineWidth',2.5)

    text(0.60,y0+0.04,...
        sprintf('y = %.1f',y0),...
        'Color','w',...
        'FontSize',14,...
        'FontWeight','bold')

    text(x0+0.03,-0.88,...
        sprintf('x = %.1f',x0),...
        'Color','k',...
        'FontSize',14,...
        'FontWeight','bold')

    title(titles{k},...
        'Interpreter','tex',...
        'FontWeight','bold')

    xlabel('x')
    ylabel('y')

    set(gca,...
        'FontSize',14,...
        'LineWidth',1.1,...
        'Box','on',...
        'TickDir','out')

    exportgraphics(fig,...
        fullfile(outdir,[filenames{k} '.png']),...
        'Resolution',450);

end


%%
%% plot_EIT_saved_posterior_maps_original_mask.m
clear; clc; close all;

outdir = '/home/sxa1351/QPATEITcode/EIT/Dbar_continuum/figures/noise_4percent';
load(fullfile(outdir,'EIT_posterior_for_figures.mat'),'posterior');

x1 = posterior.x1;
x2 = posterior.x2;

clims = posterior.cond_clims;
figpos = [100 100 820 700];

plot_recon_png(x1,x2,posterior.recon_sample_mean, ...
    'Posterior mean of \sigma', ...
    'Posterior mean of \sigma', ...
    clims,outdir,'EIT_sigma_posterior_mean_largefont',figpos);

plot_recon_png(x1,x2,posterior.recon_q025, ...
    'Lower posterior quantile of \sigma', ...
    '2.5% posterior quantile', ...
    clims,outdir,'EIT_sigma_q025_largefont',figpos);

plot_recon_png(x1,x2,posterior.recon_q975, ...
    'Upper posterior quantile of \sigma', ...
    '97.5% posterior quantile', ...
    clims,outdir,'EIT_sigma_q975_largefont',figpos);

fprintf('\nDone. Figures saved in:\n%s\n',outdir);

%% ------------------------------------------------------------------------
function plot_recon_png(x1,x2,R,ttl,cb_label,clims,outdir,filename,figpos)

    Rplot = real(R);

    % This is the important part from your original code.
    % It masks the region outside the unit disk.
    mask = real(x1).^2 + real(x2).^2 > 1;
    Rplot(mask) = NaN;

    xvals = real(x1(1,:));
    yvals = real(x2(:,1));

    fig = figure('Position',figpos,'Color','w');

    ax = axes(fig);
    ax.Units = 'normalized';
    ax.Position = [0.11 0.13 0.70 0.76];

    imagesc(xvals,yvals,Rplot);
    set(gca,'YDir','normal');
    axis equal tight;
    set(gca,'Color','w');

    colormap(jet);

    if ~isempty(clims)
        caxis(clims);
    end

    cb = colorbar(ax);
    cb.Units = 'normalized';
    cb.Position = [0.84 0.15 0.045 0.72];
    cb.Label.String = cb_label;
    cb.Label.Interpreter = 'tex';
    cb.Label.FontSize = 17;
    cb.FontSize = 15;

    title(ttl,...
        'Interpreter','tex',...
        'FontWeight','bold',...
        'FontSize',20);

    xlabel('x','FontSize',17);
    ylabel('y','FontSize',17);

    set(gca,...
        'FontSize',17,...
        'LineWidth',1.3,...
        'Box','on',...
        'TickDir','out');

    exportgraphics(fig,fullfile(outdir,[filename '.png']),'Resolution',450);
end

%%

function plot_slice(coord,truth,meanR,low,high,xlab,ylab,ttl,fname)

    fig = figure('Position',[100 100 820 520],'Color','w');
    hold on;

    h1 = plot(coord,truth,'k-','LineWidth',2.2);
    h2 = plot(coord,meanR,'b-','LineWidth',2.0);
    h3 = plot(coord,low,'b--','LineWidth',1.4);
    plot(coord,high,'b--','LineWidth',1.4);

    legend([h1,h2,h3], ...
        {'Truth','Posterior mean','2.5% and 97.5% quantiles'}, ...
        'Location','best','Box','on');

    xlabel(xlab);
    ylabel(ylab);
    title(ttl);

    grid on; box on;
    set(gca,'FontSize',14,'LineWidth',1.1,'TickDir','out');

    exportgraphics(fig,fname,'Resolution',450);
end


