%% diagnostic_cartesian_trueDBAR_postsamplesUQ_png_publication.m
% EIT posterior-sampling UQ diagnostic script.
%
% This version keeps the numerical workflow the same as your original code,
% but saves all figures as publication-style PNG files in a folder called
% "figures".  The plotting format is matched to the QPAT script:
%   - white background
%   - one figure per quantity
%   - no subplot panels
%   - consistent font sizes and line widths
%   - PNG-only export
%   - separate horizontal and vertical slice/profile plots

clear; clc; close all;
rng(2);

%% -------------------- Output folder and publication defaults --------------------
outdir = fullfile(pwd,'figures');
if ~exist(outdir,'dir')
    mkdir(outdir);
end
fprintf('Saving PNG figures to:\n%s\n', outdir);

set(groot,'defaultFigureColor','w');
set(groot,'defaultTextInterpreter','tex');
set(groot,'defaultLegendInterpreter','tex');
set(groot,'defaultAxesTickLabelInterpreter','tex');
set(groot,'defaultAxesFontSize',14);
set(groot,'defaultAxesLineWidth',1.1);
set(groot,'defaultLineLineWidth',1.8);
set(groot,'defaultAxesBox','on');

map_fig_pos   = [100 100 760 620];
slice_fig_pos = [100 100 820 520];

%% -------------------- Settings --------------------
prior_file = fullfile('data','prior_NtD_gaussian_conductivity.mat');
noise_rel = 0.04;
use_prior_rank = [];
Nsamp = 100;
cond_clims = [0.4, 2];

%% -------------------- Load prior --------------------
load(prior_file,'prior');

Ntrig = prior.Ntrig;
Nvec  = prior.Nvec;
Nm    = prior.Nmatrix;
muY   = prior.muY;

r = prior.rank;
if ~isempty(use_prior_rank)
    r = min(use_prior_rank,prior.rank);
end

U = prior.U(:,1:r);
lambda = prior.lambda(1:r);

%% -------------------- DBAR mesh and K-vector --------------------
DbarEIT02_mesh_comp;
DbarEIT04_Kvec_comp;

%% -------------------- Generate exact complex NtD from heartNlungs phantom --------------------
DbarEIT03_ND_comp;
load data/ND NtoD Nvec Ntrig

NtoD_true = NtoD;

%% -------------------- Cartesian-grid true conductivity image --------------------
gridN = 256;
tt = linspace(-1,1,gridN);
[X,Y] = meshgrid(tt,tt);
Z = X + 1i*Y;

sigma_cart = heartNlungs(Z);
sigma_cart(abs(Z)>1) = NaN;

%% -------------------- Add complex Hermitian Gaussian noise --------------------
sigmaN = noise_rel * norm(NtoD_true,'fro') / sqrt(numel(NtoD_true));

complex_noise = sigmaN/sqrt(2) * ...
    (randn(size(NtoD_true)) + 1i*randn(size(NtoD_true)));

NtoD_noisy = NtoD_true + complex_noise;
NtoD_noisy = 0.5*(NtoD_noisy + NtoD_noisy');

%% -------------------- Posterior mean and covariance of NtD data --------------------
y_true  = [real(NtoD_true(:));  imag(NtoD_true(:))];
y_noisy = [real(NtoD_noisy(:)); imag(NtoD_noisy(:))];

sigma_y = noise_rel * norm(y_true) / sqrt(length(y_true));

post_var_a = 1 ./ (1./lambda + 1/sigma_y^2);
post_mean_a = post_var_a .* ((U'*(y_noisy - muY))/sigma_y^2);

post_mean_y = muY + U*post_mean_a;

nc = Nm*Nm;

NtoD_post_mean = reshape( ...
    post_mean_y(1:nc) + 1i*post_mean_y(nc+1:end), ...
    Nm,Nm);

NtoD_post_mean = 0.5*(NtoD_post_mean + NtoD_post_mean');

%% -------------------- Diagnostics --------------------
true_herm_err = norm(NtoD_true - NtoD_true','fro')/norm(NtoD_true,'fro');
noisy_herm_err = norm(NtoD_noisy - NtoD_noisy','fro')/norm(NtoD_noisy,'fro');
post_herm_err = norm(NtoD_post_mean - NtoD_post_mean','fro')/norm(NtoD_post_mean,'fro');

actual_rel_noise = norm(NtoD_noisy - NtoD_true,'fro')/norm(NtoD_true,'fro');
post_rel_err = norm(NtoD_post_mean - NtoD_true,'fro')/norm(NtoD_true,'fro');

fprintf('\n--- NtD diagnostics ---\n');
fprintf('True Hermitian error      = %.4e\n', true_herm_err);
fprintf('Noisy Hermitian error     = %.4e\n', noisy_herm_err);
fprintf('Posterior Hermitian error = %.4e\n', post_herm_err);

fprintf('\n--- Error diagnostics ---\n');
fprintf('Actual relative noise    = %.4e\n', actual_rel_noise);
fprintf('Posterior relative error = %.4e\n', post_rel_err);

%% -------------------- Reconstruction from true noiseless NtD --------------------
recon_true = run_dbar_recon(NtoD_true,Nvec,Ntrig);

%% -------------------- Reconstruction from posterior-mean NtD --------------------
recon_post_mean = run_dbar_recon(NtoD_post_mean,Nvec,Ntrig);

%% -------------------- Posterior NtD samples and DBAR reconstructions --------------------
fprintf('\n--- Posterior sampling and reconstruction ---\n');

Lpost = chol(diag(post_var_a),'lower');

recon_samples = zeros([size(recon_true.R), Nsamp]);
NtoD_samples = cell(Nsamp,1);

for isamp = 1:Nsamp
    fprintf('Posterior sample %d / %d\n',isamp,Nsamp);

    a_samp = post_mean_a + Lpost*randn(r,1);
    y_samp = muY + U*a_samp;

    NtoD_samp = reshape( ...
        y_samp(1:nc) + 1i*y_samp(nc+1:end), ...
        Nm,Nm);

    NtoD_samp = 0.5*(NtoD_samp + NtoD_samp');

    [~, recon_samp] = evalc('run_dbar_recon(NtoD_samp,Nvec,Ntrig)');

    recon_samples(:,:,isamp) = recon_samp.R;
    NtoD_samples{isamp} = NtoD_samp;
end

recon_sample_mean = mean(recon_samples,3);
recon_q025 = quantile(recon_samples,0.025,3);
recon_q500 = quantile(recon_samples,0.500,3);
recon_q975 = quantile(recon_samples,0.975,3);
recon_qwidth = recon_q975 - recon_q025;

%% -------------------- Reconstruction error summaries --------------------
x_recon_grid = real(recon_true.x1);
y_recon_grid = real(recon_true.x2);
z_recon_grid = x_recon_grid + 1i*y_recon_grid;

sigma_truth_recon_grid = heartNlungs(z_recon_grid);
sigma_truth_recon_grid(abs(z_recon_grid)>1) = NaN;

unit_mask = abs(z_recon_grid) <= 1;
err_recon_true = norm(recon_true.R(unit_mask) - sigma_truth_recon_grid(unit_mask)) / ...
    norm(sigma_truth_recon_grid(unit_mask));
err_recon_sample_mean = norm(recon_sample_mean(unit_mask) - sigma_truth_recon_grid(unit_mask)) / ...
    norm(sigma_truth_recon_grid(unit_mask));
err_recon_post_mean = norm(recon_post_mean.R(unit_mask) - sigma_truth_recon_grid(unit_mask)) / ...
    norm(sigma_truth_recon_grid(unit_mask));

fprintf('\n--- Reconstruction diagnostics ---\n');
fprintf('Rel L2 error DBAR true-data recon        = %.4e\n', err_recon_true);
fprintf('Rel L2 error posterior sample mean recon = %.4e\n', err_recon_sample_mean);
fprintf('Rel L2 error posterior-mean NtD recon    = %.4e\n', err_recon_post_mean);

%% -------------------- Save posterior object for later figure tweaking --------------------
% This file is designed for later plotting only. It contains everything
% needed to regenerate or modify publication figures without rerunning the
% posterior sampling or DBAR reconstructions.
%
% IMPORTANT: This block is placed after sigma_truth_recon_grid is computed.

posterior = struct();

% Core posterior samples
posterior.recon_samples = recon_samples;      % conductivity reconstructions, size n1 x n2 x Nsamp
posterior.NtoD_samples  = NtoD_samples;       % posterior NtD samples, cell array

% Posterior summaries for conductivity
posterior.recon_sample_mean = recon_sample_mean;
posterior.recon_q025 = recon_q025;
posterior.recon_q500 = recon_q500;
posterior.recon_q975 = recon_q975;
posterior.recon_qwidth = recon_qwidth;

% Deterministic reconstructions
posterior.recon_true_data = recon_true.R;          % DBAR reconstruction from noiseless NtD
posterior.recon_post_mean_NtD = recon_post_mean.R; % DBAR reconstruction from posterior-mean NtD

% Reconstruction grid
posterior.x1 = recon_true.x1;
posterior.x2 = recon_true.x2;
posterior.x_recon = real(recon_true.x1(1,:));
posterior.y_recon = real(recon_true.x2(:,1));

% Truth on Cartesian plotting grid
posterior.tt = tt;
posterior.X = X;
posterior.Y = Y;
posterior.Z = Z;
posterior.sigma_cart = sigma_cart;

% Truth evaluated on reconstruction grid
posterior.sigma_truth_recon_grid = sigma_truth_recon_grid;
posterior.unit_mask = unit_mask;

% NtD data and posterior components
posterior.NtoD_true = NtoD_true;
posterior.NtoD_noisy = NtoD_noisy;
posterior.NtoD_post_mean = NtoD_post_mean;
posterior.y_true = y_true;
posterior.y_noisy = y_noisy;
posterior.muY = muY;
posterior.U = U;
posterior.lambda = lambda;
posterior.post_mean_a = post_mean_a;
posterior.post_var_a = post_var_a;

% Experimental settings
posterior.noise_rel = noise_rel;
posterior.sigmaN = sigmaN;
posterior.sigma_y = sigma_y;
posterior.rank = r;
posterior.Nsamp = Nsamp;
posterior.Nm = Nm;
posterior.Nvec = Nvec;
posterior.Ntrig = Ntrig;
posterior.cond_clims = cond_clims;

% Diagnostics
posterior.true_herm_err = true_herm_err;
posterior.noisy_herm_err = noisy_herm_err;
posterior.post_herm_err = post_herm_err;
posterior.actual_rel_noise = actual_rel_noise;
posterior.post_rel_err = post_rel_err;
posterior.err_recon_true = err_recon_true;
posterior.err_recon_sample_mean = err_recon_sample_mean;
posterior.err_recon_post_mean = err_recon_post_mean;

% Save in figures folder so it travels with the plots.
save(fullfile(outdir,'EIT_posterior_for_figures.mat'), ...
    'posterior','-v7.3');

fprintf('\nSaved posterior object for later plotting to:\n%s\n', ...
    fullfile(outdir,'EIT_posterior_for_figures.mat'));

%% -------------------- Save EIT diagnostic summary --------------------
save_EIT_summary(outdir, noise_rel, sigmaN, sigma_y, r, Nsamp, Nm, Nvec, Ntrig, ...
    true_herm_err, noisy_herm_err, post_herm_err, ...
    actual_rel_noise, post_rel_err, ...
    err_recon_true, err_recon_sample_mean, err_recon_post_mean);

%% ========================================================================
%                               FIGURES
%% ========================================================================

plot_cartesian_field_png(tt, tt, sigma_cart, ...
    'True conductivity', ...
    'Conductivity \sigma', cond_clims, ...
    outdir, 'EIT_true_conductivity', map_fig_pos);

plot_recon_png(recon_true.x1, recon_true.x2, recon_true.R, ...
    'Reconstruction from noiseless data', ...
    'Conductivity \sigma', cond_clims, ...
    outdir, 'EIT_recon_true_Dbar', map_fig_pos);

plot_recon_png(recon_true.x1, recon_true.x2, recon_sample_mean, ...
    'Posterior mean of \sigma', ...
    'Posterior mean of \sigma', cond_clims, ...
    outdir, 'EIT_recon_posterior_mean', map_fig_pos);

plot_recon_png(recon_true.x1, recon_true.x2, recon_post_mean.R, ...
    'Reconstruction from posterior-mean NtD', ...
    'Conductivity \sigma', cond_clims, ...
    outdir, 'EIT_recon_from_posterior_mean_NtD', map_fig_pos);

plot_recon_png(recon_true.x1, recon_true.x2, recon_q025, ...
    'Lower posterior quantile of \sigma', ...
    '2.5% posterior quantile', cond_clims, ...
    outdir, 'EIT_recon_q025', map_fig_pos);

plot_recon_png(recon_true.x1, recon_true.x2, recon_q500, ...
    'Posterior median of \sigma', ...
    '50% posterior quantile', cond_clims, ...
    outdir, 'EIT_recon_q500', map_fig_pos);

plot_recon_png(recon_true.x1, recon_true.x2, recon_q975, ...
    'Upper posterior quantile of \sigma', ...
    '97.5% posterior quantile', cond_clims, ...
    outdir, 'EIT_recon_q975', map_fig_pos);

plot_recon_png(recon_true.x1, recon_true.x2, recon_qwidth, ...
    'Posterior uncertainty', ...
    '95% interval width', [], ...
    outdir, 'EIT_recon_qwidth', map_fig_pos);

%% -------------------- Horizontal profile through y approximately 0 --------------------
x_recon = real(recon_true.x1(1,:));
y_recon = real(recon_true.x2(:,1));

[~,iy0] = min(abs(y_recon));

hline_x = x_recon;
hline_y = y_recon(iy0)*ones(size(hline_x));
hline_z = hline_x + 1i*hline_y;

hline_truth = heartNlungs(hline_z);
hline_truth(abs(hline_z)>1) = NaN;

hline_mean = recon_sample_mean(iy0,:);
hline_low  = recon_q025(iy0,:);
hline_high = recon_q975(iy0,:);

plot_profile_png(hline_x, hline_truth, hline_mean, hline_low, hline_high, ...
    'x', sprintf('\\sigma(x,y=%.3g)', y_recon(iy0)), ...
    sprintf('Horizontal conductivity profile at y = %.3g', y_recon(iy0)), ...
    outdir, 'EIT_horizontal_profile', slice_fig_pos);

%% -------------------- Vertical profile through x approximately 0 --------------------
[~,ix0] = min(abs(x_recon));

vline_y = y_recon;
vline_x = x_recon(ix0)*ones(size(vline_y));
vline_z = vline_x + 1i*vline_y;

vline_truth = heartNlungs(vline_z);
vline_truth(abs(vline_z)>1) = NaN;

vline_mean = recon_sample_mean(:,ix0);
vline_low  = recon_q025(:,ix0);
vline_high = recon_q975(:,ix0);

plot_profile_png(vline_y, vline_truth, vline_mean, vline_low, vline_high, ...
    'y', sprintf('\\sigma(x=%.3g,y)', x_recon(ix0)), ...
    sprintf('Vertical conductivity profile at x = %.3g', x_recon(ix0)), ...
    outdir, 'EIT_vertical_profile', slice_fig_pos);

%% -------------------- Save results --------------------
results = struct();
results.noise_rel = noise_rel;
results.sigmaN = sigmaN;
results.sigma_y = sigma_y;
results.rank = r;
results.Nsamp = Nsamp;
results.Nm = Nm;
results.Nvec = Nvec;
results.Ntrig = Ntrig;

results.tt = tt;
results.sigma_cart = sigma_cart;

results.NtoD_true = NtoD_true;
results.NtoD_noisy = NtoD_noisy;
results.NtoD_post_mean = NtoD_post_mean;
results.NtoD_samples = NtoD_samples;

results.recon_true = recon_true.R;
results.recon_post_mean = recon_post_mean.R;
results.recon_samples = recon_samples;
results.recon_sample_mean = recon_sample_mean;
results.recon_q025 = recon_q025;
results.recon_q500 = recon_q500;
results.recon_q975 = recon_q975;
results.recon_qwidth = recon_qwidth;

results.hline_x = hline_x;
results.hline_y = hline_y;
results.hline_truth = hline_truth;
results.hline_mean = hline_mean;
results.hline_low = hline_low;
results.hline_high = hline_high;

results.vline_x = vline_x;
results.vline_y = vline_y;
results.vline_truth = vline_truth;
results.vline_mean = vline_mean;
results.vline_low = vline_low;
results.vline_high = vline_high;

% Backward-compatible aliases for the vertical line profile.
results.line_x = vline_x;
results.line_y = vline_y;
results.line_truth = vline_truth;
results.line_mean = vline_mean;
results.line_low = vline_low;
results.line_high = vline_high;

results.x1 = recon_true.x1;
results.x2 = recon_true.x2;

% Also store the complete plotting posterior object in the main results file.
results.posterior_for_figures = posterior;

save(fullfile('data','diagnostic_cartesian_trueDBAR_postsamplesUQ.mat'), ...
    'results','-v7.3');

fprintf('\n--- DONE ---\n');
fprintf('PNG figures saved in:\n%s\n', outdir);

%% ========================================================================
%                               LOCAL FUNCTIONS
%% ========================================================================

function out = run_dbar_recon(NtoD,Nvec,Ntrig)

    delete_if_exists(fullfile('data','psi.mat'));
    delete_if_exists(fullfile('data','tBIE.mat'));
    delete_if_exists(fullfile('data','recon.mat'));

    save data/ND NtoD Nvec Ntrig

    DbarEIT05_psi_BIE_comp;
    DbarEIT06_tBIE_comp;
    DbarEIT07_tBIErecon_comp;

    load data/recon x1 x2 recon

    R = real(recon);

    if isvector(R)
        R = reshape(R,size(x1));
    end

    out.x1 = x1;
    out.x2 = x2;
    out.R = R;
end

function plot_cartesian_field_png(xgrid, ygrid, field, ttl, cb_label, clims, outdir, filename, figpos)

    fig = figure('Position',figpos,'Color','w');

    ax = axes(fig);
    ax.Units = 'normalized';
    ax.Position = [0.11 0.13 0.70 0.76];

    imagesc(xgrid, ygrid, field);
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

    title(ttl,'Interpreter','tex','FontWeight','bold');
    xlabel('x','FontSize',17);
    ylabel('y','FontSize',17);

    set(gca,'FontSize',14,'LineWidth',1.3,'Box','on','TickDir','out');

    save_png(fig, outdir, filename);
end

function plot_recon_png(x1,x2,R,ttl,cb_label,clims,outdir,filename,figpos)

    Rplot = real(R);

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

    title(ttl,'Interpreter','tex','FontWeight','bold');
    xlabel('x','FontSize',17);
    ylabel('y','FontSize',17);

    set(gca,'FontSize',17,'LineWidth',1.3,'Box','on','TickDir','out');

    save_png(fig,outdir,filename);
end

function plot_profile_png(coord, truth, post_mean, q025, q975, xlab, ylab, ttl, outdir, filename, figpos)

    fig = figure('Position',figpos,'Color','w');

    ax = axes(fig);
    ax.Units = 'normalized';
    ax.Position = [0.11 0.16 0.82 0.74];

    hold(ax,'on');

    h_truth = plot(ax, coord, truth,     'k-',  'LineWidth',2.2);
    h_mean  = plot(ax, coord, post_mean, 'b-',  'LineWidth',2.0);
    h_low   = plot(ax, coord, q025,      'b--', 'LineWidth',1.4);
    plot(ax, coord, q975, 'b--', 'LineWidth',1.4);

    legend(ax, [h_truth,h_mean,h_low], ...
        {'Truth','Posterior mean','2.5% and 97.5% quantiles'}, ...
        'Location','best','Box','on','FontSize',13,'Interpreter','tex');

    xlabel(ax,xlab,'Interpreter','tex','FontSize',17);
    ylabel(ax,ylab,'Interpreter','tex','FontSize',17);
    title(ax,ttl,'Interpreter','tex','FontWeight','bold','FontSize',20);

    grid(ax,'on');
    box(ax,'on');
    set(ax,'FontSize',17,'LineWidth',1.3,'TickDir','out');

    hold(ax,'off');

    save_png(fig,outdir,filename);
end

function save_png(fig,outdir,filename)
    drawnow;
    exportgraphics(fig,fullfile(outdir,[filename '.png']),'Resolution',450);
end

function save_EIT_summary(outdir, noise_rel, sigmaN, sigma_y, r, Nsamp, Nm, Nvec, Ntrig, ...
    true_herm_err, noisy_herm_err, post_herm_err, ...
    actual_rel_noise, post_rel_err, ...
    err_recon_true, err_recon_sample_mean, err_recon_post_mean)

    summary_file = fullfile(outdir,'EIT_parameters_and_diagnostics.txt');

    fid = fopen(summary_file,'w');
    if fid == -1
        warning('Could not open EIT_parameters_and_diagnostics.txt for writing.');
        return;
    end

    fprintf(fid,'=============================================\n');
    fprintf(fid,'EIT Posterior DBAR Reconstruction Summary\n');
    fprintf(fid,'=============================================\n\n');

    fprintf(fid,'Date: %s\n\n', datestr(now));

    fprintf(fid,'Noise relative level              : %.10g\n', noise_rel);
    fprintf(fid,'Complex NtD noise scale sigmaN    : %.10g\n', sigmaN);
    fprintf(fid,'Vectorized noise scale sigma_y    : %.10g\n', sigma_y);
    fprintf(fid,'Prior rank used                   : %d\n', r);
    fprintf(fid,'Number of posterior samples       : %d\n', Nsamp);
    fprintf(fid,'NtD matrix size Nm                : %d\n', Nm);
    fprintf(fid,'Nvec                              : %d\n', Nvec);
    fprintf(fid,'Ntrig                             : %d\n', Ntrig);

    fprintf(fid,'\nNtD diagnostics\n');
    fprintf(fid,'True Hermitian error              : %.10e\n', true_herm_err);
    fprintf(fid,'Noisy Hermitian error             : %.10e\n', noisy_herm_err);
    fprintf(fid,'Posterior Hermitian error         : %.10e\n', post_herm_err);

    fprintf(fid,'\nNoise and posterior diagnostics\n');
    fprintf(fid,'Actual relative noise             : %.10e\n', actual_rel_noise);
    fprintf(fid,'Posterior relative NtD error      : %.10e\n', post_rel_err);

    fprintf(fid,'\nReconstruction diagnostics\n');
    fprintf(fid,'Rel L2 error true-data DBAR recon : %.10e\n', err_recon_true);
    fprintf(fid,'Rel L2 error posterior mean recon : %.10e\n', err_recon_sample_mean);
    fprintf(fid,'Rel L2 error post-mean NtD recon  : %.10e\n', err_recon_post_mean);

    fprintf(fid,'\nSuggested caption text\n');
    fprintf(fid,'EIT experiment with %.2g relative complex Hermitian noise, prior rank %d, and %d posterior NtD samples.\n', ...
        noise_rel, r, Nsamp);

    fclose(fid);
    fprintf('\nSaved EIT summary to:\n%s\n', summary_file);
end

function delete_if_exists(fname)
    if exist(fname,'file')
        delete(fname);
    end
end
