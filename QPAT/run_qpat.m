
clear; clc; close all;

% Fixed seed for reproducible synthetic noise and posterior draws.
rng(1,'twister');

%% ========================================================================
%  QPAT synthetic example with empirical Bayes posterior for H,
%  pushforward posterior for gamma, and matched slice plots for H and gamma.
%
%  This version keeps everything in ONE script.
%
%  Plotting changes for figures:
%    1. One figure per quantity; no subplot panels.
%    2. Consistent figure size, fonts, line widths, and white background.
%    3. Short titles; details moved to colorbar labels and captions.
%    4. Matched slice plots for H and gamma:
%          black solid = truth
%          blue solid  = posterior mean
%          blue dashed = 2.5% and 97.5% posterior quantiles
%    5. Saves every figure as PNG and attempts PDF export as well.
%    6. Saves EB hyperparameters and diagnostics to TXT and MAT files.
%    7. Uses image-based PDF export to avoid PDE/vector export warnings.
%
%  Numerical/inference implementation is unchanged except that Data()
%  returns H_exact and gamma_exact on the reconstruction mesh.
%% ========================================================================

%% -------------------- Output folder and plot defaults --------------------
outdir = fullfile(pwd,'figures');
if ~exist(outdir,'dir')
    mkdir(outdir);
end
fprintf('Saving figures to:\n%s\n', outdir);

% Publication-style graphics defaults
set(groot,'defaultFigureColor','w');
set(groot,'defaultTextInterpreter','tex');
set(groot,'defaultLegendInterpreter','tex');
set(groot,'defaultAxesTickLabelInterpreter','tex');
set(groot,'defaultAxesFontSize',14);
set(groot,'defaultAxesLineWidth',1);
set(groot,'defaultLineLineWidth',1.8);
set(groot,'defaultAxesBox','on');

% Figure sizes
map_fig_pos   = [100 100 650 520];
slice_fig_pos = [100 100 720 480];

%% -------------------- Phantom choice --------------------
% phantom_type = 'starconvex_vertical';
phantom_type = 'blobs';

%% -------------------- Step 1: Data --------------------
% Data() returns truth quantities on the reconstruction mesh.
[H_noisy_coarse, p_coarse, model_shared, mu_fun_known, ...
    sigma2_noise, H_exact, gamma_exact] = Data(phantom_type);

Y = H_noisy_coarse(:);
sigma2 = sigma2_noise;
sigma  = sqrt(sigma2);

[~, N] = size(p_coarse);
fprintf('N = %d\n', N);
fprintf('sigma = %.6g (fixed)\n', sigma);

%% -------------------- Step 2: EB grids for (l, epsilon) --------------------
nu = 1.5;

l_grid = logspace(log10(0.005), log10(0.25), 14);
eps_guess = std(Y);
eps_grid = logspace(log10(0.05*eps_guess), log10(8*eps_guess), 14);

%% -------------------- Step 3: EB fit --------------------
[mu_hat, eps_hat, l_hat, best_ll] = eb_fit_mu_eps_l_grid_fast( ...
    Y, p_coarse, sigma2, nu, eps_grid, l_grid);

fprintf('\n=== EB estimate (mu, eps, l), sigma fixed ===\n');
fprintf('mu_hat      = %.6g\n', mu_hat);
fprintf('epsilon_hat = %.6g\n', eps_hat);
fprintf('l_hat       = %.6g\n', l_hat);
fprintf('max log p(Y|mu_hat,eps,l) (up to const) = %.6g\n', best_ll);

%% -------------------- Step 4: Posterior for H --------------------
K = matern_covariance_matrix(p_coarse, l_hat, nu);
K = (K + K')/2;

Lambda = (eps_hat^2) * K;
Lambda = (Lambda + Lambda')/2;

C = Lambda + sigma2*eye(N);
C = (C + C')/2;

RC = chol(C, 'upper');

onev = ones(N,1);
m0 = mu_hat * onev;

alpha = RC \ (RC' \ (Y - m0));
m_post = m0 + Lambda * alpha;

X = RC \ (RC' \ Lambda);
S_post = Lambda - Lambda * X;
S_post = (S_post + S_post')/2;

res = Y - m_post;
fprintf('\nDiagnostics:\n');
fprintf('std residual (Y - E[H|Y]) = %.4g\n', std(res));
fprintf('rel residual (L2)         = %.4g\n', norm(res)/norm(Y));

%% -------------------- Step 5: Prior draw --------------------
jitterL = 1e-12 * trace(Lambda)/N;
RL = chol(Lambda + jitterL*eye(N), 'upper');
H_prior_draw = m0 + RL' * randn(N,1);

plot_field_pub(model_shared, H_prior_draw, ...
    'Prior draw of H', ...
    sprintf('nu = %.1f, ell = %.3g, epsilon = %.3g', nu, l_hat, eps_hat), ...
    'H', [], outdir, 'prior_draw_H', map_fig_pos);

%% -------------------- Step 6: Posterior sampling for H --------------------
nsamp = 100;

Ssym = (S_post + S_post')/2;
jitterS = 1e-12 * trace(Ssym)/N;
Rpost = chol(Ssym + jitterS*eye(N), 'upper');

H_samps = m_post + Rpost' * randn(N, nsamp);

H_sorted = sort(H_samps, 2, 'ascend');
i_lo  = max(1, ceil(0.025 * nsamp));
i_med = max(1, ceil(0.50  * nsamp));
i_hi  = min(nsamp, ceil(0.975 * nsamp));

H_q025  = H_sorted(:, i_lo);
H_q50   = H_sorted(:, i_med);
H_q975  = H_sorted(:, i_hi);
H_width = H_q975 - H_q025;
H_mean  = mean(H_samps,2);

%% -------------------- Step 7: Pushforward posterior to gamma --------------------
eps_tol = 1e-12;
gamma_samps = zeros(N, nsamp);

for k = 1:nsamp
    Hk = H_samps(:,k);
    uk = PDE_solve_aa(Hk, model_shared, mu_fun_known);
    gamma_samps(:,k) = Hk ./ max(abs(uk), eps_tol);
end

gamma_sorted = sort(gamma_samps, 2, 'ascend');
gamma_q025  = gamma_sorted(:, i_lo);
gamma_q50   = gamma_sorted(:, i_med);
gamma_q975  = gamma_sorted(:, i_hi);
gamma_width = gamma_q975 - gamma_q025;
gamma_mean  = mean(gamma_samps,2);

idx = randi(nsamp);
H_draw = H_samps(:,idx);
u_draw = PDE_solve_aa(H_draw, model_shared, mu_fun_known);
gamma_draw = H_draw ./ max(abs(u_draw), eps_tol);

%% -------------------- Step 8: Synthetic reconstruction errors --------------------
fprintf('\nErrors:\n');
err_gamma_draw = norm(gamma_exact-gamma_draw)/norm(gamma_exact);
err_gamma_mean = norm(gamma_exact-gamma_mean)/norm(gamma_exact);
err_H_mean     = norm(H_exact-H_mean)/norm(H_exact);

fprintf('Rel L2 err gamma (one draw) = %.5g\n', err_gamma_draw);
fprintf('Rel L2 err gamma (mean)     = %.5g\n', err_gamma_mean);
fprintf('Rel L2 err H (mean)         = %.5g\n', err_H_mean);

%% -------------------- Save EB hyperparameters and diagnostics --------------------
% This creates two files:
%   1. EB_parameters.txt : human-readable summary for captions/manuscript notes
%   2. EB_results.mat    : MATLAB file for later analysis or tables

paramfile = fullfile(outdir,'EB_parameters.txt');

fid = fopen(paramfile,'w');
if fid == -1
    warning('Could not open EB_parameters.txt for writing.');
else
    fprintf(fid,'=============================================\n');
    fprintf(fid,'Empirical Bayes Reconstruction Summary\n');
    fprintf(fid,'=============================================\n\n');

    fprintf(fid,'Date: %s\n\n', datestr(now));

    fprintf(fid,'Phantom type                      : %s\n', phantom_type);
    fprintf(fid,'Number of reconstruction nodes N  : %d\n', N);
    fprintf(fid,'Number of posterior samples       : %d\n', nsamp);

    fprintf(fid,'\nNoise model\n');
    fprintf(fid,'Noise standard deviation sigma    : %.10g\n', sigma);
    fprintf(fid,'Noise variance sigma^2            : %.10g\n', sigma2);

    fprintf(fid,'\nEmpirical Bayes estimates\n');
    fprintf(fid,'Matern smoothness nu              : %.10g\n', nu);
    fprintf(fid,'Estimated mean mu_hat             : %.10g\n', mu_hat);
    fprintf(fid,'Estimated amplitude epsilon_hat   : %.10g\n', eps_hat);
    fprintf(fid,'Estimated length scale l_hat      : %.10g\n', l_hat);
    fprintf(fid,'Maximum log evidence              : %.10g\n', best_ll);

    fprintf(fid,'\nReconstruction diagnostics\n');
    fprintf(fid,'Relative L2 error gamma one draw  : %.10e\n', err_gamma_draw);
    fprintf(fid,'Relative L2 error gamma mean      : %.10e\n', err_gamma_mean);
    fprintf(fid,'Relative L2 error H mean          : %.10e\n', err_H_mean);

    fprintf(fid,'\nSuggested caption text\n');
    fprintf(fid,'Empirical Bayes estimates: mu_hat = %.4g, epsilon_hat = %.4g, l_hat = %.4g, nu = %.2f, sigma = %.4g.\n', ...
        mu_hat, eps_hat, l_hat, nu, sigma);

    fclose(fid);
    fprintf('\nSaved EB summary to:\n%s\n', paramfile);
end

save(fullfile(outdir,'EB_results.mat'), ...
    'mu_hat','eps_hat','l_hat','nu', ...
    'sigma','sigma2','best_ll', ...
    'err_gamma_draw','err_gamma_mean','err_H_mean', ...
    'phantom_type','nsamp','N');

%% -------------------- 1D slice setup --------------------
[c1, c2, slice_title, map_title, cax] = phantom_slice_info(phantom_type);

v = c2 - c1;
v = v / norm(v);

b = 2 * (c1.' * v);
c = (c1.' * c1) - 1;

disc = b^2 - 4*c;
if disc < 0
    error('No intersection with unit circle.');
end

t1 = (-b - sqrt(disc)) / 2;
t2 = (-b + sqrt(disc)) / 2;

p_start = c1 + t1 * v;
p_end   = c1 + t2 * v;

M = 400;
tt = linspace(0,1,M);
xy = p_start*(1-tt) + p_end*tt;

xs = xy(1,:).';
ys = xy(2,:).';

chordL = norm(p_end - p_start);
s = tt(:) * chordL;

xnode = p_coarse(1,:).';
ynode = p_coarse(2,:).';

%% -------------------- Interpolate gamma onto the slice --------------------
F_gmed = scatteredInterpolant(xnode, ynode, gamma_mean , 'linear','nearest');
F_glo  = scatteredInterpolant(xnode, ynode, gamma_q025, 'linear','nearest');
F_ghi  = scatteredInterpolant(xnode, ynode, gamma_q975, 'linear','nearest');
F_gex  = scatteredInterpolant(xnode, ynode, gamma_exact, 'linear','nearest');

g_med = F_gmed(xs,ys);
g_lo  = F_glo(xs,ys);
g_hi  = F_ghi(xs,ys);
g_ex  = F_gex(xs,ys);

%% -------------------- Interpolate H onto the same slice --------------------
F_Hmed = scatteredInterpolant(xnode, ynode, H_mean , 'linear','nearest');
F_Hlo  = scatteredInterpolant(xnode, ynode, H_q025, 'linear','nearest');
F_Hhi  = scatteredInterpolant(xnode, ynode, H_q975, 'linear','nearest');
F_Hex  = scatteredInterpolant(xnode, ynode, H_exact, 'linear','nearest');

H_med = F_Hmed(xs,ys);
H_lo  = F_Hlo(xs,ys);
H_hi  = F_Hhi(xs,ys);
H_ex  = F_Hex(xs,ys);

%% -------------------- Figure 1: Gamma slice --------------------
plot_slice_pub(s, g_ex, g_med, g_lo, g_hi, ...
    '\gamma(x)', ...
    'Coefficient reconstruction along selected slice', ...
    outdir, 'gamma_slice', slice_fig_pos);

%% -------------------- Figure 2: H slice along the same slice --------------------
plot_slice_pub(s, H_ex, H_med, H_lo, H_hi, ...
    'H(x)', ...
    'Internal data reconstruction along selected slice', ...
    outdir, 'H_slice', slice_fig_pos);

%% -------------------- Figure 3: Gamma map with selected slice --------------------
fig = figure('Position',map_fig_pos,'Color','w');
pdeplot(model_shared,'XYData',gamma_mean,'Mesh','off');
axis equal tight;
colormap(parula);
cb = colorbar;
cb.Label.String = 'Posterior mean';
cb.Label.FontSize = 14;
caxis(cax);
hold on;

plot([p_start(1), p_end(1)], [p_start(2), p_end(2)], ...
    'w-', 'LineWidth',2.4);
plot(c1(1), c1(2), 'wo', 'MarkerFaceColor','w', ...
    'MarkerEdgeColor','k', 'MarkerSize',5);
plot(c2(1), c2(2), 'wo', 'MarkerFaceColor','w', ...
    'MarkerEdgeColor','k', 'MarkerSize',5);

title('Posterior mean of gamma with selected slice','Interpreter','none');
xlabel('x','Interpreter','none');
ylabel('y','Interpreter','none');
set(gca,'FontSize',14,'LineWidth',1,'Box','on');
hold off;

save_pub_figure(fig, outdir, 'gamma_map_with_slice');

%% -------------------- Separate H figures --------------------
plot_field_pub(model_shared, Y, ...
    'Noisy observations', 'Observed H', ...
    'H', [], outdir, 'H_noisy_observations', map_fig_pos);

plot_field_pub(model_shared, H_exact, ...
    'True internal data', 'True H', ...
    'H', [], outdir, 'H_exact', map_fig_pos);

plot_field_pub(model_shared, H_mean, ...
    'Posterior mean of H', 'Posterior mean', ...
    'H', [], outdir, 'H_posterior_mean', map_fig_pos);

plot_field_pub(model_shared, H_q50, ...
    'Posterior median of H', 'Posterior median', ...
    'H', [], outdir, 'H_posterior_median', map_fig_pos);

plot_field_pub(model_shared, H_q025, ...
    'Lower posterior quantile', '2.5% posterior quantile', ...
    'H', [], outdir, 'H_q025', map_fig_pos);

plot_field_pub(model_shared, H_q975, ...
    'Upper posterior quantile', '97.5% posterior quantile', ...
    'H', [], outdir, 'H_q975', map_fig_pos);

plot_field_pub(model_shared, H_width, ...
    'Posterior uncertainty for H', '95% interval width', ...
    'Width', [], outdir, 'H_width', map_fig_pos);

%% -------------------- Separate gamma figures --------------------
plot_field_pub(model_shared, gamma_exact, ...
    'True coefficient', 'True gamma', ...
    'gamma', cax, outdir, 'gamma_exact', map_fig_pos);

plot_field_pub(model_shared, gamma_mean, ...
    'Posterior mean of gamma', 'Posterior mean', ...
    'gamma', cax, outdir, 'gamma_mean', map_fig_pos);

plot_field_pub(model_shared, gamma_draw, ...
    'Posterior draw of gamma', 'Posterior draw', ...
    'gamma', cax, outdir, 'gamma_draw', map_fig_pos);

plot_field_pub(model_shared, gamma_q025, ...
    'Lower posterior quantile', '2.5% posterior quantile', ...
    'gamma', cax, outdir, 'gamma_q025', map_fig_pos);

plot_field_pub(model_shared, gamma_q975, ...
    'Upper posterior quantile', '97.5% posterior quantile', ...
    'gamma', cax, outdir, 'gamma_q975', map_fig_pos);

plot_field_pub(model_shared, gamma_width, ...
    'Posterior uncertainty for gamma', '95% interval width', ...
    'Width', [], outdir, 'gamma_width', map_fig_pos);

fprintf('\nDone. Figures saved in:\n%s\n', outdir);

%% ========================================================================
%                               HELPERS
%% ========================================================================

function plot_slice_pub(s, truth, post_mean, q025, q975, ylab, ttl, outdir, filename, figpos)
% Publication-style slice plot.
%
% black solid = truth
% blue solid  = posterior mean
% blue dashed = 2.5% and 97.5% posterior quantiles

    fig = figure('Position',figpos,'Color','w');
    hold on;

    h_truth = plot(s, truth,     'k-',  'LineWidth',2.2);
    h_mean  = plot(s, post_mean, 'b-',  'LineWidth',2.0);
    h_lo    = plot(s, q025,      'b--', 'LineWidth',1.4);
    plot(s, q975, 'b--', 'LineWidth',1.4);

    legend([h_truth, h_mean, h_lo], ...
        {'Truth','Posterior mean','2.5% and 97.5% quantiles'}, ...
        'Location','best','Box','on','FontSize',12);

    xlabel('Distance along slice from left to right');
    ylabel(ylab);
    title(ttl);

    grid on;
    box on;
    set(gca,'FontSize',14,'LineWidth',1);
    hold off;

    save_pub_figure(fig, outdir, filename);
end

function plot_field_pub(model, field, ttl, cb_label, var_label, clim_vals, outdir, filename, figpos)
% Publication-style 2D field plot.

    fig = figure('Position',figpos,'Color','w');

    pdeplot(model,'XYData',field,'Mesh','off');
    axis equal tight;
    colormap(parula);

    cb = colorbar;
    cb.Label.String = cb_label;
    cb.Label.FontSize = 14;

    if ~isempty(clim_vals)
        caxis(clim_vals);
    end

    title(ttl,'Interpreter','none');
    xlabel('x','Interpreter','none');
    ylabel('y','Interpreter','none');
    set(gca,'FontSize',14,'LineWidth',1,'Box','on');

    % Keep variable label available for future captioning/annotation.
    %#ok<NASGU>
    var_label = var_label;

    save_pub_figure(fig, outdir, filename);
end

function save_pub_figure(fig, outdir, filename)
% Save a figure as high-resolution PNG and image-based PDF.
%
% PDE plots often export poorly as vector graphics and can trigger:
%   "Vectorized content might take a long time..."
% Image-based PDF avoids that warning and gives more reliable output on HPC.

    exportgraphics(fig, fullfile(outdir,[filename '.png']), ...
        'Resolution',300);

    exportgraphics(fig, fullfile(outdir,[filename '.pdf']), ...
        'ContentType','image', ...
        'Resolution',300);
end

function [mu_hat_best, eps_hat, l_hat, best_ll] = eb_fit_mu_eps_l_grid_fast(Y, p, sigma2, nu, eps_grid, l_grid)
% Empirical Bayes grid search over epsilon and length-scale.
% For each (epsilon, length-scale), the mean parameter mu is profiled out.

    N = numel(Y);
    I = eye(N);
    onev = ones(N,1);

    best_ll = -Inf;
    mu_hat_best = NaN;
    eps_hat = NaN;
    l_hat = NaN;

    for jl = 1:numel(l_grid)
        l = l_grid(jl);

        K = matern_covariance_matrix(p, l, nu);
        K = (K + K')/2;

        for ie = 1:numel(eps_grid)
            epsv = eps_grid(ie);

            C = (epsv^2)*K + sigma2*I;
            C = (C + C')/2;

            try
                R = chol(C, 'upper');
            catch
                continue;
            end

            Cinvy = R \ (R' \ Y);
            Cinv1 = R \ (R' \ onev);

            denom = onev' * Cinv1;
            if denom <= 0
                continue;
            end

            mu_hat = (onev' * Cinvy) / denom;

            r = Y - mu_hat*onev;
            Cinv_r = R \ (R' \ r);
            quad = r' * Cinv_r;

            logdetC = 2*sum(log(diag(R)));

            ll = -0.5*(logdetC + quad);

            if ll > best_ll
                best_ll = ll;
                mu_hat_best = mu_hat;
                eps_hat = epsv;
                l_hat = l;
            end
        end
    end
end

function cov_mat = matern_covariance_matrix(x, l, nu)
% Full Matérn covariance matrix on the point cloud x.

    [~, len] = size(x);
    cov_mat = zeros(len,len);

    for i = 1:len
        for j = 1:len
            cov_mat(i,j) = matern_covariance_th(nu, x(:,i), x(:,j), l);
        end
    end

    cov_mat = (cov_mat + cov_mat')/2;
end

function cov = matern_covariance_th(nu, x1, x2, l)
% Matérn covariance between two points.

    d = sqrt(sum((x1-x2).^2));

    if d == 0
        cov = 1;
        return;
    end

    arg  = d/l * sqrt(2*nu);
    Knu  = besselk(nu, arg);
    C1   = 2^(1-nu)/gamma(nu);
    C2   = arg^nu;

    cov  = C1 * C2 * Knu;
end

function [H_noisy_recon, p_recon, model_recon, mu_fun_known, ...
          sigma2_noise, H_true_recon, gamma_exact_recon] = Data(phantom_type)
% Generate synthetic data.
%
% This function returns the true internal data H and true coefficient gamma
% interpolated onto the reconstruction mesh. This is important for correct
% synthetic truth comparisons and slice plots.

    R = 1; xc = 0; yc = 0;
    gd = [1; xc; yc; R];
    ns = 'C1'; sf = 'C1';
    dl = decsg(gd, sf, ns');

    gamma_fun_handle = @(loc,~) phantom_gamma(loc.x, loc.y, phantom_type);

    g_fun = @(location, state) ...
        (10 * exp(-2*((location.x - sqrt(2)/2).^2 + (location.y - sqrt(2)/2).^2))) + ...
        (2  * exp(-2*((location.x + sqrt(2)/2).^2 + (location.y - sqrt(2)/2).^2))) + ...
        (5  * exp(-2*((location.x + sqrt(2)/2).^2 + (location.y + sqrt(2)/2).^2)));

    %% Fine mesh for data generation
    model_data = createpde();
    geometryFromEdges(model_data, dl);
    applyBoundaryCondition(model_data,'dirichlet', ...
        'Edge',1:model_data.Geometry.NumEdges,'u',g_fun);

    generateMesh(model_data,'Hmax',0.03);
    p_data = model_data.Mesh.Nodes;

    gamma_exact_data = gamma_fun_handle(struct('x',p_data(1,:), 'y',p_data(2,:)), []);
    gamma_exact_data = gamma_exact_data(:);

    %% Known diffusion coefficient mu
    Ngrid = 200;
    xlin = linspace(-1,1,Ngrid);
    ylin = linspace(-1,1,Ngrid);
    [Xg,Yg] = ndgrid(xlin, ylin);

    F_gamma_grid = scatteredInterpolant( ...
        p_data(1,:)', p_data(2,:)', gamma_exact_data, ...
        'linear','nearest');

    gamma_grid = F_gamma_grid(Xg,Yg);

    mu_s_grid = 100 * gamma_grid;
    mu_s_grid_smoothed = imgaussfilt(mu_s_grid,15);

    mu_grid = 1 ./ (2 * (gamma_grid + (1-0.8)*mu_s_grid_smoothed));
    F_mu = griddedInterpolant(Xg,Yg,mu_grid,'linear');

    mu_fun = @(loc,~) F_mu(loc.x, loc.y);
    mu_fun_known = mu_fun;

    %% Solve the true forward PDE on the fine mesh
    specifyCoefficients(model_data,'m',0,'d',0,'c',mu_fun,'a',gamma_fun_handle,'f',0);

    results_data = solvepde(model_data);
    u_data = results_data.NodalSolution(:);

    H_true_data = gamma_exact_data .* u_data;

    %% Add noise to H on the fine mesh
    noise_level = 0.04;
    Nfine = length(H_true_data);
    sigma2_noise = (noise_level^2) * (norm(H_true_data)^2) / Nfine;

    noise = sqrt(sigma2_noise) * randn(size(H_true_data));
    H_noisy_data = H_true_data + noise;

    %% Reconstruction mesh
    model_recon = createpde();
    geometryFromEdges(model_recon, dl);
    applyBoundaryCondition(model_recon,'dirichlet', ...
        'Edge',1:model_recon.Geometry.NumEdges,'u',g_fun);

    generateMesh(model_recon,'Hmax',0.08);
    p_recon = model_recon.Mesh.Nodes;

    %% Interpolate noisy H, true H, and true gamma onto reconstruction mesh
    F_Hnoisy = scatteredInterpolant( ...
        p_data(1,:)', p_data(2,:)', H_noisy_data, ...
        'linear','nearest');

    H_noisy_recon = F_Hnoisy(p_recon(1,:)', p_recon(2,:)');
    H_noisy_recon = H_noisy_recon(:);

    F_Htrue = scatteredInterpolant( ...
        p_data(1,:)', p_data(2,:)', H_true_data, ...
        'linear','nearest');

    H_true_recon = F_Htrue(p_recon(1,:)', p_recon(2,:)');
    H_true_recon = H_true_recon(:);

    F_gamma_true = scatteredInterpolant( ...
        p_data(1,:)', p_data(2,:)', gamma_exact_data, ...
        'linear','nearest');

    gamma_exact_recon = F_gamma_true(p_recon(1,:)', p_recon(2,:)');
    gamma_exact_recon = gamma_exact_recon(:);
end

function [u_sol] = PDE_solve_aa(f_vec, model_input, mu_fun_known)
% Solve the auxiliary PDE used in the pushforward step.

    p_nodes = model_input.Mesh.Nodes;

    f_vec = f_vec(:);

    F_f = scatteredInterpolant(p_nodes(1,:).', p_nodes(2,:).', f_vec, 'linear', 'nearest');
    fcoeff = @(location, state) -F_f(location.x, location.y);

    specifyCoefficients(model_input,'m',0,'d',0,'c',mu_fun_known,'a',0,'f',fcoeff);

    results = solvepde(model_input);
    u_sol = results.NodalSolution(:);
end

function g = phantom_gamma(x, y, phantom_type)
% Select phantom type.

    switch lower(phantom_type)
        case 'blobs'
            g = blobs_gamma(x, y);

        case 'starconvex_vertical'
            g = starconvex_vertical_gamma(x, y);

        otherwise
            error('Unknown phantom_type: %s', phantom_type);
    end
end

function g = blobs_gamma(x, y)
% Two circular inclusions.

    g = 0.2 * ones(size(x));

    blob1 = ((x + 0.40).^2 + (y).^2) < 0.15^2;
    blob2 = ((x - 0.40).^2 + (y).^2) < 0.12^2;

    g(blob1) = g(blob1) + 0.8;
    g(blob2) = g(blob2) + 0.6;
end

function g = starconvex_vertical_gamma(x, y)
% Star-shaped and convex inclusions.

    kappa1 = 0.1;
    kappa2 = 0.4;
    kappa3 = 0.2;

    c1 = [0.0,  0.42];
    c2 = [0.0, -0.42];

    inA1 = in_star_paper_style(x, y, c1);
    inA2 = in_convex_paper_style(x, y, c2);

    g = kappa1 + kappa2 * double(inA1) + kappa3 * double(inA2);
end

function inside = in_star_paper_style(x, y, center)
% Star-shaped inclusion.

    t = linspace(0, 2*pi, 1200);
    xb = center(1) + 0.18 * (cos(t) + 0.65*cos(2*t));
    yb = center(2) + 0.18 * (1.5*sin(t));

    inside = inpolygon(x, y, xb, yb);
end

function inside = in_convex_paper_style(x, y, center)
% Convex inclusion.

    xr = x - center(1);
    yr = y - center(2);

    th = atan2(yr, xr);
    r  = sqrt(xr.^2 + yr.^2);

    phi = 0.12 * sqrt(0.8 + 0.8 * (cos(4*th) - 1).^2);

    inside = (r <= phi);
end

function [c1, c2, slice_title, map_title, cax] = phantom_slice_info(phantom_type)
% Slice geometry and color limits.

    switch lower(phantom_type)

        case 'blobs'
            c1 = [-0.40;  0.0];
            c2 = [ 0.40; -0.0];

            slice_title = 'Slice through circular inclusions';
            map_title   = 'Posterior mean with selected slice';
            cax         = [0 1];

        case 'starconvex_vertical'
            c1 = [0.0;  0.42];
            c2 = [0.0; -0.42];

            slice_title = 'Slice through star-shaped and convex inclusions';
            map_title   = 'Posterior mean with selected vertical slice';
            cax         = [0 0.6];

        otherwise
            error('Unknown phantom_type: %s', phantom_type);
    end
end
