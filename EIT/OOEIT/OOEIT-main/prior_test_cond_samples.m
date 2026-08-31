%% test_matern_conductivity_prior_fast.m
% Test smooth Matérn/lognormal conductivity samples without running OOEIT solver.

clear; close all; clc;
rng(1);

%% ---------------- Load mesh ----------------
InitializeOOEIT();

mesh_file = 'meshfiles/Mesh2D_dense.mat';
load(mesh_file);                 % expects variables g, H, elfaces

%% ---------------- Prior parameters ----------------
prior_opts.bg = 1.0;
prior_opts.field_std = 0.35;     % std of Gaussian log-conductivity X
prior_opts.ell = 0.04;           % correlation length; increase for smoother fields
prior_opts.nu = 1.5;             % Matérn smoothness: 0.5, 1.5, or 2.5 supported here
prior_opts.jitter = 1e-8;        % numerical stabilizer for Cholesky
prior_opts.sigma_min = 0.20;
prior_opts.sigma_max = 4.00;

%% ---------------- Build Matérn prior cache once ----------------
fprintf('Building Matérn covariance and Cholesky factor...\n');
prior_cache = local_build_matern_prior_cache(g, prior_opts);
fprintf('Done.\n');

%% ---------------- Plot several samples ----------------
Nsamples = 9;

figure;

for k = 1:Nsamples
    [sigma, X] = local_random_conductivity(prior_cache, prior_opts);

    fprintf('Sample %d: mean(sigma)=%.4f, std(sigma)=%.4f, min=%.4f, max=%.4f, std(X)=%.4f\n', ...
        k, mean(sigma), std(sigma), min(sigma), max(sigma), std(X));

    subplot(3,3,k)

    patch('Faces',H,...
          'Vertices',g,...
          'FaceVertexCData',sigma,...
          'FaceColor','interp',...
          'EdgeColor','none');

    axis equal tight off
    title(sprintf('Sample %d',k))
end

colormap jet
colorbar

%% ---------------- Local helper: build Matérn covariance ----------------
function prior_cache = local_build_matern_prior_cache(g, opts)
    x = g(:,1);
    y = g(:,2);
    ng = size(g,1);

    % Pairwise Euclidean distances between mesh nodes.
    D = sqrt((x - x').^2 + (y - y').^2);

    % Matérn covariance K(d).
    % field_std controls the standard deviation of X = log(sigma/bg).
    r = D / opts.ell;

    if opts.nu == 0.5
        % Exponential covariance.
        K = opts.field_std^2 * exp(-r);

    elseif opts.nu == 1.5
        % Matérn 3/2 covariance.
        a = sqrt(3) * r;
        K = opts.field_std^2 * (1 + a) .* exp(-a);

    elseif opts.nu == 2.5
        % Matérn 5/2 covariance.
        a = sqrt(5) * r;
        K = opts.field_std^2 * (1 + a + a.^2/3) .* exp(-a);

    else
        error('Only nu = 0.5, 1.5, or 2.5 are supported in this simple implementation.');
    end

    % Add jitter to make the covariance numerically positive definite.
    K = K + opts.jitter * speye(ng);

    % Cholesky factor. For dense covariance, this can be memory-heavy.
    Lchol = chol(K, 'lower');

    prior_cache.Lchol = Lchol;
    prior_cache.ng = ng;
end

%% ---------------- Local helper: draw one conductivity sample ----------------
function [sigma, X] = local_random_conductivity(prior_cache, opts)
    % Draw Gaussian field X ~ N(0,K).
    X = prior_cache.Lchol * randn(prior_cache.ng, 1);

    % Center this realization so the average log-conductivity is zero.
    X = X - mean(X);

    % Convert Gaussian log-conductivity to positive conductivity.
    sigma = opts.bg * exp(X);

    % Normalize so spatial average conductivity is exactly bg.
    sigma = sigma / mean(sigma) * opts.bg;

    % Clip extreme conductivity values.
    sigma = min(max(sigma, opts.sigma_min), opts.sigma_max);
end