%% 01_generate_ooeit_measurement_prior.m
% Put this file in the OOEIT-main folder and run it first.
% It generates random Gaussian/lognormal conductivity samples, pushes them
% through OOEIT's forward solver, and builds a low-rank Gaussian prior for
% electrode data.
clear; close all; clc;
rng(1);

%% ---------------- Add OOEIT folders to MATLAB path ----------------
rootdir = pwd;   % assumes this script is run from OOEIT-main
addpath(genpath(rootdir));

if exist('ForwardMesh1st','file') ~= 2
    error('ForwardMesh1st.m was not found on the MATLAB path. Check that you are running from OOEIT-main.');
end

%% ---------------- User parameters ----------------
out_file = 'ooeit_measurement_prior.mat';
mesh_file = 'meshfiles/Mesh2D_sparse.mat';

Nprior = 2000;          % increase to 5000+ for final runs
r_keep = 300;           % measurement-space PCA rank
mode   = 'potential';   % 'potential': data are currents, stored in solver.Iel
                        % 'current'  : data are voltages, stored in solver.Uel

% Conductivity prior parameters.
% Here the Gaussian draw is made for log-conductivity X using a Matérn
% covariance kernel. Then sigma = bg * exp(X), so sigma is positive and
% lognormal.
prior_opts.bg = 1.0;
prior_opts.field_std = 0.35;     % standard deviation of Gaussian log-conductivity field
prior_opts.ell = 0.04;           % Matérn correlation length; increase for smoother fields
prior_opts.nu = 1.5;             % Matérn smoothness: 0.5, 1.5, or 2.5
prior_opts.jitter = 1e-8;        % small diagonal stabilizer for Cholesky
prior_opts.sigma_min = 0.20;     % lower clipping bound for conductivity
prior_opts.sigma_max = 4.00;     % upper clipping bound for conductivity

%% ---------------- OOEIT setup ----------------
InitializeOOEIT();
load(mesh_file);                 % expects variables g, H, elfaces
mesh = ForwardMesh1st(g, H, elfaces);
solver = EITFEM(mesh);
solver.mode = mode;

%% ---------------- Generate measurement ensemble ----------------
fprintf('Generating %d prior samples in OOEIT %s mode...\n', Nprior, mode);

% Generate first random conductivity sample.
sigma1 = local_random_conductivity(g, prior_opts);

% Push first conductivity sample through OOEIT forward solver.
y1 = solver.SolveForwardVec(sigma1);

% Number of electrode measurements.
m = numel(y1);

% Number of conductivity nodes.
ng = numel(sigma1);

% Store all simulated measurement vectors.
Y = zeros(m, Nprior);
Y(:,1) = y1(:);

% Optional: save a small number of conductivity samples for checking only.
Nsave_sigma = min(100, Nprior);
Sigma_preview = zeros(ng, Nsave_sigma);
Sigma_preview(:,1) = sigma1(:);

% Generate remaining random conductivity samples and forward data.
for k = 2:Nprior
    sigma = local_random_conductivity(g, prior_opts);
    Y(:,k) = solver.SolveForwardVec(sigma);

    if k <= Nsave_sigma
        Sigma_preview(:,k) = sigma(:);
    end

    if mod(k,100)==0 || k==Nprior
        fprintf('  sample %d / %d\n', k, Nprior);
    end
end

%% ---------------- Low-rank Gaussian prior in data space ----------------
% Empirical mean of electrode data.
mu_y = mean(Y, 2);

% Center the ensemble.
Yc = Y - mu_y;

% If Y = mu_y + U*a and a ~ N(0, diag(lambda)), then
% lambda are the empirical covariance eigenvalues.
[U,S,~] = svd(Yc ./ sqrt(Nprior-1), 'econ');
lambda = diag(S).^2;

% Keep only the requested number of dominant modes.
r_keep = min([r_keep, size(U,2), nnz(lambda > 0)]);
Ur = U(:,1:r_keep);
lambda_r = lambda(1:r_keep);

% Compute cumulative explained variance.
explained = cumsum(lambda) ./ sum(lambda);
fprintf('Kept rank r = %d. Explained variance = %.4f\n', r_keep, explained(r_keep));

% Save measurement-space prior.
save(out_file, ...
    'mu_y', 'Ur', 'lambda_r', 'lambda', 'explained', ...
    'Y', 'Sigma_preview', 'prior_opts', ...
    'mesh_file', 'mode', 'Nprior', 'r_keep');

fprintf('Saved prior to %s\n', out_file);

%% ---------------- Local helper ----------------
function sigma = local_random_conductivity(g, opts)
    % Use persistent variables so the expensive Matérn covariance and
    % Cholesky factor are built only once, not once per sample.
    persistent Lchol ng_cached opts_cached

    % Number of mesh nodes.
    ng = size(g,1);

    % Build Matérn covariance and Cholesky factor only on first call.
    if isempty(Lchol)
        fprintf('Building Matérn covariance and Cholesky factor...\n');

        % Extract nodal coordinates.
        x = g(:,1);
        y = g(:,2);

        % Pairwise Euclidean distances between all mesh nodes.
        D = sqrt((x - x').^2 + (y - y').^2);

        % Non-dimensional distance.
        r = D / opts.ell;

        % Matérn covariance kernel.
        if opts.nu == 0.5
            % Matérn 1/2, also called exponential covariance.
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
            error('Only opts.nu = 0.5, 1.5, or 2.5 are supported.');
        end

        % Add small diagonal jitter for numerical stability.
        K = K + opts.jitter * eye(ng);

        % Cholesky factor of covariance.
        % If z ~ N(0,I), then X = Lchol*z has covariance K.
        Lchol = chol(K, 'lower');

        ng_cached = ng;
        opts_cached = opts;

        fprintf('Done building Matérn prior.\n');
    end

    % Safety check in case a different mesh is accidentally used later.
    if ng ~= ng_cached
        error('Mesh size changed after Matérn prior was built.');
    end

    % Draw Gaussian log-conductivity field X ~ N(0,K).
    X = Lchol * randn(ng, 1);

    % Center this realization so log-conductivity fluctuates around zero.
    X = X - mean(X);

    % Convert Gaussian log-conductivity into positive conductivity.
    % X is Gaussian, while sigma is lognormal.
    sigma = opts.bg * exp(X);

    % Normalize each realization so the spatial average conductivity is bg.
    sigma = sigma / mean(sigma) * opts.bg;

    % Clip conductivity values to avoid extreme values.
    sigma = min(max(sigma, opts.sigma_min), opts.sigma_max);
end