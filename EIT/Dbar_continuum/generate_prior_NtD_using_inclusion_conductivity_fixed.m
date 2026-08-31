%% generate_prior_NtD_using_inclusion_conductivity.m
% -------------------------------------------------------------------------
% Drop this file in the Dbar_continuum folder and run it from there.
%
% Purpose:
%   Construct an empirical Gaussian prior for vectorized DBAR NtoD matrices
%   by pushforwarding bounded, uniformly elliptic inclusion-type
%   conductivities through the FEM forward map.
%
% The prior samples are split into three user-controlled families:
%   N_incl_one : one random circular inclusion
%   N_incl_two : two random circular inclusions
%   N_h_l      : random heart/lung-like elliptical inclusion phantoms
%
% All inclusions are kept away from the boundary and rejected if overlapping
% or too close to one another. The final Gaussian prior is still placed on
% the vectorized NtoD matrices, not on conductivity space.
% -------------------------------------------------------------------------

clear; clc; close all;
rng(1);

%% User parameters
N_incl_one = 50;
N_incl_two = 50;
N_h_l      = 50;
Nsamples_prior = N_incl_one + N_incl_two + N_h_l;

Ntrig       = 16;       % Same Fourier truncation convention as DBAR code
pca_energy  = 0.999;    % Retain enough modes to explain this fraction
max_rank    = 100;      % Hard cap on PCA rank
print_every = 50;

% Mesh control for prior generation.
force_remesh_prior = true;
Nrefine_prior_mesh = 2;

% DBAR continuum assumes sigma=1 near boundary. Keep every inclusion inside
% this radius; outside remains exactly background_value.
background_value      = 1.0;
max_object_extent     = 0.80;  % object bounding disks must lie inside this radius
min_gap_between_objs  = 0.06;  % extra separation between object bounding disks
max_placement_attempts = 5000;

% Circular inclusion family parameters.
inclusion_values = [1.5, 2.5];
circle_radius_range = [0.10, 0.26];

% Heart/lung-like family parameters. These are ellipses, also randomly
% placed. Lung values are set below one by default; edit if you want all
% anomalies to be more conductive than background.
heart_values = [1.5, 2.0, 2.5];
lung_values  = [0.5, 0.7, 0.85];
heart_axis_a_range = [0.12, 0.22];
heart_axis_b_range = [0.12, 0.24];
lung_axis_a_range  = [0.16, 0.30];
lung_axis_b_range  = [0.08, 0.18];

% Save also raw NtoD samples and conductivity phantom metadata?
save_raw_Y = true;
save_sample_metadata = true;

%% Prepare folders and helper coefficient file
if ~exist('data','dir')
    mkdir('data');
end
local_write_prior_conductivity_helper();

%% Create or load mesh
if force_remesh_prior || ~exist(fullfile('data','mesh.mat'),'file')
    fprintf('Creating DBAR FEM mesh with Nrefine=%d for prior construction...\n',Nrefine_prior_mesh);
    local_create_dbar_disc_mesh(Nrefine_prior_mesh);
else
    fprintf('Using existing data/mesh.mat.\n');
end

load data/mesh p e t
Ntri = size(t,2);
fprintf('FEM triangles in current prior mesh: %d\n',Ntri);

%% Pushforward samples to NtoD matrices
Nvec = [[-Ntrig:-1],[1:Ntrig]];
ndata_complex = (2*Ntrig)^2;
ndata_real    = 2*ndata_complex;
Y = zeros(ndata_real,Nsamples_prior);

sample_family = cell(1,Nsamples_prior);
sample_shapes = cell(1,Nsamples_prior);

fprintf('\nConstructing inclusion-induced NtoD prior samples...\n');
for jj = 1:Nsamples_prior
    if jj <= N_incl_one
        family = 'one_circular_inclusion';
        shapes = local_draw_random_circles(1,inclusion_values,circle_radius_range, ...
            max_object_extent,min_gap_between_objs,max_placement_attempts);
    elseif jj <= N_incl_one + N_incl_two
        family = 'two_circular_inclusions';
        shapes = local_draw_random_circles(2,inclusion_values,circle_radius_range, ...
            max_object_extent,min_gap_between_objs,max_placement_attempts);
    else
        family = 'heart_lung_ellipses';
        shapes = local_draw_random_heart_lung(heart_values,lung_values, ...
            heart_axis_a_range,heart_axis_b_range,lung_axis_a_range,lung_axis_b_range, ...
            max_object_extent,min_gap_between_objs,max_placement_attempts);
    end

    NtoD = local_compute_NtD_from_inclusion_shapes(p,e,t,shapes,background_value,Ntrig,Nvec);

    y = [real(NtoD(:)); imag(NtoD(:))];
    Y(:,jj) = y;
    sample_family{jj} = family;
    sample_shapes{jj} = shapes;

    if mod(jj,print_every) == 0 || jj == 1 || jj == Nsamples_prior
        fprintf('Prior sample %d / %d complete (%s).\n',jj,Nsamples_prior,family);
    end
end

%% Empirical mean and low-rank PCA prior
muY = mean(Y,2);
Yc  = Y - muY;

%% Diagnostic plot: sample-to-sample covariance/Gram matrix
% Columns of Y are vectorized NtoD samples. This gives a  Nsamples x Nsamples
% covariance-like Gram matrix between centered sample vectors.
sample_cov = (Yc.' * Yc) / (size(Yc,1)-1);

figure;
imagesc(sample_cov);
axis image;
colorbar;
title(sprintf('Sample-to-sample covariance of %d NtoD draws', Nsamples_prior));
xlabel('NtoD sample index');
ylabel('NtoD sample index');
saveas(gcf, fullfile('data','diagnostic_NtD_sample_covariance.png'));

[U,S,~] = svd(Yc,'econ');
eigsY = diag(S).^2/(Nsamples_prior-1);

cum_energy = cumsum(eigsY)/sum(eigsY);
rank_energy = find(cum_energy >= pca_energy,1,'first');
if isempty(rank_energy)
    rank_energy = numel(eigsY);
end
r = min([rank_energy,max_rank,numel(eigsY)]);

prior = struct();
prior.description = 'Empirical Gaussian prior for vectorized DBAR NtoD matrices induced by bounded random inclusion conductivities.';
prior.conductivity_measure = 'Pushforward of random inclusion-type conductivities through sigma -> NtoD.';
prior.vectorization = 'y = [real(NtoD(:)); imag(NtoD(:))]';
prior.Nsamples_prior = Nsamples_prior;
prior.N_incl_one = N_incl_one;
prior.N_incl_two = N_incl_two;
prior.N_h_l = N_h_l;
prior.Ntrig = Ntrig;
prior.Nvec = Nvec;
prior.Nmatrix = 2*Ntrig;
prior.muY = muY;
prior.U = U(:,1:r);
prior.lambda = eigsY(1:r);
prior.rank = r;
prior.all_eigs = eigsY;
prior.pca_energy_requested = pca_energy;
prior.pca_energy_retained = sum(eigsY(1:r))/sum(eigsY);
prior.diagnostics.sample_covariance = sample_cov;
prior.params.Nrefine_prior_mesh = Nrefine_prior_mesh;
prior.params.background_value = background_value;
prior.params.max_object_extent = max_object_extent;
prior.params.min_gap_between_objs = min_gap_between_objs;
prior.params.inclusion_values = inclusion_values;
prior.params.circle_radius_range = circle_radius_range;
prior.params.heart_values = heart_values;
prior.params.lung_values = lung_values;
prior.params.heart_axis_a_range = heart_axis_a_range;
prior.params.heart_axis_b_range = heart_axis_b_range;
prior.params.lung_axis_a_range = lung_axis_a_range;
prior.params.lung_axis_b_range = lung_axis_b_range;

if save_raw_Y
    prior.Y = Y;
end
if save_sample_metadata
    prior.sample_family = sample_family;
    prior.sample_shapes = sample_shapes;
end

save data/prior_NtD_inclusion_conductivity prior -v7.3
fprintf('\nSaved prior to data/prior_NtD_inclusion_conductivity.mat\n');
fprintf('Retained PCA rank: %d\n',prior.rank);
fprintf('Retained PCA energy: %.6f\n',prior.pca_energy_retained);

%% ------------------------------------------------------------------------
function NtoD = local_compute_NtD_from_inclusion_shapes(p,e,t,shapes,background_value,Ntrig,Nvec)
% Uses the original DBAR forward calculation, except the PDE coefficient is
% supplied by the helper function FEMconductivity_prior_sample.m.

global DBAR_PRIOR_SHAPES DBAR_PRIOR_BACKGROUND
DBAR_PRIOR_SHAPES = shapes;
DBAR_PRIOR_BACKGROUND = background_value;

NtoD = zeros(length(Nvec));
for nnn = 1:length(Nvec)
    n = Nvec(nnn); %#ok<NASGU>
    save data/BoundaryDataN n

    % Assemble and solve the pure Neumann problem with an explicit gauge fix.
    % Without this, the FEM stiffness matrix has the constant-vector nullspace
    % and MATLAB reports: "Matrix is close to singular or badly scaled."
    [K,~,F] = assema(p,t,'FEMconductivity_prior_sample',0,0);
    [Q,G,~,~] = assemb('BoundaryData',p,e);

    A = K + Q;
    b = F + G;

    % Ground one node to remove the additive constant ambiguity.
    refnode = 1;
    A(refnode,:) = 0;
    A(:,refnode) = 0;
    A(refnode,refnode) = 1;
    b(refnode) = 0;

    u = A\b;

    Nfii = size(e,2);
    fii  = zeros(Nfii,1);
    u_tr = zeros(Nfii,1);
    for iii = 1:Nfii
        fii(iii) = pi + (e(5,iii)-1)*pi/2 + e(3,iii)*pi/2;
        u_tr(iii) = u(e(1,iii));
    end

    [fii,ind] = sort(fii);
    u_tr = u_tr(ind);

    % The NtD voltage trace is defined modulo constants.  Project it to the
    % mean-free representative before computing Fourier coefficients.
    u_tr = u_tr - mean(u_tr);

    Dfii = fii(2)-fii(1);

    for jjj = 1:length(Nvec)
        NtoD(jjj,nnn) = 1/sqrt(2*pi)*Dfii*exp(1i*Nvec(jjj)*fii)'*u_tr;
    end
end
end

%% ------------------------------------------------------------------------
function shapes = local_draw_random_circles(nobj,values,radius_range,max_extent,min_gap,max_attempts)
shapes = struct('kind',{},'center',{},'axes',{},'angle',{},'value',{},'label',{});
for kk = 1:nobj
    placed = false;
    for attempt = 1:max_attempts %#ok<NASGU>
        rad = local_rand_uniform(radius_range);
        center = local_random_center_inside(max_extent-rad);
        value = values(randi(numel(values)));
        candidate = local_make_shape('circle',center,[rad rad],0,value,sprintf('circle_%d',kk));
        if local_accept_shape(candidate,shapes,max_extent,min_gap)
            shapes(end+1) = candidate; %#ok<AGROW>
            placed = true;
            break;
        end
    end
    if ~placed
        error('Could not place circular inclusion %d without overlap. Try smaller radii, larger max_object_extent, or smaller min_gap_between_objs.',kk);
    end
end
end

%% ------------------------------------------------------------------------
function shapes = local_draw_random_heart_lung(heart_values,lung_values,heart_ar,heart_br,lung_ar,lung_br,max_extent,min_gap,max_attempts)
% Draws three non-overlapping ellipses: left lung, right lung, heart.
% The nominal centers bias the phantom toward a torso-like layout, then a
% random shift/scale/rotation is applied by the rejection sampler.
nominal = struct([]);
nominal(1).label = 'left_lung';  nominal(1).center = [-0.45,-0.05]; nominal(1).axes = [local_rand_uniform(lung_ar),  local_rand_uniform(lung_br)];  nominal(1).angle =  pi/10; nominal(1).value = lung_values(randi(numel(lung_values)));
nominal(2).label = 'right_lung'; nominal(2).center = [ 0.45,-0.05]; nominal(2).axes = [local_rand_uniform(lung_ar),  local_rand_uniform(lung_br)];  nominal(2).angle = -pi/10; nominal(2).value = lung_values(randi(numel(lung_values)));
nominal(3).label = 'heart';      nominal(3).center = [ 0.00, 0.42]; nominal(3).axes = [local_rand_uniform(heart_ar), local_rand_uniform(heart_br)]; nominal(3).angle =  randn*0.20; nominal(3).value = heart_values(randi(numel(heart_values)));

for attempt = 1:max_attempts
    shapes = struct('kind',{},'center',{},'axes',{},'angle',{},'value',{},'label',{});
    global_shift = [local_rand_uniform([-0.12,0.12]), local_rand_uniform([-0.12,0.12])];
    global_rot = local_rand_uniform([-pi/10,pi/10]);
    R = [cos(global_rot), -sin(global_rot); sin(global_rot), cos(global_rot)];
    scale = local_rand_uniform([0.85,1.15]);

    ok = true;
    for kk = 1:numel(nominal)
        c = (R*(scale*nominal(kk).center(:))).' + global_shift;
        ax = scale*nominal(kk).axes;
        ang = nominal(kk).angle + global_rot + local_rand_uniform([-0.12,0.12]);
        cand = local_make_shape('ellipse',c,ax,ang,nominal(kk).value,nominal(kk).label);
        if ~local_accept_shape(cand,shapes,max_extent,min_gap)
            ok = false;
            break;
        end
        shapes(end+1) = cand; %#ok<AGROW>
    end
    if ok
        return;
    end
end
error('Could not place heart/lung phantom without overlap. Try smaller axes, larger max_object_extent, or smaller min_gap_between_objs.');
end

%% ------------------------------------------------------------------------
function shape = local_make_shape(kind,center,axes,angle,value,label)
shape.kind = kind;
shape.center = center(:).';
shape.axes = axes(:).';
shape.angle = angle;
shape.value = value;
shape.label = label;
end

%% ------------------------------------------------------------------------
function ok = local_accept_shape(candidate,shapes,max_extent,min_gap)
% Conservative non-overlap test using each ellipse/circle bounding radius.
rc = max(candidate.axes);
ok = (norm(candidate.center) + rc <= max_extent);
if ~ok
    return;
end
for kk = 1:numel(shapes)
    rk = max(shapes(kk).axes);
    if norm(candidate.center - shapes(kk).center) < rc + rk + min_gap
        ok = false;
        return;
    end
end
end

%% ------------------------------------------------------------------------
function center = local_random_center_inside(radius)
if radius <= 0
    error('Object radius exceeds max_object_extent.');
end
rho = radius*sqrt(rand);
theta = 2*pi*rand;
center = [rho*cos(theta), rho*sin(theta)];
end

%% ------------------------------------------------------------------------
function val = local_rand_uniform(range2)
val = range2(1) + (range2(2)-range2(1))*rand;
end

%% ------------------------------------------------------------------------
function local_write_prior_conductivity_helper()
% Writes the helper coefficient function used by assempde. This helper
% evaluates the current global list of circles/ellipses at triangle centers.

fname = 'FEMconductivity_prior_sample.m';
fid = fopen(fname,'w');
if fid < 0
    error('Could not create %s',fname);
end
fprintf(fid,'%s\n', ...
'function cond = FEMconductivity_prior_sample(p,t,u,time)', ...
'% Auto-generated helper for generate_prior_NtD_using_inclusion_conductivity.m', ...
'% Returns piecewise constant inclusion conductivity at triangle centers.', ...
'global DBAR_PRIOR_SHAPES DBAR_PRIOR_BACKGROUND', ...
'xvec = p(1,:); yvec = p(2,:);', ...
'trix = mean(xvec(t(1:3,:)));', ...
'triy = mean(yvec(t(1:3,:)));', ...
'cond = DBAR_PRIOR_BACKGROUND*ones(size(trix));', ...
'for kk = 1:numel(DBAR_PRIOR_SHAPES)', ...
'    s = DBAR_PRIOR_SHAPES(kk);', ...
'    x = trix - s.center(1);', ...
'    y = triy - s.center(2);', ...
'    ca = cos(s.angle); sa = sin(s.angle);', ...
'    xr =  ca*x + sa*y;', ...
'    yr = -sa*x + ca*y;', ...
'    inside = (xr./s.axes(1)).^2 + (yr./s.axes(2)).^2 <= 1;', ...
'    cond(inside) = s.value;', ...
'end', ...
'cond = cond(:).'';', ...
'end');
fclose(fid);
end

%% ------------------------------------------------------------------------
function local_create_dbar_disc_mesh(Nrefine)
% Same geometry logic as DbarEIT02_mesh_comp.m, but with configurable Nrefine.

dgm = [...
    [ 1, 1, 1, 1];...
    [-1, 0, 1, 0];...
    [ 0, 1, 0,-1];...
    [ 0,-1, 0, 1];...
    [-1, 0, 1,-1];...
    [ 1, 1, 1, 1];...
    [ 0, 0, 0, 0];...
    [ 0, 0, 0, 0];...
    [ 0, 0, 0, 0];...
    [ 1, 1, 1, 1];...
    [ 0, 0, 0, 0];...
    [ 0, 0, 0, 0];...
    ];

% Correct DGM row 5 exactly as in the original DBAR file.
dgm(5,:) = [-1,0,1,0];

[p,e,t] = initmesh(dgm);
for rrr = 1:Nrefine
    [p,e,t] = refinemesh(dgm,p,e,t);
    p = jigglemesh(p,e,t);
end

ecenters = (p(:,e(1,:)) + p(:,e(2,:)))/2;
bfii = angle(ecenters(1,:)+1i*ecenters(2,:));

btri_ind = zeros(size(bfii));
for ttt = 1:size(t,2)
    xtmp = [];
    if (p(1,t(1,ttt))^2+p(2,t(1,ttt))^2 > 1-1e-10)
        xtmp = [xtmp, p(:,t(1,ttt))]; %#ok<AGROW>
    end
    if (p(1,t(2,ttt))^2+p(2,t(2,ttt))^2 > 1-1e-10)
        xtmp = [xtmp, p(:,t(2,ttt))]; %#ok<AGROW>
    end
    if (p(1,t(3,ttt))^2+p(2,t(3,ttt))^2 > 1-1e-10)
        xtmp = [xtmp, p(:,t(3,ttt))]; %#ok<AGROW>
    end
    if size(xtmp,2)>1
        tmp_center = (xtmp(1,1)+xtmp(1,2))/2 + 1i*(xtmp(2,1)+xtmp(2,2))/2;
        tmp_angle = angle(tmp_center);
        e_ind = find(abs(bfii-tmp_angle)<1e-8);
        btri_ind(e_ind) = ttt;
    end
end

elengths = zeros(size(bfii));
for iii = 1:length(bfii)
    elengths(iii) = norm(p(:,e(1,iii))-p(:,e(2,iii)));
end

save data/mesh p e t bfii ecenters btri_ind elengths dgm
end
