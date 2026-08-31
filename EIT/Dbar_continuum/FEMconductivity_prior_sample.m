function cond = FEMconductivity_prior_sample(p,t,u,time)
% Auto-generated helper for inclusion conductivity diagnostics.
global DBAR_PRIOR_SHAPES DBAR_PRIOR_BACKGROUND
xvec = p(1,:); yvec = p(2,:);
trix = mean(xvec(t(1:3,:)));
triy = mean(yvec(t(1:3,:)));
cond = DBAR_PRIOR_BACKGROUND*ones(size(trix));
for kk = 1:numel(DBAR_PRIOR_SHAPES)
    s = DBAR_PRIOR_SHAPES(kk);
    x = trix - s.center(1);
    y = triy - s.center(2);
    ca = cos(s.angle); sa = sin(s.angle);
    xr =  ca*x + sa*y;
    yr = -sa*x + ca*y;
    inside = (xr./s.axes(1)).^2 + (yr./s.axes(2)).^2 <= 1;
    cond(inside) = s.value;
end
cond = cond(:).';
end
