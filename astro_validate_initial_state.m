function astro_validate_initial_state(spins,W,L)
% Validate explicit/restart spins without changing or renormalizing them.
assert(isa(spins,'double') && ~issparse(spins) && isreal(spins) && isequal(size(spins),[W L 3]) && ...
    all(isfinite(spins),'all'),'ASTRO:InvalidInitialState','Initial spins must be finite real W-by-L-by-3 doubles.');
norms=sqrt(sum(spins.^2,3));
assert(max(abs(norms-1),[],'all')<=1e-12,'ASTRO:InvalidInitialState','Initial spins must have unit norm.');
end
