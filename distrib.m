%% distribute atoms
%1 RE,0 TM
tmp=randperm(natom,round(natom*compositionn));
atomtype_=10*ones(natomW,natomL);
for ctL=1:natomL
    for ctW=1:natomW
        atomtype_(ctW,ctL)=ismember(ctW+(ctL-1)*natomW,tmp);
    end
end
clear tmp ctW ctL ctz
if ~exist('distribution_file','var'),distribution_file='atomtypee.mat';end
if load_fixed_atom_distrib
    distribution_input=load(distribution_file,'atomtype_');
    assert(isfield(distribution_input,'atomtype_'),'ASTRO:InvalidInputFile','Missing atomtype_ input.');
    atomtype_=astro_validate_atom_distribution(distribution_input.atomtype_,natomW,natomL,compositionn);
    clear distribution_input
elseif save_fixed_atom_distrib
    destination=astro_output_path(distribution_file,{});
    astro_save_payload(struct('atomtype_',atomtype_),destination,{});
    error('ASTRO:DistributionSaved','Distribution saved; enable loading and disable saving before rerunning.');
end