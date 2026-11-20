distrib();
atomtype_=astro_validate_atom_distribution(atomtype_,natomW,natomL,compositionn);
[mx_init,my_init,mz_init]=astro_initial_spin_state(atomtype_,natomW,natomL,dwcalc);

if loadstartm
    restart=load(startmname,'mmxstart','mmystart','mmzstart','natomWcheck','natomLcheck');
    assert(all(isfield(restart,{'mmxstart','mmystart','mmzstart','natomWcheck','natomLcheck'})) && ...
        isequal(restart.natomWcheck,natomW) && isequal(restart.natomLcheck,natomL), ...
        'ASTRO:InvalidInputFile','Restart variables or dimensions are invalid.');
    astro_validate_initial_state(cat(3,restart.mmxstart,restart.mmystart,restart.mmzstart),natomW,natomL);
    mx_init=restart.mmxstart;my_init=restart.mmystart;mz_init=restart.mmzstart;
    clear restart
end
