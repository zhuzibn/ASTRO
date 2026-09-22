deterministic_fields=astro_evaluate_field_terms(mmxtmp,mmytmp,mmztmp,...
    AsimnextL,AsimpreviousL,AsimnextW,AsimpreviousW,muigpu,Ksim,Dsim,Hext,bc);
if thermalenable
    %equation (15) in Atomistic spin model simulations of magnetic nanomaterials
    %calculate once for one time step
    Hthermal1=sqrt(2*kb*T*alp./(muigpu.*gamatom.*tstep));%[T]
    Hthermalx=normrnd(0,Hthermal1);
    Hthermaly=normrnd(0,Hthermal1);
    Hthermalz=normrnd(0,Hthermal1);
else
    Hthermalx=zeros(natomW,natomL,'gpuArray');
    Hthermaly=zeros(natomW,natomL,'gpuArray');
    Hthermalz=zeros(natomW,natomL,'gpuArray');
end
dipole_calc();
hhx=deterministic_fields.total.x+hdipolex_+Hthermalx;
hhy=deterministic_fields.total.y+hdipoley_+Hthermaly;
hhz=deterministic_fields.total.z+hdipolez_+Hthermalz;
