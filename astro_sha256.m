function hash=astro_sha256(filename)
f=fopen(filename,'rb');assert(f>=0,'ASTRO:Provenance','Cannot read %s.',filename);
cleanup=onCleanup(@() fclose(f));bytes=fread(f,Inf,'*uint8');
md=java.security.MessageDigest.getInstance('SHA-256');md.update(bytes);
hash=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2)',1,[]));
end
