clear
nx=2;
ny=2048;
nz=257;

fid = fopen('u_00000000.dat');
u = fread(fid, nx*ny*nz, 'double');
fclose(fid);
u=reshape(u,[nx nz ny]);

fid = fopen('v_00020000.dat');
v = fread(fid, nx*ny*nz, 'double');
fclose(fid);
v=reshape(v,[nx nz ny]);

fid = fopen('w_00020000.dat');
w = fread(fid, nx*ny*nz, 'double');
fclose(fid);
w=reshape(w,[nx nz ny]);



