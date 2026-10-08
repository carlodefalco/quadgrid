
hx = 0.025;
hy = 0.025;
nx = 2/hx;
ny = 2/hy;

in.grid_properties = struct ('hx', hx, 'hy', hy, 'nx', nx, 'ny', ny);
num_global_nodes = (in.grid_properties.nx+1)*(in.grid_properties.ny+1);

in.grid_vars = struct ( 'Mn', zeros(num_global_nodes, 1));

%% generate particles and assign position and properties

in.num_particles = 2.e5;
in.x             = randn(in.num_particles, 1) * .2/6 + 1.5;
in.y             = randn(in.num_particles, 1) * .2/6 + 1.5;

tmp = [0:numel(in.x)-1];
in.iprops.label =tmp(:);


masses=randn(in.num_particles, 1)*0.2+1;
masses(masses<0)=0.5;
in.dprops = struct ('mp', masses );


%% grid and particles are read separately but can be stored in the same file
str = jsonencode (in);
fid = fopen ('mass.json', 'w');
fwrite (fid, str, 'char');
fclose (fid);
