
%% Great code for initialization of velocity field for tutorial grid_velocity_field.cpp

% But it works only with degree 3 and regualrity 2 of the BSplines
% (constraint given by the function spline)

clear;
close all;


%% properties of the grid
hy = 0.025;
hx = 0.025;
nx = 2/hx;
ny = 2/hy;
% Not to change degrees and regularity
px=3;
py=3;
rx=2;
ry=2;

in.grid_properties = struct ('hx', hx, 'hy', hy, 'nx', nx, 'ny', ny,'rx',rx,'ry',ry,'px',px,'py',py);
num_global_nodes = ((nx - 1) * (px - rx) + (px + 1))*((ny - 1) * (py - ry) + (py + 1));

%% compute arrays to be used to define fields on the grid

x = 0 : hx : nx*hx; %% as we want to compute the velocity field
y = 0 : hy : ny*hy; %% as a function of the coordinates, we need
%%                  %% to compute the coordinates here, they need
%%                  %% not be saved in the JSON file though.




fy = @(x) 1e-3*(2*pi*(x-1));

z1= fy(x);
pp=spline(x,z1);% interpolates fy with a cubic spline
sconds=3*ones(size(pp.breaks,2)-2,1);% uguale al numero di interior breakpts, è il numero di condizioni di regolarità in ogni nodo.
sp_y=fn2fm(pp,'B-',sconds);

% We should multiply the coeffs of Bsplines in x with the ones in y, but since the function is constant in y they are 
% alwais 1 (because of partition of unity),so we need only the coeffs in x.


fx= @(y) 1e-3*(2*pi*(1-y));
z2=fx(y);
pp=spline(y,z2);% interpolates fx with a cubic spline 
% NB Usa not-a-knot convenction ovvero per fissare i 2 gdl in più fissa
% anche la derivata 3 nel 2o e penultimo breakpt, così facendo ottiene che
% due splines appartengano ad uno stesso polinomio che unifica quindi due
% intervalli rendendo un gdl solo formale, non effettivo
sconds=3*ones(size(pp.breaks,2)-2,1);
sp_x=fn2fm(pp,'B-',sconds);


sp_x2=spapi([y(1) y(1) y(1) y(1) y(1) y y(end) y(end) y(end) y(end) y(end)],[y(1) (y(1)+y(2))/2 y(2) (y(2)+y(3))/2 y(3:end-2) (y(end-2)+y(end-1))/2 y(end-1) (y(end-1)+y(end))/2 y(end)],[z2(1) (z2(1)+z2(2))/2 z2(2) (z2(2)+z2(3))/2 z2(3:end-2) (z2(end-2)+z2(end-1))/2 z2(end-1) (z2(end-1)+z2(end))/2 z2(end)]);
% così viene interpolazione di grado 5 (ordine 6) solo che così devo
% aggiungere 4 condizioni in più di quelle date dall'interpolazione per
% fissare i coeff in più rispetto al numero di dati da interpolare.
%Ho scelto di mettere a 0 le derivate nel primo e ultimo punto della spline (NB non BSpline)
% ma potrebbero esserci condizioni migliori



fnplt(sp_x);
hold on;
fnplt(sp_x2);
legend('modo1','modo2')
% figure;
%plot(y,fx(y),'-o');
% hold on;
% yyy=0:0.2:2;
% plot(yyy,spline(y,fx(y),yyy),'-o');

% NB If the function were not separable in x and y the global coeffs would not have been the multiplication of the mono-dimensional coeffs
[vy,vx]=meshgrid(sp_y.coefs,sp_x.coefs);
vy=vy(:);
vx=vx(:);

%[x, y] = meshgrid (x, y); %% the ordering in quadgrid is explicitely
%%                        %% intended to be compatible to that in
%%                        %% Matlab/Octave

%tmp = 1e-3*(2*pi*(1-y));
%vx=tmp(:); %% grid arrays must be flattened
%tmp = 1e-3*(2*pi*(x-1));
%vy=tmp(:);

in.grid_vars = struct ('vx', vx, 'vy', vy);% 'rho', zeros(num_global_nodes, 1));

%% generate particles and assign position and properties

in.num_particles = 2.e5;
in.x             = randn(in.num_particles, 1) * .2/6 + 1.5;
in.y             = randn(in.num_particles, 1) * .2/6 + 1.5;
tmp  = [0:numel(in.x)-1];
in.iprops.label  = tmp(:);

in.dprops = struct ('VX', zeros(in.num_particles, 1), 'VY', zeros(in.num_particles, 1));
% 'M',  2*pi*(.2/6)^2*ones(in.num_particles, 1)/in.num_particles,

%% grid and particles are read separately but can be stored in the same file
str = jsonencode (in);
fid = fopen ('velocity.json', 'w');
fwrite (fid, str, 'char');
fclose (fid);


