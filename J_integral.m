clear;clc
fileID=fopen('80body.lammpstrj','r');
formatSpec='%f %f %f %f %f %f %f %f %f %f %f';
data=textscan(fileID,formatSpec);
fclose(fileID);
type=data{2};
x=data{3};
y=data{4};
z=data{5};
lx=max(x)-min(x); 
ly=max(y)-min(y) 
lz=max(z)-min(z);
u=lx/2;
v=ly/2
A=lz/2
B=max(z)
w_top=390;
w_bottom=265;
stress_per_atomy=data{8};
displacement_per_atomy=data{6};
stress_per_atomz=data{9};
displacement_per_atomz=data{7};
stress_per_atomyz=data{10};
stress_average=zeros(size(stress_per_atomz));
clear data;
fprintf('dump file reading done!\n');
stress_average = zeros(size(x));
r_cutoff=30;
Num_atom=1501260;
dr=zeros(size(x));

grid_size=5.0;
y_range=0:grid_size:520;
z_range=20:grid_size:1290;
[Y,Z]=meshgrid(y_range,z_range);

Uy=griddata(y,z,displacement_per_atomy,Y,Z,'linear');
Uz=griddata(y,z,displacement_per_atomz,Y,Z,'linear');
Sy=griddata(y,z,stress_per_atomy,Y,Z,'linear');
Sz=griddata(y,z,stress_per_atomz,Y,Z,'linear');
Syz=griddata(y,z,stress_per_atomyz,Y,Z,'linear');
Uy=fillmissing(Uy,'nearest');
Uz=fillmissing(Uz,'nearest');
Sy=fillmissing(Sy,'nearest');
Sz=fillmissing(Sz,'nearest');
Syz=fillmissing(Syz,'nearest');
[dUy_dz,dUy_dy]=gradient(Uy,grid_size,grid_size);
[dUz_dz,dUz_dy]=gradient(Uz,grid_size,grid_size);

Eyy=dUy_dy;
Ezz=dUz_dz;
Eyz=0.5*(dUy_dz+dUz_dy);

w=0.5.*(Sy.*Eyy+Sz.*Ezz+Syz.*Eyz);

L=20;
H=10;
n_points=100;
T_path_y=linspace(0,520,n_points);
T_path_z=ones(1,n_points)*(1200+H);

B_path_y=linspace(0,520,n_points);
B_path_z=ones(1,n_points)*(lz/2+H);

w_T = interp2(Y,Z,w,T_path_y,T_path_z,'linear');
w_B = interp2(Y,Z,w,B_path_y,B_path_z,'linear');

Sy_T=interp2(Y,Z,Sy,T_path_y,T_path_z,'linear');
Sz_T=interp2(Y,Z,Sz,T_path_y,T_path_z,'linear');
Syz_T=interp2(Y,Z,Syz,T_path_y,T_path_z,'linear');
Eyy_T=interp2(Y,Z,Eyy,T_path_y,T_path_z,'linear');
Ezz_T=interp2(Y,Z,Ezz,T_path_y,T_path_z,'linear');
Eyz_T=interp2(Y,Z,Eyz,T_path_y,T_path_z,'linear');

dUy_dy_T = interp2(Y,Z,dUy_dy,T_path_y,T_path_z,'linear');
dUz_dy_T = interp2(Y,Z,dUz_dy,T_path_y,T_path_z,'linear');

Sy_B=interp2(Y,Z,Sy,B_path_y,B_path_z,'linear');
Sz_B=interp2(Y,Z,Sz,B_path_y,B_path_z,'linear');
Syz_B=interp2(Y,Z,Syz,B_path_y,B_path_z,'linear');
Eyy_B=interp2(Y,Z,Eyy,B_path_y,B_path_z,'linear');
Ezz_B=interp2(Y,Z,Ezz,B_path_y,B_path_z,'linear');
Eyz_B=interp2(Y,Z,Eyz,B_path_y,B_path_z,'linear');

dUy_dy_B = interp2(Y,Z,dUy_dy,B_path_y,B_path_z,'linear');
dUz_dy_B = interp2(Y,Z,dUz_dy,B_path_y,B_path_z,'linear');

ny_T=0;
nz_T=1;

ny_B=0;
nz_B=-1;

Ty_T = Syz_T*nz_T;
Tz_T = Sz_T*nz_T;

Ty_B = Syz_B*nz_B;
Tz_B = Sz_B*nz_B;


Integrand_T=w_T*ny_T-Ty_T.*dUy_dy_T-Tz_T.*dUz_dy_T;
Integrand_B=w_B*ny_B-Ty_B.*dUy_dy_B-Tz_B.*dUz_dy_B;

J_T=trapz(T_path_y, Integrand_T);
J_B=trapz(B_path_y, Integrand_B);

J=J_T+J_B




