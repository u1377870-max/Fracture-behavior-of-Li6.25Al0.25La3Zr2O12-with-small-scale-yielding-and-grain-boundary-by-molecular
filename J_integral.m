clear; clc;

%% 1. Read LAMMPS dump data
fileID = fopen('31_averaged_body.lammpstrj','r');

formatSpec = '%f %f %f %f %f %f %f %f %f %f %f';
data = textscan(fileID,formatSpec);

fclose(fileID);

type = data{2};

x = data{3};
y = data{4};
z = data{5};

lz=max(z)-min(z);

stress_per_atomy = data{8};
displacement_per_atomy = data{6};

stress_per_atomz = data{9};
displacement_per_atomz = data{7};

stress_per_atomyz = data{10};

clear data;

fprintf('Dump file reading done!\n');

%% 2. Construct the y-z grid
grid_size = 5.0;

y_range = -3:grid_size:525;
z_range = -1:grid_size:1314;

% Matrix rows correspond to y
% Matrix columns correspond to z
[Z,Y] = meshgrid(z_range,y_range);

%% 3. Interpolate displacement and stress fields
Uy = griddata(y,z,displacement_per_atomy,Y,Z,'linear');
Uz = griddata(y,z,displacement_per_atomz,Y,Z,'linear');

Sy = griddata(y,z,stress_per_atomy,Y,Z,'linear');
Sz = griddata(y,z,stress_per_atomz,Y,Z,'linear');
Syz = griddata(y,z,stress_per_atomyz,Y,Z,'linear');

% Fill missing values
Uy = fillmissing(Uy,'nearest');
Uz = fillmissing(Uz,'nearest');

Sy = fillmissing(Sy,'nearest');
Sz = fillmissing(Sz,'nearest');
Syz = fillmissing(Syz,'nearest');

%% 4. Calculate displacement gradients
% Rows: y
% Columns: z
% First output: derivative along z (columns)
% Second output: derivative along y (rows)

[dUy_dz,dUy_dy] = gradient(Uy,grid_size,grid_size);
[dUz_dz,dUz_dy] = gradient(Uz,grid_size,grid_size);

%% 5. Calculate strain components
Eyy = dUy_dy;
Ezz = dUz_dz;

Eyz = 0.5*(dUy_dz+dUz_dy);

%% 6. Calculate strain energy density
% Tensorial shear strain convention:
% W = 1/2 * (Sy*Eyy + Sz*Ezz + 2*Syz*Eyz)

w = 0.5.*(Sy.*Eyy + Sz.*Ezz+ 2*Syz.*Eyz);

%% 7. Define rectangular contour
H = 10;
L=20;
n_points = 100;

% Top path
T_path_y = linspace(2,520,n_points);
T_path_z = ones(1,n_points)*(1200);

% Bottom path
B_path_y = linspace(2,520,n_points);
B_path_z = ones(1,n_points)*(lz/2);

% Replace lz_placeholder with your actual bottom-path coordinate.
% For example:
% B_path_z = ones(1,n_points)*(1315/2+H-5);

% Left path
L_path_y = ones(1,n_points)*(2);
L_path_z = linspace(min(B_path_z),max(T_path_z),n_points);

% Right path
R_path_y = ones(1,n_points)*520;
R_path_z = linspace(min(B_path_z),max(T_path_z),n_points);

%% 8. Interpolate fields along contour

% Top
w_T = interp2(Z,Y,w,T_path_z,T_path_y,'linear');

Sy_T = interp2(Z,Y,Sy,T_path_z,T_path_y,'linear');
Sz_T = interp2(Z,Y,Sz,T_path_z,T_path_y,'linear');
Syz_T = interp2(Z,Y,Syz,T_path_z,T_path_y,'linear');

dUy_dz_T = interp2(Z,Y,dUy_dz,T_path_z,T_path_y,'linear');
dUz_dz_T = interp2(Z,Y,dUz_dz,T_path_z,T_path_y,'linear');

% Bottom
w_B = interp2(Z,Y,w,B_path_z,B_path_y,'linear');

Sy_B = interp2(Z,Y,Sy,B_path_z,B_path_y,'linear');
Sz_B = interp2(Z,Y,Sz,B_path_z,B_path_y,'linear');
Syz_B = interp2(Z,Y,Syz,B_path_z,B_path_y,'linear');

dUy_dz_B = interp2(Z,Y,dUy_dz,B_path_z,B_path_y,'linear');
dUz_dz_B = interp2(Z,Y,dUz_dz,B_path_z,B_path_y,'linear');

% Left
w_L = interp2(Z,Y,w,L_path_z,L_path_y,'linear');

Sy_L = interp2(Z,Y,Sy,L_path_z,L_path_y,'linear');
Sz_L = interp2(Z,Y,Sz,L_path_z,L_path_y,'linear');
Syz_L = interp2(Z,Y,Syz,L_path_z,L_path_y,'linear');

dUy_dz_L = interp2(Z,Y,dUy_dz,L_path_z,L_path_y,'linear');
dUz_dz_L = interp2(Z,Y,dUz_dz,L_path_z,L_path_y,'linear');

% Right
w_R = interp2(Z,Y,w,R_path_z,R_path_y,'linear');

Sy_R = interp2(Z,Y,Sy,R_path_z,R_path_y,'linear');
Sz_R = interp2(Z,Y,Sz,R_path_z,R_path_y,'linear');
Syz_R = interp2(Z,Y,Syz,R_path_z,R_path_y,'linear');

dUy_dz_R = interp2(Z,Y,dUy_dz,R_path_z,R_path_y,'linear');
dUz_dz_R = interp2(Z,Y,dUz_dz,R_path_z,R_path_y,'linear');

%% 9. Define outward normal vectors
ny_T = 0; nz_T = 1;
ny_B = 0; nz_B = -1;

ny_L = -1; nz_L = 0;
ny_R = 1; nz_R = 0;

%% 10. Calculate traction vectors
% t = sigma * n

% Top
Ty_T = Syz_T*nz_T;
Tz_T = Sz_T*nz_T;

% Bottom
Ty_B = Syz_B*nz_B;
Tz_B = Sz_B*nz_B;

% Left
Ty_L = Sy_L*ny_L;
Tz_L = Syz_L*ny_L;

% Right
Ty_R = Sy_R*ny_R;
Tz_R = Syz_R*ny_R;

%% 11. Calculate J-integral integrands
Integrand_T = w_T*nz_T ...
- Ty_T.*dUy_dz_T - Tz_T.*dUz_dz_T;

Integrand_B = w_B*nz_B ...
- Ty_B.*dUy_dz_B - Tz_B.*dUz_dz_B;

Integrand_L = w_L*nz_L ...
- Ty_L.*dUy_dz_L - Tz_L.*dUz_dz_L;

Integrand_R = w_R*nz_R ...
- Ty_R.*dUy_dz_R - Tz_R.*dUz_dz_R;

%% 12. Calculate J-integral contributions
% T and B paths: integrate along y
J_T = trapz(T_path_y,Integrand_T);
J_B = trapz(B_path_y,Integrand_B);

% L and R paths: integrate along z
J_L = trapz(L_path_z,Integrand_L);
J_R = trapz(R_path_z,Integrand_R);

J = (J_T + J_B + J_L + J_R)/10; % Units need to notice  

%% 13. Evaluate L/R cancellation
J_LR = (J_L + J_R)/10; % Units need to notice 

cancellation_error = abs(J_L+J_R) / ...
max(abs(J_L)+abs(J_R),eps)*100;

fprintf('\n----- J-integral results -----\n');

fprintf('J_T = %.8e\n',J_T);
fprintf('J_B = %.8e\n',J_B);
fprintf('J_L = %.8e\n',J_L);
fprintf('J_R = %.8e\n',J_R);

fprintf('J_L + J_R = %.8e\n',J_LR);
fprintf('Cancellation error = %.4f %%\n',cancellation_error);

fprintf('Total J = %.8e\n',J);

%% 14. Compare displacement gradients along L and R
gradient_error_Uy = norm(dUy_dz_L-dUy_dz_R) / ...
max(norm(dUy_dz_L),eps)*100;

gradient_error_Uz = norm(dUz_dz_L-dUz_dz_R) / ...
max(norm(dUz_dz_L),eps)*100;

fprintf('\n----- L/R displacement gradient comparison -----\n');

fprintf('Uy gradient difference = %.4f %%\n',gradient_error_Uy);
fprintf('Uz gradient difference = %.4f %%\n',gradient_error_Uz);

%% 15. Plot strain distribution

figure('Color','w','Position',[100 100 1500 500]);

% Eyy
subplot(1,3,1);
imagesc(z_range,y_range,Eyy);
set(gca,'YDir','normal');
axis equal tight;
colorbar;
colormap jet;
xlabel('z (Å)');
ylabel('y (Å)');
title('E_{yy}');
set(gca,'FontSize',12);
clim([-0.3,0.3]);

% Ezz
subplot(1,3,2);
imagesc(z_range,y_range,Ezz);
set(gca,'YDir','normal');
axis equal tight;
colorbar;
colormap jet;
xlabel('z (Å)');
ylabel('y (Å)');
title('E_{zz}');
set(gca,'FontSize',12);

% Eyz
subplot(1,3,3);
imagesc(z_range,y_range,Eyz);
set(gca,'YDir','normal');
axis equal tight;
colorbar;
colormap jet;
xlabel('z (Å)');
ylabel('y (Å)');
title('E_{yz}');
set(gca,'FontSize',12);

sgtitle('Strain Distribution');



