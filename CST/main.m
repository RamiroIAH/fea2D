% 2D Cantilever plate dimensions
l = 100;
h = 70;
nx = 100;
ny = 100;
t = 16;
E = 210E9; 
nu = 0.3;
forcex = 10000;
forcey = 10000;

[n,e] = tri_mesh_2D(l,h,nx,ny);
plot_mesh(n,e)
      

[Uarr,ep,sigma] = sol_FEM(l,h,nx,ny,t,E,nu,forcex,forcey);




