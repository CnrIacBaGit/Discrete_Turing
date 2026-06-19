% The Gierer-Meinhardt model
% f(u,v) = a+u^2/v-c*u
% g(u,v) = u^2-b*v
% Solve PDE system with diffusion
% IE-EVSE scheme (vector)
clear all
close all
clc

load('gm_ic.mat')

tic;
% Set parameters
Du = 1;
Dv = 50;
a = 1;
b = 2;
c = 4;
ue = (a+b)/c;
ve = (a+b)^2/(b*c^2);
gamma = 10;
% Reaction terms
f = @(u,v) gamma.*(a+(u.^2)./v-c.*u);
g = @(u,v) gamma.*(u.^2-b.*v);
% Spatial domain
Lx = 10;
Ly = 10;
nx = 100;
ny = nx;
hx = Lx/(nx-1);
hy = Ly/(ny-1);
% Spatial grid
x = linspace(0,Lx,nx);
y = linspace(0,Ly,ny);
[xx,yy] = meshgrid(x,y);
% Time domain
t0 = 0;
ht = 1e-3;
nt = 1e+7; % maximum number of time steps

% Spatial semi-discretization
n = nx*ny;
I = speye(nx);
T = ECDF(nx, hx);
A = kron(I, T) + kron(T, I);

% Set initial conditions
u = U0(:);
v = V0(:);

mean_u     = zeros(1,nt);
errore_sol = zeros(1,nt);
mean_u(1) = mean(u);

saveEvery = 100;
nsave = floor((nt-1)/saveEvery) + 1;
u_sol = zeros(n,nsave);
v_sol = zeros(n,nsave);

u_sol(:,1) = u;
v_sol(:,1) = v;

In = speye(n);
Mu = In-Du*ht*A;
Mv = In-Dv*ht*A;
err = 1;
tol = 1e-10;
k = 1;
isave = 1;
while err > tol
    k = k+1;
    uold = u;
    u1 = u + ht*gamma*(a + u.^2./v - c.*u);
    v1 = v + ht*gamma*(u1.^2 - b.*v);
    u = Mu\u1;
    v = Mv\v1;
    mean_u(k+1) = mean(u);
    err = norm(u-uold,2)
    errore_sol(k+1) = err;
    if mod(k,saveEvery) == 0
        isave = isave + 1;
        u_sol(:,isave) = u;
        v_sol(:,isave) = v;
    end
end

mean_u = mean_u(1:k);
errore_sol = errore_sol(1:k);
T = k*ht;
t = ht:ht:T;

figure
pcolor(xx,yy,reshape(u,ny,nx))
xlabel('x')
ylabel('y')
shading interp
colorbar
colormap('jet')
title('u IE-EVSE vector')
set(gca,'FontSize',12,'FontWeight','B')

figure
pcolor(xx,yy,reshape(v,ny,nx))
xlabel('x')
ylabel('y')
shading interp
colorbar
colormap('jet')
title('v IE-EVSE vector')
set(gca,'FontSize',12,'FontWeight','B')

figure
plot(t,mean_u,'LineWidth',2)
title('<u(t)>')
xlabel('t')
set(gca,'FontSize',12,'FontWeight','B')

figure
semilogy(t,errore_sol,'LineWidth',2)
xlabel('t')
set(gca,'FontSize',12,'FontWeight','B')
title('$\|u_{n+1}-u_n\|_2$','Interpreter','latex','FontSize',16)

toc;

function  M = ECDF(dim,h)
n=dim;
e=ones(n,1);

A = spdiags([e, -2*e, e], 0:2, n, n+2);
v0 = -(2/3)*[2, -1/2, zeros(1,n-2)];
vf = (2/3)*[ zeros(1,n-2), 1/2 -2];

A = full(A);
A = h^(-2)*(A);
M = A(:,2:n+1);
bcNeu = -(kron(A(:,1),v0)+ kron(A(:,end),vf));
M = M + bcNeu;
end