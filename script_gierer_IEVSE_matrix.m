% The Gierer-Meinhardt model
% f(u,v) = a + u^2/v - b*u
% g(u,v) = u^2 - c*v
% Solve PDE system with diffusion
% Matrix-oriented IE-EVSE scheme
clear; 
close all; 
clc;
load("gm_ic.mat")
tic

% Parameters
Du = 1;
Dv = 50;
a = 1; 
b = 2;
c = 4;
gamma = 10;

ue = (a+b)/c;
ve = (a+b)^2/(b*c^2);

% Reaction terms
f = @(U,V) gamma.*(a + (U.^2)./V - c.*U);
g = @(U,V) gamma.*(U.^2 - b.*V);

% Spatial domain
Lx = 10;
Ly = 10;
nx = 100;
ny = nx;

hx = Lx/(nx-1);
hy = Ly/(ny-1);

x = linspace(0,Lx,nx);
y = linspace(0,Ly,ny);
[xx,yy] = meshgrid(x,y);

% Time domain
t0 = 0;
ht = 1e-3;
nt = 1e+8;

T = ECDF(nx, hx);
I = eye(nx);
A1 = I-Du*ht*T;
B = -ht*T';
A2 = I-Dv*ht*T;
[Qa1,Ra1] = eig(A1);  %A=Qa*Ra*inv(Qa)
[Qa2,Ra2] = eig(A2);  %A=Qa*Ra*inv(Qa)
[Qb,Rb] = eig(B);  %B=Qb*Rb*inv(Qb)
I_Qa1 = inv(Qa1);
I_Qa2 = inv(Qa2);
I_Qb = inv(Qb);
dA1 = diag(Ra1);
dA2 = diag(Ra2);
dB = diag(Rb);
Inveig_u = 1./(dA1*ones(1,nx) + ones(nx,1)*dB');
Inveig_v = 1./(dA2*ones(1,nx) + ones(nx,1)*Dv*dB');

% Initial conditions
U = U0;
V = V0;

mean_u     = zeros(1,nt);
errore_sol = zeros(1,nt);
mean_u(1)  = mean(U(:));

saveEvery = 100;
nsave = floor((nt-1)/saveEvery) + 1;
U_snap = zeros(ny,nx,nsave);
V_snap = zeros(ny,nx,nsave);

isave = 1;
U_snap(:,:,isave) = U;
V_snap(:,:,isave) = V;


% Time stepping: IE-EVSE
err = 1;
tol = 1e-10;
k = 1;
while err > tol
    k = k+1;
    Uold = U;
    %-----------------------------------
    % 1) Explicit reaction step EVSE
    %-----------------------------------
    U1 = U + ht*gamma*(a + U.^2./V - c.*U);
    V1 = V + ht*gamma*(U1.^2 - b.*V);

    %-----------------------------------
    % 2) Implicit diffusion step
    %    solved in spectral coordinates
    %-----------------------------------
    Cc_u = I_Qa1*U1*Qb;
    Cc_v = I_Qa2*V1*Qb;
    Xx = Cc_u.*Inveig_u;
    Yy = Cc_v.*Inveig_v;
    U = Qa1*Xx*I_Qb;
    V = Qa2*Yy*I_Qb;

    % Diagnostics
    mean_u(k+1)     = mean(U(:));
    err = norm(U - Uold, 'fro');
    errore_sol(k+1) = err;
    % Save snapshots
    if mod(k,saveEvery) == 0
        isave = isave + 1;
        U_snap(:,:,isave) = U;
        V_snap(:,:,isave) = V;
    end

end

mean_u = mean_u(1:k);
errore_sol = errore_sol(1:k);
T = k*ht;
t = ht:ht:T;

% Final plots
figure
pcolor(xx,yy,U)
xlabel('x')
ylabel('y')
shading interp
colorbar
colormap('jet')
title('U by IE-EVSE')
set(gca,'FontSize',12,'FontWeight','bold')

figure
pcolor(xx,yy,V)
xlabel('x')
ylabel('y')
shading interp
colorbar
colormap('jet')
title('V by IE-EVSE')
set(gca,'FontSize',12,'FontWeight','bold')

figure
plot(t,mean_u,'LineWidth',2)
title('<u(t)>')
xlabel('t')
set(gca,'FontSize',12,'FontWeight','bold')

figure
semilogy(t,errore_sol,'LineWidth',2)
xlabel('t')
title('||u_{n+1}-u_n||_F')
set(gca,'FontSize',12,'FontWeight','bold')

toc

function U1 = se_u_step(U,V,ht,a,c,gamma)

    Acoef = ht*gamma ./ V;
    Bcoef = -(1 + ht*gamma*c);
    Ccoef = U + ht*gamma*a;

    disc = Bcoef.^2 - 4*Acoef.*Ccoef;

    if min(disc(:)) < 0
        error('negative discriminant in SE step');
    end

    root1 = (-Bcoef - sqrt(disc)) ./ (2*Acoef);
    root2 = (-Bcoef + sqrt(disc)) ./ (2*Acoef);

    useRoot1 = abs(root1-U) <= abs(root2-U);
    U1 = root1;
    U1(~useRoot1) = root2(~useRoot1);
end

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