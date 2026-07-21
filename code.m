%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% %-------------------------------------------------------------------------
% MATLAB Code
% Chebyshev Spectral Collocation Solution of the MHD Nanofluid Stagnation-Point Flow Problem
%%-------------------------------------------------------------------------

%-------------------------------------------------------------------------
% % Instructions
% 1. This code computes the solution for a single set of parameter values.
% 2. To study parametric effects, modify the desired parameter(s) or place
%    the solver inside a loop to generate multiple solution curves.
% 3. The present implementation is applicable only to the stretching-sheet
%    case (λ > 0) considered in the accompanying manuscript.
% 4. Different nanofluids can be analyzed by updating the thermophysical
%    properties in the corresponding section.
%-------------------------------------------------------------------------

%-------------------------------------------------------------------------
% % Outputs:
% - Dimensionless primary velocity profile, f'(η)
%   - Dimensionless secondary velocity profile, g'(η)
%   - Dimensionless temperature profile, θ(η)
%   - Skin friction coefficient
%   - Local Nusselt number
%-------------------------------------------------------------------------

%-------------------------------------------------------------------------
% % Author : Torikul Islam
% % Affiliation : Department of Quantitative Sciences,
%               IUBAT—International University of Business,
%               Agriculture and Technology, Bangladesh
%
%-------------------------------------------------------------------------
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
clear;
clc;
% %------------------------------------------------------------------------
% Spectral discretization
% % -------------------------------------------------------------------------
N = 80;                 % Number of Chebyshev collocation points
[D,x] = cheb(N);        % Chebyshev differentiation matrix
L = 6;                  % Computational domain (η∞)
% Mapping from [-1,1] to [0,L]
eta = L*(x+1)/2;
% First- and second-order differentiation matrices
D1 = (2/L)*D;
D2 = D1^2;
% % ------------------------------------------------------------------------
% Physical parameters
% %-------------------------------------------------------------------------

chi    = 2;       % Hall parameter
 M      = 0.1;     % Magnetic parameter
Pr     = 6.2;     % Prandtl number
lambda = 1.1;     % Stretching parameter
alpha  = 2;       % Velocity ratio parameter
A      = 0.02;    % Heat source/sink parameter
B      = 0.01;    % Thermal relaxation parameter
phi    = 0.20;    % Nanoparticle volume fraction

% % Uncomment the following block for comparison with the limiting case
% chi = 1;
% M = 0;
% Pr = 6.2;
% lambda = 0.9;
% alpha = 0;
% A = 0;
% B = 0;
% phi = 0;

% % ------------------------------------------------------------------------
% Thermophysical properties of nanoparticles and base fluid
% %-------------------------------------------------------------------------
% Copper (Cu)-Water nanofluid
rohs    = 8933;             % Density of Cu (kg/m^3)
rohf    = 997.0;            % Density of water
ks      = 401;              % Thermal conductivity of Cu (W/mK)
kf      = 0.613;            % Thermal conductivity of water
Cps     = 385;              % Specific heat of Cu
Cpf     = 4179;             % Specific heat of water
sigmas  = 5.96e7;           % Electrical conductivity of Cu
sigmaf  = 5.5e-6;           % Electrical conductivity of water
% % ------------------------------------------------------------------------
% Initial guesses
% %-------------------------------------------------------------------------
% Primary velocity
f = (1+lambda+alpha)*eta + exp(-eta);
F = 1+lambda+alpha-exp(-eta);
% Secondary velocity
g = eta-(2+eta).*exp(-eta)+2;
G = 1+(eta+1).*exp(-eta);
% Temperature
theta = exp(-eta);
% % ------------------------------------------------------------------------
% Effective nanofluid properties
% %-------------------------------------------------------------------------
phi1=((1-phi).^2.5).*(1-phi+phi*(rohs/rohf));
phi2=1-phi+phi*(rohs/rohf);
phi3=1+(3*phi*((sigmas/sigmaf)-1))/(((sigmas/sigmaf)+2)-phi*((sigmas/sigmaf)-1));
phi4=(ks+2*kf-2*phi*(kf-ks))/(ks+2*kf+2*phi*(kf-ks));
phi5=1-phi+phi*((rohs*Cps)/(rohf*Cpf));
% % ------------------------------------------------------------------------
% Iterative solution
% %-------------------------------------------------------------------------
iterations = 20;
for r=1:iterations
    % % ================= Primary momentum equation ======================
    A1 = diag(1/phi1)*D2 + diag(f)*D1;
    R1 = (M/phi2)*g.*(D1*G);
    % Boundary conditions
    A1(1,:)=0;
    A1(1,1)=1;
    R1(1)=1;
    A1(N+1,:)=0;
    A1(N+1,N+1)=1;
    R1(N+1)=1.03395176337433559;
    % Solve for f'
    F=A1\R1;
    % Integrate to obtain f
    A2=D1;
    R2=F;
    A2(N+1,:)=0;
    A2(N+1,N+1)=1;
    R2(N+1)=0;
    f=A2\R2;
    % % ================= Secondary momentum equation ====================
    A3=diag(phi3*chi)*D2+diag(f)*D1;
    R3=g.*(D1*F);
    A3(1,:)=0;
    A3(1,1)=1;
    R3(1)=1;
    A3(N+1,:)=0;
    A3(N+1,N+1)=1;
    R3(N+1)=1.01029694460995856;
    G=A3\R3;
    % Integrate to obtain g
    A4=D1;
    R4=G;
    A4(N+1,:)=0;
    A4(N+1,N+1)=1;
    R4(N+1)=0;
    g=A4\R4;
    % % ================= Energy equation ================================
    A5=diag(phi4)*D2 ...
       +diag(Pr*phi5*f)*D1 ...
       +diag(2*lambda*phi1*phi4*B)*eye(N+1);
    R5=-2*lambda*phi1*phi4*A.*F;
    % Boundary conditions
    A5(1,:)=0;
    A5(1,1)=1;
    A5(N+1,:)=0;
    A5(N+1,N+1)=1;
    R5(1)=0;
    R5(N+1)=1;
    theta=A5\R5;
    % % ================= Engineering quantities =========================
    % Dimensionless skin friction
    skinf=(1/((1-phi).^2.5))*D2*f;
    % Dimensionless local Nusselt number
    nuss=-(phi4)*D1*theta;
end
% % ------------------------------------------------------------------------
% Plot primary velocity
% -------------------------------------------------------------------------
figure(1)
plot(eta,F,'LineWidth',2)
xlabel('$\eta$','FontSize',18,'InterPreter','Latex')
ylabel('$f''(\eta)$','FontSize',18,'InterPreter','Latex')
hold on;
% % ------------------------------------------------------------------------
% Plot secondary velocity
% -------------------------------------------------------------------------
figure(2)
plot(eta,G,'LineWidth',2)
xlabel('$\eta$','Interpreter','latex','FontSize',18)
ylabel('$g''(\eta)$','Interpreter','latex','FontSize',18)
% % ------------------------------------------------------------------------
% Plot temperature profile
% -------------------------------------------------------------------------
figure(3)
plot(eta,theta,'LineWidth',2)
xlabel('$\eta$','Interpreter','latex','FontSize',18)
ylabel('$\theta(\eta)$','Interpreter','latex','FontSize',18)
% % ------------------------------------------------------------------------
% Display engineering quantities
% %-------------------------------------------------------------------------
fprintf('Skin friction coefficient = %.8f\n',skinf(N+1));
fprintf('Local Nusselt number      = %.8f\n',nuss(N+1));
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%