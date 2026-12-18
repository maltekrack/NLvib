%========================================================================
% DESCRIPTION:
% Investigation of the transient response (sine sweep) of a cantilevered
% beam with cubic spring at its free end, which is coupled to an exciter.
% A reduced order model conisting of a single nonlinear mode according to
% the extended periodic motion concept with linear attachment is derived.
% The system and extension of the nonlinear mode by a linear attachment
% was originally proposed in 
% Krack, JSV, 2021. doi: 10.1016/j.jsv.2021.116120
%========================================================================
% This file is part of NLvib.
%
% If you use NLvib, please refer to the book:
%   M. Krack, J. Gross: Harmonic Balance for Nonlinear Vibration
%   Problems. Springer, 2019. https://doi.org/10.1007/978-3-030-14023-6.
%
% COPYRIGHT AND LICENSING:
% NLvib Version 1.3 Copyright (C) 2020  Malte Krack
%										(malte.krack@ila.uni-stuttgart.de)
%                     					Johann Gross
%										(johann.gross@ila.uni-stuttgart.de)
%                     					University of Stuttgart
% This program comes with ABSOLUTELY NO WARRANTY.
% NLvib is free software, you can redistribute and/or modify it under the
% GNU General Public License as published by the Free Software Foundation,
% either version 3 of the License, or (at your option) any later version.
% For details on license and warranty, see http://www.gnu.org/licenses
% or gpl-3.0.txt.
%========================================================================
clearvars;
close all;
clc;
addpath('../../../SRC');
addpath('../../../SRC/MechanicalSystems');

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Define shaker model
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% electrical part
L   = 1.4e-4;   % Inductance of electrical circuit
R   = 3.0;      % Resistance of electrical circuit
G   = 15.4791;  % Force generating constant of electrical circuit

% table
mt  = 0.0243;   % Mass of table
kt  = 20707;    % Stiffness of table
dt  = 1.4163;   % Damping of table

% coil
mc  = 0.0190;   % Mass of coil

% Define Frequency sweep parameters and amplitude
etaS       = 0.4;       % eta=Omega/omega 
                        % -> start at 40% of resonance frequency
etaE       = 2;         % Define end of sweeping interval
sweepRate = .5;        % Set sweep rates
U          = 10;        % Voltage of shaker exciter

% Simplified shaker model: stinger and coil infinitely stiff, so mass of
% coil and table can be added (armature)
ma  = mt+mc; % armature mass
ka  = kt;    % armature stiffness
da  = dt;    % armature damping

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Define mechanical structure
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Properties of the beam
len       = 0.5303;                   % length
height    = 0.0185;                   % height in the bending direction
thickness = 0.014;                    % thickness in the third dimension
E         = 2.1e11;                   % Young's modulus
m         = 1;                        % mass
rho       = m/(len*height*thickness); % density
BCs       = 'clamped-free';           % constraints

% Setup one-dimensional finite element model of an Euler-Bernoulli beam
n_nodes = 100;           % number of equidistant nodes along length
beam    = FE_EulerBernoulliBeam(len, height, thickness, E, rho, ...
    BCs, n_nodes);

% Apply cubic spring element at free end in translational direction
dir   = 'trans';
knl   = 6e9;
add_nonlinear_attachment(beam, n_nodes, dir, 'cubicSpring', ...
                                                         'stiffness', knl);

% Define shaker application point
xiex = 2/3;    % physical application point of shaker (1 := free end)
inode = round (xiex*(n_nodes-1))+1; 
dir   = 'trans';
Fex1  = 1;
add_forcing(beam, inode, dir, Fex1);

% Damp modal interactions
D1      = 4e-3;   % Specify damping ratio of resonant mode
imod    = 1;      % mode to be analyzed

% Craig-Bampton reduction
IB      = find(beam.nonlinear_elements{1}.force_direction);
Nm      = 5; % Number of fixed-interface normal modes
beamCMS = CMS_ROM(beam, IB, Nm, 'CB', eps);
T = beamCMS.T; M = beamCMS.M; K = beamCMS.K; wex = beamCMS.Fex1;

% Define mechanical system
nonlinear_elements                 = beam.nonlinear_elements{1};
nonlinear_elements.force_direction = beamCMS.T' * ...
    nonlinear_elements.force_direction;

% Get node number of tip
wtip = nonlinear_elements.force_direction;

% Set damping to zero
D    = zeros(size(beam.M));

% Create mechanical system object of reduced model
SUT  = MechanicalSystem(M, D, K, nonlinear_elements, wex);

% Number of degrees of freedom
n = SUT.n;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Modal analysis of the Linearized structure for initial guess
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Solve linear eigenvalue problem
[PHI_lin, OM2] = eig(SUT.K, SUT.M);

% Extract and sort eigenfrequencies
om_lin         = sqrt(diag(OM2));
[om_lin, ind]  = sort(om_lin); PHI_lin = PHI_lin(:,ind);

% Linear reference mode including damping
om  = om_lin(imod);

% Mass normalize Eigenvectors
phi = PHI_lin(:, imod); phi = phi / (sqrt(abs(phi'*SUT.M*phi)));

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Nonlinear modal analysis of undamped structure
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Analysis type
analysis = 'NMA';

% Analysis parameters
H        = 13;    % harmonic order
N        = 2*H+1; % number of time samples per period
log10a_s = -5;    % start vibration level (log10 of modal mass)
log10a_e = -1;    % end vibration level (log10 of modal mass)
inorm    = 1;     % coordinate for phase normalization

% Initial guess vector x0 = [Psi;om;del], where del is the modal
% damping ratio, estimate from underlying linear system
Psi          = zeros((2*H+1)*n, 1);
Psi(n+(1:n)) = phi;
x0           = [Psi;om;0];
qscl         = max(abs(Psi));

% Solve and continue w.r.t. Om
ds    = .05;
Sopt  = struct('Dscale', [qscl*1e-2*ones(size(x0,1)-2,1);om;1e0;1e0], ...
    'dynamicDscale', 1);
fscl  = mean(abs(SUT.K*phi));
SUT.D = zeros(size(SUT.M));

X_HB_D0 = solve_and_continue(x0, ...
    @(X) HB_residual(X, SUT, H, N, analysis, inorm, fscl), ...
    log10a_s, log10a_e, ds, Sopt);

% Interpret solver output
Psi_HB_D0    = X_HB_D0(1:end-3, :);
om_HB_D0     = X_HB_D0(end-2, :);
del_HB_D0    = X_HB_D0(end-1, :);
log10a_HB_D0 = X_HB_D0(end, :);
a_HB_D0      = 10.^log10a_HB_D0;
Q_HB_D0      = Psi_HB_D0.*repmat(a_HB_D0, size(Psi_HB_D0, 1), 1);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Nonlinear modal analysis of damped structure
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% add damping to structure
SUT.D = 2*D1 / om_lin(1) * SUT.K;

% Solve and continue w.r.t. Om
ds   = .05;
Sopt = struct('Dscale', [qscl*1e-2*ones(size(x0,1)-2,1);om;1e0;1e0], ...
    'dynamicDscale',1);
fscl = mean(abs(SUT.K*phi));
X_HB = solve_and_continue(x0, ...
    @(X) HB_residual(X, SUT, H, N, analysis, inorm, fscl),...
    log10a_s, log10a_e, ds, Sopt);

% Interpret solver output
Psi_HB    = X_HB(1:end-3, :);
om_HB     = X_HB(end-2, :);
del_HB    = X_HB(end-1, :);
log10a_HB = X_HB(end, :);
a_HB      = 10.^log10a_HB;
Q_HB      = Psi_HB.*repmat(a_HB, size(Psi_HB, 1), 1);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Illustrate nonlinear modal characteristics
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Modal frequency vs. amplitude (with and without damping)
a_phtip = a_HB' .* (transpose(Psi_HB(n+(1:n), :) - ...
    1i * Psi_HB(n+n+(1:n), :)) * wtip);
a_phtip_D0 = a_HB_D0' .* (transpose(Psi_HB_D0(n+(1:n), :) - ...
    1i * Psi_HB_D0(n+n+(1:n), :)) * wtip);

% Plot amplitude of tip against frequency
figure; hold on;
title('Frequency - NMA');
plot(abs(a_phtip)/len, om_HB/om, 'g-');
plot(abs(a_phtip_D0(1:400))/len, om_HB_D0(1:400)/om, 'k--');
xlabel('response amplitude at tip');
ylabel('modal frequency');
set(gca, 'ylim', [.9 2.4], 'xlim', [0 .012]);
legend("D = " + num2str(round(D1*100, 1)) + "%", 'no damping', ...
    'LOCATION', 'SE');

% Zoom in on modal interaction
figure; hold on;
title('Frequency - NMA: zoom in on modal interaction');
plot(abs(a_phtip)/len,om_HB/om, 'g-');
plot(abs(a_phtip_D0(1:400))/len,om_HB_D0(1:400)/om, 'k-');
xlabel('response amplitude at tip');
ylabel('modal frequency');
set(gca, 'ylim', [1.97 1.976], 'xlim', [0.009 .0094]);
legend("D = " + num2str(round(D1*100, 1)) + "%", 'no damping', ...
    'LOCATION', 'SE');

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Backbone curve interpolants (from Harmonic Balance results)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Interpolate modal characteristics
omtil  = @(a) interp1(a_HB, om_HB, a, 'pchip');
Dtil   = @(a) interp1(a_HB, del_HB, a, 'pchip');
phiex  = @(a) interp1(a_HB', transpose(Psi_HB(n+(1:n), :) - ...
    1i * Psi_HB(n+n+(1:n),:)), a, 'pchip') * wex;
phitip = @(a) interp1(a_HB(:)', transpose(Psi_HB(n+(1:n), :) - ...
    1i * Psi_HB(n+n+(1:n), :)), a, 'pchip') * wtip;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Define instrumented system (SUT coupled with shaker armature)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Couple shaker to structure assuming rigid link
Btil = [1 -wex'];

% Define Null Space to map reduced DOFs to constrained DOFs
Ltil = null(Btil);

% Transform mass, damping, and stiffness matrices
M = Ltil'*blkdiag(ma,SUT.M)*Ltil;
D = Ltil'*blkdiag(da,SUT.D)*Ltil;
K = Ltil'*blkdiag(ka,SUT.K)*Ltil;

% Transform nonlinear elements
nonlinear_elements = SUT.nonlinear_elements{1};
nonlinear_elements.force_direction = Ltil' * ...
    [0;nonlinear_elements.force_direction];

% Extract excitation
wextil  = Ltil(1, :)';

% Reuse nonlinear force direction vector as tip response vector
wtiptil = nonlinear_elements.force_direction;

% Create coupled armature and structure system class
sys     = MechanicalSystem(M, D, K, nonlinear_elements, wextil);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Start loop over sweep rates
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

N_1pc = sweepRate;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% REFERENCE: time integration (RK45), nonlinear system
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Define sweep in normalized time
eta  = @(tau) etaS + sign(etaE-etaS)*0.01/(2*pi*N_1pc).*tau;
thex = @(tau) etaS*tau + sign(etaE-etaS)*0.01/(2*pi*N_1pc)*tau.^2/2;

tauS = 0;                               % start of nondimensional time
tauE = abs(etaE-etaS)/0.01*2*pi*N_1pc;  % end of nondimensional time

% Define nondimensional time vector
numTimeSteps = 5e2;
tauVec = linspace(tauS, tauE, numTimeSteps);

% Excitation time function
uin = @(t) real(U*exp(1i*thex(om*t)));  % voltage oscillation of input
tS  = tauS/om;                          % start of physical time
tE  = tauE/om;                          % end of physical time

% Define dynamical system \dot z = odefun(t,z) with
odefun = @(t,z) [ 1/L*( uin(t) - R*z(1) - G*wextil'*z(1+n+(1:n)) ); ...
    z(1+n+(1:n)); ...
    sys.M\( G*wextil*z(1) - sys.K*z(1+(1:n)) - sys.D*z(1+n+(1:n)) - ...
    sys.nonlinear_elements{1}.stiffness*...
    sys.nonlinear_elements{1}.force_direction*(...
    sys.nonlinear_elements{1}.force_direction'*z(1+(1:n))).^3 ) ];

% Simulate dynamical system
z0 = zeros(1 + 2*n, 1);

% nonlinear
tic; sol = ode45(odefun, [tS tE], z0);toc
t      = sol.x;                 % time vector
I      = sol.y(1,:);            % current in coil
q      = sol.y(1+(1:n),:);      % reduced generalized displacement
qdot   = sol.y(1+n+(1:n),:);    % reduced generalized velocity
qs     = wextil'*q;             % armature displacement
qsdot  = wextil'*qdot;          % armature velocity
% armature acceleration
qsddot = wextil'*(sys.M\( G*wextil*I - sys.K*q - sys.D*qdot ));
% contact force
F      = G*I - (ma*qsddot + da*qsdot + ka*qs);
% reduced generalized displacement of tip node
qtip   = wtiptil'*q;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Steady-state simulation
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Single-linear-mode approximation

% electromechanical impedance of shaker:
Z = @(Om) (wex'*phi).^2.*(-Om.^2*ma+1i*Om.*(da+G^2./(R+1i*Om*L))+ka);

% excitation force of shaker (assuming open loop system)
Fexh = @(Om) (wex'*phi)*G*U./(R+1i.*Om*L);

% Define nondimensional time vector
tau  = linspace(tauS, tauE, 1e2);

% Calculate response
Om     = om * eta(tau); % excitation frequency (for each tau)
Om_ss  = Om;            % Save for plotting
% complex modal amplitude
qh     = Fexh(Om) ./ (-Om.^2 + 1i*Om*2*D1*om + om^2 + Z(Om));
% derived force on structure (closed loop system)
Fh     = (Fexh(Om) - Z(Om).*qh) ./ (wex'*phi);
% steady state tip response amplitude
a_ss   = abs((wtip'*phi)*qh);
% steady state delivered force magnitude
F_ss   = abs(Fh);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Slow flow simulation: single-linear-mode approximation
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Calculate forced response of singe-linear-mode approximation with
% slow flow equation

% Modal properties at reference amplitude a0
a0   = a_HB(1);             % reference amplitude
om1  = omtil(a0);           % reference frequency
Dmod = Dtil(a0);            % modal damping
mmod = 1/abs(phiex(a0))^2;  % modal mass
kmod = om1^2*mmod;          % modal stiffness

% Electromechanical impedance of shaker
Z = @(Om) (-Om.^2*ma+1i*Om.*(da+G^2./(R+1i*Om*L))+ka);
Fexh = @(Om) G*U./(R+1i*Om*L);

% RHS of slow flow equations (a_dot, theta_dot)
ATHdot = @(tau,ath) 1/(2*eta(tau)) * [ imag( conj(phiex(a0))* ...
    Fexh(om1*eta(tau))/om1^2*exp(-1i*ath(2)) - ...
    (-eta(tau)^2+1i*eta(tau)*2*Dmod+1+Z(om1*eta(tau))/kmod)*ath(1) );...
    -1/ath(1)*real( conj(phiex(a0))*Fexh(om1*eta(tau))/ ...
    om1^2*exp(-1i*ath(2)) - ...
    (-eta(tau)^2+1i*eta(tau)*2*Dmod+1+Z(om1*eta(tau))/kmod)*ath(1) ) ];

% Initial condition for complex modal amplitude
Q0 = (-eta(tauS)^2+1i*eta(tauS)*2*Dtil(a0)*(omtil(a0)/om1) + ...
    (omtil(a0)/om1).^2 + Z(om1*eta(tauS))/kmod) \ ...
    (conj(phiex(a0))*Fexh(om1*eta(tauS))/om1^2);

% Solve slow flow equation
[~, ySlowLin] = ode45(ATHdot, tauVec, [abs(Q0);angle(Q0)]);

tau_linear  = tauVec;    % set nondimensional time vector
ath         = ySlowLin'; % solution vector
a_linear    = ath(1, :); % extract amplitude from solution
th_linear   = ath(2, :); % extract phase from solution

% Calculate excitation force
F_slow_linear = Fexh(om1*eta(tau_linear)) - ...
    (Z(om1*eta(tau_linear))).*(phiex(a0)*a_linear.* ...
    exp(1i*th_linear));

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Slow flow simulation: single-nonlinear-mode approximation
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Calculate forced response of singe-nonlinear-mode approximation with
% slow flow equation

% Modal properties at reference amplitude a0
a0   = a_HB(1);                % reference amplitude
om1  = omtil(a0);              % reference frequency
mmod = @(a) 1/abs(phiex(a))^2; % modal mass
kmod = @(a) om1^2*mmod(a);     % modal stiffness

% Electromechanical impedance of shaker
Z      = @(Om) (-Om.^2*ma+1i*Om.*(da+G^2./(R+1i*Om*L))+ka);
Fexh   = @(Om) G*U./(R+1i*Om*L);

% RHS of non-lin slow flow equations (a_dot, theta_dot)
ATHdot = @(tau,ath) 1/(2*eta(tau))*[ ...
    imag( conj(phiex(ath(1)))*Fexh(om1*eta(tau))/om1^2*exp(-1i*ath(2))-...
    (-eta(tau)^2+1i*eta(tau)*2*Dtil(ath(1))*(omtil(ath(1))/om1)+...
    (omtil(ath(1))/om1).^2+Z(om1*eta(tau))/kmod(ath(1)))*ath(1) ); ...
    -1/ath(1)*real( conj(phiex(ath(1)))*Fexh(om1*eta(tau))/ ...
    om1^2*exp(-1i*ath(2)) - ...
    (-eta(tau)^2+1i*eta(tau)*2*Dtil(ath(1))*(omtil(ath(1))/om1)+...
    (omtil(ath(1))/om1).^2+Z(om1*eta(tau))/kmod(ath(1)))*ath(1) ) ];

% Initial condition for complex modal amplitude
Q0 =(-eta(tauS)^2+1i*eta(tauS)*2*Dtil(a0)*(omtil(a0)/om1) + ...
    (omtil(a0)/om1).^2+Z(om1*eta(tauS))/kmod(a0)) \ ...
    (conj(phiex(a0))*Fexh(om1*eta(tauS))/om1^2);

% Solve slow flow equation
tic; [~, ySlowNonlin] = ode45(ATHdot, tauVec, [abs(Q0);angle(Q0)]);toc

tau_nonlinear   = tauVec';      % set nondimensional time vector
ath             = ySlowNonlin'; % transpose solution vector
a_slow          = ath(1, :);    % extract amplitude from solution
th_slow         = ath(2, :);    % extract phase from solution

% Allocate vectors
% delivered force to structure (closed-loop dynamics)
F_slow       = zeros(size(tau_nonlinear));
% excitation force calculated directly from EOM
F_slow_synth = zeros(size(tau_nonlinear));
% instantaneous drive-point displacement
qex          = zeros(size(tau_nonlinear));

% Index harmonics
IC     = n+repmat(1:n,1,H) + n*kron(0:2:2*(H-1), ones(1,n)); IS = IC+n;

% Complex harmonic mode shape
PhiexD = @(a) wex'*reshape(interp1(a_HB', ...
    transpose(Psi_HB(IC, :)-1i*Psi_HB(IS, :)), a, 'pchip'), n, H);

% harmonic drive-point frequency response
vex    = @(a, th) PhiexD(a)*exp(1i*(1:H)'*th);

for i=1:length(tau_nonlinear)
    % instantaneous derivative of amplitude and phase
    athdoti = ATHdot(tau_nonlinear(i), ath(:, i));
    % extract variables from athdoti
    adot    = athdoti(1); % instantaneous derivative of amplitude
    thdot   = athdoti(2); % instantaneous derivative of phase
    a       = a_slow(i);  % instantaneous amplitude
    th      = th_slow(i); % instantaneous phase
    % instantaneous excitation frequency
    Om      = om1*eta(tau_nonlinear(i));
    % reconstructed complex drive-point frequency response
    vexi    = vex(a_slow(i),thex(tau_nonlinear(i))+th_slow(i));
    qex(i)  = real(a_slow(i)*vexi);
    F_slow(i) = Fexh(om1*eta(tau_nonlinear(i)))- ...
        (Z(om1*eta(tau_nonlinear(i)))).*...
        (phiex(a_slow(i))*a_slow(i).*exp(1i*th_slow(i)));

    % Synthesis
    qexdot    = real(a_slow(i)*1i*om1*eta(tau_nonlinear(i))*...
        (vexi-conj(vexi))/2);
    qexdotdot = real(1i*Om*adot*(vexi-conj(vexi))/2 + ...
        a*1i*Om*( 1i*(thdot+Om)*vexi/2 - 1i*(thdot+Om)*conj(vexi)/2 ));

    % Current of coil
    I = (real(U*exp(1i*thex(tau_nonlinear(i))))-G*qexdot)/R;

    % Excitation force calculated directly from EOM
    F_slow_synth(i) = G*I - (ma*qexdotdot + da*qexdot + ka*qex(i));
end

%% Comparison between different results for excitation force
figure; hold on;
title("Comparison of normalized excitation forces")
plot(eta(om*t), F/(G*U/R), 'k-', 'linewidth', 0.5);
plot(eta(tau_nonlinear), abs(F_slow)/(G*U/R), 'g-');
plot(eta(tau_linear), abs(F_slow_linear)/(G*U/R), 'r--');
plot(Om_ss/om, F_ss/(G*U/R), 'r:');
xlabel("normalized frequency ratio")
ylabel("normalized excitation force")
set(gca, 'ylim', [-1 1]*1.5, 'xlim', sort([etaS etaE]));
legend('reference','nonlinear slow flow','linear slow flow',...
    'linear steady-state','LOCATION','SW');

%% Comparison between different results for tip displacement
figure; hold on;
title("Comparison of normalized tip displacements")
plot(eta(om*t), qtip/len, 'k-', 'linewidth', 0.5);
plot(eta(tau_nonlinear), abs(phitip(a_slow).*a_slow(:))/len, 'g-');
plot(eta(tau_linear), abs(phitip(a0)*a_linear)/len, 'r--');
plot(Om_ss/om, a_ss/len, 'r:');
xlabel("normalized frequency ratio")
ylabel("normalized tip displacement")
set(gca, 'ylim', max(max(abs(qtip/len)), ...
    max(abs(a_ss)/len))*[-1 1]*1.1, 'xlim',sort([etaS etaE]));
legend('reference','nonlinear slow flow','linear slow flow',...
    'linear steady-state','LOCATION','SW');

%% Comparison of reference and synthesized excitation force from EOM
figure; hold on;
title("Comparison of reference exciation force and excitaion" + ...
    "force synthsized from EOM")
plot(eta(om*t), F/(G*U/R), 'k-', 'linewidth', 0.5);
plot(eta(tau_nonlinear), (F_slow_synth)/(G*U/R), 'g-', 'linewidth', ...
    0.5);
xlabel("normalized frequency ratio")
ylabel("normalized excitation force")
legend('reference','reconstruction','LOCATION','SW')