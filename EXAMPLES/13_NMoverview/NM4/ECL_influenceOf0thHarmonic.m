clearvars;
close all;
clc;
addpath('../../../SRC');
addpath('../../../SRC/MechanicalSystems');

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Define mechanical structure
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Properties of the beam
len         = .5303;                    % length
height      = .0185;                    % height in the bending direction
thickness   = .0140;                    % thickness in the third dimension
E           = 2.1e11;                   % Young's modulus
m           = 1;                     % mass
rho         = m/(len*height*thickness); % density
BCs         = 'clamped-free';           % constraints

% Setup one-dimensional finite element model of an Euler-Bernoulli beam
n_nodes = 100; % number of equidistant nodes along length
beam    = FE_EulerBernoulliBeam(len, height, thickness, E, rho, BCs, ...
    n_nodes);

% Add unilateral spring to free end of beam
dir   = 'trans';
knl   = 2e5;
Nsat  = 1e2; % Saturation force of unilateral Spring
gap   = Nsat/knl; % Spacing of beam and unilateral Spring
add_nonlinear_attachment(beam, n_nodes, dir, 'unilateralSpring', ...
    'stiffness', knl, 'imposedGap', gap);

% Define harmonic forcing
xiex    = 2/3;
inode   = round(xiex*(n_nodes-1))+1; % node where force is applied
dir     = 'trans';
Fex1    = 10;
add_forcing(beam, inode, dir, Fex1);

% Damp modal interactions
D1      = 4e-3;   % Specify damping ratio of resonant mode
imod    = 1;      % mode to be analyzed

% Craig-Bampton reduction
IB  = find(beam.nonlinear_elements{1}.force_direction); % Boundary DOFs
Nm  = 5; % Number of fixed interface modes considered in CB reduction
CB  = CMS_ROM(beam, IB, Nm, 'CB');
wex = CB.Fex1; % reduced forcing vector

% Define reduced mechanical system
nonlinear_elements                 = beam.nonlinear_elements{1};
nonlinear_elements.force_direction = ...
                                  CB.T'*nonlinear_elements.force_direction;
wtip    = nonlinear_elements.force_direction;
D       = zeros(size(CB.M));
BEAM_CB = MechanicalSystem(CB.M,D,CB.K,nonlinear_elements,wex);

% Number of DOFs
n = BEAM_CB.n;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Modal analysis of the Linearized structure for initial guess
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Solve linear eigenvalue problem
[PHI_lin,OM2] = eig(BEAM_CB.K, BEAM_CB.M);

% Extract and sort eigenfrequencies
om_lin        = sqrt(diag(OM2));
[om_lin,ind]  = sort(om_lin); 
PHI_lin       = PHI_lin(:, ind);

% mass normalize Eigenvectors
PHI_lin = PHI_lin./...
          repmat(sqrt(diag(PHI_lin'*BEAM_CB.M*PHI_lin))', ...
          size(PHI_lin, 1), 1);

% Linear reference mode including damping
om_lin1 = om_lin(imod);
phi     = PHI_lin(:, imod);

% Stiffness-proportional damping to achieve desired damping ratio of
% relevant mode
propD     = 2*D1/om_lin(1)*BEAM_CB.K;
BEAM_CB.D = propD;

% Change name of nonlinear element to adhere to src code naming convention
tmp     = BEAM_CB.nonlinear_elements{1};
tmp.gap = tmp.imposedGap;
tmp     = rmfield(tmp, 'imposedGap');
BEAM_CB.nonlinear_elements{1} = tmp;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Frequency sweep and initial conditions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Linear reference mode including damping
om  = om_lin(imod);

% Define Frequency sweep parameters and amplitude
etaS      = 0.4;       % eta=Omega/omega 
% -> start at 40% of resonance frequency
etaE      = 2.5;         % Define end of sweeping interval
sweepRate = 1;

% Define sine sweep in normalized time
eta  = @(tau) etaS + sign(etaE-etaS)*0.01/(2*pi*sweepRate).*tau;
thex = @(tau) etaS*tau + sign(etaE-etaS)*0.01/(2*pi*sweepRate)*tau.^2/2;

tauS = 0;                                   % start of nondimensional time
tauE = abs(etaE-etaS)/0.01*2*pi*sweepRate;  % end of nondimensional time

% Define nondimensional time vector
numTimeSteps = 5e3;
tauVec       = linspace(tauS, tauE, numTimeSteps);
tauNorm      = tauVec / tauVec(end);

% physical time
tS = tauS/om; % start of physical time
tE = tauE/om; % end of physical time

% Initial conditions of the slow flow equations [a; theta]
aInit  = 1e-5; % initial modal amplitude
thInit = 0;    % initial phase

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Prepare figures
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% NOTE: The purpose of this section is purely to prepare figures. No
% approximation or references are calculated here.

% What harmonic orders shall be tested?
hamOrder = 2.^(0:4);

% manage colors
numLines   = length(hamOrder);
convColors = cool(numLines); % convergence study (w/ 0th harmonic)
noZeroCol  = [0 0.5 0];      % comparison case (w/o 0th harmonic)

% Define the analysis cases as [include 0th harmonic, index in hamOrder]:
% 1) harmonic convergence study including the 0th harmonic
% 2) comparison without the 0th harmonic for the highest harmonic order
cases    = [ones(numLines, 1), (1:numLines)'; 0, numLines];
numCases = size(cases, 1);

% prepare figures
backBone = figure('Name','Backbone curve');
axBack   = axes(backBone);
hold(axBack, "on");
grid(axBack, "on");
box(axBack, "on");
title(axBack, "Backbone Curve of the Damped Nonlinear Mode");
ylabel(axBack, "Amplitude at Tip / Length");
xlabel(axBack, "Natural Frequency / Linear Natural Frequency");
set(axBack, "yscale", "log");
colororder(axBack, [convColors; noZeroCol]);

nonLinDamping = figure('Name', 'Nonlinear Damping Ratio');
axNlDamp = axes(nonLinDamping);
hold(axNlDamp, "on");
grid(axNlDamp, "on");
box(axNlDamp, "on");
title(axNlDamp, "Nonlinear Damping Ratio");
ylabel(axNlDamp, "Damping Ratio");
xlabel(axNlDamp, "Amplitude");
set(axNlDamp, "xscale", "log");
colororder(axNlDamp, [convColors; noZeroCol]);

nlApprox = figure('Name', 'Single nonlinear mode approximation envelope');
axApprox   = axes(nlApprox);
hold(axApprox, "on");
box(axApprox, "on");
title(axApprox, "Full System vs. SNMT");
colororder(axApprox, ...
                     [repelem(convColors, 2, 1); repelem(noZeroCol, 2, 1)]);
xlabel(axApprox, "Instantaneous Frequency / Linear Natural Freuency")
ylabel(axApprox, "Tip Displacement / Length")

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Perform Nonlinear Modal Analysis for different Hamronic Orders
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Allocation for loop over different number of harmonics
legendStr = strings(1, numCases);
hHarm     = gobjects(numCases, 1);

% Start actual loop
for iCase = 1:numCases
    harmonicInfluenceOfZerothCoefficient = cases(iCase, 1);
    maxH                                 = cases(iCase, 2);

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %% Nonlinear modal analysis of damped structure
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    
    % Analysis Type: Nonlinear Modal Analysis
    analysis = 'NMA';
    
    % Analysis parameters
    H        = hamOrder(maxH); % harmonic order
    N        = 2^11;
    log10a_s = -5;      % start vibration level (log10 of modal mass)
    log10a_e = -1;      % end vibration level (log10 of modal mass)
    inorm    = 1;       % coordinate for phase normalization
    
    % Initial guess vector x0 = [Psi;om;del], where del is the modal
    % damping ratio, estimate from underlying linear system
    Psi          = zeros((2*H+1)*n,1);
    Psi(n+(1:n)) = phi;
    x0           = [Psi; om_lin1; 0];
    qscl         = max(abs(Psi));
    
    % Solve and continue w.r.t. Om
    ds      = .05;
    Sopt    = struct('Dscale', ...
   [qscl*1e-2*ones(size(x0,1)-2,1); om_lin1; 1; 1], 'dynamicDscale',1);
    fscl    = mean(abs(BEAM_CB.K*phi));
    if harmonicInfluenceOfZerothCoefficient
        X_HB = solve_and_continue(x0, ...
          @(X) HB_residual(X, BEAM_CB, H, N, analysis, inorm, fscl),...
                                         log10a_s, log10a_e, ds, Sopt);
    else
        X_HB = solve_and_continue(x0, ...
                @(X) HB_residual_noZero(X, BEAM_CB, H, N, analysis, ...
                           inorm, fscl), log10a_s, log10a_e, ds, Sopt);
    end
    
    % Interpret solver output
    Psi_HB    = X_HB(1:end-3, :);
    om_HB     = X_HB(end-2, :);
    del_HB    = X_HB(end-1, :);
    log10a_HB = X_HB(end, :);
    a_HB      = 10.^log10a_HB;

    % Store the most accurate NMA result (highest harmonic order including
    % the 0th harmonic) to synthesize the initial conditions of the
    % reference time integration
    if harmonicInfluenceOfZerothCoefficient && maxH == numLines
        Psi_ref = Psi_HB;
        a_ref   = a_HB;
        H_ref   = H;
    end
    
    % Plot modal frequency vs. amplitude
    a_phtip    = abs(a_HB'.*(transpose(Psi_HB(n+(1:n), :) - ...
                                       1i*Psi_HB(n+n+(1:n), :))*wtip));
    
    plot(axBack, om_HB/om_lin1, a_phtip/len, 'LineWidth',1.5);

    % Plot damping ratio
    plot(axNlDamp, a_HB, del_HB)

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %% Backbone curve interpolants (from Harmonic Balance results)
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    
    % Interpolate modal characteristics
    omtil  = @(a) interp1(a_HB, om_HB, a, 'pchip');
    Dtil   = @(a) interp1(a_HB, del_HB, a, 'pchip');
    % Interpolate mode shape at force application point for 1st 
    % harmonic
    phiex  = @(a) interp1(a_HB', transpose(Psi_HB(n+(1:n), :) - ...
                          1i * Psi_HB(n+n+(1:n),:)), a, 'pchip') * wex;
    
    % Interpolate the static mode shape at the tip
    phi0tip = @(a) interp1(a_HB(:)', transpose(Psi_HB(1:n, :)), ...
                                                 a(:), 'pchip') * wtip;
    
    % Interpolate the mode shape at the tip for higher harmonics
    phiTip  = cell(1, H);
    for i = 1:H
        cosIdx    = (2*i-1) * n + (1:n);
        sinIdx    = (2*i)   * n + (1:n);
        phiTip{i} = @(a) interp1(a_HB(:)', ...
                          transpose(Psi_HB(cosIdx, :) - ...
                           1i * Psi_HB(sinIdx, :)), a, 'pchip') * wtip;
    end
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %% Slow flow simulation: single-nonlinear-mode approximation
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    
    % Calculate forced response of singe-nonlinear-mode approximation 
    % with slow flow equation
    
    % Modal properties at reference amplitude a0
    a0   = a_HB(1);                % reference amplitude
    om1  = omtil(a0);              % reference frequency
    mmod = @(a) 1/abs(phiex(a))^2; % modal mass
    kmod = @(a) om1^2*mmod(a);     % modal stiffness
    
    % RHS of non-lin slow flow equations (a_dot, theta_dot)
    ATHdot = @(tau,ath) 1/(2*eta(tau))*[ ...
        imag( conj(phiex(ath(1)))/om1^2*exp(-1i*ath(2))-...
        (-eta(tau)^2+1i*eta(tau)*2*Dtil(ath(1))*(omtil(ath(1))/om1)+...
                                  (omtil(ath(1))/om1).^2)*ath(1) ); ...
        -1/ath(1)*real( conj(phiex(ath(1)))/ ...
                                            om1^2*exp(-1i*ath(2)) - ...
        (-eta(tau)^2+1i*eta(tau)*2*Dtil(ath(1))*(omtil(ath(1))/om1)+...
                                    (omtil(ath(1))/om1).^2)*ath(1) ) ];
    % Solve slow flow equation (initial conditions defined above)
    tic; [~, ySlowNonlin] = ode45(ATHdot, tauVec, [aInit; thInit]);toc
    
    ath    = ySlowNonlin'; % transpose solution vector
    aSlow  = ath(1, :);    % extract amplitude from solution
    thSlow = ath(2, :);    % extract phase from solution
    
    % calculate the 0th harmonic (Static shift)
    qStatic = aSlow(:) .* phi0tip(aSlow);
    
    % static shift
    envUpper = qStatic;
    envLower = qStatic;
    
    % accumulation of all higher harmonics
    for i = 1:H
        qDynamic = abs(phiTip{i}(aSlow)) .* aSlow(:);
        envUpper = envUpper + qDynamic;
        envLower = envLower - qDynamic;
    end
    
    % Plot SNMT envelopes against reference
    if harmonicInfluenceOfZerothCoefficient
        hHarm(iCase) = plot(axApprox, eta(tauVec), ...
                                       envUpper/len, 'linewidth', 1.2);
        plot(axApprox, eta(tauVec), envLower/len, 'linewidth', 1.2);
        legendStr(iCase) = "H=" + H +"; with 0th Harmonic";
    else
        hHarm(iCase) = plot(axApprox, eta(tauVec), ...
                                        envUpper/len, 'linewidth', .1);
        plot(axApprox, eta(tauVec), envLower/len, 'linewidth', .1);
        legendStr(iCase) = "H=" + H +"; without 0th Harmonic";
    end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Reference System (RK45)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Synthesize initial conditions from the slow flow initial conditions using
% the nonlinear mode with the highest harmonic order (incl. 0th harmonic)
Psi_init = reshape(interp1(a_ref(:), transpose(Psi_ref), aInit, ...
                                                'pchip'), n, 2*H_ref+1);
phaseInit = thex(tauS) + thInit;       % total phase at start
OmInit    = om * eta(tauS);            % excitation frequency at start
kH        = 1:H_ref;                   % harmonic indices
PsiCmplx  = Psi_init(:, 2*kH) - 1i * Psi_init(:, 2*kH+1);
expInit   = exp(1i * kH' * phaseInit);

u0    = aInit * (Psi_init(:, 1) + real(PsiCmplx * expInit));
u0dot = aInit * OmInit * real(PsiCmplx * (1i * kH' .* expInit));

% Define dynamical system \dot z = odefun(t,z) with
odefun = @(t, z) [ z(n+1:2*n);
    BEAM_CB.M \ (wex * cos(thex(om_lin1 * t)) - BEAM_CB.D * z(n+1:2*n) ...
    - BEAM_CB.K * z(1:n) - wtip * knl * max(0, wtip'*z(1:n) - Nsat/knl)) ];

% Simulate dynamical system
z0 = [u0; u0dot];
tic; sol = ode45(odefun, [tS tE], z0);toc

% Plot reference behind the slow flow envelopes
hRef = plot(axApprox, eta(sol.x*om1), (wtip' * sol.y(1:n,:))/len, ...
                                           'Color', 'k', 'linewidth', 0.5);
uistack(hRef, 'bottom');

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Postprocessing of figures
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Zoom on relevant part of each plot
xlim(axBack, [0.9 2.0])
ylim(axBack,[0 max(a_phtip/len)]);
xlim(axApprox, [etaS etaE])

axis(axNlDamp, [0 a_HB(end) 0 1.2*max(del_HB)])

% Plot legend for each plot
legend(axBack, legendStr, "Location", "southwest")
legend(axNlDamp, legendStr, "Location", "southwest")
legend(axApprox, [hRef; hHarm], ["reference time integration", legendStr], ...
                                                   "Location", "southwest")