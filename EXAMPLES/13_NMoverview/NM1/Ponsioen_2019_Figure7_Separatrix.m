%========================================================================
% DESCRIPTION: 
% Detecting isolated branches of the three-degrees-of-freedom system in 
% Ponsioen et al., NoDyn, 2019. doi: 10.1007/s11071-019-05023-4,
% based on the synthesized frequency amplitude curves according to single 
% nonlinear mode theory and the extended periodic motion concept.
%
% This script additionally determines the separating boundary between the
% basins of attraction in the case of co-existing stable solutions via the 
% slow flow equations. This boundary is called the Separatrix. The results 
% are validated against simulations of the full system's dynamics.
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
clear;
close all;
clc;
addpath('../../../SRC/');
addpath('../../../SRC/MechanicalSystems');

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Define system
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Define mass, spring stiffnesses, and damping constants
m = ones(1,2);
k = [3 3 3];
d = [1 sqrt(3) 1]*.03;

% Number of Degrees of Freedoms (DoFs)
n = length(m);

% Nonlinear Elements: Cubic spring, cubic damper, and quintic damper
nonlinear_elements = {struct('type','polynomialSpring',...
                             'stiffness',.4,...
                             'exponent',3,...
                             'force_direction',eye(n,1)),...
                     struct('type','polynomialDamper',...
                             'damping',-.6,...
                             'exponent',3,...
                             'force_direction',eye(n,1)),...
                     struct('type','polynomialDamper',...
                             'damping',1.2,...
                             'exponent',5,...
                             'force_direction',eye(n,1))};

% Unit excitation vector at first DoF
eFex1 = 1*(1:n == 1)'; eFex1 = eFex1/norm(eFex1);

% Specify range of forcing amplitudes/levels that should be investigated
forcing_amplitudes  = 3*[1e-3 2.5e-3 3e-3];

% Create Oscillator Object
oscillator = ChainOfOscillators(m,d,k,nonlinear_elements,eFex1);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Linear modal analysis
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Frequency of first linear mode
[PHI,OM2] = eig(oscillator.K,oscillator.M);

% Sort with ascending natural frequency
[om_lin,ind] = sort(sqrt(diag(OM2)));
PHI = PHI(:,ind);

% Mass-normalize mode shapes
PHI = PHI./repmat(diag(PHI' * oscillator.M * PHI)',[n,1]);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Nonlinear modal analysis using harmonic balance
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Specify analysis type to nonlinear modal anaylsis (NMA)
analysis = 'NMA';

% Analysis parameters
H           = 20;    % harmonic order
N           = 2^11;  % number of time samples per period, cf. Appendix A in 
                     % https://doi.org/10.1016/j.ymssp.2019.106503
imod        = 1;     % mode to be analyzed
log10a_s    = -4;    % start vibration level (log10 of modal mass)
log10a_e    = 0;     % end vibration level (log10 of modal mass)
inorm       = 1;     % coordinate for phase normalization

% Initial guess vector x0 = [Psi;om;del], where del is the modal
% damping ratio, estimate from underlying linear system
Psi_NMA             = zeros((2*H+1)*n,1);
Psi_NMA(n+(1:n))    = PHI(:,imod);
x0                  = [Psi_NMA;om_lin(imod);0];
qscl                = max(abs(Psi_NMA));

% Solve and continue w.r.t. Om:
ds      = .1;   % Step size
Sopt    = struct('Dscale', ...
                    [qscl*1e-2*ones(size(x0,1)-2,1);...
                    om_lin(imod);1e-2;1e1],...
                  'dynamicDscale',1);   % Enable 'dynamicDscale' option
X_NMA   = solve_and_continue(x0,...
                    @(X) HB_residual(X,oscillator,H,N,analysis,inorm),...
                    log10a_s,log10a_e,ds,Sopt);

% Interpret solver output and store as temporary variables
% Augment linear solution at zero amplitude
Psi_temp    = [Psi_NMA,X_NMA(1:end-3,:)];
om_temp     = [om_lin(imod),X_NMA(end-2,:)];
del_temp    = [0,X_NMA(end-1,:)];
log10a_temp = [-inf,X_NMA(end,:)];
a_temp      = 10.^log10a_temp;
Q_temp      = Psi_temp.*repmat(a_temp,size(Psi_temp,1),1);
Q1_temp     = Q_temp(n+(1:n),:)-1i*Q_temp(2*n+(1:n),:);

% Interpolate results of NMA
a_NMA   = linspace(min(a_temp),max(a_temp),1e4);
om_NMA  = interp1(a_temp,om_temp,a_NMA,'pchip');
del_NMA = interp1(a_temp,del_temp,a_NMA,'pchip');
Psi_NMA = transpose(interp1(a_temp,transpose(Psi_temp),a_NMA,'pchip'));
Q1_NMA  = transpose(interp1(a_temp,transpose(Q1_temp),a_NMA,'pchip'));

% Extract fundamental harmonic of mode shape
Psi1_NMA = (Psi_NMA(n+(1:n),:)-1i*Psi_NMA(2*n+(1:n),:));

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Set up terms and derivatives of slow flow equation
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Compute auxiliary variables
Psi1_temp   = (Psi_temp(n+(1:n),:)-1i*Psi_temp(2*n+(1:n),:));
phi1HeFex1  = transpose(Psi1_temp'*eFex1);
Doma        = del_temp.*om_temp.*a_temp;
om_squared  = om_temp.^2;
inva        = 1./a_temp;

% Setup piecewise interpolation objects to compute derivatives used for
% stability analysis
Doma_pp         = pchip(a_temp,Doma);
om_squared_pp   = pchip(a_temp,om_squared);
phi1HeFex1_pp   = pchip(a_temp,phi1HeFex1);
inva_pp         = pchip(a_temp,inva);

% Initialize derivatives of interpolations
order_of_derivative = Doma_pp.order-1;
dDoma_pp            = Doma_pp;  dDoma_pp.order = order_of_derivative;
dom_squared_pp      = dDoma_pp; 
dphi1HeFex1_pp      = dDoma_pp; 
dinva_pp            = dDoma_pp;

% Determine coefficients of derivatives
PDER                    = diag(order_of_derivative:-1:1,1);
dDoma_pp.coefs          = Doma_pp.coefs*PDER(:,2:end);
dom_squared_pp.coefs    = om_squared_pp.coefs*PDER(:,2:end);
dphi1HeFex1_pp.coefs    = phi1HeFex1_pp.coefs*PDER(:,2:end);
dinva_pp.coefs          = inva_pp.coefs*PDER(:,2:end);

% Evaluate at auxiliary variables and derivatives at 'a_NMA'
Doma        = ppval(Doma_pp,a_NMA);
om_squared  = ppval(om_squared_pp,a_NMA);
phi1HeFex1  = ppval(phi1HeFex1_pp,a_NMA);
inva        = ppval(inva_pp,a_NMA);
dDoma       = ppval(dDoma_pp,a_NMA);
dom_squared = ppval(dom_squared_pp,a_NMA);
dphi1HeFex1 = ppval(dphi1HeFex1_pp,a_NMA);
dinva       = ppval(dinva_pp,a_NMA);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Compute frequency amplitude curves and stability
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Response quantity is fundamental harmonic amplitude of first mass
aresp = abs(Q1_NMA(1,:));

% Specify excitation frequencies for which spearatrix should be computed at
% each forcing level
Om_separatrix       = om_lin(imod)*[1.0027, 1.0035, 1.004];

% Initial conditions of the test points for each forcing level i
% (cell entry i), one column per trajectory: [Amplitude; Phase]
x0_perLevel = { ...
    [[.45; 7*pi/8], [.1; 0]], ...  % Forcing level 1: Trajectory 1, 2
    [[.42; pi/4], [.15; 0]], ...  % Forcing level 2: Trajectory 1, 2
    [[.45; 0], [.2; 0]]};     % Forcing level 3: Trajectory 1, 2

% Loop through forcing amplitude
for i=1:length(forcing_amplitudes)

    % Assign forcing amplitude and forcing vector
    fhat            = forcing_amplitudes(i);
    Fex1            = eFex1*fhat;
    oscillator.Fex1 = Fex1;
    
    % Closed-form solution of frequency amplitude curves
    Gam = abs(Psi1_NMA'*Fex1)';
    rad = (Gam./a_NMA).^2 - om_NMA.^4.*(1-(1-2*del_NMA.^2).^2);
    OmL = sqrt(om_NMA.^2.*(1-2*del_NMA.^2) - sqrt(rad));
    OmR = sqrt(om_NMA.^2.*(1-2*del_NMA.^2) + sqrt(rad));
    val = imag(OmL)==0; % If imag(OmL==0) it follows that imag(OmR==0)

    % Phase angles
    thL = angle(phi1HeFex1*fhat./(- OmL.^2 + ...
                                 1i*2*OmL.*del_NMA.*om_NMA + ...
                                 om_NMA.^2 ));
    thR = angle(phi1HeFex1*fhat./(- OmR.^2 + ...
                                 1i*2*OmR.*del_NMA.*om_NMA + ...
                                 om_NMA.^2 ));

    % Determine leading eigenvalues and stability
    stabL = false(size(OmL)); stabR = false(size(OmR));
    for j = 1:length(val)

        % Only consider valid points
        if ~val(j); continue; end
        
        % Determine entries of linearized slow flow matrix around fixed
        % points for amplitude 'a_NMA' and phase 'th'
        AL      = zeros(2);
        AL(1,1) = -dDoma(j) + 1./(2*OmL(j))*...
                    imag( dphi1HeFex1(j)*fhat*exp(-1i*thL(j)) );
        AL(1,2) = 1/(2*OmL(j))*imag( phi1HeFex1(j)*fhat*...
                                  exp(-1i*thL(j))*(-1i) );
        AL(2,1) = (dom_squared(j)-dinva(j)*...
                    real( phi1HeFex1(j)*fhat*exp(-1i*thL(j))) )/...
                    (2*OmL(j)) - 1/(2*OmL(j)*a_NMA(j))*...
                    real( dphi1HeFex1(j)*fhat*exp(-1i*thL(j)) );
        AL(2,2) = -1/(2*OmL(j)*a_NMA(j))*...
                    real( phi1HeFex1(j)*fhat*exp(-1i*thL(j))*(-1i) );
        
        % Determine leading eigenvalues and stability
        ev       = eig(AL);
        stabL(j) = all(real(ev)<0);       
        
        % Determine entries of linearized slow flow matrix around fixed
        % points for amplitude 'a_NMA' and phase 'th'
        AR      = zeros(2);
        AR(1,1) = -dDoma(j) + 1./(2*OmR(j))*...
                    imag( dphi1HeFex1(j)*fhat*exp(-1i*thR(j)) );
        AR(1,2) = 1/(2*OmR(j))*imag( phi1HeFex1(j)*fhat*...
                                  exp(-1i*thR(j))*(-1i) );
        AR(2,1) = (dom_squared(j)-dinva(j)*...
                    real( phi1HeFex1(j)*fhat*exp(-1i*thR(j))) )/...
                    (2*OmR(j)) - 1/(2*OmR(j)*a_NMA(j))*...
                    real( dphi1HeFex1(j)*fhat*exp(-1i*thR(j)) );
        AR(2,2) = -1/(2*OmR(j)*a_NMA(j))*...
                    real( phi1HeFex1(j)*fhat*exp(-1i*thR(j))*(-1i) );
        
        % Determine leading eigenvalues and stability
        ev       = eig(AR);
        stabR(j) = all(real(ev)<0);
    end

    % Find crossing with excitation frequency for Separatrix
    crossingL   = [0 diff(sign(real(OmL-Om_separatrix(i))))] & val;
    crossingR   = [0 diff(sign(real(OmR-Om_separatrix(i))))] & val;
    a_sep       = [a_NMA(crossingL) a_NMA(crossingR)];
    th_sep      = wrapToPi([thL(crossingL) thR(crossingR)]);
    aresp_sep   = [aresp(crossingL) aresp(crossingR)];

    % Plot flow field
    a_flow = linspace(0.5*min(a_sep),1.2*max(a_sep),41);
    th_flow = linspace(-pi,pi,31);
    [A_flow,TH_flow] = meshgrid(a_flow,th_flow);
    DA_flow = zeros(size(A_flow)); DTH_flow = zeros(size(A_flow));
    for j = 1:numel(A_flow)
        dz =  SlowFlow([A_flow(j);TH_flow(j)],Om_separatrix(i),...
                        fhat,Doma_pp,om_squared_pp,phi1HeFex1_pp);
        DA_flow(j) = dz(1); DTH_flow(j) = dz(2);
    end

    figure('Name', ['Separatrix - Level ' num2str(i)]);
    hold on;
    quiver(A_flow, TH_flow, DA_flow, DTH_flow,1, 'k', 'LineWidth', 1, ...
                                                'HandleVisibility', 'off');
    xlabel('Modal Amplitude')
    ylabel('Phase')
    legend

    % color
    col = cool(length(a_sep));

    % Determine Separatrix
    fixedPointType = strings(length(a_sep), 1);
    tic
    for j = 1:length(a_sep)
        % Refine points
        tol = 1e-12;
        options = optimoptions('fsolve', ...
                      'FunctionTolerance', tol, 'StepTolerance', tol, ...
                             'OptimalityTolerance', tol, 'Display', 'off');
        x = fsolve(@(x) SlowFlow(x,Om_separatrix(i), ...
                           fhat,Doma_pp,om_squared_pp,phi1HeFex1_pp),...
                                             [a_sep(j);th_sep(j)],options);
        a_sep(j) = x(1); th_sep(j) = x(2); 
        aresp_sep(j) = pchip(a_NMA,aresp,a_sep(j));

        % Evaluate helper variables
        dDoma_sep       = ppval(dDoma_pp,a_sep(j));
        phi1HeFex1_sep  = ppval(phi1HeFex1_pp,a_sep(j));
        dphi1HeFex1_sep = ppval(dphi1HeFex1_pp,a_sep(j));
        dom_squared_sep = ppval(dom_squared_pp,a_sep(j));
        dinva_sep       = ppval(dinva_pp,a_sep(j));

        % Linearize around fixed point
        A       = zeros(2);
        A(1,1)  = -dDoma_sep + 1./(2*Om_separatrix(i))*...
                    imag( dphi1HeFex1_sep*fhat*exp(-1i*th_sep(j)) );
        A(1,2)  = 1/(2*Om_separatrix(i))*imag( phi1HeFex1_sep*fhat*...
                                  exp(-1i*th_sep(j))*(-1i) );
        A(2,1)  = (dom_squared_sep-dinva_sep*...
                    real( phi1HeFex1_sep*fhat*exp(-1i*th_sep(j))) )/...
                    (2*Om_separatrix(i)) - 1/(2*Om_separatrix(i)*...
                    a_sep(j))*...
                    real( dphi1HeFex1_sep*fhat*exp(-1i*th_sep(j)) );
        A(2,2)  = -1/(2*Om_separatrix(i)*a_sep(j))*...
                    real( phi1HeFex1_sep*fhat*exp(-1i*th_sep(j))*(-1i) );

        % Get Eigenvectors and Eigenvalues
        [chi,lam] = eig(A); lam = diag(lam);
        chi = chi./transpose(diag(chi' * chi));
       
        % Check of which type the fixed point is
        if all(~isreal(lam))
            if all(real(lam)<0)
                scatter(a_sep(j),th_sep(j),50,'Marker','pentagram',...
                    'MarkerFaceColor',col(j,:),'MarkerEdgeColor','k', ...
                                             'DisplayName', 'Stable Focus')
                fixedPointType(j) = "Stable Focus";
            else
                scatter(a_sep(j),th_sep(j),50,'Marker','pentagram',...
                    'MarkerFaceColor',col(j,:),'MarkerEdgeColor','k', ...
                                           'DisplayName', 'Unstable Focus')
                fixedPointType(j) = "Unstable Focus";
            end
        else
            if all(real(lam) > 0)
                scatter(a_sep(j),th_sep(j),50,'Marker','o',...
                    'MarkerFaceColor',col(j,:),'MarkerEdgeColor','k', ...
                                             'DisplayName','Unstable Node')
                fixedPointType(j) = "Unstable Node";
            elseif all(real(lam) < 0)
                scatter(a_sep(j),th_sep(j),50,'Marker','o',...
                    'MarkerFaceColor',col(j,:),'MarkerEdgeColor','k', ...
                                               'DisplayName','Stable Node')
                fixedPointType(j) = "Stable Node";
            else
                scatter(a_sep(j),th_sep(j),50,'Marker','diamond',...
                    'MarkerFaceColor',col(j,:),'MarkerEdgeColor','k', ...
                                                    'DisplayName','Saddle')
                fixedPointType(j) = "Saddle Point";
            end
        end

        % Inital condition array
        z0 = zeros(2,4);
        
        % Differentiate cases
        step = 1e-5;
        if isreal(lam)
            z0(:,1)  = [a_sep(j);th_sep(j)] + chi(:,1)*step;
            z0(:,2)  = [a_sep(j);th_sep(j)] - chi(:,1)*step;
            z0(:,3)  = [a_sep(j);th_sep(j)] + chi(:,2)*step;
            z0(:,4)  = [a_sep(j);th_sep(j)] - chi(:,2)*step;
        else
            rechi = real(chi(:,1))/norm(real(chi(:,1)));
            if any(imag(chi(:,1))) % Catch division by zero
                imchi = imag(chi(:,1))/norm(imag(chi(:,1)));
            else
                imchi = 0;
            end
            z0(:,1)  = [a_sep(j);th_sep(j)] + rechi*step;
            z0(:,2)  = [a_sep(j);th_sep(j)] - rechi*step;
            z0(:,3)  = [a_sep(j);th_sep(j)] + imchi*step;
            z0(:,4)  = [a_sep(j);th_sep(j)] - imchi*step;
        end

        % Perform integration
        for dimPet = 1:4
            % Fixed point has to be of type saddle point. Plot
            % the time integration of the perturbed Eigenvector 
            % corresponding to the unstbale eigenvalue. 
            % The results yields the Separatrix.
            if strcmp(fixedPointType(j), "Saddle Point") && ...
                                              (real(lam(ceil(dimPet/2)))<0)
                
                [~,yRef] = ode45(@(t,x) SlowFlow(x,Om_separatrix(i),fhat, ...
                            Doma_pp,om_squared_pp,phi1HeFex1_pp),...
                                         -logspace(-1,5,1e4),z0(:,dimPet));

                idx_valid = yRef(:,1)<a_flow(end);
                yRef(:,2) = wrapToPi(yRef(:,2));

                % Break the line (insert NaN) where the wrapped phase jumps
                % by more than pi and where points are outside the valid
                % amplitude range, to avoid spurious connecting lines
                a_sepLine  = yRef(:,1);
                a_sepLine(~idx_valid) = NaN;
                [a_plot, th_plot] = breakAtPhaseJumps(a_sepLine, yRef(:,2));

                plot(a_plot, th_plot, "r-", ...
                    "DisplayName", ...
                        "Separatrix", ...
                                                         "LineWidth", 2);
            end
        end
        axis tight;
        ylim([-pi pi]);
        yticks(-pi:pi/2:pi);
        yticklabels({'-\pi','-\pi/2','0','\pi/2','\pi'});
    end

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %% Define test point and time integration settings
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    % Initial conditions of the test points for this forcing level
    % (defined in x0_perLevel), one column per trajectory
    x0_all = x0_perLevel{i};
    trajColors = {'b', [0.85 0.33 0.10]};
    endTime = 1e3;
    timeResolution = 1e4;

    Omega = Om_separatrix(i);

    % Figure of the phase portrait, in which the slow flow trajectories
    % are plotted
    hPhaseFig = gcf;
    hPhaseAx  = gca;

    for iTraj = 1:size(x0_all, 2)

    x0       = x0_all(:, iTraj);
    trajCol  = trajColors{iTraj};
    trajName = ['Trajectory ' num2str(iTraj)];

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %% Slow  Flow Approximation of test point
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    figure(hPhaseFig);
    hold on;

    % Integrate system
    [tSlow, ySlow] = ode45(@(t,x) SlowFlow(x,Om_separatrix(i),fhat, ...
        Doma_pp,om_squared_pp,phi1HeFex1_pp),...
        linspace(0, endTime, timeResolution),x0);

    % Postprocess solution (System is 2pi periodic in phase coordinate)
    aSlow = ySlow(:, 1); 
    ySlow(:,2) = wrapToPi(ySlow(:,2)); % ySlow(:, 2) is Theta

    % Break the line (insert NaN) wherever the wrapped phase jumps
    [a_trajPlot, th_trajPlot] = breakAtPhaseJumps(ySlow(:,1), ySlow(:,2));

    plot(a_trajPlot, th_trajPlot, '-', 'Color', trajCol, ...
        'LineWidth', 2, "DisplayName",trajName)

    % Plot initial point of integration
    scatter(x0(1), x0(2), 100, trajCol, "x", ...
        "LineWidth",2,"HandleVisibility", "off")

    % Now reconstruct the envelope of the slow flow approximation by
    % transforming back to full system:

    % Reconstruct static offset
    phi0     = interp1(a_temp(:)', transpose(Psi_temp(1:n, :)), ...
                       aSlow(:), 'pchip');
    qStatic  = aSlow(:) .* phi0;
    envUpper = qStatic;
    envLower = qStatic;

    % Reconstruct higher harmonics
    for h = 1:H
        cosIdx    = (2*h-1) * n + (1:n);
        sinIdx    = (2*h)   * n + (1:n);
        phi = interp1(a_temp(:)', transpose(Psi_temp(cosIdx, :) - ...
                               1i * Psi_temp(sinIdx, :)), aSlow, 'pchip');
        qDynamic = abs(phi) .* aSlow(:);
        envUpper = envUpper + qDynamic;
        envLower = envLower - qDynamic;
    end

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %% Reference time integration of test points
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    a0    = x0(1);
    th0   = x0(2);

    % Find initial frequency and fourier coefficients (at t=0)
    om0 = pchip(a_temp, om_temp, a0);
    Q0  = pchip(a_temp, Q_temp, a0);

    % Reconstruct initial condition's static offset
    q0  = Q0(1:n); 
    u0  = zeros(n, 1);

    % Reconstruct initial condition in higher harmonics
    for h = 1:H
        QC = Q0((2*h-1)*n + (1:n)) - 1i * Q0(2*h*n + (1:n));
        phase0 = exp(1i * h * th0);
        q0 = q0 + real(QC * phase0); 
        u0 = u0 + real(1i * h * om0 * QC * phase0);
    end

    % Build full ODEs initial condition vector
    z0  = [q0; u0]; 
    % Calculate physical forcing vector (periodicity recognized in 
    % dynamical system synthesis)
    Fex = eFex1 * forcing_amplitudes(i);

    % Construct and integrate dynamical system
    % Stiffness Matrix
    K = [k(1) + k(2), -k(2); -k(2) ,k(3) + k(2)];
    % Damping Matrix
    D = [d(1) + d(2), -d(2); -d(2) ,d(3) + d(2)];

    % Integrate System (Note that mass matrix has to be normalized
    %                                                    -> M^(-1) = M = I)
    opts = odeset('RelTol',1e-10,'AbsTol',1e-11);
    [tRef, zRef] = ode45(@(t, z) ...
                fullDynSys(t, z, Omega, Fex, K, D, nonlinear_elements), ...
                           linspace(0, endTime, timeResolution), z0, opts);

    % Plot results
    figure('Name', (['Reference vs slow flow - Level ' num2str(i) ...
                                                     ' - ' trajName])')
    hold on
    title(["Reduced vs. Full System - ", trajName])
    plot(tRef, zRef(:, 1), "k-", "DisplayName", "Reference Solution", ...
                                                           "LineWidth", .1)
    plot(tSlow, envUpper(:, 1), "g-", "DisplayName", ...
                                                 "Slow Flow")
    plot(tSlow, envLower(:, 1), "g-", "HandleVisibility", "off")
    legend

    end % Loop over trajectories

    % Remove double legend entries in the phase portrait (e.g. several
    % separatrix branches or several saddle points)
    removeDuplicateLegendEntries(hPhaseAx);

    % Draw scatter markers (fixed points, start points) on top of lines
    bringScattersToFront(hPhaseAx);

    %% Plot Frequency Amplitude Curve
    figure('Name',['Frequency Amplitude Curve - Level ' num2str(i)]);
    hold on; box on; grid on;
    plot(OmL(val&stabL)/om_lin(imod),aresp(val&stabL),'g.',...
        'DisplayName','SNMT Stable');
    plot(OmR(val&stabR)/om_lin(imod),aresp(val&stabR),'g.',...
        'HandleVisibility','off');
    plot(OmL(val&~stabL)/om_lin(imod),aresp(val&~stabL),'r.',...
        'DisplayName','SNMT Unstable');
    plot(OmR(val&~stabR)/om_lin(imod),aresp(val&~stabR),'r.',...
        'HandleVisibility','off');
    xline(Om_separatrix(i)/om_lin(imod),'-k','DisplayName',...
        'Frequency for Separatrix')
    scatter(Om_separatrix(i)/om_lin(imod)*ones(1,length(a_sep)),...
            aresp_sep,100,"magenta","filled",'Marker','pentagram',...
            'MarkerEdgeColor','k','DisplayName','Fixed Points')
    hold off;
    legend;
    % Draw scatter markers (fixed points) on top of lines
    bringScattersToFront(gca);
    title(['Forcing Amplitude: ' num2str(fhat)])
    set(gca,'xlim',[1.69 1.77]/om_lin(imod),'ylim',[0 .4]);
    xlabel('Excitation Frequency / Linear Natural Frequency')
    ylabel('Fundamental Harmonic Amplitude')
    
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% State Space functions of reduced and full system
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% State space function of slow flow equations
function dz = SlowFlow(z,Om,fhat,Doma_pp,om_squared_pp,phi1HeFex1_pp)
    % z = [amplitude; phase]
    dz = zeros(2,1);

    %
    a = z(1); th = z(2);

    phi1HFex1 = exp(-1i*th)*fhat*ppval(phi1HeFex1_pp,a);

    dz(1) = -ppval(Doma_pp,a) + 0.5/Om*imag(phi1HFex1);
    dz(2) = (ppval(om_squared_pp,a)-Om^2)/(2*Om) - ...
            real(phi1HFex1)/a/Om/2;
end

% State space function of full dynamical system
function dz = fullDynSys(t, z, Omega, Fex, k, d, nonlinear_elements)
% The persistent variables have to be cleared if system definition changes!
persistent D K n FnonLin
if isempty(D)
    K = k; D = d; n = size(K, 2); FnonLin = @(q, qDot) 0;
    for i = 1:numel(nonlinear_elements)
        element   = nonlinear_elements{i};
        direction = element.force_direction;
        exponent    = element.exponent;

        switch element.type
            % Currently only polynomial Spring and Damper are defined. If
            % System initialization changes new force laws may have to be
            % added.
            case 'polynomialSpring'
                pS = element.stiffness * direction;
                FnonLin = @(q, qDot) FnonLin(q, qDot) + ...
                                           pS * (direction' * q).^exponent;
            case 'polynomialDamper'
                pD = element.damping * direction;
                FnonLin = @(q, qDot) FnonLin(q, qDot) + ...
                                        pD * (direction' * qDot).^exponent;
        end
    end
end

% state vector
q = z(1:n);
qDot = z(n+1:end);

% state space function synthesis
dz = [qDot; (Fex*cos(Omega*t)) - (D*qDot) - (K*q) - FnonLin(q, qDot)];
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Function for Plotting
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Insert NaN rows wherever the wrapped phase th jumps by more than pi, so
% that plot() does not draw connecting lines across the phase portrait
function [a_plot, th_plot] = breakAtPhaseJumps(a, th)
    a  = a(:); th = th(:);
    isJump  = abs(diff(th)) > pi;
    newIdx  = (1:numel(a))' + [0; cumsum(isJump)];
    a_plot  = NaN(numel(a)+nnz(isJump), 1);
    th_plot = NaN(size(a_plot));
    a_plot(newIdx)  = a;
    th_plot(newIdx) = th;
end

% Move all scatter objects of an axes to the top of the stacking order.
% Called after the legend is created, so the legend order is unaffected.
function bringScattersToFront(ax)
    % Draw objects in child order (not by depth), so that the stacking
    % order determines what is drawn on top in 2D plots
    ax.SortMethod = 'childorder';

    % Objects hidden from the legend (HandleVisibility 'off', e.g. by
    % removeDuplicateLegendEntries) are not listed in ax.Children. Make
    % them temporarily visible so that they are reordered as well.
    hidden = findall(ax, '-depth', 1, 'HandleVisibility', 'off');
    % Exclude the axes itself and its title/label text objects
    hidden = hidden(hidden ~= ax & ...
        ~arrayfun(@(o) isa(o, 'matlab.graphics.primitive.Text'), hidden));
    set(hidden, 'HandleVisibility', 'on');

    objs      = ax.Children;
    isScatter = arrayfun(@(o) isa(o, 'matlab.graphics.chart.primitive.Scatter'), objs);
    ax.Children = [objs(isScatter); objs(~isScatter)]; % First = on top

    % Restore hidden state
    set(hidden, 'HandleVisibility', 'off');
end

% Hide all but the first plotted object per DisplayName from the legend
function removeDuplicateLegendEntries(ax)
    objs  = flipud(ax.Children); % Children are stored newest first
    names = {};
    for iObj = 1:numel(objs)
        if ~isprop(objs(iObj), 'DisplayName') || ...
                strcmp(objs(iObj).HandleVisibility, 'off')
            continue
        end
        name = char(objs(iObj).DisplayName);
        if any(strcmp(names, name))
            objs(iObj).HandleVisibility = 'off';
        else
            names{end+1} = name; %#ok<AGROW>
        end
    end
    % Rebuild legend so that it only shows the remaining entries
    legend(ax, 'off');
    legend(ax, 'show');
end