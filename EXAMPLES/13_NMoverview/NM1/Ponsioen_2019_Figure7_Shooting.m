%========================================================================
% DESCRIPTION: 
% Detecting isolated branches of the three-degrees-of-freedom system in 
% Ponsioen et al., NoDyn, 2019. doi: 10.1007/s11071-019-05023-4,
% based on the synthesized frequency amplitude curves according to single 
% nonlinear mode theory and the extended periodic motion concept.
%
% This script validates the synthedsized frequency-amplitude curves and 
% their stability via shooting. This may take a few minutes on a personal 
% computer.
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

% Specify range of forcing amplitudes/levels that should be investiagted
forcing_amplitudes = 3*[1e-3 2.5e-3 3e-3];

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

% SPecify analysis type to nonlinear modal anaylsis (NMA)
analysis = 'NMA';

% Analysis parameters
H           = 10;    % harmonic order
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
Psi_temp    = X_NMA(1:end-3,:);
om_temp     = X_NMA(end-2,:);
del_temp    = X_NMA(end-1,:);
log10a_temp = X_NMA(end,:);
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
%% Determine force level ranges with isolated branches
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Compute modal forcing direction along backbone of single nonlinear mode
PsiHeFex1_SNM = transpose(Psi1_NMA' * eFex1);

% Compute equivalent harmonic excitation amplitude along backbone
fhat_SNM = abs(2*del_NMA.*om_NMA.^2 .* a_NMA) ./ abs(PsiHeFex1_SNM);

% Find local minima and maxima of force level ranges
idx_minima  = find(islocalmin(fhat_SNM));
idx_maxima  = find(islocalmax(fhat_SNM));

% The smallest local minimum is the smallest forcing amplitude at which an
% isolated branch emerges and the largest local maximum is the highest
% forcing amplitude at which the isolated branch vanishes
if ~isempty(idx_minima)
    fhat_isola_min = min(fhat_SNM(idx_minima));
else
    fhat_isola_min = NaN;
end
if ~isempty(idx_maxima)
    fhat_isola_max = max(fhat_SNM(idx_maxima));
else
    fhat_isola_max = NaN;
end

% Plot force level ranges along backbone
figure('Name','Force Level Ranges')
hold on; box on; grid on;
fill([0.9*a_NMA(1) 1.1*a_NMA(end) 1.1*a_NMA(end) 0.9*a_NMA(1)],...
    [fhat_isola_min fhat_isola_min fhat_isola_max fhat_isola_max],...
    0.7*[1 1 1],'EdgeColor','k','LineStyle','--', ...
    'DisplayName','Range with Isola(s)')
plot(a_NMA,fhat_SNM,'-r','LineWidth',1.5,'DisplayName', ...
    'Single Nonlinear Mode')
HandleVisibility = 'on';
for i=1:length(forcing_amplitudes)
    yline(forcing_amplitudes(i),'-g','DisplayName', ...
        'Considered Forcing Levels', ...
        'HandleVisibility',HandleVisibility,'Alpha',1)
    HandleVisibility = 'off';
end
hold off;
legend;
xlim([a_NMA(1) a_NMA(end)])
if ~isnan(fhat_isola_max)
    ylim([0 2*fhat_isola_max])
end
set(gca,'XScale','log')
xlabel('Resonant Modal Amplitude')
ylabel('Excitation Amplitude along Backbone')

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
        AL = zeros(2);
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
        AR = zeros(2);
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

    % Find starting points of branches
    idx_start = find(diff(val)==1) + 1;

    % Intialize cell array with solutions and leading Floquet multiplier
    % used for plotting
    Om_shoot        = cell(1,length(idx_start));
    Q1_shoot        = cell(1,length(idx_start));
    bif_shoot       = cell(1,length(idx_start));
    stab_shoot      = cell(1,length(idx_start));
    
    for k = 1:length(idx_start)

        % Get initial condition at starting point based on SNMT
        OmS     = OmL(idx_start(k));
        OmE     = max(OmR(val));
        QS      = a_NMA(idx_start(k)).*Psi_NMA(:,idx_start(k));
        thS     = thL(idx_start(k));
        stabS   = stabL(idx_start(k));
        qs      = QS(1:oscillator.n); us = zeros(oscillator.n,1);
        for h = 1:H
            % Complexify
            QS_complex = ...
                QS((2*h-1)*oscillator.n + (1:oscillator.n)) - 1i*...
                QS((2*h)*oscillator.n + (1:oscillator.n));
            % Apply phase shift
            QS_complex = exp(1i*h*thS)*QS_complex;
            % Split into real and imaginary component
            QS((2*h-1)*oscillator.n + (1:oscillator.n)) = ...
                                                        real(QS_complex);
            QS((2*h)*oscillator.n + (1:oscillator.n)) = ...
                                                        -imag(QS_complex);
            
            % Time domain initial conditions
            qs = qs + QS((2*h-1)*oscillator.n + (1:oscillator.n));
            us = us + h*QS((2*h)*oscillator.n + (1:oscillator.n));
        end       
        x0 = [qs;us];

        % Number of time samples per period
        Ntd = 2^10;

        % Solve and continue w.r.t. Om
        ds      = .01;
        qscl    = max(abs(QS(oscillator.n + (1:oscillator.n)) - 1i* ...
                          QS(2*oscillator.n + (1:oscillator.n))));
        % Set options of path continuation, see above
        Sopt = struct('Dscale',[qscl*ones(size(x0));OmS],...
            'dynamicDscale',1,'reversaltolerance', ds);
        Np = 1; % we seek period-one solutions
        X_shoot = solve_and_continue(x0,...
            @(X) shooting_residual(X,oscillator,Ntd,Np,'FRF',1e-1*qscl),...
                                    OmS,OmE,ds,Sopt);
        
        % Determine fundamental harmonic amplitude and stability
        % information
        Q1_shoot{k}         = zeros(1,size(X_shoot,2));
        Om_shoot{k}         = X_shoot(end,:);
        stab_shoot{k}       = false(1,size(X_shoot,2));
        bif_shoot{k}        = zeros(1,size(X_shoot,2));

        for l=1:size(X_shoot,2)
            [~,~,~,Y,dye_dys]   = shooting_residual(X_shoot(:,l),...
                                                    oscillator,...
                                                    Ntd,Np,'FRF');
            Q_shoot             = fft(Y(1:end-1,1))/(Ntd-1);
            Q1_shoot{k}(l)      = 2*abs(Q_shoot(2));

            % Leading Floquet multiplier must be in unit circle if solution
            % is stable
            leading_floq        = eigs(dye_dys,1,'largestabs');
            stab_shoot{k}(l)    = abs(leading_floq)<1;

            % Determine bifurcation type if stability changed
            if l>1
                if stab_shoot{k}(l) ~= stab_shoot{k}(l-1)
                    arg_leading_floq = angle(leading_floq);
                    if arg_leading_floq == 0
                        % Floquet Multiplier leaves unit circle on positive
                        % real axis -> Fold bifurcation
                        bif_shoot{k}(l) = 1;
                    elseif arg_leading_floq == pi
                        % Floquet Multiplier leaves unit circle on negative
                        % real axis -> Period Doubling Bifurcation
                        bif_shoot{k}(l) = 2;
                    else
                        % Floquet Multiplier leaves unit circle as complex 
                        % conjugated pair -> Neimark-Sacker Bifurcation
                        bif_shoot{k}(l) = 3;
                    end
                end
            end      
        end
    end

    % Plot Frequency Amplitude Curve
    figure('Name',['Frequency Amplitude Curve - Level ' num2str(i)]);
    hold on; box on; grid on;
    plot(om_NMA/om_lin(imod),aresp,'-k','DisplayName','Backbone')
    plot(OmL(val&stabL)/om_lin(imod),aresp(val&stabL),'g.',...
        'DisplayName','SNMT Stable');
    plot(OmR(val&stabR)/om_lin(imod),aresp(val&stabR),'g.',...
        'HandleVisibility','off');
    plot(OmL(val&~stabL)/om_lin(imod),aresp(val&~stabL),'r.',...
        'DisplayName','SNMT Unstable');
    plot(OmR(val&~stabR)/om_lin(imod),aresp(val&~stabR),'r.',...
        'HandleVisibility','off');
    HandleVisibility = 'on';
    for k = 1:length(idx_start)
        plot(Om_shoot{k}/om_lin(imod),Q1_shoot{k},'--k',...
                        'DisplayName','Shooting',...
                        'HandleVisibility',HandleVisibility,...
                        'LineWidth',1.5);
        HandleVisibility = 'off';
    end
    hold off;
    legend;
    title(['Forcing Amplitude: ' num2str(fhat)])
    set(gca,'xlim',[1.69 1.77]/om_lin(imod),'ylim',[0 .4]);
    xlabel('Excitation Frequency / Linear Natural Frequency')
    ylabel('Fundamental Harmonic Amplitude')

    % Validate Stability Information from Shooting
    Om_shoot_mat    = cell2mat(Om_shoot);
    Q1_shoot_mat    = cell2mat(Q1_shoot);
    bif_shoot_mat   = cell2mat(bif_shoot);
    figure('Name',['Frequency Amplitude Curve - Level ' num2str(i)]);
    hold on; box on; grid on;
    HandleVisibility = 'on';
    for k = 1:length(idx_start)
        plot(Om_shoot{k}/om_lin(imod),Q1_shoot{k},'-k',...
                        'DisplayName','Shooting',...
                        'HandleVisibility',HandleVisibility);
        plot(Om_shoot{k}(stab_shoot{k})/om_lin(imod),...
             Q1_shoot{k}(stab_shoot{k}),'g.',...
                        'DisplayName','Stable',...
                        'HandleVisibility',HandleVisibility);
        plot(Om_shoot{k}(~stab_shoot{k})/om_lin(imod),...
             Q1_shoot{k}(~stab_shoot{k}),'r.',...
                        'DisplayName','Unstable',...
                        'HandleVisibility',HandleVisibility);
        HandleVisibility = 'off';
    end
    scatter(Om_shoot_mat(bif_shoot_mat==1)/om_lin(imod),...
            Q1_shoot_mat(bif_shoot_mat==1),...
            50,'b','filled','diamond','DisplayName','Fold',...
            'MarkerEdgeColor','k')
    scatter(Om_shoot_mat(bif_shoot_mat==2)/om_lin(imod),...
            Q1_shoot_mat(bif_shoot_mat==2),...
            100,'c','filled','hexagram','DisplayName','Period Doubling',...
            'MarkerEdgeColor','k')
    scatter(Om_shoot_mat(bif_shoot_mat==3)/om_lin(imod),...
            Q1_shoot_mat(bif_shoot_mat==3),...
            100,'m','filled','pentagram','DisplayName','Neimark-Sacker',...
            'MarkerEdgeColor','k')
    hold off;
    legend;
    title(['Forcing Amplitude: ' num2str(fhat)])
    set(gca,'xlim',[1.69 1.77]/om_lin(imod),'ylim',[0 .4]);
    xlabel('Excitation Frequency / Linear Natural Frequency')
    ylabel('Fundamental Harmonic Amplitude')
  
end