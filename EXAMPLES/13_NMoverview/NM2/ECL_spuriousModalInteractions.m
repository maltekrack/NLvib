%========================================================================
% DESCRIPTION: 
% Investigation of the dynamics of a cantilevered beam with a cubic spring
% at its free end, undergoing harmonic excitation. The system exhibits
% resonant modal interactions. This example shows that the nonlinear modal
% anaylsis of the damped system according to the EPMC eliminates spurious
% modal interactions which are only visible in the conservative backbone.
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
%% Define mechanical structure
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Properties of the beam
len         = .5303;                    % length
height      = .0185;                    % height in the bending direction
thickness   = .0140;                    % thickness in the third dimension
E           = 2.1e11;                   % Young's modulus
m           = 1.07;                     % mass
rho         = m/(len*height*thickness); % density
BCs         = 'clamped-free';           % constraints

% Specify damping ratio of resonant mode
D1 = 2e-3;

% Setup one-dimensional finite element model of an Euler-Bernoulli beam
n_nodes = 100; % number of equidistant nodes along length
beam    = FE_EulerBernoulliBeam(len, height, thickness, E, rho, BCs, ...
                                                                  n_nodes);

% Apply cubic spring element at free end in Translational direction
inode   = n_nodes;
dir     = 'trans';
knl     = 6e9;
add_nonlinear_attachment(beam,inode,dir,'cubicSpring','stiffness',knl);

% Define harmonic forcing
xiex    = 2/3;  % Define where forcing shall be applied 
                % (0 = clamped support, 1 = free end)
inode   = round(xiex*(n_nodes-1))+1; % node where force is applied
dir     = 'trans';
Fex1    = 1;
add_forcing(beam,inode,dir,Fex1);

% Craig-Bampton reduction
IB  = find(beam.nonlinear_elements{1}.force_direction); % Boundary DOFs
Nm  = 5; % Number of fixed interface modes considered in CB reduction
CB  = CMS_ROM(beam,IB,Nm,'CB');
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

% Mode to be analyzed
imod = 1;

% Solve linear eigenvalue problem
[PHI_lin,OM2] = eig(BEAM_CB.K, BEAM_CB.M);

% Extract and sort eigenfrequencies
om_lin        = sqrt(diag(OM2));
[om_lin,ind]  = sort(om_lin); 
PHI_lin       = PHI_lin(:, ind);

% mass normalize eigenvectors
PHI_lin = PHI_lin./...
          repmat(sqrt(diag(PHI_lin'*BEAM_CB.M*PHI_lin))', ...
          size(PHI_lin, 1), 1);

% Linear reference mode including damping
om_lin1 = om_lin(imod);
phi     = PHI_lin(:, imod);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Nonlinear modal analysis of undamped structure
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Analysis Type: Nonlinear Modal Analysis
analysis = 'NMA';

% Analysis parameters
H        = 13;      % harmonic order
N        = 4*H+1;   % number of time samples per period,
                    % cf. Appendix A in 
                    % https://doi.org/10.1016/j.ymssp.2019.106503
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
X_HB_D0 = solve_and_continue(x0, ...
                 @(X) HB_residual(X, BEAM_CB, H, N, analysis, inorm, fscl),...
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

% Stiffness-proportional damping to achieve desired damping ratio of
% relevant mode
propD = 2*D1/om_lin(1)*BEAM_CB.K;
BEAM_CB.D = propD;

% Update initial guess
x0  = [Psi; om_lin1; D1];

% Solve and continue w.r.t. Om
% Use the same parameters as in undamped case
X_HB  = solve_and_continue(x0,...
            @(X) HB_residual(X, BEAM_CB, H, N, analysis, inorm, fscl),...
                                             log10a_s, log10a_e, ds, Sopt);

% Interpret solver output
Psi_HB    = X_HB(1:end-3, :);
om_HB     = X_HB(end-2, :);
del_HB    = X_HB(end-1, :);
log10a_HB = X_HB(end, :);
a_HB      = 10.^log10a_HB;
Q_HB      = Psi_HB.*repmat(a_HB, size(Psi_HB, 1), 1);
Psi1_HB   = (Psi_HB(n+(1:n), :)-1i*Psi_HB(2*n+(1:n), :));

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Illustrate NMA Results
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Modal frequency vs. amplitude
a_phtip    = abs(a_HB'.*(transpose(Psi_HB(n+(1:n), :) - ...
                                           1i*Psi_HB(n+n+(1:n), :))*wtip));
a_phtip_D0 = abs(a_HB_D0'.*(transpose(Psi_HB_D0(n+(1:n),:) - ...
                                         1i*Psi_HB_D0(n+n+(1:n),:))*wtip));

% Natural Frequency
figure('Name','Frequency - NMA'); 
hold on; box on;
plot(a_phtip_D0/len, om_HB_D0/om_lin1, 'k-', ...
    'LineWidth',1.5,'DisplayName','Conservative');
plot(a_phtip/len, om_HB/om_lin1, 'g--', ...
    'LineWidth',1.5,'DisplayName','Damped');
hold off;
xlabel('Amplitude at Tip / Length');
ylabel({'Natural Frequency /', 'Linear Natural Frequency'});
legend('LOCATION','SE');
ylim([1 max(om_HB_D0)/om_lin1])
xlim([0 1.1*max(a_phtip_D0/len)]); 

% Damping ratio
figure('Name','Damping - NMA');
hold on; box on;
plot(a_phtip/len, del_HB*1e2,'LineWidth',1.5,'DisplayName','NMA');
yline(D1*1e2,'--k','Alpha',1,'DisplayName','Linear')
hold off;
xlabel('Amplitude at Tip / Length');
ylabel('Modal Damping Ratio in %');
legend('LOCATION','NE');
ylim([0 inf])
xlim([0 inf]); 

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Identify Harmonic and Modal Contributions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Calculate period averaged modal energy
E = zeros(n, H, size(om_HB, 2));
for h=1:H
    % Extract Complex Fourier Coefficients from HB
    Qh       = Q_HB(n*(2*h-1)+(1:n), :) - 1i*Q_HB(n*(2*h-1)+n+(1:n), :);
    % Project harmonics onto linear modal coordinates
    Qhmod    = PHI_lin'*BEAM_CB.M*Qh;
    % Calculate period averaged modal energies per mode
    E(:,h,:) = 1/4*((h*repmat(om_HB,n, 1)).^2 + ...
                repmat(om_lin(:), 1, size(om_HB, 2)).^2 ) .* abs(Qhmod).^2;
end

% Find frequency points where each mode/harmonic's energy ratio exceeds 
% threshold
energyRatioThreshold     = 1; 
energyRatioContributions = sum(E ./ repmat(E(1, 1, :), n, H, 1) > ...
                               energyRatioThreshold, 3);
[modeIdx, harmonicIdx]   = find(energyRatioContributions >= 1);

% Reference energy of fundamental harmonic of mode 1
E_ref                      = E(1, 1, :);

% Plot modal Energies of relevant modes (normalized to mode-1 fundamental)
figure('Name','Modal and Harmonic Energy'); 
hold on; box on;
legstr = cell(length(modeIdx), 1);
for i=2:length(modeIdx)
    plot(a_phtip/len, squeeze(E(modeIdx(i), harmonicIdx(i), :)./E_ref),...
        'LineWidth',1.5,'DisplayName', ...
        ['m=' num2str(modeIdx(i)) ', h=' num2str(harmonicIdx(i))]);
end
yline(energyRatioThreshold,'--k','Alpha',1,'DisplayName','Threshold')
legend
set(gca, 'xscale', 'lin', 'yscale', 'log');
ylim([1e-2 inf])
xlim([0 inf]);
xlabel('Amplitude at Tip / Length');
ylabel('E(m,h)/E(1,1)');

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Frequency Response Curves with Single Nonlinear Mode
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Define forcing amplitudes
F = [40 100 1e3];

% Interpolate results of NMA and ensure monotonicity
s_amplitude = cumtrapz(abs(diff(a_HB)));
s_amplitude = s_amplitude/s_amplitude(end);
s_grid      = linspace(0, 1, 1e5);
a           = interp1(s_amplitude, a_HB(2:end), s_grid);
om          = interp1(s_amplitude, om_HB(2:end), s_grid, 'pchip');
del         = interp1(s_amplitude, del_HB(2:end), s_grid, 'pchip');
Psi         = transpose(interp1(s_amplitude, ...
                            transpose(Psi_HB(:, 2:end)), s_grid, 'pchip'));
aresp       = interp1(s_amplitude, a_phtip(2:end), s_grid, 'pchip');
Psi1        = (Psi(n+(1:n), :) - 1i*Psi(2*n+(1:n), :));

% Create figure array
FRC_figs   = cell(1,length(F));

% Loop through forcing levels
for i=1:length(F)
    Fex1 = wex*F(i);
    Gam = abs(Psi1'*Fex1)'; % modal forcing amplitude
    rad = (Gam./a).^2 - om.^4.*(1-(1-2*del.^2).^2); %  inner radicand

    % amplitude-frequency curve left of the backbone
    OmL = sqrt(om.^2.*(1-2*del.^2) - sqrt(rad));

    % amplitude-frequency curve right of the backbone
    OmR = sqrt(om.^2.*(1-2*del.^2) + sqrt(rad));

    % Check if OmL is real and omit instances where not
    % Note that if imag(OmL)==0, then imag(OmR)==0
    val = imag(OmL)==0;

    % Get Initial conditions on isola
    if i == 2
        idx_isola = round(mean([find(diff(val)==1,1,"last")+1,...
                            find(diff(val)==-1,1,"last")]));
        Om_isola  = OmL(idx_isola);
        phi1HFex1 = Psi1(:,idx_isola)'*Fex1;
        th_isola = angle(phi1HFex1./(- Om_isola^2 + ...
                             1i*2*Om_isola.*del(idx_isola).*om(idx_isola) + ...
                             om(idx_isola).^2 ));
        Q0_isola = a(idx_isola)*Psi(:,idx_isola);
        for h = 1:H
            QC = Q0_isola((2*h-1)*n + 1:n) - 1i*...
                 Q0_isola(2*h*n + 1:n);
            QC = QC*exp(1i*th_isola);
            Q0_isola((2*h-1)*n + 1:n) = real(QC);
            Q0_isola(2*h*n + 1:n) = -imag(QC);
        end
    end

    % Plot results
    FRC_figs{i} = figure('Name',['FRC - Forcing level ' num2str(i)]); 
    hold on; box on; grid on;
    lstyl = 'g.';
    plot(OmL(val)/om_lin1, aresp(val)/len,lstyl,'DisplayName',...
        'Single Nonlinear Mode');
    plot(OmR(val)/om_lin1, aresp(val)/len,lstyl, ...
        'HandleVisibility','off');
    plot(om/om_lin(imod), aresp/len, 'k-','DisplayName','Backbone');
    xlim([0  1.1*max(OmR(val))/om_lin1])
    ylim([0 1.1*max(aresp(val))/len])
    hold off;
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Validate Frequency Response Curves with Harmonic Balance
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Loop through forcing levels
for i=1:length(F)
    analysis = 'FRF';

    % Define scaled forcing vector
    Fex1     = wex*F(i);
    BEAM_CB.Fex1 = Fex1;
    
    % Define start and end frequency
    % Define start and end frequency
    if i == 3
        Om_s = 4*om_lin1;
    elseif i == 2
        Om_s = 3.5*om_lin1;
    else
        Om_s = 3*om_lin1;
    end
    Om_e =  .5*om_lin1;
    
    % Initial guess (from underlying linear system)
    Fex1 = BEAM_CB.Fex1;
    Q1   = (-Om_s^2*BEAM_CB.M + 1i*Om_s*BEAM_CB.D + BEAM_CB.K)\Fex1;
    qscl = max(abs(Q1));
    x0   = zeros((2*H+1)*size(Q1,1), 1);
    x0(size(Q1,1)+(1:2*size(Q1,1))) = [real(Q1); -imag(Q1)];
    
    % Solve and continue w.r.t. Om
    % Adjust DScale and Reversal Tolerance based on forcing level
    ds = 2;
    if i==length(F)
        Sopt = struct('flag', 1, 'stepadapt', 1, 'dynamicDscale', 1, ...
       'Dscale', [1e1*qscl*ones(size(x0));Om_s], ...
       'reversaltolerance', inf,'stepmax',2000);
    else
        Sopt = struct('flag', 1, 'stepadapt', 1, 'dynamicDscale', 1, ...
                                  'Dscale',[1e2*qscl*ones(size(x0));Om_s]);
    end    
    X_HB = solve_and_continue(x0, ...
                           @(X) HB_residual(X, BEAM_CB, H, N, analysis),...
                           Om_s, Om_e, ds, Sopt);
    
    % Interpret solver output
    OM_HB      = X_HB(end, :);
    Q_HB       = X_HB(1:end-1, :);
    a_phtip_HB = abs((transpose(Q_HB(n+(1:n), :) - ...
                                1i*Q_HB(n+n+(1:n), :))*wtip));

    % Plot FRF curve for respective forcing level
    figure(FRC_figs{i}); hold on;
    plot(OM_HB/om_lin(imod), a_phtip_HB/len, 'k--','LineWidth',1.5,...
        'DisplayName','Full System');
    legend('Location','NW');
    hold off;
    xlabel('Excitation Frequency / Linear Natural Frequency')
    ylabel('Amplitude at Tip / Length');
    
    % Validate and plot isola if applicable
    if i == 2
        Om_s    = Om_isola;
        x0      = Q0_isola;
        qscl = max(abs(Q0_isola));
        Sopt = struct('flag', 1, 'stepadapt', 1, 'dynamicDscale', 1, ...
            'reversaltolerance', inf,...
                                  'Dscale',[1e1*qscl*ones(size(x0));Om_s]);
        X_HB    = solve_and_continue(x0, ...
                       @(X) HB_residual(X, BEAM_CB, H, N, analysis),...
                       Om_s, Om_e, ds, Sopt);

        OM_HB_isola     = X_HB(end, :);
        Q_HB            = X_HB(1:end-1, :);
        a_phtip_isola   = abs((transpose(Q_HB(n+(1:n), :) - ...
                                1i*Q_HB(n+n+(1:n), :))*wtip));

        figure(FRC_figs{i}); hold on;
        plot(OM_HB_isola/om_lin(imod), a_phtip_isola/len, 'k--', ...
            'LineWidth',2,'HandleVisibility','off');
    end
end