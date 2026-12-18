%========================================================================
% DESCRIPTION:
% Investigation of the dynamics of a cantilevered Euler-Bernoulli beam
% with Jenkins element, similar (!) to the one experimentally studied in
% Scheel et al., JSV, 2020. doi: 10.1016/j.jsv.2020.115580. Depending on
% the location of the Jenkins element, the nonlienar mode either exhibits
% mode warping or resonant modal interactions.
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
%% Build FE Model of the Beam
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% properties of the beam
len         = .710;             % length
height      = .05;              % height in the bending direction
thickness   = .06;              % thickness in the third dimension
E           = 210e9*0.6725;     % Young's modulus
rho         = 7850;             % density
BCs         = 'clamped-free';   % constraints
n_nodes     = 15;               % number of equidistant nodes along length

% Create FE Model
beam = FE_EulerBernoulliBeam(len,height,thickness,E,rho,BCs,n_nodes);

% Number of Dofs
n = beam.n;  

% Define properties of elastic dry friction (Jenkins) element
kt      = 1e7;              % tangential stiffness
muN     = 106;              % limit friction force
dir     = 'trans';          % transverse direction

% Define location of Jenkins element in terms of the pocket:
inode_nl   = 14;               % ~6th pocket        

% Add nonlinear attachment to FE Model
add_nonlinear_attachment(beam,inode_nl,dir,'elasticDryFriction',...
            'stiffness',kt,'friction_limit_force',muN,'ishysteretic',1);

% vector recovering deflection at nonlinearity location
T_nl = beam.nonlinear_elements{1}.force_direction';

% Add harmonic unit forcing at beam's tip
inode_ex    = ceil(n_nodes/2);          % Node at center of beam
add_forcing(beam,inode_ex,dir,1);       % Add to beam

% Vector recovering deflection at forcing location
idof_ex     = find_coordinate(beam,inode_ex,'trans');  
T_ex        = double(1:n == idof_ex);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Create reduced model
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

ROMmodes    = 4;            % Number of fixed-interface normal mode
idof_nl     = find(T_nl);   % Get index of nonlinear DoF 
ROM         = CMS_ROM(beam,idof_nl,ROMmodes,'CB'); % Craig-Bampton Model

% Update number of DoFs
n = ROM.n;

% Transformation matrix ROM coordinates to nonlinearity location
T_nl_ROM    = T_nl * ROM.T;

% Transformation matrix ROM coordinates to forcing location
T_ex_ROM    = T_ex * ROM.T;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Linear Modal Analysis and Damping Definition
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Sticking-Slider Modes
w               = ROM.nonlinear_elements{1}.force_direction;
[PHI_stick,OM2] = eig(ROM.K+kt*(w*w'),ROM.M);
om_stick        = sqrt(diag(OM2));
% Sort and mass-normalize
[om_stick,ind]  = sort(om_stick); PHI_stick = PHI_stick(:,ind);
PHI_stick       = PHI_stick./...
                    repmat(sqrt(diag(PHI_stick'*ROM.M*PHI_stick)'),n,1);

% Define uniform modal damping of sticking slider modes
D               = 5e-3;                 % modal damping ratio
PHI_stick_inv   = PHI_stick' * ROM.M;   % Inverse modal matrix   
ROM.D           = PHI_stick_inv' * diag(2*D*om_stick) * PHI_stick_inv;

% Free-Slider Modes
[Psi_free,lam_free] = polyeig(ROM.K,ROM.D,ROM.M);
% Only consider every other eigenvalue as they are complex conjugated
lam_free = lam_free(1:2:end); Psi_free = Psi_free(:,1:2:end);
om_free  = abs(lam_free);
% Sort and mass-normalize
[om_free,ind]  = sort(om_free); Psi_free = Psi_free(:,ind);
Psi_free       = Psi_free./...
                  repmat(sqrt(real(diag(Psi_free'*ROM.M*Psi_free)')),n,1);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Nonlinear modal analysis using harmonic balance
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Analysis parameters
analysis = 'NMA';
imod     = 1;          % Mode to be analyzed
H        = 9;          % Harmonic truncation order    
N        = 2^10;       % number of time samples per period in AFT
inorm    = 1+imod;     % coordinate for phase normalization
log10a_s = -5.1;       % start vibration level (log10 of modal mass)
log10a_e = 0;          % end vibration level (log10 of modal mass) 
ds       = .01;        % Step size
dsmin    = 1e-5;       % Minimum step size
dsmax    = 0.01;       % Maximum step size

% Initial guess vector x0 = [Psi;om;del], where del is the modal
% damping ratio, estimate from underlying linear system (sticking)    
om_lin          = om_stick(imod);           % Linear natural frequency
phi             = PHI_stick(:,imod);        % Linear mode shape
Psi             = zeros((2*H+1)*n,1);
Psi(n+(1:n))    = phi;
x0              = [Psi;om_lin;D];
qscl            = max(abs((Psi)));
fscl            = mean(abs(ROM.K*phi));

% Solve and continue w.r.t. Om
Sopt    = struct('flag',1,'stepadapt',1,'dynamicDscale',1,...
                      'Dscale',[qscl*ones(size(Psi));om_lin;1e-1;1e0],...
                      'dsmin',dsmin,'dsmax',dsmax,'stepmax',1e4);
X_NMA   = solve_and_continue(x0, @(X) HB_residual(X,ROM,H,N, ...
                                            analysis,inorm,fscl),...
                                            log10a_s,log10a_e,ds,Sopt);

% Interpret solver output
Psi_NMA     = X_NMA(1:end-3,:);
om_NMA      = X_NMA(end-2,:);
del_NMA     = X_NMA(end-1,:);
log10a_NMA  = X_NMA(end,:);
a_NMA       = 10.^log10a_NMA;

% Interpolate onto fine grid
a       = logspace(log10(a_NMA(1)),log10(a_NMA(end)),1e4);
om      = pchip(a_NMA,om_NMA,a);
del     = pchip(a_NMA,del_NMA,a);
Psi     = pchip(a_NMA,Psi_NMA,a);
Psi1    = Psi(n+(1:n),:) - 1i*Psi(2*n+(1:n),:);

% Fundamental harmonic amplitude at tip
qtip_NM =  T_ex_ROM*(repmat(a,[n,1]) .* abs(Psi1));

% Find maximum and potential minimum for phase portrait plot
[~,idx_localmax] = max(del);
idx_localmin     = find(islocalmin(del) & del>2*D);

% Plot Natural Frequency
figure('Name','Natural Frequency');
hold on; box on;
plot(qtip_NM/len,om/om_lin,'-g','DisplayName','EPMC','LineWidth',2);
xline(qtip_NM(idx_localmax)/len,'-k','LineWidth',1, ...
    'HandleVisibility','on','Alpha',1,...
    'DisplayName','Maximum Damping Ratio')
if ~isempty(idx_localmin)
    xline(qtip_NM(idx_localmin)/len,'--k','LineWidth',1, ...
    'HandleVisibility','on','Alpha',1,...
    'DisplayName','Local Minimum of Damping Ratio')
end
set(gca,'XScale','log')
xlim([qtip_NM(1) qtip_NM(end)]/len)
ylim([0.9*min(om/om_lin) 1.1])
xlabel('Amplitude at Tip / Length')
ylabel({'Natural Frequency /','Linear Natural Frequency'})
legend('Location','NE')
hold off;

% Plot Damping Ratio
figure('Name','Damping Ratio');
hold on; box on;
plot(qtip_NM/len,del*100,'-g','DisplayName','EPMC','LineWidth',2);
xline(qtip_NM(idx_localmax)/len,'-k','LineWidth',1, ...
    'HandleVisibility','on','Alpha',1,...
    'DisplayName','Maximum Damping Ratio')
if ~isempty(idx_localmin)
    xline(qtip_NM(idx_localmin)/len,'--k','LineWidth',1, ...
    'HandleVisibility','on','Alpha',1,...
    'DisplayName','Local Minimum of Damping Ratio')
end
set(gca,'XScale','log')
xlim([qtip_NM(1) qtip_NM(end)]/len)
ylim([0.6*D*100 1.1*max(del)*100])
xlabel('Amplitude at Tip / Length')
ylabel('Damping Ratio in %')
legend('Location','NE')
hold off;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Phase portrait at nonlinearity location
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Coulomb Slider vs. Tip Displacement for different amplitudes before the
% modal interaction, which occurs roughly at the local minimum of the
% damping ratio

% Initialize Amplitudes for plot
idx_a   = round(linspace(1115,idx_localmin,4));

% Initialize plot
figure_phase = figure('Name','Phase Portraits');
hold on; box on;
xlabel('Slider Displacement / Length')
ylabel({'Tip Displacement / Length'})
colors  = cool(length(idx_a));

% Loop through amplitudes
for i = 1:length(idx_a)
    % Recover Coordinates
    [qnl,qsl] = Recover_Slider_Displacement(a(idx_a(i))* ...
                                            Psi(:,idx_a(i)),H,1e4,ROM);
    plot(qsl/len,qnl/len,'-','LineWidth',1.5,'Color',colors(i,:))
end
hold off;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Analyze modal harmonic energy contributions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Initialize modal harmonic energies
E = zeros(n,length(a),H);

% Loop through harmonics
for h = 1:H

    % Complex amplitude of h-th harmonic of nonlinear mode shape
    Psi_complex = Psi((2*h-1)*n + (1:n) , :) - 1i*...
                      Psi(2*h*n + (1:n) , :);

    % Transform to linear modal coordinates
    eta = PHI_stick_inv * Psi_complex;

    % Compute modal harmonic energies
    E(:,:,h) = 0.25*(repmat(h*om.^2,[n,1]) + ...
                    repmat(om_stick.^2,[1,length(a)])).*abs(eta).^2;

end

% Permute to have mode and harmonic order along first dimension
E = permute(E,[1 3 2]);

% Set threshold for modal harmonic contributions
threshold = 5e-2;

% Detect modal harmonics that exceed the threshold
[m_int, h_int] =  find(sum(E./repmat(E(imod,1,:),[n,h,1]) > threshold,3));

% Exclude resonant mode
h_int = h_int(m_int~=imod); m_int = m_int(m_int~=imod);

% Plot contributions that exceed threshold
if ~isempty(h_int)

    color = winter(length(h_int));

    figure('Name','Modal Harmonic Energy Contributions');
    hold on; box on;
    yline(threshold,'-r','DisplayName','Threshold','Alpha',1,'LineWidth',1)
    for h = 1:length(h_int)
        plot(qtip_NM/len,squeeze(E(m_int(h),h_int(h),:)./E(imod,1,:)),...
            'LineWidth',1.5,'Color',color(h,:),...
            'DisplayName',['m=' num2str(m_int(h)) ' ; h=' num2str(h_int(h))])
    end
    xline(qtip_NM(idx_localmax)/len,'-k','LineWidth',1, ...
        'HandleVisibility','on','Alpha',1,...
        'DisplayName','Maximum Damping Ratio')
    if ~isempty(idx_localmin)
        xline(qtip_NM(idx_localmin)/len,'--k','LineWidth',1, ...
        'HandleVisibility','on','Alpha',1,...
        'DisplayName','Local Minimum of Damping Ratio')
    end
    legend('Location','SE');
    set(gca,'XScale','log','YScale','log')
    xlim([qtip_NM(1) qtip_NM(end)]/len)
    ylim([1e-4 1])
    xlabel('Amplitude at Tip / Length')
    ylabel('Modal Harmonic Energy - E(m,h)/E(p,1)')
    hold off;

end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Compute forced response curve
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Select forcing amplitudes and copy forcing directions
fhat        = [20,100,200]; 
beamFex     = beam.Fex1;
ROMFex      = ROM.Fex1;

% Loop through forcing amplitudes
for i = 1:length(fhat)

    % Assign Forcing
    beam.Fex1   = fhat(i)*beamFex;
    ROM.Fex1    = fhat(i)*ROMFex;
    
    % Synthesize with SNMT
    Gam = abs(Psi1'*ROM.Fex1)'; % modal forcing amplitude
    rad = (Gam./a).^2 - om.^4.*(1-(1-2*del.^2).^2); %  inner radicand
    
    % amplitude-frequency curve left of the backbone
    OmL = sqrt(om.^2.*(1-2*del.^2) - sqrt(rad));
    
    % amplitude-frequency curve right of the backbone
    OmR = sqrt(om.^2.*(1-2*del.^2) + sqrt(rad));
    
    % Check if Om is real
    valL = imag(OmL)==0; valR = imag(OmR)==0;
    qtipL = qtip_NM; qtipL(~valL) = NaN;  OmL(~valL) = NaN;
    qtipR = qtip_NM; qtipR(~valR) = NaN;  OmR(~valR) = NaN;
    
    % Plot results
    figure_frc(i) = figure('Name',['FRC ' num2str(i)]); 
    hold on; box on;
    plot([1 om/om_lin], [0, qtip_NM]/len, 'k-','DisplayName','Backbone');
    plot(real(OmL)/om_lin, qtipL/len,'-g','DisplayName',...
        'SNMT','LineWidth',2);
    plot(real(OmR)/om_lin, qtipR/len,'-g', ...
        'HandleVisibility','off','LineWidth',2);
    hold off;
    

    % Compute forced response curve with harmonic balance
    
    % Analysis parameters
    analysis    = 'FRF';        % analysis type
    Om_s        = om_lin*.2;    % start frequency
    Om_e        = om_lin*1.5;   % end frequency   
    ds          = 0.1;          % Step size
    % Initial guess (solution of underlying linear system)
    Q1              = (-Om_s^2*ROM.M + 1i*Om_s*ROM.D + ROM.K)\ROM.Fex1;
    x0              = zeros((2*H+1)*length(Q1),1);
    x0(n+(1:2*n))   = [real(Q1);-imag(Q1)];  
    
    % Solve and continue w.r.t. Om
    Sopt    = struct('flag',1,'stepadapt',1,'dynamicDscale',1, ...
                    'Dscale',[1e-2*ones(size(x0));Om_s],...
                    'dsmin',1e-4,'dsmax',5,'stepmax',1e4);
    X_HB    = solve_and_continue(x0,@(X) HB_residual(X,ROM,H,N,analysis),...
                                                     Om_s,Om_e,ds,Sopt);
    
    % Interpret solver output
    Om          = X_HB(end,:);
    qtip_FRC    = abs(T_ex_ROM*(X_HB(n+(1:n),:)-1i*X_HB(2*n+(1:n),:)));
    
    % Add to FRC plot
    figure(figure_frc(i))
    hold on;
    plot(Om/om_lin, qtip_FRC/len,'k--','DisplayName',...
        'HB','LineWidth',2,'DisplayName','Full System');
    xlim([0.4  1.3])
    ylim([0 1.1*max(qtipL)/len])
    ylabel('Amplitude at Tip / Length')
    xlabel('Excitation Frequency / Linear Natural Frequency')
    legend('Location','NE')
    hold off;

end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Helper Function to Recover Slider Force
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [qnl,qsl] = Recover_Slider_Displacement(X,H,N,ROM)

% Implicit treatment of slider according to 'HB_nonlinear_forces_AFT'

% Conversion from sine-cosine to complex-exponential representation
n  = ROM.n;
I0 = 1:n; ID = n+(1:H*n);
IC = n+repmat(1:n,1,H)+n*kron(0:2:2*(H-1),ones(1,n)); 
IS = IC+n;
Q = zeros(n*(H+1),1); 
Q(I0) = X(I0);
Q(ID) = X(IC)-1i*X(IS);

% Specify time samples along period
tau = (0:2*pi/N:2*pi-2*pi/N)'; tau = [tau;tau+2*pi;4*pi];

% Determine force direction associated with nonlinear element
w = ROM.nonlinear_elements{1}.force_direction;
W = kron(eye(H+1),w);

% Apply inverse discrete Fourier transform
H_iDFT  = exp(1i*tau*(0:H));
qnl     = real(H_iDFT*(W'*Q));

% Set stiffness of elastic dry friction element (aka
% Jenkins element)
k   = ROM.nonlinear_elements{1}.stiffness;
fc  = ROM.nonlinear_elements{1}.friction_limit_force;

% Initialize slider position
qsl = zeros(size( qnl ));

% Iterative computation of force
for ij = 2:length(qsl)
    
    % Predictor step
    fnl= k*( qnl(ij) - qsl(ij-1) );
    
    % Corrector step
    if(abs(fnl) >= fc)
        fnl     = fc*sign(fnl);
        qsl(ij) = qnl(ij) - fnl/k;
    else
        qsl(ij) = qsl(ij-1);
    end
end

% Truncate to output to steady state hysteresis
qsl = qsl((N+1):end); qnl = qnl((N+1):end);
         
end