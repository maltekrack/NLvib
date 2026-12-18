%========================================================================
% DESCRIPTION: 
% Comparison between single nonlinear mode theory (SNMT) according to the
% extended periodic motion concept (EPMC) and spectral submanifolds (SSMs) 
% trained on data (SSMLearn).
%
% The systems consists of a single degree of freedom oscillator with 
% coordiante q and a (massless) Jenkin's element with regularized Coulomb
% friction. The errorfunction is used as a sigmoid function.
% The equations of motion are:
%
%       q'' + 2D*q' + (1-kt)*q + kt*(q-qs)  = 0
%            kt*(q-qs) + muN*erf(qs' / eps) = 0
%
% Herein, q and qs are the oscillator and slider coordinates and erfinv is
% the inverse error function. The regularization parameter eps is set to
% accureately reproduce the dynamics of the non-regularized Jenkins
% element.
%
% We first perform a nonlinear modal anaylsis according to the EPMC using
% Harmonic Balance. We then simulate test trajectories of the full system
% as well as the reduced model based on SNMT. The test trajectories are
% then fed into SSMLearn to fit SSMs and reduced order models of varying 
% order. The resulting trajectories of the reduced order model as well as
% the backbone curves are then compared to the full system and EPMC/SNMT.
%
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
addpath(genpath('../../../SRC'));
addpath(genpath('./EXT'));

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Define system
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Damping ratio of sticking mode
D = 1e-3;

% Tangential stiffness of Jenkin's Element
kt = 0.25;

% Regularization Parameter of friction law
reg = 1e-3;

% System with regularized Jenkins Element using the errorfunction
nonlinear_elements = struct('type','elasticDryFrictionErf', ...
                            'friction_limit_force',1, ...
                            'stiffness',kt,...
                            'force_direction',1,...
                            'eps',reg, ...
                            'ishysteretic',1);
system  = MechanicalSystem(1,2*D,1-kt,nonlinear_elements,[]);

% System with regularized Jenkins Element using the errorfunction
% and slider DoF included (needed for time step integration)
nonlinear_elements_slider = struct('type','erfFriction', ...
                            'friction_limit_force',1, ...
                            'stiffness',kt,...
                            'force_direction',[0;1],...
                            'eps',reg, ...
                            'ishysteretic',1);
system_reg_slider  = MechanicalSystem([1, 0;0, 0], ...
                                      [2*D, 0; ...
                                       0 , 0],...
                                      [1,-kt;...
                                      -kt, kt], ...
                                      nonlinear_elements_slider,[]);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Linear Modes
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Natural Frequency in sticking case
om_stick = sqrt((system.K + kt)/system.M);

% Natural Frequency in free sliding case
om_free = sqrt(system.K/system.M);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Nonlinear Modal Analysis using EPMC with Harmonic Balance
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Specify analysis type to nonlinear modal anaylsis (NMA)
analysis = 'NMA';

% Analysis parameters
H           = 11;    % harmonic order
N           = 2^10;  % number of time samples per period
log10a_s    = 0;     % start vibration level (log10 of modal mass)
log10a_e    = 4;     % end vibration level (log10 of modal mass)
inorm       = 1;     % coordinate for phase normalization

% Initial guess vector x0 = [Psi;om;del], where del is the modal
% damping ratio, estimate from underlying linear system
Psi_NMA     = zeros(2*H+1,1);
Psi_NMA(2)  = 1;
x0          = [Psi_NMA;om_stick;D];
qscl        = max(abs(Psi_NMA));

% Solve and continue w.r.t. Om:
ds      = .01;   % Step size
Sopt    = struct('Dscale', ...
                    [qscl*1e-2*ones(size(x0,1)-2,1);...
                    om_stick;1e-2;1e0],...
                  'dynamicDscale',1,'eps',1e-8); 
X_NMA   = solve_and_continue(x0,...
                    @(X) HB_residual(X,system,H,N,analysis,inorm),...
                    log10a_s,log10a_e,ds,Sopt);

% Interpret solver output and store as temporary variables
Psi_temp    = X_NMA(1:end-3,:);  % Real and imaginary parts of harmonic 
                                 % components of mode shape   
om_temp     = X_NMA(end-2,:);    % Natural Frequency in rad/s
del_temp    = X_NMA(end-1,:);    % Damping ratio
log10a_temp = X_NMA(end,:);      % log10 of modal amplitude
a_temp      = 10.^log10a_temp;   % Modal amplitude

% Complex mode shapes
Psi_complex = zeros(system.n*(H+1),length(a_temp)); 
Psi_complex(1:system.n,:) = Psi_temp(1:system.n,:);
for h = 1:H   
    Psi_complex(h*system.n + (1:system.n),:) = ...
        Psi_temp((2*h-1)*system.n + (1:system.n),:) - 1i*...                            
        Psi_temp((2*h)*system.n + (1:system.n),:);
end

% Compute auxiliary variable interpolation used for simulating the 
% slow flow equations
Doma = del_temp.*om_temp.*a_temp; Doma_pp = pchip(a_temp,Doma);
Psi_complex_pp = pchip(a_temp,Psi_complex);
om_pp          = pchip(a_temp,om_temp);

% Plot Natural Frequency
fig_frequency = figure('Name','Frequency');
hold on; box on;
plot(a_temp,om_temp/om_stick,'-k','DisplayName','EPMC',...
    'LineWidth',2)
set(gca,'XScale','log')
xlabel('Amplitude')
ylabel({'Natural Frequency /', 'Linear Natural Frequency'})
xlim([a_temp(1), a_temp(end)])
legend('Location','northeast')
hold off;

% Plot Damping Ratio
fig_damping = figure('Name','Damping');
hold on; box on;
plot(a_temp,del_temp*100,'-k','DisplayName','EPMC',...
    'LineWidth',2)
set(gca,'XScale','log')
xlabel('Amplitude')
ylabel('Damping Ratio in %')
xlim([a_temp(1), a_temp(end)])
legend('Location','northeast')
hold off;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Simulate trajectories with full system
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Amplitude at maximum damping
[~,idx_maxdamp] = max(del_temp);
a_maxdamp       = a_temp(idx_maxdamp);

% Initial conditions on manifold int erms of modal amplitude and phase
a0  = 2^4*a_maxdamp*[1 1];
th0 = [0 pi/2];

% Compute nitial conditions for full system
q0 = real(a0.*sum( ((1:(H+1) > 1)' * exp(1i*th0) + eye(H+1,1)).* ...
                    ppval(Psi_complex_pp,a0) ) );
u0 = -ppval(om_pp,a0).*imag(a0.*sum( ((0:H)' * exp(1i*th0)) .* ...
                            ppval(Psi_complex_pp,a0) ) );

% Response cell array
xData = cell(length(q0),2);

% Initialize figures
fig_trajectories = cell(1,length(q0));

% Compute trajectories
for i = 1:length(q0)

    % Time Vector
    T_stick = 2*pi/om_stick;
    N_T = 100;
    t   = linspace(0,N_T*T_stick,N_T*N+1);
    tau = t/T_stick;

    % Compute Response
    [q,u,fnl,Solinfo] = sim_leapfrogRegularNL(t,[q0(i);q0(i)], ...
                                        [u0(i);0],system_reg_slider,Sopt);
    
    % Assign simualted trajectories
    % We include information about
    % q(1,:) - Displacement of the oscillator
    % u(1,:) - Velocity of the oscillator
    % q(1,:)-q(2,:) - Relative Displacement between oscillator and slider
    %                 This behaves better than including the absolute
    %                 slider displacement q(2,:)
    xData{i,1}  = t;
    xData{i,2}  = [q(1,:);u(1,:);q(1,:)-q(2,:)]; 

    % Plot Trajectory
    fig_trajectories{i} = figure('Name',['Trajectory ' num2str(i)]);
    hold on; box on;
    plot(tau,q(1,:),'-k','LineWidth',1.5,'DisplayName','Full System')
    xlim([0 100])
    xlabel('Number of Sticking Periods')
    ylabel('Displacement')
    hold off;

end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Simulate trajectories with SNMT/EPMC
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Simulate slow flow equations
for i = 1:length(q0)
    
    % Define slow flow equations to instantaneous amplitude and phase
    slowflow = @(t,x) [-ppval(Doma_pp,x(1));ppval(om_pp,x(1))];
    
    % Simulate slow flow
    [~,y] = ode45(@(t,a) slowflow(t,a),t,[a0(i);th0(i)]); 
    
    % Decompose output to amplitude and instantaneous phase
    a_sf = y(:,1)'; phase = y(:,2)'; 

    % Sythesize full response
    q_sf = real(a_sf.*sum( ((1:(H+1) > 1)' * ...
                    exp(1i*phase) + ...
                    eye(H+1,1)).* ppval(Psi_complex_pp,a_sf) ) );

    % Plot
    figure(fig_trajectories{i}); hold on;
    plot(tau,q_sf,'--g','LineWidth',1.5,'DisplayName','EPMC')
    hold off;
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Compute spectral quotient
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% The spectral quotient can be computed analytically
% To this end, the linearized state space matrix A is computed as:
A = [0, 1, 0;
    -1, -2*D, kt;
    reg*kt*sqrt(pi)/2, 0 , -reg*kt*sqrt(pi)/2];

% The real parts of its eigenvalues and the spectral quotient are:
lamre = real(eig(A));
Sigma = ceil(min(lamre)/max(lamre));
disp(['Theoretical spectral quotient: ' num2str(Sigma)])

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Fit SSM
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Considered Polynomial orders of SSM based on spectral quotient
SSMorder_all = Sigma + [0, 4, 8];

% Colors for plot
col = cool(length(SSMorder_all));

% Delete first period where slider coordinate is not on manifold yet
yData = sliceTrajectories(xData, [2*pi/om_free t(end)]);

for i = 1:length(SSMorder_all)

    % Assign order
    SSMorder = SSMorder_all(i);
    ROMorder = SSMorder_all(i);
    
    % Fit SSM
    % No embedding neeeded as information about all states is supplied
    % Dimension of the SSM is two (displacement and velocity of oscillator)
    IMInfo = IMGeometry(yData, 2*system.n, SSMorder);
    
    % Get reduced coordinates
    etaData = projectTrajectories(IMInfo, yData);

    % Obtain normal for equations
    RDInfo = IMDynamicsFlow(etaData, 'R_PolyOrd', ...
                            ROMorder,'style', 'normalform',...
                            'MaxIter',1e4,...
                            'MaxFunctionEvaluations',1e4);
    
    % Plot trajectories and SSM
    plotSSMWithTrajectories(IMInfo, [1,2,3], yData);
    xlabel('Displacement')
    ylabel('Velocity')
    zlabel({'Relative Displacement','Mass and Slider'})
    
    % Compute response of reduced order model
    [yRec, uRec, wRec] = advect(IMInfo, RDInfo, yData);

    % Compare trajectories to full system and EPMC for highest SSM order
    if i == length(SSMorder_all)
        for n = 1:length(a0)
            figure(fig_trajectories{n}); 
            hold on;
            plot(yRec{n,1}/T_stick,yRec{n,2}(1,:),...
                '-.r','LineWidth',1.5,'DisplayName',...
                ['SSM Order ' num2str(SSMorder)])
            legend('Location','northeast')
            hold off;
        end
    end

    % Use first cooridnate for amplitude
    amplitudeFunction = @(x) x(1,:);
    
    % Compute backbone
    zData   = transformTrajectories(RDInfo.inverseTransformation.map, ...
                                    etaData);
    rhoMax  = abs(zData{end,2}(1,1));   
    BBCInfo = backboneCurves(IMInfo, RDInfo, amplitudeFunction, ...
                             rhoMax, 'Hz');
    
    % Plot comparison to EPMC Backbone for natural frequency
    figure(fig_frequency);
    hold on;
    plot(BBCInfo.amplitude,BBCInfo.frequency/om_stick, ...
        'LineWidth',1.5,'Color',col(i,:),'DisplayName',...
        ['SSM Order ' num2str(SSMorder)])
    hold off;
    
    % Plot comparison to EPMC Backbone for damping
    figure(fig_damping);
    hold on;
    plot(BBCInfo.amplitude,-BBCInfo.damping./BBCInfo.frequency*100, ...
        'LineWidth',1.5,'Color',col(i,:),'DisplayName',...
        ['SSM Order ' num2str(SSMorder)])
    hold off;

end