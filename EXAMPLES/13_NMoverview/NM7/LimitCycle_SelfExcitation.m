%========================================================================
% DESCRIPTION:
% Revealing coexisiting limit cycle osclliations of the
% three-degrees-of-freedom system in 
% Jahn et al., CompStruc, 2020. doi: 10.1016/j.compstruc.2019.106139,
% by continuing the nonlinear mode and detecting zero crossings of the
% damping ratio. 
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
%% Define system
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% System parameters
mu      = .65;  
klin    = 10;
kx      = 20;
ky      = 20;
kz      = 100;
d       = 0.02*10^(-1/3);
dx      = d;
dy      = d;
dz      = d;
dlin    = .02;
m       = 1;
m1      = 1;

% System Matrices      
M       = diag([m m m1]);
D       = [dx+dlin/2 dlin/2 -dlin/sqrt(2); ...
            dlin/2 dy+dlin/2 -dlin/sqrt(2); ...
            -dlin/sqrt(2) -dlin/sqrt(2) dz+dlin];
K       = [kx+klin/2 klin/2-mu*ky -klin/sqrt(2); ...
            klin/2 ky+klin/2 -klin/sqrt(2); ...
            -klin/sqrt(2) -klin/sqrt(2) kz+klin];

% Add cubic spring
knl = 5;
nonlinear_elements = struct('type','cubicSpring',...
                            'force_direction',[-1/sqrt(2);-1/sqrt(2);1],...
                            'stiffness',knl);

% Build Mechanical System
% Stiffness Matrix is unassigned for now
model = MechanicalSystem(M,D,K,nonlinear_elements);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Linear Modal Analysis
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Determine linear eigenvalues and -vectors
[Phi,lam] = polyeig(model.K,model.D,model.M);

% Take only eigenvalues with positive imaginary part (rest is mirrored)
Phi = Phi(:,imag(lam)>0);
lam = lam(imag(lam)>0);

% Determine frequency and damping ratio
omlin = abs(lam);
Dlin = -real(lam)./abs(lam);

% Sort with ascending frequency
[omlin,idx_sort]    = sort(omlin);
Dlin                = Dlin(idx_sort);
Phi                 = Phi(:,idx_sort);

% Apply phase and mass-normalization to linear modes
inorm   = 1; % coordinate for phase normalization (same as in NMA)
Phi     = Phi ./repmat(diag(Phi' * model.M * Phi)',[model.n,1]);
Phi     = Phi.*repmat(exp(-1i*angle(Phi(inorm,:))),[model.n,1]);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Nonlinear Modal Analysis
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Analysis parameters
analysis = 'NMA';
H = 17;             % harmonic order
N = 4*H+1;          % number of time samples per period, 
                    % cf. Appendix A in 
                    % https://doi.org/10.1016/j.ymssp.2019.106503
log10a_s = -4;      % start vibration level (log10 of modal mass)
log10a_e = 3;       % end vibration level (log10 of modal mass)

% Line Style for plot of different modes
ls = {'--','-',':'};

% Initialize figure
figure_del = figure;
hold on; box on;
xline(0,'-r','LineWidth',2,'HandleVisibility','off','Alpha',1)
legend('Location','northwest')
xlabel('Modal Damping Ratio')
ylabel('Amplitude of x')
hold off;

% Array of initial conditions on limit cycle for validation
LC_initial_conditions = cell(1,model.n);
LC_frequencies        = cell(1,model.n);
LC_amplitudes         = cell(1,model.n);
LC_displacement       = cell(1,model.n);
LC_velocity           = cell(1,model.n);

% Loop through modes and limit cycles
for imod = 1:model.n    
    
    % Initial guess vector x0 = [Psi;om;del], where del is the modal
    % damping ratio, estimate from underlying linear system
    Psi                         = zeros((2*H+1)*model.n,1);
    Psi(model.n+(1:model.n))    = real(Phi(:,imod));
    Psi(2*model.n+(1:model.n))  = -imag(Phi(:,imod));
    x0                          = [Psi;omlin(imod);Dlin(imod)];
    qscl                        = max(abs(Psi));
    
    % Solve and continue w.r.t. Om
    ds = .04;
    Sopt = struct('Dscale',[qscl*1e-2*ones(size(x0,1)-2,1); ...
                        omlin(imod);1e-3;1e0],'dynamicDscale',1);
    X = solve_and_continue(x0,...
    @(X) HB_residual(X,model,H,N,analysis,inorm),...
                        log10a_s,log10a_e,ds,Sopt);
    
    % Interpret solver output
    Psitmp  = X(1:end-3,:);
    omtmp   = X(end-2,:);
    deltmp  = X(end-1,:);
    log10a  = X(end,:);
    atmp    = 10.^log10a;
    Q       = Psitmp.*repmat(atmp,size(Psitmp,1),1);
    Q1tmp   = abs(Q(model.n+1,:)-1i*Q(2*model.n+1,:));
    
    % Find zero crossings of damping ratio
    idx_zeros = find(diff(sign(deltmp)));
    amplitude_lc = zeros(1,length(idx_zeros));
    LC_initial_conditions{imod} = zeros(2*model.n,length(idx_zeros));
    LC_frequencies{imod}        = zeros(1,length(idx_zeros));
    LC_amplitudes{imod}         = zeros(1,length(idx_zeros));
    LC_displacement{imod}       = zeros(length(idx_zeros),1000);
    LC_velocity{imod}           = zeros(length(idx_zeros),1000);
    for i = 1:length(idx_zeros)

        % Interpolate amplitude
        s = linspace(0,1,length(deltmp));
        s0 = fzero(@(x) pchip(s,deltmp,x), ...
            [s(idx_zeros(i)) s(idx_zeros(i)+1)]);
        amplitude_lc(i) = pchip(s,Q1tmp,s0);

        % Get frequency
        om0 = pchip(s,omtmp,s0);

        % Initial conditions and phase portrait for validation
        Q0  = pchip(s,Q,s0);
        a0  = pchip(s,atmp,s0);
        q0  = Q0(1:model.n); u0 = zeros(model.n,1);
        tau = linspace(0,2*pi,1000);
        q   = zeros(1,1000) + q0(inorm);
        u   = zeros(1,1000);
        for h = 1:H
            QC = Q0((2*h-1)*model.n + (1:model.n)) - 1i*...
                 Q0(2*h*model.n + (1:model.n));
            q0 = q0 + real(QC); 
            u0 = u0 - h*om0*imag(QC);

            q  = q + real(QC(inorm)*exp(1i*h*tau));
            u  = u + real(1i*h*om0*QC(inorm)*exp(1i*h*tau));
        end
        LC_initial_conditions{imod}(:,i) = [q0;u0];
        LC_frequencies{imod}(i)          = om0;
        LC_amplitudes{imod}(i)           = amplitude_lc(i);
        LC_displacement{imod}(i,:)       = q;
        LC_velocity{imod}(i,:)           = u;

    end

    % Plot
    figure(figure_del);
    hold on;
    plot(deltmp,Q1tmp,'-k','LineWidth',2,'LineStyle',ls{imod},...
        'DisplayName',['Mode ' num2str(imod)])
    scatter(zeros(size(idx_zeros)),amplitude_lc,100,...
            'red','Marker','x','LineWidth',2,'HandleVisibility','off')
    hold off;
    xlim(1e-3*[-1 1])
    ylim([0 30])

end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Validate with Time-Step Integration
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Stability information not available with single nonlinear mode theory
% since natural frequency and damping ratio is not a function of modal
% amplitude. To validate results, it suffices to intialize a time step
% integration scheme on initial guess and simulate a few periods.

% State Space Matrix and helper variables
A   = [zeros(model.n), eye(model.n);...
        -model.M\model.K, -model.M\model.D];
Mw  = [zeros(model.n,1);
      -model.M\model.nonlinear_elements{1}.force_direction];
w   = [model.nonlinear_elements{1}.force_direction',zeros(1,model.n)];

% Loop through modes
for imod = 1:model.n
    for n = 1:size(LC_initial_conditions{imod},2)

        % Get initial Conditions
        y0 = LC_initial_conditions{imod}(:,n);

        % Simulate 100 periods
        t = linspace(0,100*2*pi/LC_frequencies{imod}(n),50*100);
        [t,y] = ode78(@(t,y) A*y + Mw*knl*(w*y).^3,t,y0);
        
        % Plot Limit Cycle
        figure;
        hold on; box on;
        plot(y(:,inorm),y(:,inorm+model.n)/LC_frequencies{imod}(n), ...
            '-g','LineWidth',2,...
            'DisplayName','Time Step Integration')
        plot(LC_displacement{imod}(n,:),LC_velocity{imod}(n,:)/...
            LC_frequencies{imod}(n), ...
            '--k','LineWidth',2,'DisplayName','EPMC')
        if all(Dlin<0)
            scatter(0,0,100,'k','Marker','o', ...
                'LineWidth',2,...
                'DisplayName','Stable Equilibrium')
        else
            scatter(0,0,100,'k','Marker','x', ...
                'LineWidth',2,...
                'DisplayName','Unstable Equilibrium')
        end
        xlabel('Displacement x')
        ylabel('Velocity x')
        daspect([1 1 1])
        xlim(1.5*LC_amplitudes{imod}(n)*[-1 1])
        ylim(1.5*LC_amplitudes{imod}(n)*[-1 1])
        legend;
        hold off;

    end
end