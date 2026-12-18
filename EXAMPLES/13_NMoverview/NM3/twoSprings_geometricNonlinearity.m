%========================================================================
% DESCRIPTION: 
% Investigation of the dynamics of a mass connected via two orthogonal 
% springs undergoing large deflections. The equations of motion of the
% autonomous system with viscous linear damping read
% 
%   \ddot q1 + 2*zt1*om1*\dot q1 + om1^2*q1 + om1^2/2*(3*q1^2+q2^2) ...
%           + om2^2*q1*q2 + (om1^2+om2^2)/2*q1*(q1^2+q2^2) = 0
%   \ddot q2 + 2*zt2*om2*\dot q2 + om2^2*q2 + om2^2/2*(3*q2^2+q1^2) ...
%           + om1^2*q1*q2 + (om1^2+om2^2)/2*q2*(q1^2+q2^2) = 0.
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

% Fundamental parameters
om1 = 1.13;     % Frequency direction 1
om2 = 2;        % Frequency direction 2
zt1 = 1e-3;     % Damping direction 1

% Specify weak and strong damping of direction 2
zt2_weak    = 5e-3;
zt2_strong  = zt2_weak*1e1;

% Mass and stiffness matrices
M = eye(2);
K = diag([om1^2 om2^2]);

% Weak and strong damping matrices
D_weak      = diag([2*zt1*om1 2*zt2_weak*om2]);
D_strong    = diag([2*zt1*om1 2*zt2_strong*om2]);

% Add polynomial nonlinearity, with the parameters p and E fnl = E'*z, 
% where z(i) = q1^(p(i,1)) * q2^(p(i,2)) * q3^(p(i,3)) * ...
% 
% In our case, we want to describe 
% fnl(1)=om1^2/2*(3*q1^2+q2^2)+om2^2*q1*q2+(om1^2+om2^2)/2*q1*(q1^2+q2^2)
% fnl(2)=om2^2/2*(3*q2^2+q1^2)+om1^2*q1*q2+(om1^2+om2^2)/2*q2*(q1^2+q2^2) 
p = [2 0; 1 1; 0 2; 3 0; 2 1; 1 2; 0 3];
E = [3*om1^2/2 om2^2/2; om2^2 om1^2; om1^2/2 3*om2^2/2; ... % quadratic,
    (om1^2+om2^2)/2*[1 0; 0 1; 1 0; 0 1] ...                % cubic terms
    ];

% Fundamental harmonic of external forcing
Fex1 = [1;1];

% Define oscillator as system with polynomial stiffness nonlinearities
% Leave damping matrix undefined for now
oscillator = System_with_PolynomialStiffnessNonlinearity(M,[],K,p,E,Fex1);

% Number of degrees of freedom
n = oscillator.n;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Loop through damping configurations
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Initialize figure handles
figure_energy      = figure('Name','Modal Harmonic Energy');
tile_energy        = tiledlayout(1,2,"TileSpacing","loose", ...
                                    "Padding","compact");
figure_damping      = figure('Name','Modal Damping Ratio');
tile_damping        = tiledlayout(1,2,"TileSpacing","loose", ...
                                    "Padding","compact");
figure_frequency    = figure('Name','Natural Frequency');
tile_frequency      = tiledlayout(1,2,"TileSpacing","loose", ...
                                    "Padding","compact");
figure_frc          = figure('Name','Frequency Response');
tile_frc            = tiledlayout(1,2,"TileSpacing","loose", ...
                                    "Padding","compact");

% Loop through weak and strong damping case
for damping  = {'Weak','Strong'}
    
    % Set Damping matrix
    switch char(damping)
        case 'Weak'
            D = D_weak;
            tile_idx     = 1;
        case 'Strong'
            D = D_strong;
            tile_idx     = 2;
    end

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %% Nonlinear modal analysis using harmonic balance
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    
    % Analysis Type
    analysis = 'NMA';
    
    % Analysis parameters
    H = 7;              % harmonic order
    N = 4*H+1;          % number of time samples per period, 
                        % cf. Appendix A in 
                        % https://doi.org/10.1016/j.ymssp.2019.106503
    imod = 1;           % mode to be analyzed
    log10a_s = -6;      % start vibration level (log10 of modal mass)
    log10a_e = -.15;    % end vibration level (log10 of modal mass)
    inorm = 1;          % coordinate for phase normalization
    
    % Prepare initial guess vector x0 = [Psi;om;del], where del is the 
    % modal damping ratio, estimate from underlying linear system
    om = sqrt(K(imod,imod)); phi = zeros(n,1); phi(imod) = 1;
    Psi = zeros((2*H+1)*n,1);
    Psi(n+(1:n)) = phi;

    % Compute conservative backbone and EPMC
    for specNM = {'Conservative','EPMC'}
    
        % Depending on backbone type specify ...
        switch char(specNM)
            case 'Conservative'
                oscillator.D    = 0*D;          % Damping Matrix
                linespec        = '-g';         % Line Style for Plots
                x0              = [Psi;om;0];   % Initial Guess
            case 'EPMC'
                oscillator.D    = D;            % Damping Matrix
                linespec        = '--k';        % Line Style for Plots
                x0              = [Psi;om;zt1]; % Initial Guess
        end
    
        % Solve and continue w.r.t. Om
        ds = .01;
        Sopt.termination_criterion = {@(Y) Y(end-2)<1.0};  % stop if om<1.0
        X = solve_and_continue(x0,...
            @(X) HB_residual(X,oscillator,H,N,analysis,inorm),...
            log10a_s,log10a_e,ds);
        
        % Interpret solver output
        Psi_NM = X(1:end-3,:);
        om_NM = X(end-2,:);
        del_NM = X(end-1,:);
        log10a_NM = X(end,:);
        a_NM = 10.^log10a_NM;
        Q_NM = Psi_NM.*repmat(a_NM,size(Psi_NM,1),1);
    
        % Redefine amplitude as magnitude of the fundamental harmonic of 
        % the first coordinate's displacement
        a_NM = sqrt(Q_NM(n+1,:).^2 + Q_NM(2*n+1,:).^2);
        
        % Assign measures for plot
        switch char(specNM)
            case 'Conservative'
                a_NM_conservative   = a_NM;
                om_NM_conservative  = om_NM;
            case 'EPMC'
                a_NM_EPMC   = a_NM;
                om_NM_EPMC  = om_NM;
        end

        % Analyze modal harmonic energy contribution
        E_mh = zeros(H,length(a_NM));
        E_p1 = zeros(1,length(a_NM));
        for i = 1:length(a_NM)

            % Fundamenal harmonic amplitude of considered mode
            etahat      =   Psi_NM(n    + inorm,i) - 1i*...
                            Psi_NM(2*n  + inorm,i);
            E_p1(i)     =   0.25*(om_NM(i)^2 + om1^2)*abs(etahat)^2;

            % Modal harmonic energies of other mode
            for h = 1:H
                % Complexify
                etahat      = Psi_NM((2*h-1)*n + 2,i) - 1i*...
                                Psi_NM(2*h*n + 2,i);
                E_mh(h,i)   = 0.25*((h*om_NM(i))^2 + om2^2)*abs(etahat)^2;
            end
        end

        % Normalize Energies
        E_mh = E_mh./repmat(E_p1,[H 1]);

        % Plot Modal Harmonic Energies
        figure(figure_energy);
        nexttile(tile_energy,tile_idx); hold on; box on;
        plot(a_NM,E_mh(2,:)*100,linespec,'LineWidth',1.5,...
            'DisplayName',char(specNM));     
        xlabel('Response Level');
        ylabel('Modal Harmonic Energy E(2,2)/E(1,1) in %');
        legend; axis tight;
        title([char(damping) ' Damping'])
        hold off;

        % Plot Natural Frequency
        figure(figure_frequency);
        nexttile(tile_frequency,tile_idx); hold on; box on;
        plot(a_NM,om_NM,linespec,'LineWidth',1.5,...
            'DisplayName',char(specNM));     
        xlabel('Response Level');
        ylabel('Natural Frequency');
        legend; axis tight;
        title([char(damping) ' Damping'])
        hold off;

        % Plot Damping Ratio
        figure(figure_damping);
        nexttile(tile_damping,tile_idx); hold on; box on;
        plot(a_NM,del_NM*100,linespec,'LineWidth',1.5,...
            'DisplayName',char(specNM));     
        xlabel('Response Level');
        ylabel('Damping Ratio in %');
        legend; axis tight;
        title([char(damping) ' Damping'])
        hold off;
    end
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %% Compute frequency response curves using harmonic balance
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    % Re-assign Damping Matrix
    oscillator.D = D;

    % Analysis Type
    analysis = 'FRF';
    
    % Analysis parameters
    Om_e = .8;      % start frequency
    Om_s = 1.6;     % end frequency
    
    % Excitation levels
    switch char(damping)
        case 'Weak'
            exc_lev = [3e-4 5e-4 1e-3 3e-3];
        case 'Strong'
            exc_lev = [3e-4 5e-4 1e-3 3e-3 6e-3 1.2e-2];
    end
    Om = cell(size(exc_lev)); a = cell(size(exc_lev));
    for iex=1:length(exc_lev)
        % Set excitation level
        oscillator.Fex1 = Fex1*exc_lev(iex);
        
        % Initial guess (solution of underlying linear system)
        Q1 = (-Om_s^2*M + 1i*Om_s*D + K)\oscillator.Fex1;
        y0 = zeros((2*H+1)*length(Q1),1);
        y0(length(Q1)+(1:2*length(Q1))) = [real(Q1);-imag(Q1)];
        qscl = max(abs((-om1^2*M + 1i*om1*D + K)\oscillator.Fex1));
        
        % Solve and continue w.r.t. Om
        ds = .002;
        Sopt = struct('Dscale',[qscl*ones(size(y0));Om_s],'eps',1e-7);
        X = solve_and_continue(y0,...
            @(X) HB_residual(X,oscillator,H,N,analysis),...
            Om_s,Om_e,ds,Sopt);
        
        % Interpret solver output
        Om{iex} = X(end,:);
        Q = X(1:end-1,:);
        
        % Define amplitude as magnitude of the fundamental harmonic of the 
        % first coordinate's displacement
        a{iex} = sqrt(Q(n+1,:).^2 + Q(2*n+1,:).^2);
    end


    % Illustrate frequency response curves
    figure(figure_frc);
    nexttile(tile_frc,tile_idx); hold on; box on;
    HandleVisibility = 'on';
    for iex=1:length(a)
        plot(Om{iex},a{iex},'r-','HandleVisibility',HandleVisibility, ...
            'LineWidth',1.5,'DisplayName','FRCs');
        HandleVisibility = 'off';
    end
    plot(om_NM_conservative,a_NM_conservative,'g-', ...
        'LineWidth',1.5,...
        'DisplayName','Conservative Backbone');
    plot(om_NM_EPMC,a_NM_EPMC,'k--', ...
        'LineWidth',1.5,...
        'DisplayName','EPMC Backbone');
    set(gca,'xlim',[1.085 1.15],'ylim',[0 .35]);
    xlabel('Excitation Frequency');
    ylabel('Response Amplitude |Q_{1,1}|');
    legend;
    title([char(damping) ' Damping'])
    hold off;
end