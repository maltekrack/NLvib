%========================================================================
% Matlab function for the time step integration of a linear time-invariant
% mechanical system with local regular nonlinear elements, a possibly
% singular mass matrix, and possible forcing with explicit time
% dependence, using the leapfrog scheme of sim_contact3D.m in conjunction
% with a Newton method for the massless coordinates.
%
% DYNAMIC FORCE BALANCE
% As in sim_regularNL.m, the governing equations read
%
%       M * \ddot q + D * \dot q + K * q + fnl = fex(t),            (1)
%       fnl = \sum_j w_j * f_j ( w_j^T * q, w_j^T * \dot q ).       (2)
%
% PARTITIONING INTO MASSLESS AND MASS-CARRYING COORDINATES
% The coordinates are split into massless coordinates q_b (zero rows AND
% columns in M) and mass-carrying coordinates q_i (regular partition M_ii).
% This generalizes the massless-boundary structure required by
% sim_contact3D.m: the massless coordinates need not be sorted first, and
% are detected automatically (or specified via Sopt.masslessDOFs). If M is
% singular, but its null space is not spanned by unit vectors, an error is
% thrown; in that case, transform the model to such coordinates first.
% With this partitioning, (1) reads
%
%   K_bb q_b + K_bi q_i + D_bb u_b + D_bi u_i + fnl_b = fex_b(t),   (3a)
%   M_ii \dot u_i + D_ii u_i + D_ib u_b + K_ii q_i + K_ib q_b
%                                             + fnl_i = fex_i(t).   (3b)
%
% TIME STEP INTEGRATION (LEAPFROG, AS IN sim_contact3D.m)
% Coordinates live on the integer time levels t_k, velocities on the
% half-levels t_{k-1/2}. In time step k:
%   1. The static force balance (3a) at t_k is solved IMPLICITLY for the
%      massless coordinates q_b,k, with
%           u_b,k-1/2 = (q_b,k - q_b,k-1)/dt          (backward Euler)
%      and u_i taken as u_i,k-1/2 (known). This nonlinear algebraic
%      system is solved with the Newton method (analytical Jacobian, LU
%      decomposition via backslash, simple backtracking line search).
%      This replaces the projected Jacobi over-relaxation of
%      sim_contact3D.m, since only regular (single-valued, continuous)
%      nonlinear force laws are considered here.
%   2. The dynamic force balance (3b) is stepped EXPLICITLY:
%      (M_ii/dt + D_ii/2) u_i,k+1/2 = fex_i(t_k)
%           + (M_ii/dt - D_ii/2) u_i,k-1/2 - K_ii q_i,k - K_ib q_b,k
%           - D_ib u_b,k-1/2 - fnl_i,k
%   3. q_i,k+1 = q_i,k + dt * u_i,k+1/2.
%
% CONSEQUENCES / LIMITATIONS
% - The scheme is explicit in the mass-carrying coordinates, so it is only
%   conditionally stable: dt < 2/omega_max, where omega_max is the highest
%   natural frequency of the (condensed) mass-carrying subsystem. A linear
%   estimate (based on K_ii, M_ii) is checked at the start, if
%   Sopt.checkTimeStep is true.
% - Nonlinear forces acting on the MASSLESS coordinates are treated
%   implicitly (unconditionally stable, also for stiff penalty or
%   tanh-regularized friction laws with small eps).
% - Nonlinear forces acting on MASS-CARRYING coordinates are treated
%   explicitly. Stiff elastic laws (high penalty/tangential stiffness) or
%   strongly velocity-dependent laws (e.g. tanhfriction with small eps:
%   effective viscous damping friction_limit_force/eps) there reduce the
%   stable time step considerably. If possible, place such elements on
%   massless coordinates.
% - The velocity used inside the nonlinear force laws at t_k is the
%   backward difference u_k-1/2 (first-order accurate), as in
%   sim_contact3D.m.
%
% HYSTERETIC ELEMENTS
% As in sim_regularNL.m, hysteretic elements ('elasticdryfriction', '3D',
% 'jenkinstanhregularization') use an incremental predictor-corrector
% formulation based on the coordinates and forces at the previous time
% level. In contrast to sim_regularNL.m, the previous force is stored per
% element (local force), instead of being recovered by projecting the
% global force vector, which is also correct when several elements act
% on the same coordinates.
%
% NONLINEAR ELEMENTS
% Same as in sim_regularNL.m: 'unilateralSpring', 'quadraticDamper',
% 'tanhFriction', 'elasticDryFriction', '3D', plus
% 'jenkinsTanhRegularization' (Jenkins element with tanh-regularized
% stick-slip transition; fields stiffness, friction_limit_force, eps).
% The force direction field 'force_direction' is mandatory (except for
% models with 3D contact only, see sim_regularNL.m).
%========================================================================
%
% Mandatory input variables:
%   t                       time vector with equidistant time samples; can
%                           also be specified as two-element vector with
%                           t(1) = dt, t(2) = tend, so that the actual time
%                           vector is set up in this function as
%                           t = 0:dt:tend
%   q0                      initial coordinate vector (the entries
%                           associated with massless coordinates are only
%                           used as previous time level, q_b(t0-dt), unless
%                           Sopt.qprevious is specified; the massless
%                           coordinates at t0 follow from (3a))
%   u0                      initial velocity vector (interpreted as
%                           velocity at t0-dt/2, as in sim_contact3D.m; for
%                           the massless coordinates, it is only used for
%                           the Newton predictor)
%   model                   model defining M,D,K and nonlinear_elements
%                           (structure, MechanicalSystem or CMS_ROM)
%
% Optional input variables:
%   varargin{1} = Sopt   Options structure; only specified options
%                           are changed from their default values
%       masslessDOFs            index vector (or logical vector) of
%                               massless coordinates; default: detected
%                               automatically from zero rows/columns of M
%       massTolerance           relative tolerance for automatic detection
%                               of zero rows/columns of M (default 1e-12)
%       checkTimeStep           check linear stability limit (default true)
%       qprevious               coordinate vector at time level prior to q0
%                               (default: q0)
%       fnlprevious             nonlinear force vector at time level
%                               prior to q0 (default: 0*q0)
%       tol                     convergence tolerance on L-infinity norm of
%                               residual of (3a) (default 1e-6)
%       itermax                 maximum number of Newton iterations per
%                               time step (default 100)
%       maxLineSearchSteps      maximum number of step halvings in the
%                               backtracking line search (default 10;
%                               set to 0 for pure Newton)
%       dataStorageFrequency    set this to n>1 to store data only every n
%                               time levels
%       cmdWindowOutputFrequency    ... (as data storage but for command
%                                   window output)
%       verbosity               0: none; 1: basic; 2: iter; 3: detailed
%   varargin{2} = func_fex  function handle to external forcing with known
%                           explicit time dependence, fex(t)
%
% Output variables:
%   Q, U, FNL               matrices whose colums are the coordinates,
%                           velocities, and nonlinear forces at the time
%                           instants defined in t. For the mass-carrying
%                           coordinates, U is the centered velocity
%                           (u_k-1/2 + u_k+1/2)/2; for the massless
%                           coordinates, it is the backward difference
%                           (q_k - q_k-1)/dt.
%   Solinfo                 Structure of solver info for each time instant
%       NIT                     number of Newton iterations
%       RESIDUUM                residuum norm
%       IEx                     1: converged; 0: not converged
%========================================================================
% This file is derived from NLstep (sim_regularNL.m, sim_contact3D.m),
% NLstep Copyright (C) 2025 Malte Krack, Johann Gross, University of
% Stuttgart, and is distributed under the same license.
% If you use NLstep, please refer to the article:
% "A massless boundary component mode synthesis method for elastodynamic
% contact problems", C.D. Monjaraz-Tec, J. Gross, M. Krack:
% https://doi.org/10.1016/j.compstruc.2021.106698
%
% This program comes with ABSOLUTELY NO WARRANTY.
% It is free software, you can redistribute and/or modify it under the
% GNU General Public License as published by the Free Software Foundation,
% either version 3 of the License, or (at your option) any later version.
% For details on license and warranty, see http://www.gnu.org/licenses
%========================================================================
function [Q,U,FNL,Solinfo] = sim_leapfrogRegularNL(t,q0,u0,model,varargin)

%% SET AND CHECK OPTIONS

% Set default values
Sopt = struct( ...
    'tol',1e-6, ...
    'itermax',1e2,...
    'maxLineSearchSteps',10,...
    'dataStorageFrequency',1,...
    'cmdWindowOutputFrequency',10,...
    'verbosity',1,...
    'qprevious',[],...
    'fnlprevious',[],...
    'masslessDOFs',[],...
    'massTolerance',1e-12,...
    'checkTimeStep',true);

% Overwrite by user-specified values
if nargin>=5 && isstruct(varargin{1})
    tmp = varargin{1};
    new_fieldnames = fieldnames(tmp);
    for ij=1:length(new_fieldnames)
        if ~isfield(Sopt,new_fieldnames{ij})
            warning(['Option ''' new_fieldnames{ij} ''' is not used by ' ...
                'this function and will be ignored.']);
            continue;
        end
        Sopt.(new_fieldnames{ij}) = tmp.(new_fieldnames{ij});
    end
end

% Check for reasonable values
if numel(Sopt.tol)~=1 || ~isreal(Sopt.tol) || Sopt.tol<=0
    error('Sopt.tol must be positive real scalar.');
end
if numel(Sopt.itermax)~=1 || ~isreal(Sopt.itermax) || Sopt.itermax<1
    error('Sopt.itermax must be real scalar => 1.');
end
if numel(Sopt.maxLineSearchSteps)~=1 || ~isreal(Sopt.maxLineSearchSteps) ...
        || Sopt.maxLineSearchSteps<0
    error('Sopt.maxLineSearchSteps must be real scalar => 0.');
end
if numel(Sopt.dataStorageFrequency)~=1 || ...
        ~isreal(Sopt.dataStorageFrequency) || Sopt.dataStorageFrequency<1
    error('Sopt.dataStorageFrequency must be real scalar => 1.');
end
if numel(Sopt.cmdWindowOutputFrequency)~=1 || ...
        ~isreal(Sopt.cmdWindowOutputFrequency) || ...
        Sopt.cmdWindowOutputFrequency<1
    error('Sopt.cmdWindowOutputFrequency must be real scalar => 1.');
end
if numel(Sopt.verbosity)~=1 || ~isreal(Sopt.verbosity)
    error(['Sopt.verbosity must be real scalar (values 0, 1, 2, 3 ' ...
        'are reasonable).']);
end

if Sopt.verbosity>0
    disp('=================================================================');
    disp('Derived from NLstep, Copyright (C) 2025 Malte Krack, Johann Gross');
    disp('This program comes with ABSOLUTELY NO WARRANTY.');
    disp('This is free software, and you are welcome to redistribute');
    disp('it under certain conditions, see gpl-3.0.txt.');
    disp('=================================================================');
end

%% HANDLE INPUT

% Set up /check time vector
if length(t)==2
    dt = t(1);
    tend = t(2);
    if dt<=0 || tend<=0 || dt>tend
        error(['Time step and end time must be positive, ' ...
            'and time step must not be larger than end time.']);
    else
        t = 0:t(1):t(2);
    end
elseif length(t)>2
    t = t(:).'; % enforce row vector
    dt = t(2)-t(1);
    if max(abs((diff(t)/dt-1)))>1e-6
        error('Time vector must be equidistant.');
    end
else
    error('Time vector must contain at least two elements.')
end
nt = length(t);

% Check M,D,K matrices
if ~isa(model,'MechanicalSystem') && ~isa(model,'CMS_ROM') && ...
        ~(isfield(model,'M') && isfield(model,'D') && ...
        isfield(model,'K') && isfield(model,'nonlinear_elements'))
    error('Model must contain matrices M,D,K as fields.');
end
M = model.M;
D = model.D;
K = model.K;
n = size(M,1);
if size(M,2)~=n || size(D,1)~=n || size(D,2)~=n ...
        || size(K,1)~=n || size(K,2)~=n || ~isreal(M) || ~isreal(D) ...
        || ~isreal(K) || any(isnan(M(:))) || any(isinf(M(:))) ...
        || any(isnan(D(:))) || any(isinf(D(:))) ...
        || any(isnan(K(:))) || any(isinf(K(:)))
    error(['Coefficients M,D,K must be n x n matrices with neither ' ...
        'NaN nor INF, real entries.']);
end

% Determine massless (b) and mass-carrying (i) coordinates
if isempty(Sopt.masslessDOFs)
    Mabs = abs(M);
    Mscl = full(max(Mabs(:)));
    if Mscl==0
        error('Mass matrix is zero; there are no mass-carrying coordinates.');
    end
    isZero = Mabs <= Sopt.massTolerance*Mscl;
    isMassless = full(all(isZero,1).' & all(isZero,2));
else
    if islogical(Sopt.masslessDOFs)
        if numel(Sopt.masslessDOFs)~=n
            error('Logical Sopt.masslessDOFs must have n elements.');
        end
        isMassless = Sopt.masslessDOFs(:);
    else
        isMassless = false(n,1);
        isMassless(Sopt.masslessDOFs) = true;
    end
end
IB = find(isMassless);  % massless coordinates
II = find(~isMassless); % mass-carrying coordinates
nb = length(IB);
ni = length(II);
if ni==0
    error(['All coordinates are massless. Use a static/quasi-static ' ...
        'solver instead.']);
end
% Check that the massless coordinates have no mass coupling
if nb>0 && (any(any(abs(M(IB,:))>Sopt.massTolerance*full(max(abs(M(:)))))) ...
        || any(any(abs(M(:,IB))>Sopt.massTolerance*full(max(abs(M(:)))))))
    error(['The specified massless coordinates have nonzero entries in ' ...
        'the mass matrix.']);
end
% Check regularity of the mass-carrying partition
Mii = M(II,II);
if issparse(Mii)
    rcMii = 1/condest(Mii);
else
    rcMii = rcond(Mii);
end
if ~(rcMii>1e3*eps)
    error(['The mass matrix partition associated with coordinates ' ...
        'that have nonzero rows/columns in M is singular. The null ' ...
        'space of M is apparently not spanned by unit vectors. ' ...
        'Transform the model to coordinates where it is (e.g. ' ...
        'massless-boundary CMS), or specify Sopt.masslessDOFs.']);
end

% Check initial value dimensions and reasonable numbers
q0 = q0(:); u0 = u0(:);
if size(q0,1)~=n || size(u0,1)~=n
    error(['Initial coordinate and velocity must be provided as ' ...
        'vector of length matching the provided model.']);
elseif any(isnan([q0;u0])) || any(isinf([q0;u0]))
    error(['Initial coordinate and velocity values must not be ' ...
        'NaN or INF.']);
end
if isempty(Sopt.qprevious)
    qprevious = q0;
elseif numel(Sopt.qprevious)==n && ...
        ~(any(isnan(Sopt.qprevious(:))) || any(isinf(Sopt.qprevious(:))))
    qprevious = Sopt.qprevious(:);
else
    error(['Specified previous coordinate vector must have appropriate ' ...
        'number of elements and reasonable values.']);
end
if isempty(Sopt.fnlprevious)
    fnlprevious = 0*q0;
elseif numel(Sopt.fnlprevious)==n && ...
        ~(any(isnan(Sopt.fnlprevious(:))) || any(isinf(Sopt.fnlprevious(:))))
    fnlprevious = Sopt.fnlprevious(:);
else
    error(['Specified previous nonlinear force vector must have ' ...
        'appropriate number of elements and reasonable values.']);
end

% Ensure force directions are provided for all nonlinear elements
NL = model.nonlinear_elements;
is3DcontactOnly = ~isempty(NL);
isForceDirectionSpecified = true;
for inl=1:length(NL)
    if ~isfield(NL{inl},'force_direction')
        isForceDirectionSpecified = false;
    end
    if ~strcmpi(NL{inl}.type,'3D')
        is3DcontactOnly = false;
    end
end
if is3DcontactOnly && ~isForceDirectionSpecified
    W = eye(n,3*length(NL));
    for inl=1:length(NL)
        NL{inl}.force_direction = W(:,(1:3)+3*(inl-1));
    end
elseif isForceDirectionSpecified
    for inl=1:length(NL)
        if strcmpi(NL{inl}.type,'3D') && ...
                (size(NL{inl}.force_direction,1)~=n||...
                size(NL{inl}.force_direction,2)~=3)
            error(['In case of 3D contact, specified force direction ' ...
                'must be n x 3 matrix.']);
        elseif ~strcmpi(NL{inl}.type,'3D') && ...
                (size(NL{inl}.force_direction,1)~=n ||...
                size(NL{inl}.force_direction,2)~=1)
            error(['Force direction must be n x 1 vector ' ...
                '(except for 3D contact).']);
        end
    end
else
    error(['Force direction must be specified for all nonlinear ' ...
        'elements (except if you have 3D contact only).']);
end

% Check parameters of 3D contact elements (as in sim_regularNL.m)
for inl = 1:length(NL)
    if strcmpi(NL{inl}.type,'3D')
        if isfield(NL{inl},'imposedGap')
            if isa(NL{inl}.imposedGap,'function_handle')
                error(['Function handle not permitted for imposed gap ' ...
                    'in this function.']);
            elseif ~isscalar(NL{inl}.imposedGap)
                error(['Imposed gap specified per 3D contact element must' ...
                    ' be scalar.']);
            end
        else
            NL{inl}.imposedGap = [];
        end
        if isfield(NL{inl},'imposedGapVelocity')
            error('Imposed gap velocity not allowed in this function.');
        end
        if isfield(NL{inl},'preload')
            if isa(NL{inl}.preload,'function_handle')
                error('Preload must not be function handle.');
            elseif ~isscalar(NL{inl}.preload)
                error(['Preload specified per 3D contact element must' ...
                    ' be scalar.']);
            end
        else
            NL{inl}.preload = [];
        end
        if (~isempty(NL{inl}.preload) && ~isempty(NL{inl}.imposedGap)) ...
                || (isempty(NL{inl}.preload) && isempty(NL{inl}.imposedGap))
            error('Either preload or imposed gap must be specified.');
        end
        if isfield(NL{inl},'frictionCoefficient')
            if isa(NL{inl}.frictionCoefficient,'function_handle')
                error('Friction coefficient must not be function handle.');
            elseif ~isscalar(NL{inl}.frictionCoefficient)
                error(['Friction coefficient specified per 3D contact ' ...
                    'element must be scalar.']);
            end
        else
            error(['A friction coefficient must be specified for 3D ' ...
                'contact. Set it to zero if you want frictionless contact.']);
        end
        if isfield(NL{inl},'stiffness')
            if isa(NL{inl}.stiffness,'function_handle')
                error('Stiffness must not be function handle.');
            elseif ~isscalar(NL{inl}.stiffness)
                error(['Stiffness specified per 3D contact element must' ...
                    ' be scalar.']);
            end
        else
            error('A (penalty) stiffness must be specified for 3D contact.');
        end
    end
end

% Warn about nonlinear elements acting on mass-carrying coordinates
% (treated explicitly, may restrict stable time step)
for inl=1:length(NL)
    if any(any(NL{inl}.force_direction(II,:)))
        if Sopt.verbosity>0
            fprintf(['Note: nonlinear element %d (%s) acts on mass-' ...
                'carrying coordinates and is treated explicitly there.\n'], ...
                inl,NL{inl}.type);
        end
    end
end

% Check for function handle to external forcing (explicit time dependence)
if nargin>=6
    func_fex = varargin{2};
    fex_S = func_fex(t(1)); fex_E = func_fex(t(end));
    if size(fex_S,1)~=n || size(fex_S,2)~=1 || ...
            size(fex_E,1)~=n || size(fex_E,2)~=1
        error(['Function handle to external forcing must return ' ...
            'column vector of length ' num2str(n) ' for scalar input' ...
            ' for specified model.']);
    elseif any(isnan([fex_S;fex_E])) || any(isinf([fex_S;fex_E]))
        error(['Function handle to external forcing must not return ' ...
            'NaN or INF.']);
    end
else
    func_fex = @(t) zeros(n,1);
end

%% PREPARE PARTITIONED MATRICES

Kib = K(II,IB);
Kii = K(II,II);
Dib = D(II,IB);
Dii = D(II,II);
KbAll = K(IB,:); % rows of K associated with massless coordinates
DbAll = D(IB,:); % rows of D associated with massless coordinates

% Leapfrog matrices for the mass-carrying coordinates
MdtMinus = Mii/dt - Dii/2;
MdtPlus  = Mii/dt + Dii/2;
try
    MdtPlusFact = decomposition(MdtPlus); % factorize once (R2017b+)
catch
    MdtPlusFact = MdtPlus; % fallback: backslash in every step
end

% Check (linear estimate of) stability limit
if Sopt.checkTimeStep
    try
        if ni<=1000
            lamKM = eig(full(Kii),full(Mii));
        else
            lamKM = eigs(sparse(Kii),sparse(Mii),1,'largestabs');
        end
        lamKM = lamKM(isfinite(lamKM));
        omMax = sqrt(max(abs(lamKM)));
        if omMax>0
            dtCrit = 2/omMax;
            if Sopt.verbosity>0
                fprintf(['Linear stability limit of leapfrog scheme ' ...
                    '(undamped, without nonlinear stiffness): ' ...
                    'dt_crit = %.4g, dt = %.4g.\n'],dtCrit,dt);
            end
            if dt>dtCrit
                warning(['Time step dt=%.4g exceeds the linear stability ' ...
                    'limit dt_crit=2/omega_max=%.4g of the explicit ' ...
                    'leapfrog scheme. Expect instability.'],dt,dtCrit);
            end
        end
    catch
        if Sopt.verbosity>0
            disp('Could not estimate stability limit; check skipped.');
        end
    end
end

%% PREPARE OUTPUT

ntout = floor(nt/Sopt.dataStorageFrequency);
Q = zeros(n,ntout);
U = zeros(n,ntout);
FNL = zeros(n,ntout);
Solinfo.NIT = zeros(1,ntout);
Solinfo.IEx = ones(1,ntout);
Solinfo.RESIDUUM = zeros(1,ntout);

% Command window output
kPrintStats = unique(round(linspace(1,nt,Sopt.cmdWindowOutputFrequency+1)));
numIterationsSincePrint = 0;
numStepsSincePrint = 0;
numNotConverged = 0;
simStopWatch = tic;
istep = 1; % counter for data storage

if Sopt.verbosity>0
    fprintf(['Begin simulation with leapfrog scheme (Newton for %d ' ...
        'massless coordinates, %d mass-carrying coordinates) ' ...
        'for %.6g equidistant time steps (dt=%.5g).\n'],nb,ni,nt,dt);
    fprintf('--------------------\n');
end

%% INITIALIZE

% Mass-carrying coordinates at t(1), velocities at t(1)-dt/2
qi_k = q0(II);
ui_km12 = u0(II);
% Massless coordinates at t(1)-dt, velocity at t(1)-3dt/2 (predictor only)
qb_km1 = qprevious(IB);
ub_km12 = u0(IB);
% History for hysteretic elements
qS = qprevious;
fnlLocS = cell(1,length(NL));
for inl=1:length(NL)
    fnlLocS{inl} = NL{inl}.force_direction'*fnlprevious;
end

%% LOOP OVER TIME STEPS

for k=1:nt
    % External forcing at t(k)
    fex_k = real(feval(func_fex,t(k)));

    % Full coordinate/velocity vector at t(k) (massless part to be solved)
    q_k = zeros(n,1);
    q_k(II) = qi_k;
    u_k = zeros(n,1);
    u_k(II) = ui_km12;

    %% 1. IMPLICIT SOLUTION FOR MASSLESS COORDINATES (Newton)
    if nb>0
        % Predict assuming uniform motion
        qb_pre = qb_km1 + dt*ub_km12;
        [qb_k,fnl_k,fnlLoc_k,output] = solveMasslessProblem(qb_pre, ...
            q_k,u_k,IB,qb_km1,dt,KbAll,DbAll,fex_k(IB),qS,fnlLocS,NL,Sopt);
        q_k(IB) = qb_k;
        ub_km12 = (qb_k-qb_km1)/dt;
        u_k(IB) = ub_km12;
    else
        [fnl_k,~,~,fnlLoc_k] = nonlinear_forces(q_k,u_k,qS,fnlLocS,NL);
        qb_k = zeros(0,1);
        output = struct('iter',0,'residuum',0,'isConverged',1);
    end

    %% 2. EXPLICIT LEAPFROG STEP FOR MASS-CARRYING COORDINATES
    rhs = fex_k(II) + MdtMinus*ui_km12 - Kii*qi_k - Kib*qb_k ...
        - Dib*ub_km12 - fnl_k(II);
    ui_kp12 = MdtPlusFact\rhs;

    %% OUTPUT
    numIterationsSincePrint = numIterationsSincePrint + output.iter;
    numStepsSincePrint = numStepsSincePrint + 1;
    if ~output.isConverged
        numNotConverged = numNotConverged + 1;
        if Sopt.verbosity>2
            fprintf('No convergence at t=%.6g, residual %.2e.\n',...
                t(k),output.residuum);
        end
    end
    if mod(k,Sopt.dataStorageFrequency)==0
        Q(:,istep) = q_k;
        U(II,istep) = 0.5*(ui_km12+ui_kp12); % centered velocity at t(k)
        U(IB,istep) = ub_km12;               % backward difference
        FNL(:,istep) = fnl_k;
        Solinfo.NIT(istep) = output.iter;
        Solinfo.RESIDUUM(istep) = output.residuum;
        Solinfo.IEx(istep) = output.isConverged;
        istep = istep+1;
    end

    if ~isempty(kPrintStats) && k==kPrintStats(1)
        if Sopt.verbosity>0
            fprintf('Progress = %.2f %%.', 100*(k-1)/max(nt-1,1));
            if Sopt.verbosity>1
                fprintf(' Mean number of Newton iterations = %2.1f.', ...
                    numIterationsSincePrint/numStepsSincePrint);
            end
            fprintf('\n');
        end
        numIterationsSincePrint = 0;
        numStepsSincePrint = 0;
        kPrintStats(1) = [];
    end

    % Check for divergence
    if any(~isfinite(q_k)) || any(~isfinite(ui_kp12))
        warning(['Simulation diverged at t=%.6g (NaN/INF). Reduce time ' ...
            'step. Remaining output set to NaN.'],t(k));
        Q(:,istep:end) = NaN; U(:,istep:end) = NaN; FNL(:,istep:end) = NaN;
        break;
    end

    %% ADVANCE TO NEXT TIME LEVEL
    qi_k = qi_k + dt*ui_kp12;
    ui_km12 = ui_kp12;
    qb_km1 = qb_k;
    qS = q_k;
    fnlLocS = fnlLoc_k;
end

if Sopt.verbosity>0
    disp('--------------------');
    disp('End of simulation.');
    disp('COMPUTATIONAL EFFORT:');
    disp(['Total elapsed time is ', ...
        num2str(toc(simStopWatch),'%16.1f'),' s']);
    disp(['Average number of iterations is ', ...
        num2str(mean(Solinfo.NIT),'%2.1f'),'.']);
    if numNotConverged>0
        fprintf(['WARNING: Newton method did not converge in %d of %d ' ...
            'time steps (see Solinfo.IEx).\n'],numNotConverged,nt);
    end
end
end

function [qb,fnl,fnlLoc,output] = solveMasslessProblem(qb,q,u,IB,...
    qb_km1,dt,KbAll,DbAll,fexb,qS,fnlLocS,NL,Sopt)
%========================================================================
% Newton method (with simple backtracking line search) for the static
% force balance of the massless coordinates at the current time level,
%   r(qb) = K_b: * q + D_b: * u + fnl_b(q,u) - fex_b = 0,
% with q(IB) = qb, u(IB) = (qb - qb_km1)/dt, and q(II), u(II) fixed.
%========================================================================
[r,J,fnl,fnlLoc] = masslessResidual(qb,q,u,IB,qb_km1,dt,KbAll,DbAll,...
    fexb,qS,fnlLocS,NL);
normr = max(abs(r));
iter = 0;
while normr>=Sopt.tol && iter<Sopt.itermax
    iter = iter+1;
    dqb = -(J\r);

    % Backtracking: accept first step length that reduces the residual;
    % if none does, take the full Newton step
    lsFactor = 1;
    accepted = false;
    for ils=0:Sopt.maxLineSearchSteps
        qbTrial = qb + lsFactor*dqb;
        [rT,JT,fnlT,fnlLocT] = masslessResidual(qbTrial,q,u,IB,qb_km1,dt,...
            KbAll,DbAll,fexb,qS,fnlLocS,NL);
        if max(abs(rT))<normr
            accepted = true;
            break;
        end
        lsFactor = lsFactor/2;
    end
    if ~accepted && Sopt.maxLineSearchSteps>0
        qbTrial = qb + dqb;
        [rT,JT,fnlT,fnlLocT] = masslessResidual(qbTrial,q,u,IB,qb_km1,dt,...
            KbAll,DbAll,fexb,qS,fnlLocS,NL);
    end
    qb = qbTrial; r = rT; J = JT; fnl = fnlT; fnlLoc = fnlLocT;
    normr = max(abs(r));
end
output.iter = iter;
output.residuum = normr;
output.isConverged = double(normr<Sopt.tol);
end

function [r,J,fnl,fnlLoc] = masslessResidual(qb,q,u,IB,qb_km1,dt,...
    KbAll,DbAll,fexb,qS,fnlLocS,NL)
% Residual and Jacobian of the static force balance of massless coordinates
q(IB) = qb;
u(IB) = (qb-qb_km1)/dt;
[fnl,dfnl_dq,dfnl_du,fnlLoc] = nonlinear_forces(q,u,qS,fnlLocS,NL);
r = KbAll*q + DbAll*u + fnl(IB) - fexb;
J = KbAll(:,IB) + DbAll(:,IB)/dt + dfnl_dq(IB,IB) + dfnl_du(IB,IB)/dt;
r = full(r);
end

function [fnlE,dfnlE_dqE,dfnlE_duE,fnlLocE] = ...
    nonlinear_forces(qE,uE,qS,fnlLocS,NL)
%========================================================================
% Nonlinear forces and their derivatives, as in sim_regularNL.m. The
% difference is that the force of each element at the previous time level
% is passed as local quantity (fnlLocS{inl}), and the local forces at the
% current time level are returned (fnlLocE{inl}).
%========================================================================
n = size(qE,1);
fnlE = zeros(n,1);
dfnlE_dqE = sparse(n,n);
dfnlE_duE = sparse(n,n);
fnlLocE = cell(1,length(NL));

for inl=1:length(NL)
    w = NL{inl}.force_direction;
    qnl = w'*qE;
    unl = w'*uE;
    dfnldunl = zeros(size(qnl,1));

    switch lower(NL{inl}.type)
        case 'unilateralspring'
            fnl = NL{inl}.stiffness*...
                (qnl+NL{inl}.gap).*...
                double(qnl+NL{inl}.gap<=0);
            dfnldqnl = NL{inl}.stiffness*...
                double(qnl+NL{inl}.gap<=0);
        case 'quadraticdamper'
            fnl = NL{inl}.damping*qnl.^2.*unl;
            dfnldqnl = NL{inl}.damping*2*qnl.*unl;
            dfnldunl = NL{inl}.damping*qnl.^2;
        case 'tanhfriction'
            fnl = NL{inl}.friction_limit_force*tanh(unl/NL{inl}.eps);
            dfnldqnl = 0;
            dfnldunl = (NL{inl}.friction_limit_force/NL{inl}.eps) * ...
                (1-tanh(unl/NL{inl}.eps).^2);
        case 'erffriction'
            fnl = NL{inl}.friction_limit_force*erf(unl/NL{inl}.eps);
            dfnldqnl = 0;
            dfnldunl = 2*NL{inl}.friction_limit_force/NL{inl}.eps * ...
                        exp(-(unl/NL{inl}.eps).^2)/sqrt(pi);
        case 'elasticdryfriction'
            k = NL{inl}.stiffness;
            fc = NL{inl}.friction_limit_force;
            % Predict force assuming sticking contact
            fnlPre = fnlLocS{inl} + k*(qnl-w'*qS);
            % Correct force distinguishing stick and slip
            if abs(fnlPre)>fc
                fnl = sign(fnlPre)*fc;
                dfnldqnl = 0;
            else
                fnl = fnlPre;
                dfnldqnl = k;
            end
        case 'jenkinstanhregularization'
            % Jenkins element with tanh-regularized stick-slip transition
            % (incremental formulation, force at previous level as state)
            k = NL{inl}.stiffness;
            fc = NL{inl}.friction_limit_force;
            epsJ = NL{inl}.eps;
            fS = fnlLocS{inl};
            dqStep = qnl-w'*qS;
            dirStep = sign(dqStep);
            s = 0.5*(1+tanh((fS*dirStep-fc)/epsJ));
            fnl = fS + k*dqStep*(1-s);
            dfnldqnl = k*(1-s);
        case {'3d'}
            mu = NL{inl}.frictionCoefficient;
            kc = NL{inl}.stiffness;
            if ~isempty(NL{inl}.preload)
                fN0 = NL{inl}.preload;
            else
                fN0 = - kc*NL{inl}.imposedGap;
            end
            % Normal contact force
            qN = qnl(1); dqN = [1 0 0];
            fN = (kc*qN-fN0)*double(kc*qN-fN0<0);
            dfN = kc*double((kc*qN-fN0)<0)*dqN;
            % Tangential contact force
            if fN==0
                fT = [0;0];
                dfT = zeros(2,3);
            else
                qT = qnl(2:3); dqT = [0 1 0; 0 0 1];
                fTpre = fnlLocS{inl}(2:3) + kc*(qT-w(:,2:3)'*qS);
                dfTpre = kc*dqT;
                norm_fTpre = sqrt(fTpre'*fTpre);
                if norm_fTpre<=-mu*fN
                    fT = fTpre;
                    dfT = dfTpre;
                else
                    fT = -mu*fN*fTpre/norm_fTpre;
                    dfT = - mu*fTpre/norm_fTpre*dfN ...
                        - mu*fN/norm_fTpre*dfTpre ...
                        + mu*fN*fTpre/norm_fTpre^3*(fTpre'*dfTpre);
                end
            end
            fnl = [fN + max(fN0,0);fT];
            dfnldqnl = [dfN;dfT];
        otherwise
            error(['Unknown nonlinear element ' NL{inl}.type '.']);
    end

    fnlLocE{inl} = fnl;
    Ws = sparse(w);
    fnlE = fnlE + w*fnl;
    dfnlE_dqE = dfnlE_dqE + Ws*sparse(dfnldqnl)*Ws';
    dfnlE_duE = dfnlE_duE + Ws*sparse(dfnldunl)*Ws';
end
end
