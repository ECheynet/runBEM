function data = runBEM(U, turbine, opt)
% runBEM  Steady Blade Element Momentum (BEM) model of a wind turbine rotor
%
%   data = runBEM(U, turbine) computes the aerodynamic power, thrust and
%   torque of a wind turbine at the mean wind speed U (m/s).
%   "turbine" is the name of the turbine folder, next to runBEM.m, e.g.
%       data = runBEM(10, '15MW');   % IEA 15 MW reference turbine
%       data = runBEM(10, '5MW');    % NREL 5 MW reference turbine
%   data = runBEM(U) uses the default turbine '15MW'.
%
%   A turbine folder contains
%     - turbine.txt : number of blades, hub radius, control parameters
%     - the blade geometry file named in turbine.txt (AeroDyn format)
%     - a folder "Airfoils" with one airfoil table per file (AeroDyn
%       format). Airfoil number k in the blade file (column BlAFID) is the
%       k-th file of the folder in alphabetical order.
%   To add a new turbine, create a new folder with these three items.
%
%   The rotor speed and the blade pitch angle are chosen inside runBEM,
%   as the turbine controller would do:
%     - Rotor speed: keeps the optimal tip-speed ratio TSRopt, within the
%       limits RPMmin and RPMrated.
%     - Pitch angle: below rated power, the pitch giving the largest power
%       (optimisation with fminbnd); above rated power, the pitch giving
%       exactly Prated (equation solved with fzero).
%
%   data = runBEM(U, turbine, Name=Value) changes one of the options listed in the
%   "arguments" block below, for example
%       data = runBEM(9, '15MW', TipLoss=false);    % no Prandtl tip loss
%       data = runBEM(9, '15MW', RPM=6, pitch=2);   % imposed RPM and pitch
%       data = runBEM(9, '15MW', 'TipLoss', false); % MATLAB older than R2021a
%   With turbine.txt, these options replace the AeroDyn input files
%   (input.dat, driver.dvr).
%
%   Output: structure "data" with
%     Turbine: turbine (name), Prated (W)
%     Rotor values (one number each)
%       meanU (m/s), RPM (rpm), pitch (deg), TSR (-), R (m)
%       P (W), T (N), Q (N m), Cp (-), Ct (-), Cq (-)
%     Spanwise values (one value per blade element, column vectors)
%       r (m), a (-), ap (-), phi (deg), alpha (deg), Cl (-), Cd (-),
%       F (-), dTdr (N/m), dQdr (N)
%     Solver information
%       nIter, converged
%
%   BEM method (see e.g. M.O.L. Hansen, Aerodynamics of Wind Turbines, Chap. 6)
%     1. The blade is divided into annular elements.
%     2. Start with a guess of the induction factors a and a'.
%     3. Compute the flow angle phi and the angle of attack alpha, then
%        read the lift and drag coefficients Cl and Cd in the airfoil tables.
%     4. Compute new values of a and a' from momentum theory, including
%        the Prandtl tip/hub loss and a correction for high induction.
%     5. Repeat 3-4 until a and a' do not change anymore.
%     6. Sum the loads of all elements to get thrust, torque and power.
%
%   Simplifications compared with AeroDyn: steady flow, no tower, no yaw,
%   no shaft tilt, no precone, no blade deflection, one airfoil table per
%   blade section (no Reynolds number effect).
%
%   Requires MATLAB R2019b or newer.
%   Author: written for ENERGI210 (UiB), inspired by AeroDyn v15

arguments
    U (1,1) double {mustBePositive}      % mean wind speed (m/s)
    turbine char = '15MW'                % turbine folder (next to runBEM.m)
    % ---- Operating point (control strategy of turbine.txt if NaN) -------
    opt.RPM       (1,1) double = NaN     % imposed rotor speed (rpm); NaN = from control strategy
    opt.pitch     (1,1) double = NaN     % imposed pitch angle (deg); NaN = from control strategy
    % ---- Air ------------------------------------------------------------
    opt.rho       (1,1) double = 1.225   % air density (kg/m^3)
    % ---- BEM corrections (true = used, false = not used) ----------------
    opt.TipLoss   (1,1) logical = true   % Prandtl tip-loss factor
    opt.HubLoss   (1,1) logical = true   % Prandtl hub-loss factor
    opt.HighInd   (1,1) logical = true   % Buhl correction for high induction (a > 0.4)
    opt.TanInd    (1,1) logical = true   % include the tangential induction a'
    opt.AIDrag    (1,1) logical = true   % include drag when computing a
    opt.TIDrag    (1,1) logical = true   % include drag when computing a'
    % ---- Iterative BEM solver -------------------------------------------
    opt.tol       (1,1) double = 1e-6    % stop when a and a' change less than this
    opt.maxIter   (1,1) double = 500     % maximum number of iterations
    opt.relax     (1,1) double = 0.25    % relaxation factor (0 < relax <= 1)
end

%% 1. Read the turbine parameters, blade geometry and airfoil tables
% runBEM is called many times with the same turbine, so the files are read
% at the first call only and then kept in memory ("persistent" variable).
% They are read again when the turbine changes. Type "clear runBEM" to
% force the files to be read again.
persistent turb
folder = fullfile(fileparts(mfilename('fullpath')), turbine);
if isempty(turb) || ~strcmp(turb.folder, folder)
    if ~isfolder(folder)
        error('runBEM:noTurbine', 'Turbine folder not found: %s', folder)
    end
    turb = readTurbine(fullfile(folder, 'turbine.txt'));
    turb.blade  = readBlade(folder, turb.bladeFile);
    turb.folder = folder;
end
blade = turb.blade;

%% 2. Blade elements
% The blade file gives the geometry at N nodes along the blade. The blade
% is divided into the N-1 elements between two nodes. Each element is
% represented by its mid-point, with the average properties of its 2 nodes.
rNode       = turb.Rhub + blade.span;                         % radius of the nodes (m)
rotor.R     = rNode(end);                                    % rotor radius (m)
rotor.r     = (rNode(1:end-1) + rNode(2:end))/2;             % radius of the elements (m)
rotor.dr    = diff(rNode);                                   % width of the elements (m)
rotor.c     = (blade.chord(1:end-1) + blade.chord(2:end))/2; % chord (m)
rotor.twist = (blade.twist(1:end-1) + blade.twist(2:end))/2; % twist angle (deg)
rotor.B     = turb.B;                                        % number of blades (-)
rotor.Rhub  = turb.Rhub;                                     % hub radius (m)
rotor.name  = turb.name;                                     % turbine name
rotor.Prated = turb.Prated;                                  % rated power (W)

% Airfoil tables of the elements (column j = element j), turned into
% interpolation functions: Cl = rotor.ClFun(alpha, element number)
Ne    = numel(rotor.r);
ClTab = (blade.Cl(:,1:end-1) + blade.Cl(:,2:end))/2;
CdTab = (blade.Cd(:,1:end-1) + blade.Cd(:,2:end))/2;
rotor.ClFun = griddedInterpolant({blade.alpha, (1:Ne)'}, ClTab);
rotor.CdFun = griddedInterpolant({blade.alpha, (1:Ne)'}, CdTab);

%% 3. Rotor speed (control strategy)
% Keep the optimal tip-speed ratio, TSR = Omega*R/U, within the limits
if isnan(opt.RPM)
    RPM = turb.TSRopt*U/rotor.R * 60/(2*pi);
    RPM = min(max(RPM, turb.RPMmin), turb.RPMrated);
else
    RPM = opt.RPM;
end

%% 4. Pitch angle (control strategy)
% Ppitch(pitch) is the power (W) computed by the BEM for a pitch angle (deg)
%  - Below rated power: optimisation. fminbnd finds the pitch between 0 and
%    10 deg giving the largest power (it minimises -Ppitch).
%  - Above rated power: fzero solves Ppitch(pitch) = Prated, i.e. the
%    pitch is increased until the power is reduced to its rated value.
if isnan(opt.pitch)
    Ppitch = @(pitch) solveBEM(U, RPM, pitch, rotor, opt);
    pitch  = fminbnd(@(pitch) -Ppitch(pitch), 0, 10, optimset('TolX', 1e-2));
    if Ppitch(pitch) > turb.Prated
        pitch = fzero(@(pitch) Ppitch(pitch) - turb.Prated, [pitch, 40]);
    end
else
    pitch = opt.pitch;
end

%% 5. BEM calculation at the chosen operating point
[~, data] = solveBEM(U, RPM, pitch, rotor, opt);
end


%% ========================================================================
function [P, data] = solveBEM(U, RPM, pitch, rotor, opt)
% BEM calculation for given wind speed U (m/s), rotor speed RPM (rpm) and
% pitch angle (deg). Returns the power P (W) and all results in "data".

% Shorter names for the blade elements
r     = rotor.r;       % radius of the elements (m)
dr    = rotor.dr;      % width of the elements (m)
c     = rotor.c;       % chord (m)
twist = rotor.twist;   % twist angle (deg)
R     = rotor.R;       % rotor radius (m)
B     = rotor.B;       % number of blades
Ne    = numel(r);      % number of elements
element = (1:Ne)';     % element numbers, to read the airfoil tables

sigma = B*c./(2*pi*r);   % local solidity (-)
Omega = RPM*2*pi/60;     % rotor speed (rad/s)

%% Iterative solution for the induction factors a and a'
a  = zeros(Ne,1);   % axial induction factor (-)
ap = zeros(Ne,1);   % tangential induction factor (-)
converged = false;

for iter = 1:opt.maxIter

    % a. Flow angle phi between the relative wind and the rotor plane,
    %    and angle of attack alpha
    phi   = atan2((1-a)*U, (1+ap)*Omega.*r);       % (rad)
    alpha = phi*180/pi - twist - pitch;           % (deg)
    alpha = mod(alpha + 180, 360) - 180;          % keep alpha in [-180, 180[

    % b. Lift and drag coefficients from the airfoil tables
    Cl = rotor.ClFun(alpha, element);
    Cd = rotor.CdFun(alpha, element);

    % c. Force coefficients normal (Cn) and tangential (Ctan) to the rotor plane
    Cn   = Cl.*cos(phi) + opt.AIDrag*Cd.*sin(phi);
    Ctan = Cl.*sin(phi) - opt.TIDrag*Cd.*cos(phi);

    % d. Prandtl loss factor F (F = 1: no loss, F = 0: no load)
    %    It accounts for the finite number of blades near the tip and hub.
    F = ones(Ne,1);
    if opt.TipLoss
        f = B/2*(R - r)./(r.*abs(sin(phi)));
        F = F .* 2/pi.*acos(exp(-f));
    end
    if opt.HubLoss
        f = B/2*(r - rotor.Rhub)./(rotor.Rhub*abs(sin(phi)));
        F = F .* 2/pi.*acos(exp(-f));
    end

    % e. New axial induction factor (momentum theory)
    aNew = 1./(4*F.*sin(phi).^2./(sigma.*Cn) + 1);

    % High-induction correction: momentum theory is not valid when a > 0.4
    % (turbulent wake state). Where the local thrust coefficient CTloc is
    % larger than 0.96*F, Buhl's empirical relation gives a instead.
    if opt.HighInd
        CTloc = sigma.*(1-a).^2.*Cn./sin(phi).^2;
        k = CTloc > 0.96*F;
        aNew(k) = (18*F(k) - 20 - 3*sqrt(CTloc(k).*(50 - 36*F(k)) + 12*F(k).*(3*F(k) - 4))) ...
                  ./ (36*F(k) - 50);
    end

    % f. New tangential induction factor (angular momentum theory)
    if opt.TanInd
        apNew = 1./(4*F.*sin(phi).*cos(phi)./(sigma.*Ctan) - 1);
    else
        apNew = zeros(Ne,1);
    end

    % g. Convergence check, then update a and a'. Only a fraction "relax"
    %    of the change is applied, which keeps the iterations stable.
    change = max(abs([aNew - a; apNew - ap]));
    a  = a  + opt.relax*(aNew  - a);
    ap = ap + opt.relax*(apNew - ap);
    if change < opt.tol
        converged = true;
        break
    end
end

if ~converged
    warning('runBEM:noConvergence', ...
        'BEM not converged: U = %.2f m/s, RPM = %.2f, pitch = %.2f deg (change = %.1e)', ...
        U, RPM, pitch, change)
end

%% Aerodynamic loads along the blade
% Flow angle and airfoil coefficients with the final a and a'
phi   = atan2((1-a)*U, (1+ap)*Omega.*r);
alpha = phi*180/pi - twist - pitch;
alpha = mod(alpha + 180, 360) - 180;
Cl    = rotor.ClFun(alpha, element);
Cd    = rotor.CdFun(alpha, element);
W     = sqrt(((1-a)*U).^2 + ((1+ap)*Omega.*r).^2);   % relative wind speed (m/s)

% Loads per unit length on ONE blade, normal (pN) and tangential (pT) to
% the rotor plane. The drag is always included here.
pN = 1/2*opt.rho*W.^2.*c.*(Cl.*cos(phi) + Cd.*sin(phi));   % (N/m)
pT = 1/2*opt.rho*W.^2.*c.*(Cl.*sin(phi) - Cd.*cos(phi));   % (N/m)

dTdr = B*pN;      % thrust per unit length, all blades (N/m)
dQdr = B*pT.*r;   % torque per unit length, all blades (N)

%% Rotor thrust, torque, power and their coefficients
T = sum(dTdr.*dr);   % thrust (N)
Q = sum(dQdr.*dr);   % torque (N m)
P = Q*Omega;         % aerodynamic power (W)

A = pi*R^2;          % rotor swept area (m^2)
q = 1/2*opt.rho*U^2; % dynamic pressure of the wind (Pa)

data.turbine = rotor.name;
data.Prated  = rotor.Prated;
data.meanU = U;
data.RPM   = RPM;
data.pitch = pitch;
data.TSR   = Omega*R/U;      % tip-speed ratio (-)
data.R     = R;
data.P     = P;
data.T     = T;
data.Q     = Q;
data.Cp    = P/(q*A*U);      % power coefficient (-)
data.Ct    = T/(q*A);        % thrust coefficient (-)
data.Cq    = Q/(q*A*R);      % torque coefficient (-)

data.r     = r;
data.a     = a;
data.ap    = ap;
data.phi   = phi*180/pi;
data.alpha = alpha;
data.Cl    = Cl;
data.Cd    = Cd;
data.F     = F;
data.dTdr  = dTdr;
data.dQdr  = dQdr;

data.nIter     = iter;
data.converged = converged;
end


%% ========================================================================
function blade = readBlade(folder, bladeFile)
% Read the blade geometry (AeroDyn blade file) and the airfoil tables.
% All airfoil tables are stored on the same grid of angles of attack, so
% that they can be put side by side in a matrix (one column per node).

% Blade geometry: one row per node
geo = readNumbers(fullfile(folder, bladeFile), 'NumBlNds');
blade.span  = geo(:,1);   % distance from the blade root (m)
blade.twist = geo(:,5);   % twist angle (deg)
blade.chord = geo(:,6);   % chord length (m)
afID        = geo(:,7);   % airfoil number of each node (1 = first file)

% Airfoil tables (columns: alpha (deg), Cl, Cd, Cm), in alphabetical order
files = dir(fullfile(folder, 'Airfoils', '*.dat'));
[~, order] = sort({files.name});
files = files(order);
polar = cell(numel(files), 1);
alpha = [];
for k = 1:numel(files)
    polar{k} = readNumbers(fullfile(files(k).folder, files(k).name), 'NumAlf');
    alpha = [alpha; polar{k}(:,1)]; %#ok<AGROW>
end
blade.alpha = unique(alpha);   % common grid with all angles of attack (deg)

% Cl and Cd of each node on the common grid
Nnode = numel(blade.span);
blade.Cl = zeros(numel(blade.alpha), Nnode);
blade.Cd = zeros(numel(blade.alpha), Nnode);
for i = 1:Nnode
    p = polar{afID(i)};
    blade.Cl(:,i) = interp1(p(:,1), p(:,2), blade.alpha);
    blade.Cd(:,i) = interp1(p(:,1), p(:,3), blade.alpha);
end
end


function M = readNumbers(fileName, keyword)
% Read the table of numbers that follows the line containing "keyword"
% ('NumBlNds' in the blade file, 'NumAlf' in an airfoil file). This line
% starts with the number of rows. It is followed by two header lines
% (names and units of the columns), and then by the numbers.
txt  = splitlines(fileread(fileName));
k    = find(contains(txt, keyword), 1);    % line with the keyword
nRow = sscanf(txt{k}, '%d', 1);            % number of rows
rows = txt(k+3 : k+2+nRow);                % lines with the numbers
nCol = numel(sscanf(rows{1}, '%f'));       % number of columns
M    = sscanf(sprintf('%s ', rows{:}), '%f', [nCol, nRow])';
end


function turb = readTurbine(fileName)
% Read the turbine parameters: one "name = value" per line, where "%"
% starts a comment. Numbers are converted, other values are kept as text.
txt = splitlines(fileread(fileName));
for k = 1:numel(txt)
    str = strtrim(extractBefore([txt{k} '%'], '%'));   % remove the comment
    if isempty(str), continue, end
    parts = strtrim(split(str, '='));
    value = str2double(parts{2});
    if isnan(value), value = parts{2}; end            % text value
    turb.(parts{1}) = value;
end
end
