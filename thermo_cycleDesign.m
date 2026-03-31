clc; clear;

%% Inputs from coursework & design point

% Cruise conditions from coursework
cruiseMach = 0.83;
cruiseAltitude = 35000*0.3048; % m

% Values from constraint analysis
maxSFC = 1.745807425735283e-05; % kg/Ns, target. If we're higher the NEP won't meet design reqs
maxThrust = 8.750760795000001e+05 /2; % N, hard minimum
cruiseThrust = 1.442785320547751e+05 /2; % N, hard target

% Parameters from coursework
polytropicEfficiency_compressor = 0.915;
polytropicEfficiency_HPTurbine = 0.925;
polytropicEfficiency_LPTurbine = 0.915;
isentropicEfficiency_intake = 0.98;
thermalEfficiency_burner = 0.98;
isentropicEfficiency_fan = 0.91;
isentropicEfficiency_exitNozzle = 0.985;
pressureDrop_chamber = 0.04;
pressureDrop_bypass = 0.035;
mechanicalEfficiency = 0.985;

% Gas properties
fuel_calorificValue = 43100000; % J/kgK

air_specHeat_constPressure = 1005; % J/kgK
air_specHeatRatio = 1.4;
air_R = 287; % J/kgK

postCombGas_specHeat_constPressure = 1148; % J/kgK
postCombGas_specHeatRatio = 1.333;
postCombGas_R = 287; % J/kgK

% Design constraints
fanHubTipDiameterRatio = 0.26;
lim_max_turbineEntryTemp = 1950; % K
lim_max_overallPressureRatio = 50;
lim_max_IPCompressorPressureRatio = 3.2;
lim_max_fanDiameter = 3.2; % m
lim_max_fanPressureRatio = 2.2;
lim_min_fanInletMachNo = 0.4;
lim_max_fanInletMachNo = 0.65;
lim_max_bypassRatio = 11;
lim_min_nozzleExitVelRatio = 0.7;
lim_max_nozzleExitVelRatio = 0.85;

% Optimisation starting point TODO justify these values - maybe use A350-900 engine?
pi_cHP_init = 11;
pi_cIP_init = 3;
To4_init = 1600;
pi_fc_init = 1.5;
pi_fb_init = 1.65;
B_init = 9.6;

%% Setup of structures to send to functions

designParameters.cruiseMach                          = cruiseMach;
designParameters.cruiseAltitude                      = cruiseAltitude; % m
designParameters.cruiseThrust                        = cruiseThrust;
designParameters.maxSFC                              = maxSFC;

designParameters.polytropicEfficiency_compressor     = polytropicEfficiency_compressor;
designParameters.polytropicEfficiency_HPTurbine      = polytropicEfficiency_HPTurbine;
designParameters.polytropicEfficiency_LPTurbine      = polytropicEfficiency_LPTurbine;
designParameters.isentropicEfficiency_intake         = isentropicEfficiency_intake;
designParameters.thermalEfficiency_burner            = thermalEfficiency_burner;
designParameters.isentropicEfficiency_fan            = isentropicEfficiency_fan;
designParameters.isentropicEfficiency_exitNozzle     = isentropicEfficiency_exitNozzle;
designParameters.pressureDrop_chamber                = pressureDrop_chamber;
designParameters.pressureDrop_bypass                 = pressureDrop_bypass;
designParameters.mechanicalEfficiency                = mechanicalEfficiency;

designParameters.fuel_calorificValue                 = fuel_calorificValue;
designParameters.air_specHeat_constPressure          = air_specHeat_constPressure;
designParameters.air_specHeatRatio                   = air_specHeatRatio;
designParameters.air_R                               = air_R;
designParameters.postCombGas_specHeat_constPressure  = postCombGas_specHeat_constPressure;
designParameters.postCombGas_specHeatRatio           = postCombGas_specHeatRatio;
designParameters.postCombGas_R                       = postCombGas_R;

designParameters.fanHubTipDiameterRatio              = fanHubTipDiameterRatio;
designParameters.lim_max_turbineEntryTemp            = lim_max_turbineEntryTemp;
designParameters.lim_max_overallPressureRatio        = lim_max_overallPressureRatio;
designParameters.lim_max_IPCompressorPressureRatio   = lim_max_IPCompressorPressureRatio;
designParameters.lim_max_fanDiameter                 = lim_max_fanDiameter;
designParameters.lim_max_fanPressureRatio            = lim_max_fanPressureRatio;
designParameters.lim_min_fanInletMachNo              = lim_min_fanInletMachNo;
designParameters.lim_max_fanInletMachNo              = lim_max_fanInletMachNo;
designParameters.lim_max_bypassRatio                 = lim_max_bypassRatio;
designParameters.lim_min_nozzleExitVelRatio          = lim_min_nozzleExitVelRatio;
designParameters.lim_max_nozzleExitVelRatio          = lim_max_nozzleExitVelRatio;

%% Optimisation setup

% Initial point and bounds for design parameters
x0  = [pi_cHP_init, pi_cIP_init, To4_init, pi_fc_init, pi_fb_init, B_init];
lb  = [1, 1, 1200, 1, 1, 1];
ub  = [50,  lim_max_IPCompressorPressureRatio, lim_max_turbineEntryTemp, lim_max_fanPressureRatio, lim_max_fanPressureRatio, lim_max_bypassRatio];

% Objective function - minimise SFC
function SFC = objectiveSFC(x, params)
    try
        results = thermo_turbofanCycle(x, params);
        SFC = results.SFC;
        % Return large penalty if result is non-physical
        if ~isfinite(SFC) || SFC <= 0
            SFC = 1e6;
        end
    catch
        SFC = 1e6;
    end
end

% Constraints, as per brief (with error checking for constraint violations)
function [c, ceq] = cycleConstraints(x, params)
    try
        results = thermo_turbofanCycle(x, params);
        
        % Inequality constraints: c <= 0
        c(1) = results.OPR - 50;                          % OPR < 50
        c(2) = x(2) - 3.2;                                % pi_cIP < 3.2
        c(3) = results.fanDiameter - 3.2;                 % Fan diameter < 3.2 m
        c(4) = results.fanInletMach - 0.65;               % M2 < 0.65
        c(5) = 0.4 - results.fanInletMach;                % M2 > 0.4
        c(6) = x(4) - 2.2;                                % pi_fc < 2.2
        c(7) = x(5) - 2.2;                                % pi_fb < 2.2
        c(8) = x(3) - 1950;                               % TET < 1950 K
        c(9) = 0.7 - results.velocityRatio;               % V19/V9 > 0.7
        c(10) = results.velocityRatio - 0.85;             % V19/V9 < 0.85
        c(11) = (results.po4/1e6) - 1.0;                  % p04 < 1000 kPa
        
        % Equality constraint: pi_cHP = pi_cIP^k, calibrated after analysis
        % of exit swirl angle
        k = 1.7;
        ceq = log(x(1)) - k * log(x(2));
    catch
        % Return large positive constraint violations to push solver away
        c = ones(11,1) * 1e6;
        ceq = zeros(1, 1) * 1e6;
    end
end

options = optimoptions('fmincon', ...
    'Algorithm',                'interior-point', ...
    'Display',                  'iter', ...
    'MaxFunctionEvaluations',   10000, ...
    'MaxIterations',            200, ...
    'OptimalityTolerance',      1e-10, ...
    'StepTolerance',            1e-10, ...
    'ConstraintTolerance',      1e-12, ...
    'FiniteDifferenceType',     'central', ...
    'FiniteDifferenceStepSize', 1e-8, ...
    'HessianApproximation',     'lbfgs');

obj     = @(x) objectiveSFC(x, designParameters);
nonlcon = @(x) cycleConstraints(x, designParameters);
[x_opt, SFC_opt] = fmincon(obj, x0, [], [], [], [], lb, ub, nonlcon, options);

%% Optimisation results

% Get results for design point
results_opt = thermo_turbofanCycle(x_opt, designParameters);

% Save results
save('optimised_results.mat', 'x_opt', 'results_opt', 'designParameters');

% Print
fprintf('\n=== OPTIMISED CYCLE RESULTS ===\n\n');

fprintf('--- Design Variables ---\n');
fprintf('HP Compressor PR:        %.4f\n',   x_opt(1));
fprintf('IP Compressor PR:        %.4f\n',   x_opt(2));
fprintf('TET:                     %.2f K\n', x_opt(3));
fprintf('Fan PR (core):           %.4f\n',   x_opt(4));
fprintf('Fan PR (bypass):         %.4f\n',   x_opt(5));
fprintf('Bypass Ratio:            %.4f\n',   x_opt(6));

fprintf('\n--- Performance ---\n');
fprintf('SFC:                     %.6f kg/kNs\n',  results_opt.SFC * 1000);
fprintf('Specific Thrust:         %.4f Ns/kg\n',   results_opt.specificThrust);
fprintf('Cruse Thrust:            %.2f kN\n',      results_opt.cruiseThrust/1000);
fprintf('Fuel-Air Ratio:          %.4f\n',          results_opt.fuelAirRatio);
fprintf('OPR:                     %.4f\n',          results_opt.OPR);
fprintf('Propulsive Efficiency:   %.2f %%\n',       results_opt.eta_propulsive * 100);
fprintf('Thermal Efficiency:      %.2f %%\n',       results_opt.eta_thermal * 100);
fprintf('Overall Efficiency:      %.2f %%\n',       results_opt.eta_overall * 100);


fprintf('\n--- Geometry ---\n');
fprintf('Fan Diameter:            %.4f m\n',  results_opt.fanDiameter);
fprintf('Fan Inlet Mach:          %.4f\n',    results_opt.fanInletMach);
fprintf('Fan Inlet Area:          %.4f m2\n', results_opt.A2);
fprintf('Core Nozzle Area:        %.4f m2\n', results_opt.A9);
fprintf('Bypass Nozzle Area:      %.4f m2\n', results_opt.A19);
fprintf('Core Nozzle Diameter:    %.4f m\n',  results_opt.D9);
fprintf('Bypass Nozzle Diameter:  %.4f m\n',  results_opt.D19);

fprintf('\n--- Mass Flows ---\n');
fprintf('Total Mass Flow:         %.4f kg/s\n', results_opt.mdot_total);
fprintf('Core Mass Flow:          %.4f kg/s\n', results_opt.mdot_core);
fprintf('Bypass Mass Flow:        %.4f kg/s\n', results_opt.mdot_bypass);

fprintf('\n--- Station Temperatures (K) ---\n');
fprintf('To2:                     %.4f\n', results_opt.To2);
fprintf('To21:                    %.4f\n', results_opt.To21);
fprintf('To25:                    %.4f\n', results_opt.To25);
fprintf('To3:                     %.4f\n', results_opt.To3);
fprintf('To4:                     %.4f\n', results_opt.To4);
fprintf('To45:                    %.4f\n', results_opt.To45);
fprintf('To5:                     %.4f\n', results_opt.To5);
fprintf('T9:                      %.4f\n', results_opt.T9);
fprintf('T19:                     %.4f\n', results_opt.T19);
fprintf('dTo:                     %.4f\n', results_opt.dTo);

fprintf('\n--- Station Pressures (Pa) ---\n');
fprintf('po2:                     %.2f\n', results_opt.po2);
fprintf('po21:                    %.2f\n', results_opt.po21);
fprintf('po25:                    %.2f\n', results_opt.po25);
fprintf('po3:                     %.2f\n', results_opt.po3);
fprintf('po4:                     %.2f\n', results_opt.po4);
fprintf('po45:                    %.2f\n', results_opt.po45);
fprintf('po5:                     %.2f\n', results_opt.po5);
fprintf('p9:                      %.2f\n', results_opt.p9);
fprintf('p19:                     %.2f\n', results_opt.p19);

fprintf('\n--- Exit Velocities ---\n');
fprintf('V9:                      %.4f m/s\n', results_opt.V9);
fprintf('V19:                     %.4f m/s\n', results_opt.V19);
fprintf('Velocity Ratio V19/V9:   %.4f\n',     results_opt.velocityRatio);

% --- Template: Section 2 missing outputs ---

fprintf('\n--- Ambient / Freestream Conditions ---\n');
fprintf('Ambient static pressure Pa:      %.4f kPa\n',  results_opt.pa / 1e3);
fprintf('Ambient static temperature Ta:   %.4f K\n',   results_opt.Ta);
fprintf('Flight velocity V0:              %.4f m/s\n', results_opt.V0);
fprintf('Inlet total temperature Toa:     %.4f K\n',   results_opt.To0);
fprintf('Inlet total pressure Poa:        %.4f kPa\n', results_opt.po0 / 1e3);

fprintf('\n--- Mass Flows (template fields) ---\n');
fprintf('Total inlet mass flow:           %.4f kg/s\n', results_opt.mdot_total);
fprintf('Bypass mass flow:                %.4f kg/s\n', results_opt.mdot_bypass);

fprintf('\n--- Bypass Stream (missing fields) ---\n');
fprintf('Fan exit pressure po13:          %.4f kPa\n', results_opt.po13 / 1e3);
fprintf('Fan exit temperature To13:       %.4f K\n',   results_opt.To13);
fprintf('Bypass nozzle exit total press.: %.4f kPa\n', results_opt.po19 / 1e3);

fprintf('\n--- Core Stream (missing fields) ---\n');
fprintf('IP compressor inlet press. Po23: %.4f kPa\n', results_opt.po21 / 1e3);
fprintf('IP compressor inlet temp.  To23: %.4f K\n',   results_opt.To21);

fprintf('\n--- IP/LP Turbine Exit (Po47/To47 = Po45/To45, no IP turbine) ---\n');
fprintf('Po47 (= Po45):                   %.4f kPa\n', results_opt.po47 / 1e3);
fprintf('To47 (= To45):                   %.4f K\n',   results_opt.To47);

fprintf('\n--- Nozzle Exit Geometry ---\n');
fprintf('Total nozzle exit area Aexit:    %.4f m2\n',  results_opt.A_exit);
fprintf('Nozzle exit diameter dexit:      %.4f m\n',   results_opt.D_exit);