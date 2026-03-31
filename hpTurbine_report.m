%% hpTurbine_report.m
% Final HP turbine design evaluation and formatted output.
% Calls hpTurbine_design with chosen design parameters, prints results
% in the format required by the submission template, and generates
% figures for the report.

clear;clc;

%% Cycle data (from previous results)

% Load in previous results and pass relevant ones back to struct
load('optimised_results.mat');
cycle_data.To4        = results_opt.To4;
cycle_data.To45       = results_opt.To45;
cycle_data.po4        = results_opt.po4;
cycle_data.po45       = results_opt.po45;
cycle_data.mdot_core  = results_opt.mdot_core;
cycle_data.f_a        = results_opt.fuelAirRatio;

% Other key parameters from brief
cycle_data.Cpg        = 1148;
cycle_data.gamma_g    = 1.333;
cycle_data.R          = 287;
cycle_data.eta_t_poly = 0.925;

%% Chosen design parameters from sweep
N = 11000;
r_m = 0.4;
Ma_x = 0.37;
Lambda_m = 0.5;
% TODO choose values from sweep
% TODO mention Lambda_m not being fixed at 0.5

%% Design function
results = hpTurbine_design(N, r_m, Ma_x, Lambda_m, cycle_data, 1);

%% Print results

function s = yn(tf)
    if tf; s = 'PASS'; else; s = 'FAIL'; end
end

fprintf('=== HP Turbine Design Test ===\n');
fprintf('Blade speed U_m:           %.2f m/s\n', results.U_m);
fprintf('Total dTo:                 %.2f K\n', results.dTo);
fprintf('Specific work w:           %.0f J/kg\n', results.w);
fprintf('Turbine mass flow:         %.2f kg/s\n', results.m_turb);
fprintf('Stage loading (per stage): %.4f\n', results.psi);
fprintf('Number of stages:          %d\n', results.n_stages);
fprintf('Flow coefficient:          %.4f\n', results.phi);

fprintf('\n--- Velocity Triangles (mid-height, all stages) ---\n');
fprintf('Axial velocity Ca:         %.2f m/s\n', results.Ca);
fprintf('alpha1 (NGV inlet):        %.2f deg\n', 0);
fprintf('alpha2 (NGV exit):         %.2f deg\n', results.alpha2);
fprintf('alpha3 (rotor exit):       %.2f deg\n', results.alpha3);
fprintf('beta2  (rotor inlet rel):  %.2f deg\n', results.beta2);
fprintf('beta3  (rotor exit rel):   %.2f deg\n', results.beta3);
fprintf('C1:                        %.2f m/s\n', results.C1);
fprintf('C2:                        %.2f m/s\n', results.C2);
fprintf('C3:                        %.2f m/s\n', results.C3);
fprintf('V2r:                       %.2f m/s\n', results.V2r);
fprintf('V3r:                       %.2f m/s\n', results.V3r);
fprintf('Reaction (mid):            %.4f\n',     results.Lambda_m);

fprintf('\n--- Per-Stage Annulus Geometry ---\n');
for s = 1:results.n_stages
    st = results.stages(s);
    fprintf('  Stage %d:\n', s);
    fprintf('    To_in / To_out:        %.2f / %.2f K\n',  st.To_in, st.To_out);
    fprintf('    po_in / po_out:        %.2f / %.2f kPa\n', st.po_in/1e3, st.po_out/1e3);
    fprintf('    Rotor inlet:  h=%.4f m,  r_h=%.4f m,  r_t=%.4f m\n', ...
            st.h_in,  st.r_hub_in,  st.r_tip_in);
    fprintf('    Rotor exit:   h=%.4f m,  r_h=%.4f m,  r_t=%.4f m\n', ...
            st.h_out, st.r_hub_out, st.r_tip_out);
    fprintf('    Hub/tip ratio (inlet): %.4f\n', st.r_hub_in / st.r_tip_in);
end

%% Constraint summary

fprintf('\n--- Constraint Checks ---\n');

% Brief constraints
fprintf('psi < 2.45:                %s  (psi = %.4f)\n', ...
        yn(results.psi < 2.45), results.psi);
fprintf('Ma_x in [0.32, 0.40]:     %s  (Ma_x = %.4f)\n', ...
        yn(Ma_x >= 0.32 && Ma_x <= 0.40), Ma_x);
fprintf('N in [8000, 11000] rpm:    %s  (N = %d)\n', ...
        yn(N >= 8000 && N <= 11000), N);
fprintf('r_m in [0.3, 0.4] m:      %s  (r_m = %.3f)\n', ...
        yn(r_m >= 0.3 && r_m <= 0.4), r_m);
fprintf('h_in >= 0.04 m (stg 1):   %s  (h = %.4f m)\n', ...
        yn(results.stages(1).h_in >= 0.04), results.stages(1).h_in);
fprintf('|alpha3_exit| < 15 deg:   %s  (alpha3 = %.2f deg)\n', ...
        yn(abs(results.alpha3) < 15), results.alpha3);

% Implicit constraints
fprintf('M2r_hub < 0.75 (stg 1):   %s  (M2r_hub = %.4f)\n', ...
        yn(results.stages(1).M2r_r(1) < 0.75), results.stages(1).M2r_r(1));
fprintf('Lambda_hub > 0 (stg 1):   %s  (Lambda_hub = %.4f)\n', ...
        yn(results.stages(1).Lambda_r(1) > 0), results.stages(1).Lambda_r(1));
fprintf('phi in [0.4, 1.6]:        %s  (phi = %.4f)\n', ...
        yn(results.phi >= 0.4 && results.phi <= 1.6), results.phi);

%% Velocity triangle figures

% Generate a velocity triangle plot at mid-height for the report.
% Show both the inlet triangle (C2, V2r, U) and exit triangle
% (C3, V3r, U) side by side or overlaid.
% Optional: also plot hub and tip triangles for comparison.

%% Annulus cross-section figure

% Simple 2D plot showing the meridional view of the HP turbine:
% hub and tip radii at inlet and exit, with r_m marked.
% Helps visualise the annulus flare and blade heights.