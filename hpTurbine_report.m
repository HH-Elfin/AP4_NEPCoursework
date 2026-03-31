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


%% Additional printing for report

% --- Template: Section 3 structured output ---

fprintf('\n=== SUBMISSION TEMPLATE OUTPUT (Section 3) ===\n');

% Top-level annulus quantities (stage 1 inlet, last stage exit)
st1   = results.stages(1);
st_n  = results.stages(results.n_stages);

fprintf('Hub-tip radius ratio at HP turbine inlet:  %.4f\n', st1.rh_rt_in);
fprintf('Hub radius at HP turbine inlet (m):        %.4f\n', st1.r_hub_in);
fprintf('Tip radius at HP turbine inlet (m):        %.4f\n', st1.r_tip_in);
fprintf('Hub radius at HP turbine exit  (m):        %.4f\n', st_n.r_hub_out);
fprintf('Tip radius at HP turbine exit  (m):        %.4f\n', st_n.r_tip_out);
fprintf('Blade height at HP turbine inlet (m):      %.4f\n', st1.h_in);
fprintf('Blade height at HP turbine exit  (m):      %.4f\n', st_n.h_out);
fprintf('Mid (mean) height radius (m):              %.4f\n', r_m);
fprintf('Stage loading psi:                         %.4f\n', results.psi);
fprintf('Flow coefficient phi:                      %.4f\n', results.phi);
fprintf('Mid-height axial velocity Ca (m/s):        %.4f\n', results.Ca);
fprintf('Shaft speed (rpm):                         %d\n',   N);

% Per-stage radial tables
lbl = {'Hub', 'Mid', 'Tip'};
for s = 1:results.n_stages
    st = results.stages(s);
    fprintf('\n--- Stage %d: Radial Summary ---\n', s);
    fprintf('%-40s  %10s  %10s  %10s\n', 'Quantity', 'Hub', 'Mid', 'Tip');
    fprintf('%-40s  %10.4f  %10.4f  %10.4f\n', 'Reaction Lambda',         st.Lambda_r(1),   st.Lambda_r(2),   st.Lambda_r(3));
    fprintf('%-40s  %10.2f  %10.2f  %10.2f\n', 'Blade speed U_in (m/s)',  st.U_r(1),        st.U_r(2),        st.U_r(3));
    fprintf('%-40s  %10.2f  %10.2f  %10.2f\n', 'Blade speed U_out (m/s)', st.U_r(1),        st.U_r(2),        st.U_r(3));  % constant r_m → same
    fprintf('%-40s  %10.2f  %10.2f  %10.2f\n', 'NGV inlet angle alpha1 (deg)',   st.alpha1_r(1),   st.alpha1_r(2),   st.alpha1_r(3));
    fprintf('%-40s  %10.2f  %10.2f  %10.2f\n', 'NGV exit angle alpha2 (deg)',    st.alpha2_r(1),   st.alpha2_r(2),   st.alpha2_r(3));
    fprintf('%-40s  %10.2f  %10.2f  %10.2f\n', 'Rotor inlet rel. angle beta2 (deg)', st.beta2_r(1), st.beta2_r(2), st.beta2_r(3));
    fprintf('%-40s  %10.2f  %10.2f  %10.2f\n', 'Rotor exit rel. angle beta3 (deg)',  st.beta3_r(1), st.beta3_r(2), st.beta3_r(3));
    fprintf('%-40s  %10.2f  %10.2f  %10.2f\n', 'Rotor exit abs. angle alpha3 (deg)', st.alpha3_r(1), st.alpha3_r(2), st.alpha3_r(3));
    fprintf('%-40s  %10.2f  %10.2f  %10.2f\n', 'NGV inlet velocity C1 (m/s)',    st.C1_r(1),   st.C1_r(2),   st.C1_r(3));
    fprintf('%-40s  %10.2f  %10.2f  %10.2f\n', 'NGV exit velocity C2 (m/s)',     st.C2_r(1),   st.C2_r(2),   st.C2_r(3));
    fprintf('%-40s  %10.2f  %10.2f  %10.2f\n', 'Rotor inlet rel. vel. V2r (m/s)',st.V2r_r(1),  st.V2r_r(2),  st.V2r_r(3));
    fprintf('%-40s  %10.2f  %10.2f  %10.2f\n', 'Rotor exit rel. vel. V3r (m/s)', st.V3r_r(1),  st.V3r_r(2),  st.V3r_r(3));
    fprintf('%-40s  %10.2f  %10.2f  %10.2f\n', 'Rotor exit abs. vel. C3 (m/s)',  st.C3_r(1),   st.C3_r(2),   st.C3_r(3));
end