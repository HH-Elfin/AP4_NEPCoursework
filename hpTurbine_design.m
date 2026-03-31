function results = hpTurbine_design(N, r_m, Ma_x, Lambda_m, cycle_data, n_stages_override)
% hpTurbine_design  Complete HP turbine meanline + free vortex design.
%
%   results = hp_turbine_design(N, r_m, Ma_x, cycle_data)
%
%   INPUTS
%       N          – shaft speed (rpm)
%       r_m        – mid-height radius (m)
%       Ma_x       – axial Mach number at stage 1 rotor inlet (absolute)
%       cycle_data – struct with fields from Section 2:
%                    .To4, .To45, .po4, .po45, .mdot_core, .f_a,
%                    .Cpg, .gamma_g, .R, .eta_t_poly
%
%   OUTPUTS
%       results    – struct containing all design quantities and
%                    constraint flags

% TODO mention equal work as assumption

    %% Unpack input data

    To4        = cycle_data.To4;        % HP turbine entry total temperature (K)
    To45       = cycle_data.To45;       % HP turbine exit total temperature (K)
    po4        = cycle_data.po4;        % HP turbine entry total pressure (Pa)
    po45       = cycle_data.po45;       % HP turbine exit total pressure (Pa)
    mdot_core  = cycle_data.mdot_core;     % Core mass flow (kg/s)
    f_a        = cycle_data.f_a;        % Actual fuel-air ratio
    Cpg        = cycle_data.Cpg;        % Post-combustion Cp (J/kgK)
    gamma_g    = cycle_data.gamma_g;    % Post-combustion gamma
    R          = cycle_data.R;          % Gas constant (J/kgK)
    eta_t_poly = cycle_data.eta_t_poly; % HP turbine polytropic efficiency

    %% Determine fixed quantities

    % Total HP turbine temperature drop (K)
    dTo = To4 - To45;

    % Turbine mass flow includes fuel addition (kg/s)
    m_turb = mdot_core * (1 + f_a);

    % Blade speed at mid-height (m/s)
    omega = 2 * pi * N / 60;   % angular velocity (rad/s)
    U_m = omega * r_m;

    % Specific work extracted by the HP turbine (J/kg)
    w = Cpg * dTo;

    %% Determine no. of stages

    psi_max = 2.45;
    psi_1   = w / U_m^2;

    if nargin < 6 || isempty(n_stages_override)
        % Automatic selection based on loading limit
        if psi_1 < psi_max
            n_stages  = 1;
        elseif (w/2)/U_m^2 < psi_max
            n_stages  = 2;
        elseif (w/3)/U_m^2 < psi_max
            n_stages  = 3;
        else
            n_stages  = NaN;
        end
    else
        % Designer-specified stage count — validate it is feasible
        n_stages = n_stages_override;
        if (w / n_stages) / U_m^2 >= psi_max
            warning('hpTurbine_design: specified %d stages gives psi = %.3f >= %.2f', ...
                n_stages, (w/n_stages)/U_m^2, psi_max);
        end
    end

    if isnan(n_stages)
        % Cannot satisfy loading even in 3 stages — flag and return
        results.n_stages = NaN;
        results.psi      = psi_1;
        return
    end

    dTo_stage = dTo / n_stages;
    psi       = (w / n_stages) / U_m^2;

    % Iterative solve of Ca to fix circular dependency
    Ca = Ma_x * sqrt(gamma_g * R * To4); % axial-only initial guess
    for iter = 1:50
        phi_iter    = Ca / U_m;
        tan_b3_iter = 0.5 * (psi / phi_iter + 2*Lambda_m / phi_iter);
        tan_b2_iter = 0.5 * (psi / phi_iter - 2*Lambda_m / phi_iter);
        tan_a2_iter = tan_b2_iter + U_m / Ca;
        alpha2_iter = atand(tan_a2_iter);
        C2_iter     = Ca / cosd(alpha2_iter);
        T2_iter     = To4 - C2_iter^2 / (2*Cpg);
        Ca_new      = Ma_x * sqrt(gamma_g * R * T2_iter);
        if abs(Ca_new - Ca) < 1e-6; break; end
        Ca = Ca_new;
    end
    
    % Mid-height design parameters (same for all stages)
    phi    = Ca / U_m;
    tan_b3 = 0.5 * (psi / phi + 2*Lambda_m / phi);
    tan_b2 = 0.5 * (psi / phi - 2*Lambda_m / phi);
    beta2  = atand(tan_b2);
    beta3  = atand(tan_b3);
    tan_a2 = tan_b2 + U_m / Ca;
    tan_a3 = tan_b3 - U_m / Ca;
    alpha2 = atand(tan_a2);
    alpha3 = atand(tan_a3);
    
    % Absolute and relative velocities at mid-height
    C1  = Ca; % axial entry to NGV, alpha1 = 0
    C2  = Ca / cosd(alpha2);
    C3  = Ca / cosd(alpha3);
    V2r = Ca / cosd(beta2);
    V3r = Ca / cosd(beta3);

    %% Per-stage calculations

    for s = 1:n_stages

        % Stage inlet & outlet total temperatures
        To_in = To4 - (s-1)*dTo_stage;
        To_out = To4 - s * dTo_stage;

        % Stage inlet & outlet total pressures (via polytropic relation)
        exponent = gamma_g / (eta_t_poly * (gamma_g - 1));
        
        po_in = po4 * (To_in  / To4)^exponent;
        po_out = po4 * (To_out / To4)^exponent;
        
        % Station 2: rotor inlet static conditions
        T2    = To_in  - C2^2 / (2*Cpg);
        p2    = po_in  * (T2 / To_in )^(gamma_g/(gamma_g-1));
        rho2  = p2 / (R * T2);
        A2    = m_turb / (rho2 * Ca);
        h2    = A2 / (2 * pi * r_m);
        r_hub_in = r_m - h2/2;
        r_tip_in = r_m + h2/2;

        % Station 3: rotor exit static conditions
        T3    = To_out - C3^2 / (2*Cpg);
        p3    = po_out * (T3 / To_out)^(gamma_g/(gamma_g-1));
        rho3  = p3 / (R * T3);
        A3    = m_turb / (rho3 * Ca);
        h3    = A3 / (2 * pi * r_m);
        r_hub_out = r_m - h3/2;
        r_tip_out = r_m + h3/2;

        % Free vortex at hub, mid, tip
        % Radii to evaluate: hub and tip at rotor inlet (worst case for M2r)
        % Mid is already known; store all three as [hub, mid, tip]
        r_vec = [r_hub_in, r_m, r_tip_in];   % rotor inlet stations
        n_rad = numel(r_vec);

        alpha1_r = zeros(1, n_rad);   % always zero (axial NGV entry)
        alpha2_r = zeros(1, n_rad);
        alpha3_r = zeros(1, n_rad);
        beta2_r  = zeros(1, n_rad);
        beta3_r  = zeros(1, n_rad);
        U_r      = zeros(1, n_rad);
        C1_r     = zeros(1, n_rad);
        C2_r     = zeros(1, n_rad);
        C3_r     = zeros(1, n_rad);
        V2r_r    = zeros(1, n_rad);
        V3r_r    = zeros(1, n_rad);
        M2r_r    = zeros(1, n_rad);
        Lambda_r  = zeros(1, n_rad);

        for k = 1:n_rad
            r = r_vec(k);
            U_r(k) = omega * r;

            % Eq. 9.27 — free vortex angles
            tan_a2r = (r_m/r) * tand(alpha2);
            tan_a3r = (r_m/r) * tand(alpha3);
            tan_b2r = (r_m/r) * tand(alpha2) - (r/r_m) * (U_m/Ca);
            tan_b3r = (r_m/r) * tand(alpha3) + (r/r_m) * (U_m/Ca);

            alpha2_r(k) = atand(tan_a2r);
            alpha3_r(k) = atand(tan_a3r);
            beta2_r(k)  = atand(tan_b2r);
            beta3_r(k)  = atand(tan_b3r);

            % Velocities
            C1_r(k)  = Ca;                          % axial entry, alpha1 = 0
            C2_r(k)  = Ca / cosd(alpha2_r(k));
            C3_r(k)  = Ca / cosd(alpha3_r(k));
            V2r_r(k) = Ca / cosd(beta2_r(k));
            V3r_r(k) = Ca / cosd(beta3_r(k));

            % Local static temperature at rotor inlet (To constant radially)
            T2_r       = To_in - C2_r(k)^2 / (2*Cpg);
            M2r_r(k)   = V2r_r(k) / sqrt(gamma_g * R * T2_r);

            % Reaction at this radius (Eq. 9.23 applied locally)
            Lambda_r(k) = Ca / (2*U_r(k)) * (tan_b3r - tan_b2r);
        end
        
        % Results per stage
        st.To_in      = To_in;
        st.To_out     = To_out;
        st.po_in      = po_in;
        st.po_out     = po_out;

        st.A_in       = A2;          st.A_out      = A3;
        st.h_in       = h2;          st.h_out      = h3;
        st.r_hub_in   = r_hub_in;    st.r_hub_out  = r_hub_out;
        st.r_tip_in   = r_tip_in;    st.r_tip_out  = r_tip_out;
        st.rh_rt_in   = r_hub_in / r_tip_in;

        st.U_r        = U_r;         % [hub, mid, tip]  (m/s)
        st.alpha1_r   = alpha1_r;
        st.alpha2_r   = alpha2_r;
        st.alpha3_r   = alpha3_r;
        st.beta2_r    = beta2_r;
        st.beta3_r    = beta3_r;
        st.C1_r       = C1_r;
        st.C2_r       = C2_r;
        st.C3_r       = C3_r;
        st.V2r_r      = V2r_r;
        st.V3r_r      = V3r_r;
        st.M2r_r      = M2r_r;
        st.Lambda_r   = Lambda_r;

        % Constraint flags
        st.ok_h_min       = (h2 >= 0.04);
        st.ok_M2r_hub     = (M2r_r(1) < 0.75);   % index 1 = hub (worst case)
        st.ok_Lambda_hub  = (Lambda_r(1) > 0);

        stages(s) = st;
        
    end

    %% Constraint checking
    % --- Explicit (from brief) ---
    % - psi < 2.45
    % - n_stages <= 3
    % - h_inlet >= 0.04 m
    % - abs(alpha_3_last_stage) < 15 deg  (exit swirl)
    % - 0.32 <= Ma_x <= 0.4
    % - 8000 <= N <= 11000
    % - 0.3 <= r_m <= 0.4
    %
    % --- Implicit (good practice, flag but don't hard-reject) ---
    % - Lambda_hub >= 0         (hub reaction non-negative)
    % - HTR_inlet ~ 0.85–0.92  (reasonable hub-tip ratio)
    % - AN^2 check              (blade stress indicator)
    % - Absolute Mach at NGV exit (C2/a2) — check for transonic
    % - Relative Mach at rotor inlet (V2r/a2) — check < ~0.9
    % - Annulus flare angle between inlet and exit — check < ~25 deg

    %% Pack results

    % TODO add more as we continue
    % Global design parameters
    results.N          = N;           % shaft speed (rpm)
    results.r_m        = r_m;         % mid-height radius (m)
    results.Ma_x       = Ma_x;        % axial Mach number at stage 1 rotor inlet
    results.Lambda_m   = Lambda_m;    % mid-height reaction (input)
    results.omega      = omega;        % angular velocity (rad/s)
    results.U_m        = U_m;         % mid-height blade speed (m/s)

    % Cycle-derived quantities
    results.dTo        = dTo;         % total HP turbine temperature drop (K)
    results.dTo_stage  = dTo_stage;   % temperature drop per stage (K)
    results.m_turb     = m_turb;      % turbine mass flow (kg/s)
    results.w          = w;           % total specific work (J/kg)
    results.n_stages   = n_stages;    % number of stages

    % Mid-height velocity triangle (same for all stages)
    results.psi        = psi;         % stage loading
    results.phi        = phi;         % flow coefficient
    results.Ca         = Ca;          % axial velocity (m/s)

    results.alpha1     = 0;           % NGV inlet angle (deg) - axial entry
    results.alpha2     = alpha2;      % NGV exit / rotor inlet absolute angle (deg)
    results.alpha3     = alpha3;      % rotor exit absolute angle / exit swirl (deg)
    results.beta2      = beta2;       % rotor inlet relative angle (deg)
    results.beta3      = beta3;       % rotor exit relative angle (deg)

    results.C1         = Ca;          % NGV inlet velocity = Ca (m/s)
    results.C2         = C2;          % NGV exit / rotor inlet absolute velocity (m/s)
    results.C3         = C3;          % rotor exit absolute velocity (m/s)
    results.V2r        = V2r;         % rotor inlet relative velocity (m/s)
    results.V3r        = V3r;         % rotor exit relative velocity (m/s)

    % Whirl components (useful for free vortex scaling)
    results.Cw2        = Ca * tand(alpha2);
    results.Cw3        = Ca * tand(alpha3);

    % Mid-height relative Mach at rotor inlet (constraint check)
    T2_mid             = To4 - C2^2 / (2*Cpg);
    results.M2r_mid    = V2r / sqrt(gamma_g * R * T2_mid);

    % Per-stage struct array
    % stages(s) fields:
    %   Thermodynamic state
    %     .To_in, .To_out          total temperature at NGV inlet / rotor exit (K)
    %     .po_in, .po_out          total pressure at NGV inlet / rotor exit (Pa)
    %
    %   Annulus geometry — rotor INLET (station 2)
    %     .A_in                    annulus flow area (m^2)
    %     .h_in                    blade height (m)
    %     .r_hub_in                hub radius (m)
    %     .r_tip_in                tip radius (m)
    %     .rh_rt_in                hub-to-tip radius ratio
    %
    %   Annulus geometry — rotor EXIT (station 3)
    %     .A_out                   annulus flow area (m^2)
    %     .h_out                   blade height (m)
    %     .r_hub_out               hub radius (m)
    %     .r_tip_out               tip radius (m)
    %
    %   Radial variation [hub, mid, tip] at rotor INLET
    %     .U_in(3)                 blade speed (m/s)
    %     .alpha1_r(3)             NGV inlet angle (deg)
    %     .alpha2_r(3)             NGV exit angle (deg)
    %     .beta2_r(3)              rotor inlet relative angle (deg)
    %     .C1_r(3)                 NGV inlet velocity (m/s)
    %     .C2_r(3)                 NGV exit velocity (m/s)
    %     .V2r_r(3)                rotor inlet relative velocity (m/s)
    %     .M2r_r(3)                rotor inlet relative Mach number
    %     .Lambda_r_in(3)          reaction at hub/mid/tip
    %
    %   Radial variation [hub, mid, tip] at rotor EXIT
    %     .U_out(3)                blade speed (m/s)  [= U_in for constant r_m]
    %     .alpha3_r(3)             rotor exit absolute angle (deg)
    %     .beta3_r(3)              rotor exit relative angle (deg)
    %     .C3_r(3)                 rotor exit absolute velocity (m/s)
    %     .V3r_r(3)                rotor exit relative velocity (m/s)
    %
    %   Constraint flags (true = PASS)
    %     .ok_h_min                blade height >= 0.04 m (rotor inlet)
    %     .ok_M2r_hub              hub relative Mach < 0.75
    %     .ok_Lambda_hub           hub reaction > 0
    %     .ok_swirl                |alpha3| < 15 deg (last stage only meaningful)

    results.stages     = stages;      % struct array, length n_stages

    % Top-level constraint flags
    results.ok_psi      = (psi < 2.45);
    results.ok_phi      = (phi >= 0.4 && phi <= 1.6);
    results.ok_Ma_x     = (Ma_x >= 0.32 && Ma_x <= 0.40);
    results.ok_N        = (N >= 8000 && N <= 11000);
    results.ok_r_m      = (r_m >= 0.3 && r_m <= 0.4);
    results.ok_stages   = ~isnan(n_stages);
    results.ok_swirl    = (abs(alpha3) < 15);   % mid-height exit swirl

    % Stage 1 blade height and hub Mach (filled once stages loop is complete)
    if results.ok_stages
        results.ok_h_min    = stages(1).ok_h_min;
        results.ok_M2r_hub  = stages(1).ok_M2r_hub;
        results.ok_Lambda_hub = stages(1).ok_Lambda_hub;
    else
        results.ok_h_min      = false;
        results.ok_M2r_hub    = false;
        results.ok_Lambda_hub = false;
    end
end